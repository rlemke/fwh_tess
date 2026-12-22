"""A classifier for single-transit candidates, trained without any real planet.

The rule-based vetoes in singles.py remove what can be named (a gap edge, a dip
the background explains, a dip a step or ramp fits better). What is left
upside down still looks like a transit to those tests. This module learns the
difference from examples instead:

* positives: transits INJECTED into the no-TCE control stars, as the detector
  recovered them (its own t0, duration and features, not the truth);
* negatives: what the detector finds in the same stars searched UPSIDE DOWN,
  which by construction contains no transit.

No Planet Hunters star is a control, so the PHT list never enters training and
stays a clean test of real events. Each candidate becomes two views of the
light curve around it -- local (±3 durations, 64 bins) and wide
(±max(2.5 d, 5 durations), 128 bins) -- with five channels each: flux,
background, the two flux-weighted centroids and the fraction of cadences
present. A small 1-D CNN reads both views plus the detector's scalar features.

Three stages, each a subcommand::

    python -m tesstransit.classify build --run RUN --lc-dir LC --out RUN/views.npz
    python -m tesstransit.classify train --views A.npz B.npz ... --out model.pt
    python -m tesstransit.classify score --model model.pt --views RUN/views.npz \
        --run RUN

``score`` writes observed-cnn.jsonl and inverted-cnn.jsonl beside the run's
own files, with a ``cnn`` probability on every scored event (injected hits
included), so ``singles match`` evaluates the ``cnn`` vetoes unchanged.
Training folds are split by star (TIC), never by event, since one star's
events share its systematics.
"""

from __future__ import annotations

import argparse
import json
import os
from multiprocessing import Pool
from pathlib import Path
from typing import Any

import numpy as np

from .singles import _read, trapezoid

N_LOCAL = 64
N_WIDE = 128
CHANNELS = ("flux", "bkg", "centr1", "centr2", "fill")
SCALARS = (
    "log_snr",
    "log_dur",
    "dbic",
    "dbic_null",
    "bkg_t",
    "depth_kept",
    "asym",
    "near_dump",
    "edge_d",
    "alt_step",
    "alt_ramp",
    "alt_wiggle",
    "has_dbic",
)
MIN_SNR = 5.0  # train on 5-6 too: upside-down candidates are scarce
CAD_D = 2 / 1440


def load_full(path: str) -> dict[str, Any]:
    """Like singles.load, plus the flux-weighted centroids."""
    from astropy.io import fits

    with fits.open(path) as h:
        d = h[1].data
        tic, sec = int(h[0].header["TICID"]), int(h[0].header["SECTOR"])
        cols = {
            k: np.asarray(d[k], float)
            for k in ("TIME", "PDCSAP_FLUX", "SAP_BKG", "MOM_CENTR1", "MOM_CENTR2")
        }
        q = np.asarray(d["QUALITY"], np.int64)
    ok = q == 0
    for v in cols.values():
        ok &= np.isfinite(v)
    med = np.median(cols["PDCSAP_FLUX"][ok])
    return {
        "tic": tic,
        "sector": sec,
        "t": cols["TIME"][ok],
        "f": cols["PDCSAP_FLUX"][ok] / med,
        "bkg": cols["SAP_BKG"][ok] / med,
        "c1": cols["MOM_CENTR1"][ok],
        "c2": cols["MOM_CENTR2"][ok],
    }


def _bin(x: np.ndarray, y: np.ndarray, lo: float, hi: float, n: int) -> np.ndarray:
    idx = np.floor((x - lo) / (hi - lo) * n).astype(int)
    ok = (idx >= 0) & (idx < n)
    s = np.bincount(idx[ok], y[ok], n)
    c = np.bincount(idx[ok], None, n)
    with np.errstate(invalid="ignore"):
        return np.where(c > 0, s / np.maximum(c, 1), 0.0)


def _view(
    t: np.ndarray,
    chans: dict[str, np.ndarray],
    t0: float,
    dur: float,
    depth: float,
    half: float,
    n: int,
) -> np.ndarray:
    """(5, n): flux and background in units of the depth, centroids in their own
    scatter, and the fraction of the expected cadences in each bin."""
    sel = np.abs(t - t0) < half
    out = np.zeros((len(CHANNELS), n), np.float32)
    if sel.sum() < 10:
        return out
    x = t[sel] - t0
    oot = np.abs(x) >= dur / 2
    if oot.sum() < 5:
        oot = np.ones_like(x, bool)
    dep = max(depth, 1e-5)
    for i, k in enumerate(("f", "bkg")):
        y = chans[k][sel]
        y = (y - np.median(y[oot])) / dep
        out[i] = np.clip(_bin(x, y, -half, half, n), -5, 5)
    for i, k in ((2, "c1"), (3, "c2")):
        y = chans[k][sel]
        y = y - np.median(y[oot])
        s = 1.4826 * np.median(np.abs(y[oot])) or 1.0
        # a bin mean of m cadences has scatter s / sqrt(m)
        m = max(1.0, (2 * half / n) / CAD_D)
        out[i] = np.clip(_bin(x, y / (s / np.sqrt(m)), -half, half, n), -10, 10)
    cnt = np.bincount(
        np.clip(((x + half) / (2 * half) * n).astype(int), 0, n - 1), None, n
    )
    out[4] = np.minimum(cnt / ((2 * half / n) / CAD_D), 1.0)
    return out


def scalars(e: dict[str, Any]) -> np.ndarray:
    def slog(v: float | None) -> float:
        v = 0.0 if v is None else float(v)
        return float(np.sign(v) * np.log1p(abs(v)))

    alt = e.get("alt") or ""
    return np.array(
        [
            np.log(e["snr"]),
            np.log(e["dur_h"]),
            slog(e.get("dbic")),
            slog(e.get("dbic_null")),
            float(np.clip(e.get("bkg_t", 0.0), -10, 10)) / 5,
            float(np.clip(e.get("depth_kept", 1.0), -2, 3)),
            float(np.clip(e.get("asym", 0.0), -3, 3)),
            float(bool(e.get("near_dump"))),
            min(float(e.get("edge_d", 5.0)), 2.0),
            float(alt == "step"),
            float(alt == "ramp"),
            float(alt == "wiggle"),
            float(e.get("dbic") is not None),
        ],
        np.float32,
    )


def views_of(lc: dict[str, Any], f: np.ndarray, e: dict[str, Any]) -> tuple:
    t = lc["t"]
    chans = {"f": f, "bkg": lc["bkg"], "c1": lc["c1"], "c2": lc["c2"]}
    dur = e["dur_h"] / 24.0
    dep = e["depth_ppm"] / 1e6
    loc = _view(t, chans, e["t0"], dur, dep, 3 * dur, N_LOCAL)
    wide = _view(t, chans, e["t0"], dur, dep, max(2.5, 5 * dur), N_WIDE)
    return loc, wide, scalars(e)


def _eligible(e: dict[str, Any] | None) -> bool:
    return bool(e) and e["snr"] >= MIN_SNR


def _build_one(job: tuple) -> list[tuple]:
    """Every scorable candidate of one light curve: (kind, index, views)."""
    path, key, obs, inv, control = job
    try:
        lc = load_full(path)
    except (OSError, ValueError, KeyError):
        return []
    rows = []
    f = lc["f"]
    for i, e in enumerate(obs.get("events", [])):
        if _eligible(e):
            rows.append(("obs" if control else "pht", key, i, views_of(lc, f, e)))
    if inv is not None:
        for i, e in enumerate(inv.get("events", [])):
            if _eligible(e):
                # upside down on a PHT star: scored, never trained on
                kind = "neg" if control else "pinv"
                rows.append((kind, key, i, views_of(lc, 2.0 - f, e)))
    for i, r in enumerate(obs.get("inj", []) or []):
        e = r.get("event")
        if not _eligible(e):
            continue
        fi = f * (
            1 - trapezoid(lc["t"], r["t0"], r["dur_h"] / 24, r["depth_ppm"] / 1e6)
        )
        rows.append(("pos", key, i, views_of(lc, fi, e)))
    return rows


def build(run: str, lc_dir: str, out: str, workers: int = 8) -> dict[str, Any]:
    """Views of every candidate at SNR >= MIN_SNR in one run directory.

    Upside-down candidates on PHT stars (kind "pinv") come LAST, so adding them
    leaves the order of the training rows, and any saved out-of-fold scores,
    unchanged.
    """
    p = json.loads(Path(run, "plan.json").read_text())
    control = set(p["control"])
    obs = {
        f"{r['tic']}-{r['sector']}": r
        for r in _read(f"{run}/observed.jsonl")
        if r["ok"]
    }
    inv = {
        f"{r['tic']}-{r['sector']}": r
        for r in _read(f"{run}/inverted.jsonl")
        if r["ok"]
    }
    jobs = []
    for k, key in p["keys"].items():
        if k not in obs:
            continue
        path = os.path.join(lc_dir, key.rsplit("/", 1)[1])
        jobs.append((path, k, obs[k], inv.get(k), k in control))
    with Pool(workers) as pool:
        res = pool.map(_build_one, jobs, chunksize=4)
    rows = [r for rs in res for r in rs if r[0] != "pinv"]
    rows += [r for rs in res for r in rs if r[0] == "pinv"]
    kinds = np.array([r[0] for r in rows])
    np.savez_compressed(
        out,
        local=np.stack([r[3][0] for r in rows]),
        wide=np.stack([r[3][1] for r in rows]),
        scal=np.stack([r[3][2] for r in rows]),
        kind=kinds,
        key=np.array([r[1] for r in rows]),
        idx=np.array([r[2] for r in rows]),
        tic=np.array([int(r[1].split("-")[0]) for r in rows]),
    )
    return {
        "light_curves": len(jobs),
        **{k: int((kinds == k).sum()) for k in ("pos", "neg", "obs", "pht", "pinv")},
    }


def _net(n_scal: int) -> Any:
    import torch
    from torch import nn

    def branch(n: int) -> nn.Module:
        return nn.Sequential(
            nn.Conv1d(len(CHANNELS), 16, 5, padding=2),
            nn.ReLU(),
            nn.Conv1d(16, 16, 5, padding=2),
            nn.ReLU(),
            nn.MaxPool1d(2),
            nn.Conv1d(16, 32, 5, padding=2),
            nn.ReLU(),
            nn.MaxPool1d(2),
            nn.Conv1d(32, 32, 5, padding=2),
            nn.ReLU(),
            nn.AdaptiveMaxPool1d(4),
            nn.Flatten(),
        )

    class Net(nn.Module):
        def __init__(self) -> None:
            super().__init__()
            self.loc, self.wide = branch(N_LOCAL), branch(N_WIDE)
            self.head = nn.Sequential(
                nn.Linear(32 * 4 * 2 + n_scal, 64),
                nn.ReLU(),
                nn.Dropout(0.3),
                nn.Linear(64, 1),
            )

        def forward(self, a: Any, b: Any, s: Any) -> Any:
            return self.head(torch.cat([self.loc(a), self.wide(b), s], 1)).squeeze(1)

    return Net()


def _load_views(paths: list[str]) -> dict[str, np.ndarray]:
    parts = [dict(np.load(p)) for p in paths]
    return {k: np.concatenate([d[k] for d in parts]) for k in parts[0]}


def _fit(
    V: dict[str, np.ndarray],
    tr: np.ndarray,
    va: np.ndarray,
    seed: int,
    epochs: int = 30,
) -> tuple[Any, float]:
    """Train on rows tr, keep the epoch with the lowest loss on rows va."""
    import torch

    torch.manual_seed(seed)
    y = (V["kind"] == "pos").astype(np.float32)
    T = {k: torch.from_numpy(V[k]) for k in ("local", "wide", "scal")}
    Y = torch.from_numpy(y)
    net = _net(V["scal"].shape[1])
    opt = torch.optim.AdamW(net.parameters(), lr=1e-3, weight_decay=1e-3)
    pw = torch.tensor(float((y[tr] == 0).sum()) / max(float(y[tr].sum()), 1.0))
    lossf = torch.nn.BCEWithLogitsLoss(pos_weight=pw)
    rng = np.random.default_rng(seed)
    best, best_state = np.inf, None
    for _ep in range(epochs):
        net.train()
        for b in np.array_split(rng.permutation(tr), max(1, len(tr) // 256)):
            opt.zero_grad()
            loss = lossf(net(T["local"][b], T["wide"][b], T["scal"][b]), Y[b])
            loss.backward()
            opt.step()
        net.eval()
        with torch.no_grad():
            vl = float(lossf(net(T["local"][va], T["wide"][va], T["scal"][va]), Y[va]))
        if vl < best:
            best = vl
            best_state = {k: v.clone() for k, v in net.state_dict().items()}
    net.load_state_dict(best_state)
    return net, best


def _predict(nets: list[Any], V: dict[str, np.ndarray]) -> np.ndarray:
    import torch

    T = {k: torch.from_numpy(V[k]) for k in ("local", "wide", "scal")}
    out = np.zeros(len(V["kind"]))
    with torch.no_grad():
        for net in nets:
            net.eval()
            out += torch.sigmoid(net(T["local"], T["wide"], T["scal"])).numpy()
    return out / len(nets)


def train(
    views: list[str],
    out: str,
    folds: int = 5,
    seed: int = 0,
    obs_negatives: bool = True,
) -> dict[str, Any]:
    """K models, each trained with one fold of STARS held out.

    Returns out-of-fold scores for every training row (so thresholds are chosen
    on scores no model was trained on) and saves the K models as an ensemble.
    """
    import torch

    torch.set_num_threads(8)
    V = _load_views(views)
    # Upside-down candidates alone teach what an INVERTED artefact looks like,
    # and the classifier then passes real-flux artefacts it never saw (measured:
    # 35 observed vs 9 inverted control stars at 0.8). The observed candidates of
    # no-TCE stars are almost all artefacts too (PHT's rate predicts ~0.2 real
    # single events among 1,559 light curves), so they are negatives as well.
    lab = np.isin(V["kind"], ["pos", "neg", "obs"] if obs_negatives else ["pos", "neg"])
    tics = np.unique(V["tic"][lab])
    rng = np.random.default_rng(seed)
    fold_of = dict(zip(rng.permutation(tics), np.arange(len(tics)) % folds))
    fo = np.array([fold_of.get(t, -1) for t in V["tic"]])
    oof = np.full(len(fo), np.nan)
    nets = []
    for k in range(folds):
        test = np.flatnonzero(lab & (fo == k))
        rest = np.flatnonzero(lab & (fo != k))
        # early stopping on a further tenth of the remaining stars
        es = np.isin(
            V["tic"][rest],
            rng.choice(
                np.unique(V["tic"][rest]),
                max(1, len(np.unique(V["tic"][rest])) // 10),
                replace=False,
            ),
        )
        net, _ = _fit(V, rest[~es], rest[es], seed + k)
        oof[test] = _predict([net], {kk: vv[test] for kk, vv in V.items()})
        nets.append(net)
    torch.save(
        {"states": [n.state_dict() for n in nets], "n_scal": V["scal"].shape[1]}, out
    )
    y = V["kind"] == "pos"
    auc = _auc(y[lab], oof[lab])
    np.save(out + ".oof.npy", oof)
    return {
        "rows": int(lab.sum()),
        "pos": int(y.sum()),
        "neg": int((lab & ~y).sum()),
        "stars": len(tics),
        "oof_auc": round(auc, 4),
    }


def _auc(y: np.ndarray, s: np.ndarray) -> float:
    """Area under the ROC curve by ranks (ties averaged)."""
    from scipy.stats import rankdata

    r = rankdata(s)
    n1 = int(y.sum())
    n0 = len(y) - n1
    if n1 == 0 or n0 == 0:
        return float("nan")
    return float((r[y].sum() - n1 * (n1 + 1) / 2) / (n1 * n0))


def load_model(path: str) -> list[Any]:
    import torch

    d = torch.load(path, weights_only=True)
    nets = []
    for s in d["states"]:
        n = _net(d["n_scal"])
        n.load_state_dict(s)
        nets.append(n)
    return nets


def score(model: str, views: str, run: str, oof: str | None = None) -> dict[str, Any]:
    """Write observed-cnn.jsonl and inverted-cnn.jsonl with a cnn score per event.

    With --oof (the training rows of this run, in order), a training run's
    labelled rows get their OUT-OF-FOLD score rather than the ensemble's, which
    has seen them.
    """
    V = dict(np.load(views))
    s = _predict(load_model(model), V)
    if oof is not None:
        o = np.load(oof)
        o = np.concatenate([o, np.full(len(s) - len(o), np.nan)])
        s = np.where(np.isfinite(o), o, s)
    look: dict[tuple, float] = {}
    for kind, key, i, v in zip(V["kind"], V["key"], V["idx"], s):
        look[(str(kind), str(key), int(i))] = float(v)
    n = 0
    for name, kinds in (("observed", ("obs", "pht")), ("inverted", ("neg", "pinv"))):
        rows = _read(f"{run}/{name}.jsonl")
        with open(f"{run}/{name}-cnn.jsonl", "w") as fh:
            for r in rows:
                if r.get("ok"):
                    k = f"{r['tic']}-{r['sector']}"
                    for i, e in enumerate(r["events"]):
                        for kd in kinds:
                            if (kd, k, i) in look:
                                e["cnn"] = round(look[(kd, k, i)], 4)
                                n += 1
                    for i, x in enumerate(r.get("inj") or []):
                        if x.get("event") and ("pos", k, i) in look:
                            x["event"]["cnn"] = round(look[("pos", k, i)], 4)
                            n += 1
                fh.write(json.dumps(r) + "\n")
    return {"scored": n}


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=(__doc__ or "").split("\n\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("build")
    s.add_argument("--run", required=True)
    s.add_argument("--lc-dir", required=True)
    s.add_argument("--out", required=True)
    s.add_argument("--workers", type=int, default=8)
    s = sub.add_parser("train")
    s.add_argument("--views", nargs="+", required=True)
    s.add_argument("--out", required=True)
    s.add_argument("--folds", type=int, default=5)
    s.add_argument(
        "--inverted-only",
        action="store_true",
        help="negatives from the upside-down search only (not recommended)",
    )
    s = sub.add_parser("score")
    s.add_argument("--model", required=True)
    s.add_argument("--views", required=True)
    s.add_argument("--run", required=True)
    s.add_argument("--oof")
    a = ap.parse_args(argv)
    if a.cmd == "build":
        r = build(a.run, a.lc_dir, a.out, a.workers)
    elif a.cmd == "train":
        r = train(a.views, a.out, a.folds, obs_negatives=not a.inverted_only)
    else:
        r = score(a.model, a.views, a.run, a.oof)
    print(json.dumps(r, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
