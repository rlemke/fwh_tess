"""Does a single-transit candidate also appear in the OTHER stars? A common-mode test.

A spacecraft systematic (pointing jitter, scattered light, a heater cycle)
moves many stars at once; a transit moves one. Measured in s1-108: upside-down
false alarms coincide in time with candidates on other stars of the same
sector about twice as often as random times do, while Planet Hunters events do
not. Counting candidates is too coarse to veto on, so this module uses the
light curves themselves, the way singles.background_regression uses SAP_BKG:

1. For each sector and camera, every planned light curve (controls and PHT
   stars) is put on the sector's cadence grid (CADENCENO is common to every
   2-minute target of a sector) as fractional flux, PDCSAP / median - 1.
2. For each star, the ENSEMBLE is the median over the other stars of that
   camera (leave one out), so its own transit cannot leak in. The median
   ignores the odd star with an event of its own.
3. Over ±max(1 d, 3 durations) around a candidate, the flux is fitted twice:
   quadratic baseline + box, and quadratic baseline + box + c × ensemble.
   ``cm_kept`` is the second box depth over the first; ``cm_t`` is c over its
   standard error. A dip the ensemble explains has |cm_t| large and cm_kept
   small.

The same is done with the whole sector as the ensemble (``cms_*``), since a
camera may hold only about ten planned stars. Usage::

    python -m tesstransit.commonmode --run RUN --lc-dir LC \
        --observed RUN/observed-cnn.jsonl --inverted RUN/inverted-cnn.jsonl

writes RUN/observed-cm.jsonl and RUN/inverted-cm.jsonl (input plus the cm
fields on every event at SNR >= 5, injected hits included).
"""

from __future__ import annotations

import argparse
import collections
import json
import os
from multiprocessing import Pool
from pathlib import Path
from typing import Any

import numpy as np

from .singles import _read, max_gap_min, trapezoid

MIN_SNR = 5.0
MIN_ENSEMBLE = 4  # fewer other stars than this: no common-mode test


def load_cad(path: str) -> dict[str, Any] | None:
    from astropy.io import fits

    try:
        with fits.open(path) as h:
            d = h[1].data
            hd = h[0].header
            tic, sec, cam = int(hd["TICID"]), int(hd["SECTOR"]), int(hd["CAMERA"])
            t = np.asarray(d["TIME"], float)
            f = np.asarray(d["PDCSAP_FLUX"], float)
            q = np.asarray(d["QUALITY"], np.int64)
            cad = np.asarray(d["CADENCENO"], np.int64)
    except (OSError, KeyError, ValueError):
        return None
    ok = (q == 0) & np.isfinite(t) & np.isfinite(f)
    if ok.sum() < 500:
        return None
    return {
        "tic": tic,
        "sector": sec,
        "camera": cam,
        "t": t[ok],
        "f": f[ok] / np.median(f[ok]),
        "cad": cad[ok],
    }


def fit_with_ensemble(
    t: np.ndarray, f: np.ndarray, ens: np.ndarray, t0: float, dur: float
) -> tuple[float, float]:
    """``(cm_kept, cm_t)``; (1, 0) when there is too little to fit."""
    w = max(1.0, 3 * dur)
    sel = (np.abs(t - t0) < w) & np.isfinite(ens)
    if sel.sum() < 50:
        return 1.0, 0.0
    tt, y, e = t[sel], f[sel] - 1.0, ens[sel] - np.nanmedian(ens[sel])
    box = (np.abs(tt - t0) < dur / 2).astype(float)
    if box.sum() < 3 or np.std(e) == 0:
        return 1.0, 0.0
    xs = (tt - t0) / w
    X0 = np.column_stack([np.ones_like(xs), xs, xs**2, -box])
    X1 = np.column_stack([X0, e])
    c0, *_ = np.linalg.lstsq(X0, y, rcond=None)
    c1, *_ = np.linalg.lstsq(X1, y, rcond=None)
    if c0[3] <= 0:
        return 1.0, 0.0
    r = y - X1 @ c1
    s2 = float(r @ r) / max(len(y) - X1.shape[1], 1)
    try:
        cov = s2 * np.linalg.inv(X1.T @ X1)
    except np.linalg.LinAlgError:
        return 1.0, 0.0
    return float(c1[3] / c0[3]), float(c1[4] / np.sqrt(max(cov[4, 4], 1e-30)))


def fit_with_components(
    f: np.ndarray, t: np.ndarray, C: np.ndarray, t0: float, dur: float
) -> float:
    """Box depth with the other stars' leading components in the fit, over without.

    PDC removes the shared systematics with a fit of its own per star, so what
    it leaves behind has a DIFFERENT sign and size on each star, and a median
    of the other stars cancels it. Free coefficients on the components do not.
    ``t``, ``f`` and the columns of ``C`` (k, n) are the window's cadences.
    """
    xs = (t - t0) / max(1.0, 3 * dur)
    box = (np.abs(t - t0) < dur / 2).astype(float)
    X0 = np.column_stack([np.ones_like(xs), xs, xs**2, -box])
    X1 = np.column_stack([X0, C.T])
    y = f - 1.0
    c0, *_ = np.linalg.lstsq(X0, y, rcond=None)
    c1, *_ = np.linalg.lstsq(X1, y, rcond=None)
    return float(c1[3] / c0[3]) if c0[3] > 0 else 1.0


N_COMP = 3


def _components(S: np.ndarray, rows: np.ndarray, cols: np.ndarray) -> np.ndarray | None:
    """Leading N_COMP time components of the other stars over the window."""
    B = S[np.ix_(rows, cols)].astype(float)
    good = np.isfinite(B).mean(axis=1) > 0.8
    if good.sum() < MIN_ENSEMBLE:
        return None
    B = B[good]
    med = np.nanmedian(B, axis=1, keepdims=True)
    B = np.where(np.isfinite(B), B, med) - med
    sd = B.std(axis=1, keepdims=True)
    B = B / np.where(sd > 0, sd, 1.0)
    _, _, vt = np.linalg.svd(B, full_matrices=False)
    return vt[: min(N_COMP, len(vt))]


def _ensembles(lcs: list[dict[str, Any]]) -> tuple[np.ndarray, np.ndarray]:
    """(cadence grid, stack of fractional flux, NaN where a star has no data)."""
    lo = min(int(x["cad"][0]) for x in lcs)
    hi = max(int(x["cad"][-1]) for x in lcs)
    grid = np.arange(lo, hi + 1)
    S = np.full((len(lcs), len(grid)), np.nan, np.float32)
    for i, x in enumerate(lcs):
        S[i, x["cad"] - lo] = x["f"] - 1.0
    return grid, S


def _loo_median(S: np.ndarray, i: int) -> tuple[np.ndarray, int]:
    others = np.delete(S, i, axis=0)
    n = int((np.isfinite(others).sum(axis=1) > 0).sum())
    with np.errstate(all="ignore"):
        import warnings

        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            return np.nanmedian(others, axis=0), n


def _group(job: tuple) -> dict[str, dict[str, Any]]:
    """Common-mode fits for every candidate of one sector's light curves."""
    paths, rows = job  # rows: key -> (obs record, inv record or None)
    lcs = [x for x in (load_cad(p) for p in paths) if x is not None]
    out: dict[str, dict[str, Any]] = {}
    if len(lcs) < 2:
        return out
    grid, S = _ensembles(lcs)
    cams = np.array([x["camera"] for x in lcs])
    for i, x in enumerate(lcs):
        key = f"{x['tic']}-{x['sector']}"
        if key not in rows:
            continue
        idx = x["cad"] - grid[0]
        ens = {}
        sec_med, n_sec = _loo_median(S, i)
        ens["cms"] = (sec_med[idx], n_sec)
        same = np.flatnonzero(cams == x["camera"])
        j = int(np.flatnonzero(same == i)[0])
        cam_med, n_cam = _loo_median(S[same], j)
        ens["cm"] = (cam_med[idx], n_cam)

        others_cam = np.flatnonzero((cams == x["camera"]) & (np.arange(len(lcs)) != i))

        def fields(  # loop values bound as defaults
            fl: np.ndarray,
            e: dict[str, Any],
            x: dict[str, Any] = x,
            others_cam: np.ndarray = others_cam,
            idx: np.ndarray = idx,
            ens: dict[str, Any] = ens,
        ) -> dict[str, Any]:
            d: dict[str, Any] = {
                "max_gap_min": max_gap_min(x["t"], e["t0"], e["dur_h"] / 24)
            }
            dur = e["dur_h"] / 24
            sel = np.abs(x["t"] - e["t0"]) < max(1.0, 3 * dur)
            C = _components(S, others_cam, idx[sel]) if sel.sum() >= 50 else None
            d["pca_kept"] = (
                None
                if C is None
                else round(
                    fit_with_components(fl[sel], x["t"][sel], C, e["t0"], dur), 3
                )
            )
            for tag, (en, n) in ens.items():
                if n < MIN_ENSEMBLE:
                    d[f"{tag}_kept"], d[f"{tag}_t"] = None, None
                else:
                    k, tt = fit_with_ensemble(x["t"], fl, en, e["t0"], e["dur_h"] / 24)
                    d[f"{tag}_kept"], d[f"{tag}_t"] = round(k, 3), round(tt, 2)
                d[f"{tag}_n"] = n
            return d

        obs, inv = rows[key]
        res: dict[str, Any] = {"obs": {}, "inv": {}, "inj": {}}
        for j2, e in enumerate(obs.get("events", [])):
            if e["snr"] >= MIN_SNR:
                res["obs"][j2] = fields(x["f"], e)
        if inv is not None:
            for j2, e in enumerate(inv.get("events", [])):
                if e["snr"] >= MIN_SNR:
                    res["inv"][j2] = fields(2.0 - x["f"], e)
        for j2, r in enumerate(obs.get("inj") or []):
            e = r.get("event")
            if e and e["snr"] >= MIN_SNR:
                fi = x["f"] * (
                    1
                    - trapezoid(x["t"], r["t0"], r["dur_h"] / 24, r["depth_ppm"] / 1e6)
                )
                res["inj"][j2] = fields(fi, e)
        out[key] = res
    return out


def run(
    run_dir: str, lc_dir: str, observed: str, inverted: str, workers: int = 8
) -> dict[str, Any]:
    p = json.loads(Path(run_dir, "plan.json").read_text())
    obs_rows = _read(observed)
    inv_rows = _read(inverted)
    obs = {f"{r['tic']}-{r['sector']}": r for r in obs_rows if r.get("ok")}
    inv = {f"{r['tic']}-{r['sector']}": r for r in inv_rows if r.get("ok")}
    by_sector: dict[int, list[str]] = collections.defaultdict(list)
    for k in p["keys"]:
        by_sector[int(k.split("-")[1])].append(k)
    jobs = []
    for _sec, ks in sorted(by_sector.items()):
        paths = [os.path.join(lc_dir, p["keys"][k].rsplit("/", 1)[1]) for k in ks]
        rows = {k: (obs[k], inv.get(k)) for k in ks if k in obs}
        jobs.append(([q for q in paths if os.path.exists(q)], rows))
    with Pool(workers) as pool:
        parts = pool.map(_group, jobs, chunksize=1)
    found = {k: v for d in parts for k, v in d.items()}
    n = 0
    for rows, kind, out in ((obs_rows, "obs", observed), (inv_rows, "inv", inverted)):
        dst = out.replace("-cnn.jsonl", ".jsonl").replace(".jsonl", "-cm.jsonl")
        with open(dst, "w") as fh:
            for r in rows:
                if r.get("ok"):
                    res = found.get(f"{r['tic']}-{r['sector']}")
                    if res:
                        for j, e in enumerate(r["events"]):
                            if j in res[kind]:
                                e.update(res[kind][j])
                                n += 1
                        if kind == "obs":
                            for j, x in enumerate(r.get("inj") or []):
                                if j in res["inj"] and x.get("event"):
                                    x["event"].update(res["inj"][j])
                                    n += 1
                fh.write(json.dumps(r) + "\n")
    return {"sectors": len(jobs), "light_curves_with_fits": len(found), "fitted": n}


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=(__doc__ or "").split("\n\n")[0])
    ap.add_argument("--run", required=True)
    ap.add_argument("--lc-dir", required=True)
    ap.add_argument("--observed", required=True)
    ap.add_argument("--inverted", required=True)
    ap.add_argument("--workers", type=int, default=8)
    a = ap.parse_args(argv)
    print(json.dumps(run(a.run, a.lc_dir, a.observed, a.inverted, a.workers), indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
