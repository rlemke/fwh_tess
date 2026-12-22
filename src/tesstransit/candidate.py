"""A page per candidate: what was found, in the form a reader can check.

For one Planet Hunters CTOI with events in more than one sector, writes into
OUT/<ctoi>/:

* page.md: the event table (sector, mid-time in BTJD, depth with its error,
  duration, SNR, classifier score), SPOC's TCEs on the same star, the periods
  the coverage check still allows, and the chance rate of such a pair;
* sectors.png: every sector of the star, binned to 30 minutes, with each
  event marked;
* events.png: one column per event, ±1.5 d: flux, background, and the flux-
  weighted centroid (column and row), the channels the classifier reads.

Usage::

    python -m tesstransit.candidate --ctoi 293649602.01 --duos duos.json \
        --coverage cov.json --runs RUNS_DIR --lc LC_DIR --tce-dir TD --out OUT
"""

from __future__ import annotations

import argparse
import csv
import glob
import json
from pathlib import Path
from typing import Any

import numpy as np

from .duos import passes, similar
from .singles import _read

# reference palette: data in text inks; the candidate's events slot 1, others slot 2
INK, INK2, GRID = "#191919", "#666666", "#e5e5e5"
RAW = "#c8c8c8"
CAND, OTHER = "#257de0", "#f47230"
ZOOM_D = 1.5
BIN_D = 30 / 1440


def read_lc(path: str | Path) -> dict[str, Any]:
    """Time, normalised flux and background, centroids minus their median."""
    from astropy.io import fits

    with fits.open(path) as h:
        d = h[1].data
        sec = int(h[0].header["SECTOR"])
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
        "sector": sec,
        "t": cols["TIME"][ok],
        "f": cols["PDCSAP_FLUX"][ok] / med,
        "bkg": cols["SAP_BKG"][ok] / med,
        "c1": cols["MOM_CENTR1"][ok] - np.median(cols["MOM_CENTR1"][ok]),
        "c2": cols["MOM_CENTR2"][ok] - np.median(cols["MOM_CENTR2"][ok]),
    }


def binned(t: np.ndarray, y: np.ndarray, w: float = BIN_D) -> tuple[np.ndarray, ...]:
    """Means in bins of w days; empty bins dropped, so gaps stay gaps."""
    k = np.floor((t - t[0]) / w).astype(int)
    n = np.bincount(k)
    keep = n > 0
    tb = np.bincount(k, t)[keep] / n[keep]
    yb = np.bincount(k, y)[keep] / n[keep]
    return tb, yb


def star_events(runs_dir: str, tic: int, cnn: float) -> list[dict[str, Any]]:
    """Every event on the star that passes the pairing cuts, by time."""
    out = []
    for f in sorted(glob.glob(f"{runs_dir}/pht-s*/observed-cm.jsonl")):
        for r in _read(f):
            if r.get("tic") == tic and r.get("ok"):
                out += [
                    {**e, "sector": r["sector"]} for e in r["events"] if passes(e, cnn)
                ]
    return sorted(out, key=lambda e: e["t0"])


def tces(tce_dir: str, tic: int) -> list[dict[str, Any]]:
    """SPOC TCEs on the star, one row per (sectors, planet number), newest table."""
    rows: dict[tuple[str, str], dict[str, Any]] = {}
    for f in sorted(glob.glob(f"{tce_dir}/s*_tcestats.csv")):
        with open(f) as fh:
            for r in csv.DictReader(ln for ln in fh if not ln.startswith("#")):
                if r.get("ticid") and int(r["ticid"]) == tic:
                    rows[(r["sectors"], r["tce_plnt_num"])] = {
                        "sectors": r["sectors"],
                        "n": r["tce_plnt_num"],
                        "P": float(r["tce_period"]),
                        "t0": float(r["tce_time0bt"]),
                        "depth_ppm": float(r["tce_depth"]),
                        "dur_h": float(r["tce_duration"]),
                        "transits": r["tce_num_transits"],
                    }
    return sorted(rows.values(), key=lambda x: (x["sectors"], x["n"]))


def shared_period(
    cov: dict[str, Any], others: list[dict[str, Any]]
) -> tuple[float, float, list[dict[str, Any]]] | None:
    """The allowed period that puts the most OTHER events at one phase (>= 2).

    Ties go to the longest period: the shorter ones are its aliases.
    """
    t_ref, tol = cov["events"][0], cov["dur_h"] / 48
    best: tuple[float, float, list[dict[str, Any]]] | None = None
    for x in cov["allowed"]:
        P = x["P"]
        ph = [((e["t0"] - t_ref) % P, e) for e in others]
        for p0, _ in ph:
            grp = [e for p, e in ph if min(abs(p - p0), P - abs(p - p0)) <= tol]
            if len(grp) >= 2 and (best is None or len(grp) > len(best[2])):
                best = (P, p0, grp)
    return best


def _mean_depth(x: dict[str, Any]) -> str:
    return "-" if not x["covered"] else f"{x['depth_ppm']} ± {x['err_ppm']}"


def _t0s(evs: list[dict[str, Any]]) -> list[str]:
    return [f"{e['t0']:.2f}" for e in evs]


def _style(ax: Any) -> None:
    ax.grid(True, color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(INK2)
    ax.tick_params(colors=INK2, labelsize=7)


def plot_sectors(
    lcs: list[dict[str, Any]],
    events: list[dict[str, Any]],
    is_cand: list[bool],
    path: Path,
) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axs = plt.subplots(
        len(lcs), 1, figsize=(10, 1.25 * len(lcs) + 0.6), squeeze=False
    )
    lo = min(1 - 1.4e-6 * max(e["depth_ppm"] for e in events), 0.996)
    for ax, lc in zip(axs[:, 0], lcs, strict=True):
        tb, fb = binned(lc["t"], lc["f"])
        ax.plot(tb, fb, ".", ms=1.5, color=INK, rasterized=True)
        for e, c in zip(events, is_cand, strict=True):
            if lc["t"][0] <= e["t0"] <= lc["t"][-1]:
                ax.plot(
                    [e["t0"]],
                    [lo + 0.0006],
                    marker="^",
                    ms=8,
                    color=CAND if c else OTHER,
                    mec="white",
                    mew=1,
                )
        ax.set_ylim(lo, 1.004)
        ax.text(
            0.005,
            0.08,
            f"S{lc['sector']}",
            transform=ax.transAxes,
            fontsize=8,
            color=INK,
        )
        _style(ax)
    axs[-1, 0].set_xlabel("BTJD (BJD - 2457000)", fontsize=8, color=INK2)
    fig.text(
        0.01, 0.5, "flux, 30-min bins", rotation=90, va="center", fontsize=8, color=INK2
    )
    fig.legend(
        handles=[
            plt.Line2D(
                [],
                [],
                ls="",
                marker="^",
                ms=8,
                color=CAND,
                mec="white",
                label="like the CTOI event",
            ),
            plt.Line2D(
                [],
                [],
                ls="",
                marker="^",
                ms=8,
                color=OTHER,
                mec="white",
                label="other event",
            ),
        ],
        loc="upper right",
        fontsize=8,
        frameon=False,
        ncol=2,
    )
    fig.tight_layout(rect=(0.02, 0, 1, 0.97))
    fig.savefig(path, dpi=130)
    plt.close(fig)


def plot_events(
    lcs: dict[int, dict[str, Any]],
    events: list[dict[str, Any]],
    is_cand: list[bool],
    path: Path,
) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    n = len(events)
    fig, axs = plt.subplots(
        4, n, figsize=(2.3 * n + 0.8, 6.4), sharex="col", squeeze=False
    )
    rows = [
        ("f", "flux"),
        ("bkg", "background"),
        ("c1", "centroid col (px)"),
        ("c2", "centroid row (px)"),
    ]
    for j, (e, c) in enumerate(zip(events, is_cand, strict=True)):
        lc = lcs[e["sector"]]
        m = np.abs(lc["t"] - e["t0"]) < ZOOM_D
        x = lc["t"][m] - e["t0"]
        for i, (k, name) in enumerate(rows):
            ax = axs[i, j]
            y = lc[k][m]
            ax.plot(x, y, ".", ms=1, color=RAW, rasterized=True)
            if len(x) > 2:
                xb, yb = binned(x, y)
                ax.plot(xb, yb, "-", lw=1.4, color=INK)
            ax.axvspan(
                -e["dur_h"] / 48,
                e["dur_h"] / 48,
                color=CAND if c else OTHER,
                alpha=0.15,
                lw=0,
            )
            if len(y) > 10:
                lo, hi = np.percentile(y, [1, 99])
                pad = 0.15 * (hi - lo)
                ax.set_ylim(lo - pad, hi + pad)
            _style(ax)
            if j == 0:
                ax.set_ylabel(name, fontsize=8, color=INK2)
        axs[0, j].set_title(
            f"S{e['sector']}  {e['t0']:.2f}\n{e['depth_ppm']:.0f} ppm, SNR {e['snr']:.0f}",
            fontsize=8,
            color=INK,
        )
        axs[-1, j].set_xlabel("days from mid-event", fontsize=8, color=INK2)
    fig.tight_layout()
    fig.savefig(path, dpi=130)
    plt.close(fig)


def write_page(
    ctoi: str,
    duos_json: str,
    cov_json: str,
    runs_dir: str,
    lc_dir: str,
    tce_dir: str,
    out: str,
    cnn: float = 0.5,
) -> Path:
    d = json.loads(Path(duos_json).read_text())
    cand = next(c for c in d["second_events"] if c["ctoi"] == ctoi)
    cov = next(
        (c for c in json.loads(Path(cov_json).read_text()) if c["ctoi"] == ctoi), None
    )
    tic = cand["tic"]
    ev = star_events(runs_dir, tic, cnn)
    ref = cand["ref"]
    is_cand = [similar(e, ref) for e in ev]
    paths = sorted(Path(lc_dir).glob(f"*-{tic:016d}-*_lc.fits"))
    lcs = sorted((read_lc(p) for p in paths), key=lambda x: x["sector"])
    by_sec = {lc["sector"]: lc for lc in lcs}
    od = Path(out, ctoi)
    od.mkdir(parents=True, exist_ok=True)
    plot_sectors(lcs, ev, is_cand, od / "sectors.png")
    plot_events(by_sec, ev, is_cand, od / "events.png")

    n_c = sum(is_cand)
    L = [
        (
            f"# TIC {tic} (CTOI {ctoi}): {n_c} dips like the Planet Hunters event, "
            f"{len(ev) - n_c} other"
        ),
        "",
        (
            f"Sectors with 2-minute data: {', '.join(str(x['sector']) for x in lcs)}. "
            f"Events: SNR >= 5, at least 0.25 d from a data edge, classifier >= {cnn}."
        ),
        "",
        "## Events",
        "",
        "| Sector | Mid-time (BTJD) | Depth (ppm) | Duration (h) | SNR | Classifier | Like the CTOI |",
        "|---|---|---|---|---|---|---|",
    ]
    for e, c in zip(ev, is_cand, strict=True):
        err = e["depth_ppm"] / e["snr"]
        L.append(
            f"| {e['sector']} | {e['t0']:.3f} | {e['depth_ppm']:.0f} ± {err:.0f} | "
            f"{e['dur_h']:g} | {e['snr']:.1f} | {e.get('cnn', float('nan')):.2f} | "
            f"{'yes' if c else 'no'} |"
        )
    L += [
        "",
        (
            "Depth error = depth / SNR. Mid-times are the detector's box centres "
            "(steps of a sixth of the duration), good to about 0.1 d."
        ),
        "",
        "![sectors](sectors.png)",
        "",
        "![events](events.png)",
        "",
        (
            "Shaded: the event's box. A dip that is in the background or moves the "
            "centroid is not on the target star."
        ),
        "",
    ]
    T = tces(tce_dir, tic)
    L += ["## SPOC threshold-crossing events on this star", ""]
    if T:
        L += [
            "| Sectors | TCE | Period (d) | Epoch (BTJD) | Depth (ppm) | Duration (h) | Transits |",
            "|---|---|---|---|---|---|---|",
        ]
        L += [
            f"| {x['sectors']} | {x['n']} | {x['P']:.4f} | {x['t0']:.3f} | "
            f"{x['depth_ppm']:.0f} | {x['dur_h']:.2f} | {x['transits']} |"
            for x in T
        ]
    else:
        L.append("None in the TCE tables on disk.")
    L += ["", "## Periods", ""]
    if cov:
        al = cov["allowed"]
        L += [
            (
                f"Every period that divides the gaps between the {len(cov['events'])} matching "
                f"events, down to 1 d, is {cov['periods_tested']}. Ruled out by data taken at "
                f"a predicted transit (no dip at half the depth, or a dip more than twice as "
                f"deep, at 3 sigma): {cov['periods_tested'] - cov['periods_allowed']}. Allowed: "
                f"{cov['periods_allowed']}."
            ),
            "",
            "| Period (d) | Predicted transits in data | Mean depth there (ppm) |",
            "|---|---|---|",
        ]
        L += [f"| {x['P']:g} | {x['covered']} | {_mean_depth(x)} |" for x in al]
        L += [
            "",
            (
                "Only sectors with 2-minute data are checked; full-frame-image sectors "
                "count as unobserved, so the list is an upper bound."
            ),
        ]
    if cov:
        others = [e for e, c in zip(ev, is_cand, strict=True) if not c]
        L += ["", "## Other events on the same period", ""]
        best = shared_period(cov, others)
        if best:
            P, p0, grp = best
            dep = np.median([e["depth_ppm"] for e in grp])
            L.append(
                f"At P = {P:g} d, {len(grp)} other events ({', '.join(_t0s(grp))}; "
                f"median {dep:.0f} ppm) all fall {p0:.2f} d (phase {p0 / P:.3f}) after "
                f"the CTOI's events. One period with two kinds of dip at a fixed offset "
                f"is the signature of an eclipsing binary, eccentric when the phase is "
                f"not 0.5. Longer allowed periods that also fit are multiples of this one."
            )
        else:
            L.append("None: no two other events on the star share an allowed period.")
    if cov and not cov["periods_allowed"]:
        L += [
            "",
            (
                "No single period fits all the matching events. Either they come from "
                "more than one body (on stars with two TOIs this is the usual reason) or "
                "the dips are not one body's transits."
            ),
        ]
    ch = d["chance_pairs_upside_down"]
    L += [
        "",
        "## How often noise does this",
        "",
        (
            f"The same pairing run on the upside-down light curves of the "
            f"{d['stars_two_plus_sectors']} Planet Hunters stars with two or more sectors "
            f"finds a pair on {ch.get(str(cnn), ch.get(cnn))} stars at classifier >= {cnn} "
            f"({ch.get('0.1')} at 0.1)."
        ),
        "",
    ]
    (od / "page.md").write_text("\n".join(L))
    return od / "page.md"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=(__doc__ or "").split("\n\n")[0])
    for k in ("ctoi", "duos", "coverage", "runs", "lc", "tce-dir", "out"):
        ap.add_argument(f"--{k}", required=True)
    ap.add_argument("--cnn", type=float, default=0.5)
    a = ap.parse_args(argv)
    print(write_page(a.ctoi, a.duos, a.coverage, a.runs, a.lc, a.tce_dir, a.out, a.cnn))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
