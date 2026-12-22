"""Which periods of a repeating single event the data still allow.

Two events on one star in different sectors allow every period that divides
the gap. Most of those would have put another transit into data that were
taken, and those periods are ruled out by looking: the flux at each predicted
time is measured with the same local-baseline box the detector uses.

A period is RULED OUT when, over the predicted transits that fall in data
(at least half the box covered, baseline on both sides), the weighted mean
depth is below HALF the depth of the events seen, at more than 3 sigma.
Half, so that a depth that differs between sectors (a different aperture, a
different contaminating neighbour) does not rule out the true period.

A period is also ruled out when any single predicted transit is more than
TWICE as deep as the events seen, at more than 3 sigma: a deeper dip at a
predicted time is something else (an eclipse, another body), and it would
otherwise raise the mean and let the period through. A
period whose predicted transits all fall in gaps or unobserved sectors is
ALLOWED, with no covered epochs, and is reported as such.

Only the sectors with 2-minute light curves on disk are checked. A sector
seen only in full-frame images is treated as unobserved, so the allowed list
is an upper bound.

Usage::

    python -m tesstransit.coverage --duos duos.json --lc LC_DIR --out cov.json
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any

import numpy as np

from .duos import common_periods
from .singles import SIDE_WIDTHS, _flats, box_noise, load

MIN_COVER = 0.5  # of the box's cadences, in the box and on each side
DEPTH_FRAC = 0.5  # a period is ruled out below this fraction of the seen depth
DEEP_FRAC = 2.0  # ... or by any predicted transit this many times deeper
RULE_SIGMA = 3.0
CAD_D = 2.0 / 1440.0


def light_curves(lc_dir: str, tic: int) -> list[Path]:
    """Every 2-minute light curve of a TIC in the directory, by sector."""
    return sorted(Path(lc_dir).glob(f"*-{tic:016d}-*_lc.fits"))


def prepare(paths: list[Path], dur_d: float) -> list[dict[str, Any]]:
    """Per sector: time, the flattening made for this duration, and box noise."""
    out = []
    dh = dur_d * 24
    for p in paths:
        try:
            lc = load(p)
        except ValueError:
            continue
        flats = _flats(lc["t"], lc["f"])
        _durs, flat, _ = min(flats, key=lambda x: min(abs(d - dh) for d in x[0]))
        sd = box_noise(lc["t"], flat, dur_d)
        if sd is None:
            continue
        out.append(
            {
                "sector": lc["sector"],
                "t": lc["t"],
                "flat": flat,
                "sd": sd,
                "cs": np.concatenate([[0.0], np.cumsum(flat)]),
            }
        )
    return out


def box_at(s: dict[str, Any], tc: np.ndarray, dur: float) -> tuple[np.ndarray, ...]:
    """Depth, its sigma, and whether the box is measurable, at each centre."""
    t, cs = s["t"], s["cs"]
    n_full = dur / CAD_D

    def win(a: np.ndarray, b: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        i, j = np.searchsorted(t, a), np.searchsorted(t, b)
        return (j - i).astype(float), cs[j] - cs[i]

    n_in, s_in = win(tc - dur / 2, tc + dur / 2)
    w = SIDE_WIDTHS * dur
    n_l, s_l = win(tc - dur / 2 - w, tc - dur / 2)
    n_r, s_r = win(tc + dur / 2, tc + dur / 2 + w)
    ok = (
        (n_in >= MIN_COVER * n_full)
        & (n_l >= MIN_COVER * n_full)
        & (n_r >= MIN_COVER * n_full)
    )
    with np.errstate(invalid="ignore", divide="ignore"):
        depth = (s_l + s_r) / (n_l + n_r) - s_in / n_in
        sig = s["sd"] * np.sqrt(np.maximum(1.0, n_full / np.maximum(n_in, 1.0)))
        sig = sig * np.sqrt(1.0 + n_full / np.maximum(n_l + n_r, 1.0))
    return np.where(ok, depth, np.nan), np.where(ok, sig, np.nan), ok


def test_period(
    sectors: list[dict[str, Any]],
    P: float,
    t_ref: float,
    dur: float,
    depth: float,
    seen: list[float],
) -> dict[str, Any]:
    """Measured depth at every predicted transit that is not one already seen."""
    d_all, s_all, where = [], [], []
    for s in sectors:
        t = s["t"]
        k0 = int(np.ceil((t[0] - t_ref) / P))
        k1 = int(np.floor((t[-1] - t_ref) / P))
        if k1 < k0:
            continue
        tc = t_ref + P * np.arange(k0, k1 + 1)
        tc = tc[[min(abs(x - y) for y in seen) > dur for x in tc]]
        if not len(tc):
            continue
        d, sg, ok = box_at(s, tc, dur)
        d_all.extend(d[ok])
        s_all.extend(sg[ok])
        where.extend((s["sector"], round(float(x), 3)) for x in tc[ok])
    if not d_all:
        return {"P": P, "covered": 0, "ruled_out": False}
    d, sg = np.array(d_all), np.array(s_all)
    w = 1 / sg**2
    mean = float(np.sum(w * d) / np.sum(w))
    err = float(1 / np.sqrt(np.sum(w)))
    z = (DEPTH_FRAC * depth - mean) / err
    deep = [
        list(x)
        for x, a, b in zip(where, d, sg, strict=True)
        if (a - DEEP_FRAC * depth) / b > RULE_SIGMA
    ]
    return {
        "P": P,
        "covered": len(d),
        "sectors": sorted({x[0] for x in where}),
        "depth_ppm": round(mean * 1e6, 1),
        "err_ppm": round(err * 1e6, 1),
        "z_below_half": round(z, 2),
        "too_deep": deep,
        "ruled_out": bool(z > RULE_SIGMA or deep),
    }


def check(cand: dict[str, Any], lc_dir: str, p_min: float = 1.0) -> dict[str, Any]:
    """Allowed periods of one second-event candidate from duos.json."""
    # An event on another TOI's ephemeris is that planet's transit, not this one's.
    ev = [cand["ref"], *(e for e in cand["others"] if not e.get("other_toi"))]
    times = sorted(e["t0"] for e in ev)
    dur = float(np.median([e["dur_h"] for e in ev])) / 24
    depth = float(np.median([e["depth_ppm"] for e in ev])) / 1e6
    base = times[-1] - times[0]
    periods = common_periods(times, dur, p_min=p_min, n_max=int(base / p_min) + 1)
    paths = light_curves(lc_dir, cand["tic"])
    secs = prepare(paths, dur)
    rows = [test_period(secs, P, times[0], dur, depth, times) for P in periods]
    allowed = [r for r in rows if not r["ruled_out"]]
    return {
        "ctoi": cand["ctoi"],
        "tic": cand["tic"],
        "events": [round(t, 4) for t in times],
        "dur_h": round(dur * 24, 2),
        "depth_ppm": round(depth * 1e6, 1),
        "sectors_checked": [s["sector"] for s in secs],
        "periods_tested": len(rows),
        "periods_allowed": len(allowed),
        "allowed": allowed,
        "ruled_out_examples": [r for r in rows if r["ruled_out"]][:5],
    }


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=(__doc__ or "").split("\n\n")[0])
    ap.add_argument("--duos", required=True)
    ap.add_argument("--lc", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--ctoi", action="append", help="only these (repeatable)")
    ap.add_argument(
        "--no-toi", action="store_true", help="only stars with no periodic TOI"
    )
    a = ap.parse_args(argv)
    d = json.loads(Path(a.duos).read_text())
    cands = [
        c
        for c in d["second_events"]
        if (not a.ctoi or c["ctoi"] in a.ctoi)
        and (not a.no_toi or not c["periodic_tois"])
    ]
    out = [check(c, a.lc) for c in cands]
    Path(a.out).write_text(json.dumps(out, indent=1))
    for r in out:
        top = [x["P"] for x in r["allowed"]][:6]
        print(
            f"{r['ctoi']:>14}  tested {r['periods_tested']:5d}  allowed "
            f"{r['periods_allowed']:4d}  longest {top}"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
