"""Single transits in TESS 2-minute light curves, scored against Planet Hunters TESS.

Planet Hunters TESS (PHT, Zooniverse) volunteers look at every 2-minute light
curve by eye, and its team files what survives vetting as community TOIs
(CTOIs). Two thirds of PHT's CTOIs have NO period: one transit in the data, or
two far apart. The periodic search (_search.py) cannot see those by
construction -- it needs two transits inside a sector (min_transits = 2) and
boxes of at most 8 h, while a tenth of PHT's single events last longer than
12.7 h. This module is the search for ONE event, built the way the periodic
one was: a detector, its false alarms measured upside down, its completeness
measured by injection, and a reference it did not choose.

Four stages, each a subcommand::

    python -m tesstransit.singles plan   --ctoi ctois.csv --manifest-dir LC \
        --tce-dir TESS --runs-dir RUNS --control-runs 's{N}-pilot-pwC' \
        --sectors 1-13 --out plan.json
    python -m tesstransit.singles fetch  --plan plan.json --lc-dir LC_SINGLES
    python -m tesstransit.singles search --plan plan.json --lc-dir LC_SINGLES \
        --out observed.jsonl --trials 5
    python -m tesstransit.singles search --plan plan.json --lc-dir LC_SINGLES \
        --out inverted.jsonl --inverted --trials 0
    python -m tesstransit.singles match  --plan plan.json \
        --observed observed.jsonl --inverted inverted.jsonl --out match.json

The detector, one light curve at a time:

1. PDCSAP flux, every SPOC-flagged cadence dropped (as the periodic search).
2. Two flattenings with the BIC-chosen clipped spline of _search.py: knots of
   0.5-3 d for boxes up to 6 h, and 1.5-3 d for 8-24 h, because a knot
   spacing shorter than 1.5x the box fits the dip away.
3. For every trial duration (1-24 h) and every centre (steps of 1/6 of the
   duration), the box mean against a LOCAL baseline: the mean of one duration
   of data on each side. The noise is the red-noise-aware binned scatter at
   that duration (binned_scatter), inflated where the box is not full.
4. A box needs 75% of its cadences, and 75% of a box of data on EACH side, so an
   event cannot sit on a gap or a segment edge (where the periodic stitched
   search found most of its fakes).
5. Peaks above the floor, strongest first, non-overlapping.

Each event carries flags, decided on the development sample and then frozen:
``near_dump`` (a momentum dump inside the box), ``edge_d`` (days from the box
to the nearest segment edge), ``bkg_ratio`` (the background's change at the
event over the dip's depth: over-subtracted scattered light fakes a dip as
deep as the background rose) and ``bkg_z`` (the same change in the
background's own noise), ``asym`` (first half against second half of the box) and ``repeats`` (other events of similar depth and duration in the same
light curve: a periodic signal, the periodic search's business).

Raw volunteer classifications are not public; the reference is the PHT team's
vetted CTOI list. Recall is measured against that output, over the events that
fall in a 2-minute light curve WITH DATA at the event, which the match stage
decides from the light curve itself, never from a sector table.
"""

from __future__ import annotations

import argparse
import collections
import csv
import json
import os
import sys
import time
from multiprocessing import Pool
from pathlib import Path
from typing import Any

import numpy as np

from . import _search as sr

CAD_D = 2.0 / 1440.0
#: QUALITY bit of a reaction-wheel desaturation (momentum dump). Only this bit
#: marks an event: the coarse-point and manual-exclude bits ride along with
#: every dump, and in sectors 1-13 a dump comes every 2.5-3.1 d, so "within a
#: duration of any flagged cadence" was true of 18 of 27 PHT single events.
DUMP_BIT = 32
BTJD0 = 2457000.0

#: (trial durations in hours, knot spacings in days) per flattening.
LAYERS: tuple[tuple[tuple[float, ...], tuple[float, ...]], ...] = (
    ((1.0, 2.0, 3.0, 4.0, 6.0), (0.5, 0.75, 1.0, 1.5, 2.0, 3.0)),
    ((8.0, 12.0, 16.0, 24.0), (1.5, 2.0, 3.0)),
)
FLOOR_SNR = 5.0  # events below this are not kept at all
MAX_EVENTS = 12
MIN_FILL = 0.75  # of the box's cadences
MIN_SIDE = 0.75  # of a box's worth of cadences, on each side
SIDE_WIDTHS = 1.0  # the local baseline: this many box widths on each side


# ---------------------------------------------------------------- reference


def is_pht(row: dict[str, str]) -> bool:
    """A CTOI filed by Planet Hunters TESS.

    PHT's CTOIs are filed by its lead (user ``eisner``) and say so in the
    notes ("PHT candidate", "PHT Community", "Planet Hunters"). Either is
    enough.
    """
    notes = (row.get("Notes") or "").lower()
    words = notes.replace(".", " ").replace(",", " ").split()
    return (
        (row.get("User") or "").strip().lower() == "eisner"
        or "pht" in words
        or "planet hunters" in notes
    )


def _f(x: str | None) -> float | None:
    try:
        v = float(x)  # type: ignore[arg-type]
    except (TypeError, ValueError):
        return None
    return v if np.isfinite(v) else None


def read_reference(ctoi_csv: str) -> list[dict[str, Any]]:
    """PHT's CTOIs with an epoch, as reference events (BTJD, hours, ppm)."""
    out = []
    with open(ctoi_csv, newline="") as fh:
        for r in csv.DictReader(fh):
            if not is_pht(r):
                continue
            epoch = _f(r.get("Transit Epoch (BJD)"))
            if epoch is None:
                continue
            period = _f(r.get("Period (days)")) or 0.0
            promoted = (r.get("Promoted to TOI") or "").strip()
            out.append(
                {
                    "ctoi": r["CTOI"],
                    "tic": int(r["TIC ID"]),
                    "epoch_btjd": epoch - BTJD0 if epoch > 2.4e6 else epoch,
                    "period_days": period if period > 0 else None,
                    "duration_h": _f(r.get("Duration (hrs)")),
                    "depth_ppm": _f(r.get("Depth ppm")),
                    "kind": "periodic" if period > 0 else "single",
                    "toi": promoted if promoted not in ("", "0") else None,
                    "notes": (r.get("Notes") or "")[:200],
                }
            )
    return out


def reference_times(ref: dict[str, Any], t_min: float, t_max: float) -> list[float]:
    """The reference's event times inside [t_min, t_max]."""
    e, p = ref["epoch_btjd"], ref["period_days"]
    if not p:
        return [e] if t_min <= e <= t_max else []
    k0 = int(np.ceil((t_min - e) / p))
    k1 = int(np.floor((t_max - e) / p))
    return [e + k * p for k in range(k0, k1 + 1)]


def has_data(segments: list[list[float]], t: float, half: float) -> bool:
    """Data on both sides of ``t`` within one segment (the event is observable)."""
    return any(a <= t - half and t + half <= b for a, b in segments)


# ---------------------------------------------------------------- plan / fetch


def parse_sectors(spec: str) -> list[int]:
    out: list[int] = []
    for part in spec.split(","):
        if "-" in part:
            a, b = part.split("-")
            out.extend(range(int(a), int(b) + 1))
        elif part.strip():
            out.append(int(part))
    return out


def plan(
    ctoi_csv: str,
    manifest_dir: str,
    tce_dir: str,
    runs_dir: str,
    control_runs: str,
    sectors: list[int],
    out: str,
) -> dict[str, Any]:
    """Which light curves to search: PHT stars, and no-TCE control stars.

    Every sector in which a PHT star has a 2-minute light curve is searched,
    with or without a reference event in it; the match stage decides which
    reference events actually have data. The control stars are the no-TCE
    stars of the periodic search's own per-sector samples (``control_runs``,
    with {N} the sector), so the false-alarm rates of the two searches are
    measured on the same stars.
    """
    from ._manifest import parse
    from ._match import parse_tce_csv

    ref = read_reference(ctoi_csv)
    pht_tics = {r["tic"] for r in ref}
    keys: dict[str, str] = {}
    pht_targets, control = [], []
    no_lc: dict[int, int] = {}
    for s in sectors:
        man = parse(Path(manifest_dir, f"manifest-s{s:04d}.json").read_text(), s)
        for tic in sorted(pht_tics & set(man)):
            keys[f"{tic}-{s}"] = man[tic]
            pht_targets.append(f"{tic}-{s}")
        tce_text = Path(tce_dir, f"s{s:04d}_tcestats.csv").read_text()
        tces = {t.tic_id for t in parse_tce_csv(tce_text)}
        res = Path(runs_dir, control_runs.replace("{N}", str(s)), "results.jsonl")
        stars = [
            json.loads(ln)["tic_id"]
            for ln in res.read_text().splitlines()
            if ln.strip()
        ]
        quiet = sorted(set(stars) - tces - pht_tics)
        no_lc[s] = sum(1 for t in quiet if t not in man)
        for tic in quiet:
            if tic in man:
                keys[f"{tic}-{s}"] = man[tic]
                control.append(f"{tic}-{s}")
    body = {
        "sectors": sectors,
        "ctoi_csv": os.path.basename(ctoi_csv),
        "reference": ref,
        "reference_rule": "User == eisner, or the notes name PHT / Planet Hunters",
        "pht_targets": pht_targets,
        "control": control,
        "control_runs": control_runs,
        "control_without_lc": no_lc,
        "keys": keys,
    }
    Path(out).write_text(json.dumps(body, indent=1))
    return {
        "reference_events": len(ref),
        "reference_single": sum(r["kind"] == "single" for r in ref),
        "pht_light_curves": len(pht_targets),
        "control_light_curves": len(control),
        "control_without_lc": sum(no_lc.values()),
    }


def fetch(plan_json: str, lc_dir: str, threads: int) -> dict[str, Any]:
    """Download every light curve the plan names (reused when already there)."""
    from .flares import fetch as _fetch

    return _fetch(plan_json, lc_dir, threads)


# ---------------------------------------------------------------- detector


def load(path: str | Path) -> dict[str, Any]:
    """Time, flux, background and the times of hard-flagged cadences."""
    from astropy.io import fits

    with fits.open(path) as h:
        d = h[1].data
        tic, sec = int(h[0].header["TICID"]), int(h[0].header["SECTOR"])
        t = np.asarray(d["TIME"], float)
        f = np.asarray(d["PDCSAP_FLUX"], float)
        b = np.asarray(d["SAP_BKG"], float)
        q = np.asarray(d["QUALITY"], np.int64)
    ok = (q == 0) & np.isfinite(t) & np.isfinite(f) & np.isfinite(b)
    if ok.sum() < 500:
        raise ValueError(f"{Path(path).name}: only {int(ok.sum())} usable cadences")
    dump = np.isfinite(t) & ((q & DUMP_BIT) != 0)
    med = np.median(f[ok])
    return {
        "tic": tic,
        "sector": sec,
        "t": t[ok],
        "f": f[ok] / med,
        "bkg": b[ok] / med,
        "hard_t": t[dump],
        "n_cad": len(t),
    }


def box_scan(
    t: np.ndarray, flat: np.ndarray, dur: float, sigma_d: float
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """``(centres, depth, snr, fill)`` of a box of ``dur`` days slid over the data."""
    n_full = dur / CAD_D
    centres = np.arange(t[0] + 1.5 * dur, t[-1] - 1.5 * dur, dur / 6.0)
    if len(centres) == 0:
        z = np.zeros(0)
        return z, z, z, z
    cs = np.concatenate([[0.0], np.cumsum(flat)])

    def win(a: np.ndarray, b: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        i, j = np.searchsorted(t, a), np.searchsorted(t, b)
        return (j - i).astype(float), cs[j] - cs[i]

    n_in, s_in = win(centres - dur / 2, centres + dur / 2)
    w = SIDE_WIDTHS * dur
    n_l, s_l = win(centres - dur / 2 - w, centres - dur / 2)
    n_r, s_r = win(centres + dur / 2, centres + dur / 2 + w)
    good = (
        (n_in >= MIN_FILL * n_full)
        & (n_l >= MIN_SIDE * n_full)
        & (n_r >= MIN_SIDE * n_full)
    )
    with np.errstate(invalid="ignore", divide="ignore"):
        base = (s_l + s_r) / (n_l + n_r)
        depth = base - s_in / n_in
        sig = sigma_d * np.sqrt(np.maximum(1.0, n_full / np.maximum(n_in, 1.0)))
        # the baseline has noise of its own: two boxes' worth at best
        sig = sig * np.sqrt(1.0 + n_full / np.maximum(n_l + n_r, 1.0))
        snr = np.where(good, depth / sig, 0.0)
    return centres, np.where(good, depth, 0.0), snr, n_in / n_full


def box_noise(t: np.ndarray, flat: np.ndarray, dur: float) -> float | None:
    """Noise of a box mean of ``dur`` days: binned scatter, never below white noise.

    The spline that flattened the data also absorbs scatter on scales near its
    knot spacing, so at long boxes the binned scatter falls BELOW the white-
    noise expectation (measured on pure white noise: 10 ppm at 24 h where
    sigma/sqrt(n) is 19). Scored against that, a long box around a short dip
    out-scores the dip's own box. The floor is the point-to-point scatter
    divided by sqrt(cadences per box).
    """
    try:
        binned = sr.binned_scatter(t, flat, dur)
    except ValueError:
        return None
    p2p = (
        1.4826
        * float(np.median(np.abs(np.diff(flat) - np.median(np.diff(flat)))))
        / np.sqrt(2)
    )
    return max(binned, p2p / np.sqrt(dur / CAD_D))


def bkg_excess(
    t: np.ndarray, bkg: np.ndarray, t0: float, dur: float
) -> tuple[float, float]:
    """Background change at an event: ``(delta, z)``.

    ``delta`` is the box-minus-sides change of the background, in the same
    normalised units as the flux; ``z`` is that change in the background's own
    noise. The background is far quieter than the flux, so ``z`` is large for
    any background feature at all; what says the background CAUSED a dip is
    ``delta`` against the dip's depth (VETOES["bkg"]).
    """
    r = bkg - sr.running_median(t, bkg, max(1.0, 4 * dur))
    x = np.abs(t - t0)
    inn = x < dur / 2
    side = (x >= dur / 2) & (x < 1.5 * dur)
    if inn.sum() < 3 or side.sum() < 3:
        return 0.0, 0.0
    delta = float(r[inn].mean() - r[side].mean())
    try:
        s = sr.binned_scatter(t, r, dur)
    except ValueError:
        return delta, 0.0
    return delta, float(delta / s) if s > 0 else 0.0


def background_regression(
    t: np.ndarray,
    flat: np.ndarray,
    bkg: np.ndarray,
    t0: float,
    dur: float,
    depth: float,
) -> tuple[float, float]:
    """Does the dip survive a background term? ``(depth_kept, bkg_t)``.

    Over ±max(1 d, 3 durations) the flux is fitted as baseline + box +
    c × background (background minus its running median, like the flux). If
    the background caused the dip, the box depth falls once the background term
    is in: ``depth_kept`` is the fitted box depth over the box-only depth.
    ``bkg_t`` is c over its standard error, i.e. whether the flux follows the
    background at all. A faint star's background wiggles more than the transit
    is deep, which is what made the plain ratio (``bkg_ratio``) reject real
    planets; a regression only removes what the flux actually tracks.
    """
    w = max(1.0, 3 * dur)
    sel = np.abs(t - t0) < w
    if sel.sum() < 50 or depth <= 0:
        return 1.0, 0.0
    tt, y = t[sel], flat[sel] - 1.0
    r = bkg - sr.running_median(t, bkg, max(1.0, 4 * dur))
    b = r[sel] - np.median(r[sel])
    box = (np.abs(tt - t0) < dur / 2).astype(float)
    if box.sum() < 3 or np.std(b) == 0:
        return 1.0, 0.0
    X = np.column_stack([np.ones_like(tt), -box, b])
    coef, *_ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ coef
    s2 = float(resid @ resid) / max(len(y) - 3, 1)
    try:
        cov = s2 * np.linalg.inv(X.T @ X)
    except np.linalg.LinAlgError:
        return 1.0, 0.0
    se_c = float(np.sqrt(max(cov[2, 2], 1e-30)))
    return float(coef[1] / depth), float(coef[2] / se_c)


def asymmetry(
    t: np.ndarray, flat: np.ndarray, t0: float, dur: float, depth: float
) -> float:
    """(second-half depth − first-half depth) / depth inside the box.

    A transit is symmetric (about 0). A flare searched upside down is a sharp
    drop and a slow recovery, so its first half is the deeper (negative).
    """
    base = float(
        np.median(flat[(np.abs(t - t0) >= dur / 2) & (np.abs(t - t0) < 1.5 * dur)])
    )
    a = flat[(t >= t0 - dur / 2) & (t < t0)]
    b = flat[(t >= t0) & (t < t0 + dur / 2)]
    if len(a) < 3 or len(b) < 3 or depth <= 0:
        return 0.0
    return float(((base - b.mean()) - (base - a.mean())) / depth)


def _flats(
    t: np.ndarray, f: np.ndarray
) -> list[tuple[tuple[float, ...], np.ndarray, float]]:
    out = []
    for durs_h, knot_days in LAYERS:
        trend, kd = sr.spline_trend(t, f, knot_days)
        out.append((durs_h, f / trend, kd))
    return out


def _p2p(y: np.ndarray) -> float:
    d = np.diff(y)
    return 1.4826 * float(np.median(np.abs(d - np.median(d)))) / np.sqrt(2)


#: Shapes tried by model_compare, and how many fitted parameters each costs
#: (nonlinear ones included), on top of the shared quadratic baseline.
MODEL_K = {"transit": 4, "step": 2, "ramp": 3, "wiggle": 3}


def model_compare(
    t: np.ndarray, f: np.ndarray, t0: float, dur: float, beta: float = 1.0
) -> dict[str, Any]:
    """Is a dip better explained by a transit than by a systematic? (BIC).

    On the UNFLATTENED flux within ±max(1 d, 3 durations), every model shares a
    quadratic baseline and adds one shape:

    - ``transit``: a trapezoid, depth > 0, centre within half a duration of the
      candidate, duration 0.5-2x, ingress 5-50% of it (50% = V-shaped);
    - ``step``: a jump that stays (a pointing shift, a gap edge);
    - ``ramp``: a jump that relaxes exponentially, tau 0.01-3 d (thermal
      settling after a dump, and a flare seen upside down);
    - ``wiggle``: one sinusoid, period 2-12 durations (stellar variability).

    Each shape is linear in its amplitude, so for a fixed nonlinear setting the
    fit is a projection; the grid is searched exhaustively. Chi-square uses the
    white (point-to-point) noise and is divided by ``beta``², the red-noise
    factor at this duration, so correlated noise cannot buy significance.
    Returns ``dbic`` = BIC(best alternative) − BIC(transit) (positive favours the
    transit), the name of that alternative, and ``dbic_null`` against the
    baseline alone.
    """
    w = max(1.0, 3 * dur)
    sel = np.abs(t - t0) < w
    if sel.sum() < 60:
        return {"dbic": None, "alt": None, "dbic_null": None}
    x, y = t[sel] - t0, f[sel] - 1.0
    n = len(y)
    s2 = _p2p(y) ** 2 * max(beta, 1.0) ** 2
    if s2 <= 0:
        return {"dbic": None, "alt": None, "dbic_null": None}
    xs = x / w
    q, _ = np.linalg.qr(np.column_stack([np.ones(n), xs, xs * xs]))
    r0 = y - q @ (q.T @ y)
    chi0 = float(r0 @ r0)

    def best_single(cols: np.ndarray, sign: int = 0) -> float:
        """Smallest chi2 over shape columns (n, m); sign=+1 keeps dips only."""
        perp = cols - q @ (q.T @ cols)
        den = np.einsum("ij,ij->j", perp, perp)
        num = perp.T @ r0
        ok = den > 1e-12
        if sign:
            # a transit column is negative-going; its amplitude must be positive
            ok &= num * sign > 0
        if not ok.any():
            return chi0
        return float(chi0 - np.max(num[ok] ** 2 / den[ok]))

    # transit: -trapezoid shape, so a positive amplitude is a dip
    shapes = []
    for dc in np.arange(-0.5, 0.501, 1 / 12):
        for fd in (0.5, 0.7, 1.0, 1.4, 2.0):
            for ing in (0.05, 0.15, 0.3, 0.5):
                dd = dur * fd
                tc = dc * dur
                a = np.abs(x - tc)
                ramp = ing * dd
                s = np.where(
                    a <= dd / 2 - ramp, 1.0, np.clip((dd / 2 - a) / ramp, 0.0, 1.0)
                )
                shapes.append(-s)
    chi_tr = best_single(np.array(shapes).T, sign=1)
    # step and ramp
    ts_grid = np.linspace(-1.5 * dur, 1.5 * dur, 37)
    steps = np.array([(x >= ts).astype(float) for ts in ts_grid]).T
    chi_step = best_single(steps)
    ramps = []
    for ts in ts_grid:
        for tau in (0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1.0, 3.0):
            dt = x - ts
            ramps.append(np.where(dt >= 0, np.exp(-np.clip(dt, 0, None) / tau), 0.0))
    chi_ramp = best_single(np.array(ramps).T)
    # wiggle: two columns per period, done as a 2-d projection each
    chi_wig = chi0
    for per in dur * np.array([2.0, 3.0, 4.0, 6.0, 8.0, 12.0]):
        c = np.column_stack([np.sin(2 * np.pi * x / per), np.cos(2 * np.pi * x / per)])
        perp = c - q @ (q.T @ c)
        coef, *_ = np.linalg.lstsq(perp, r0, rcond=None)
        res = r0 - perp @ coef
        chi_wig = min(chi_wig, float(res @ res))
    ln_n = np.log(n)
    bic = {
        "transit": chi_tr / s2 + MODEL_K["transit"] * ln_n,
        "step": chi_step / s2 + MODEL_K["step"] * ln_n,
        "ramp": chi_ramp / s2 + MODEL_K["ramp"] * ln_n,
        "wiggle": chi_wig / s2 + MODEL_K["wiggle"] * ln_n,
    }
    alt = min(("step", "ramp", "wiggle"), key=lambda k: bic[k])
    return {
        "dbic": round(float(bic[alt] - bic["transit"]), 2),
        "alt": alt,
        "dbic_null": round(float(chi0 / s2 - bic["transit"]), 2),
    }


MC_MIN_SNR = 6.0  # model comparison is run on events at or above this

#: The adopted list (docs/experiments.md, hold-out on sectors 40-55): veto
#: "lean0" at SNR >= 6 -- PHT single events 18/22, upside down 4.4%.
DEFAULT_VETO = "lean0"
DEFAULT_SNR = 6.0


def max_gap_min(t: np.ndarray, t0: float, dur: float) -> float:
    """Longest gap in minutes within ±max(1.5 durations, 6 h) of the event.

    Gaps shorter than a segment break (0.5 d) stay inside a segment, at the
    same cadences on every star of the sector. Measured over s1-108: a gap of
    over an hour lies near 15% of the false alarms that pass lean0, against
    3% of injected transits and none of the PHT events.
    """
    w = t[np.abs(t - t0) < max(1.5 * dur, 0.25)]
    return round(float(np.max(np.diff(w)) * 1440), 1) if len(w) > 2 else 999.0


def detect(
    t: np.ndarray,
    f: np.ndarray,
    bkg: np.ndarray | None = None,
    hard_t: np.ndarray | None = None,
    floor: float = FLOOR_SNR,
    mc_at: float | None = None,
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    """Every single dip above ``floor``, strongest first, with its flags."""
    # snr, t0, dur, depth, fill, index of the flattening it came from
    cands: list[tuple[float, float, float, float, float, int]] = []
    sigmas: dict[str, float] = {}
    betas: dict[float, float] = {}
    knots: dict[str, float] = {}
    flats = _flats(t, f)
    p2p_all = _p2p(flats[0][1])
    for li, (durs_h, flat, kd) in enumerate(flats):
        knots[f"{durs_h[0]:g}-{durs_h[-1]:g}h"] = kd
        for dh in durs_h:
            d = dh / 24.0
            sd = box_noise(t, flat, d)
            if sd is None:
                continue
            sigmas[f"{dh:g}"] = sd
            betas[d] = sd / (p2p_all / np.sqrt(d / CAD_D)) if p2p_all > 0 else 1.0
            c, dep, snr, fill = box_scan(t, flat, d, sd)
            if len(snr) < 3:
                continue
            mid = snr[1:-1]
            pk = (
                np.flatnonzero((mid >= snr[:-2]) & (mid >= snr[2:]) & (mid >= floor))
                + 1
            )
            cands.extend(
                (float(snr[i]), float(c[i]), d, float(dep[i]), float(fill[i]), li)
                for i in pk
            )
    cands.sort(reverse=True)
    seg_list = sr._segments(t, 0.5)
    edges = np.array([x for s in seg_list for x in (t[s][0], t[s][-1])])
    events: list[dict[str, Any]] = []
    for snr, t0, d, dep, fill, li in cands:
        if len(events) >= MAX_EVENTS:
            break
        if any(abs(t0 - e["t0"]) < 0.5 * (d + e["dur_h"] / 24.0) for e in events):
            continue
        dump = hard_t is not None and bool(np.any(np.abs(hard_t - t0) < d / 2))
        bd, bz = (0.0, 0.0) if bkg is None else bkg_excess(t, bkg, t0, d)
        kept, bt = (
            (1.0, 0.0)
            if bkg is None
            else background_regression(t, flats[li][1], bkg, t0, d, dep)
        )
        events.append(
            {
                "t0": round(t0, 5),
                "dur_h": round(d * 24.0, 2),
                "depth_ppm": round(dep * 1e6, 1),
                "snr": round(snr, 2),
                "fill": round(fill, 2),
                "near_dump": dump,
                "edge_d": round(float(np.min(np.abs(edges - t0))) - d / 2, 3),
                "bkg_z": round(bz, 2),
                "bkg_ratio": round(bd / dep, 3) if dep > 0 else 0.0,
                "depth_kept": round(kept, 3),
                "bkg_t": round(bt, 2),
                **(
                    model_compare(t, f, t0, d, betas.get(d, 1.0))
                    if snr >= MC_MIN_SNR and (mc_at is None or abs(t0 - mc_at) < 0.5)
                    else {"dbic": None, "alt": None, "dbic_null": None}
                ),
                "asym": round(asymmetry(t, flats[li][1], t0, d, dep), 3),
                "max_gap_min": max_gap_min(t, t0, d),
            }
        )
    for e in events:
        e["repeats"] = sum(
            1
            for o in events
            if o is not e
            and 0.5 <= o["depth_ppm"] / max(e["depth_ppm"], 1e-9) <= 2.0
            and 1 / 1.5 <= o["dur_h"] / e["dur_h"] <= 1.5
        )
    segs = [[float(t[s][0]), float(t[s][-1])] for s in seg_list]
    meta = {
        "t_min": float(t[0]),
        "t_max": float(t[-1]),
        "segments": segs,
        "n_kept": len(t),
        "sigma_ppm": {k: round(v * 1e6, 1) for k, v in sigmas.items()},
        "knot_days": knots,
    }
    return events, meta


def trapezoid(t: np.ndarray, t0: float, dur: float, depth: float) -> np.ndarray:
    """A single transit: flat bottom, ingress and egress each 15% of the duration."""
    x = np.abs(t - t0)
    ramp = 0.15 * dur
    m = np.zeros_like(t)
    m[x <= dur / 2 - ramp] = depth
    edge = (x > dur / 2 - ramp) & (x < dur / 2)
    m[edge] = depth * (dur / 2 - x[edge]) / ramp
    return m


def inject_and_recover(
    t: np.ndarray,
    f: np.ndarray,
    rng: np.random.Generator,
    trials: int,
    floor: float,
    bkg: np.ndarray | None = None,
    hard_t: np.ndarray | None = None,
) -> list[dict[str, Any]]:
    """One injected single transit per trial into the real flux; what came back.

    Depth log-uniform 300-10,000 ppm, duration uniform 2-16 h (PHT's single
    events: median 1,900 ppm, 6.2 h). Placed where a box of that duration is
    fully observable, so recovery measures the detector, not the gaps.
    """
    out = []
    segs = sr._segments(t, 0.5)
    for _ in range(trials):
        dur = float(rng.uniform(2, 16)) / 24.0
        depth = float(10 ** rng.uniform(np.log10(300e-6), np.log10(10000e-6)))
        t0 = None
        for _try in range(200):
            seg = t[segs[int(rng.integers(len(segs)))]]
            a, b = seg[0] + 2 * dur, seg[-1] - 2 * dur
            if b > a:
                t0 = float(rng.uniform(a, b))
                break
        if t0 is None:
            continue
        found, _ = detect(
            t, f * (1 - trapezoid(t, t0, dur, depth)), bkg, hard_t, floor, mc_at=t0
        )
        hit = [e for e in found if abs(e["t0"] - t0) < max(dur / 2, 0.1)]
        out.append(
            {
                "t0": round(t0, 4),
                "dur_h": round(dur * 24, 2),
                "depth_ppm": round(depth * 1e6, 1),
                "snr": max(e["snr"] for e in hit) if hit else None,
                "event": max(hit, key=lambda e: e["snr"]) if hit else None,
            }
        )
    return out


def forced(
    t: np.ndarray, flats: list[tuple[tuple[float, ...], np.ndarray, float]], t0: float
) -> dict[str, Any]:
    """The best box SNR within 0.1 d of a reference time, over every trial duration."""
    best: dict[str, Any] = {"snr": None}
    for durs_h, flat, _ in flats:
        for dh in durs_h:
            d = dh / 24.0
            sd = box_noise(t, flat, d)
            if sd is None:
                continue
            c, dep, snr, fill = box_scan(t, flat, d, sd)
            near = np.abs(c - t0) < max(0.1, d / 4)
            if not near.any():
                continue
            i = int(np.flatnonzero(near)[np.argmax(snr[near])])
            if best["snr"] is None or snr[i] > best["snr"]:
                best = {
                    "snr": round(float(snr[i]), 2),
                    "dur_h": dh,
                    "depth_ppm": round(float(dep[i]) * 1e6, 1),
                    "fill": round(float(fill[i]), 2),
                }
    return best


# ---------------------------------------------------------------- search


def _search_one(job: tuple[str, bool, int, float, list[float]]) -> dict[str, Any]:
    path, inverted, trials, floor, ref_times = job
    t_start = time.time()
    try:
        lc = load(path)
    except (OSError, ValueError, KeyError) as e:
        return {
            "path": os.path.basename(path),
            "ok": False,
            "error": f"{type(e).__name__}: {e}",
        }
    t, f = lc["t"], lc["f"]
    if inverted:
        f = 2.0 - f
    events, meta = detect(t, f, lc["bkg"], lc["hard_t"], floor)
    res: dict[str, Any] = {
        "tic": lc["tic"],
        "sector": lc["sector"],
        "ok": True,
        "events": events,
        "meta": meta,
    }
    inside = [x for x in ref_times if meta["t_min"] <= x <= meta["t_max"]]
    if inside and not inverted:
        flats = _flats(t, f)
        res["forced"] = [{"t": x, **forced(t, flats, x)} for x in inside]
    if trials:
        rng = np.random.default_rng(lc["tic"] * 1000 + lc["sector"])
        res["inj"] = inject_and_recover(
            t, f, rng, trials, floor, lc["bkg"], lc["hard_t"]
        )
    res["seconds"] = round(time.time() - t_start, 2)
    return res


def search(
    plan_json: str,
    lc_dir: str,
    out: str,
    workers: int,
    inverted: bool,
    trials: int,
    floor: float,
) -> dict[str, Any]:
    """Run the detector on every planned light curve; injections on control stars only."""
    p = json.loads(Path(plan_json).read_text())
    control = set(p["control"])
    times: dict[int, list[float]] = collections.defaultdict(list)
    for r in p["reference"]:
        if r["period_days"]:
            times[r["tic"]].extend(
                r["epoch_btjd"] + k * r["period_days"] for k in range(-400, 401)
            )
        else:
            times[r["tic"]].append(r["epoch_btjd"])
    jobs, missing = [], []
    for k, key in p["keys"].items():
        path = os.path.join(lc_dir, key.rsplit("/", 1)[1])
        if not os.path.exists(path):
            missing.append(k)
            continue
        tic = int(k.split("-")[0])
        jobs.append(
            (path, inverted, trials if k in control else 0, floor, times.get(tic, []))
        )
    t0 = time.time()
    with Pool(workers) as pool:
        res = pool.map(_search_one, jobs, chunksize=2)
    with open(out, "w") as fh:
        for r in res:
            fh.write(json.dumps(r) + "\n")
    return {
        "light_curves": len(res),
        "failed": [r["path"] + ": " + r["error"] for r in res if not r["ok"]],
        "missing_files": missing,
        "wall_s": round(time.time() - t0, 1),
        "cpu_s": round(sum(r.get("seconds", 0) for r in res), 1),
        "events": sum(len(r.get("events", [])) for r in res),
    }


# ---------------------------------------------------------------- match


def wilson(k: int, n: int, z: float = 1.96) -> list[float]:
    """95% Wilson interval of k/n, in percent."""
    if n == 0:
        return [0.0, 0.0]
    p = k / n
    c = (p + z * z / (2 * n)) / (1 + z * z / n)
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n)
    return [round(100 * (c - h), 1), round(100 * (c + h), 1)]


def _transit_wins(e: dict[str, Any], margin: float) -> bool:
    """The transit beats every systematic model by more than ``margin`` in BIC.

    Events below MC_MIN_SNR carry no comparison and pass (they fail the SNR
    threshold anyway).
    """
    return e.get("dbic") is None or e["dbic"] > margin


def _bkg_driven(e: dict[str, Any]) -> bool:
    """The flux follows the background (|t| > 3) and less than half the dip survives it."""
    return abs(e.get("bkg_t", 0.0)) > 3.0 and e.get("depth_kept", 1.0) < 0.5


#: Candidate vetoes, compared side by side in the match table. ``edge``: the
#: box ends less than 0.25 d from a segment edge (a ramp after a gap, or a
#: transit the gap cut in half -- both exist, and the box cannot tell them
#: apart). ``dump``: a momentum dump inside the box. ``bkg``: the background
#: changed by more than half the dip's depth. ``asym``: the first half of the
#: box is deeper than the second by more than half the depth (a flare, upside
#: down). ``mcN``: the transit beats every systematic model (model_compare) by
#: more than N in BIC. ``leanN``: edge + background regression + mcN, without
#: the dump and asymmetry flags, whose cases the step and ramp models cover.
#: ``bkgreg``: see background_regression. ``all-reg``: all, with the
#: regression in place of the ratio.
VETOES: dict[str, Any] = {
    "none": lambda e: True,
    "edge": lambda e: e["edge_d"] >= 0.25,
    "dump": lambda e: not e["near_dump"],
    "bkg": lambda e: abs(e["bkg_ratio"]) <= 0.5,
    "asym": lambda e: e["asym"] >= -0.5,
    "bkg+asym": lambda e: abs(e["bkg_ratio"]) <= 0.5 and e["asym"] >= -0.5,
    "bkgreg": lambda e: not _bkg_driven(e),
    "all-reg": lambda e: (
        e["edge_d"] >= 0.25
        and not e["near_dump"]
        and not _bkg_driven(e)
        and e["asym"] >= -0.5
    ),
    "all": lambda e: (
        e["edge_d"] >= 0.25
        and not e["near_dump"]
        and abs(e["bkg_ratio"]) <= 0.5
        and e["asym"] >= -0.5
    ),
    "mc0": lambda e: _transit_wins(e, 0.0),
    "lean0": lambda e: (
        e["edge_d"] >= 0.25 and not _bkg_driven(e) and _transit_wins(e, 0.0)
    ),
    "lean10": lambda e: (
        e["edge_d"] >= 0.25 and not _bkg_driven(e) and _transit_wins(e, 10.0)
    ),
    "mc10": lambda e: _transit_wins(e, 10.0),
    "all-reg+mc0": lambda e: VETOES["all-reg"](e) and _transit_wins(e, 0.0),
    "all-reg+mc10": lambda e: VETOES["all-reg"](e) and _transit_wins(e, 10.0),
}


def _cm_driven(e: dict[str, Any], tag: str = "cm") -> bool:
    """The other stars' flux explains the dip (commonmode.py); untested = no."""
    t, k = e.get(f"{tag}_t"), e.get(f"{tag}_kept")
    if t is None or k is None:
        return False
    return abs(t) > 3 and k < 0.5


MAX_GAP_MIN = 60.0


def _gap_ok(e: dict[str, Any], limit: float = MAX_GAP_MIN) -> bool:
    """No in-segment gap over ``limit`` minutes near the event; unknown = ok."""
    g = e.get("max_gap_min")
    return g is None or g <= limit


for _g in (30, 60, 120):
    VETOES[f"gap{_g}"] = lambda e, g=_g: e["edge_d"] >= 0.25 and _gap_ok(e, g)
    VETOES[f"lean0+gap{_g}"] = lambda e, g=_g: VETOES["lean0"](e) and _gap_ok(e, g)
    VETOES[f"cnn80+gap{_g}"] = lambda e, g=_g: VETOES["cnn80"](e) and _gap_ok(e, g)
    VETOES[f"cnn50+gap{_g}"] = lambda e, g=_g: VETOES["cnn50"](e) and _gap_ok(e, g)


def _pca_driven(e: dict[str, Any], kept: float = 0.5) -> bool:
    k = e.get("pca_kept")
    return k is not None and k < kept


for _k in (0.3, 0.5, 0.7):
    VETOES[f"pca{round(_k * 10)}"] = lambda e, k=_k: (
        e["edge_d"] >= 0.25 and not _pca_driven(e, k)
    )
    VETOES[f"lean0+pca{round(_k * 10)}"] = lambda e, k=_k: (
        VETOES["lean0"](e) and not _pca_driven(e, k)
    )
    VETOES[f"cnn80+pca{round(_k * 10)}"] = lambda e, k=_k: (
        VETOES["cnn80"](e) and not _pca_driven(e, k)
    )


for _tag in ("cm", "cms"):
    VETOES[_tag] = lambda e, tg=_tag: e["edge_d"] >= 0.25 and not _cm_driven(e, tg)
    VETOES[f"lean0+{_tag}"] = lambda e, tg=_tag: (
        VETOES["lean0"](e) and not _cm_driven(e, tg)
    )
    VETOES[f"cnn80+{_tag}"] = lambda e, tg=_tag: (
        VETOES["cnn80"](e) and not _cm_driven(e, tg)
    )


# The classifier's vetoes (classify.py writes e["cnn"]); an event it did not
# score passes, so a missing score can only overstate the false alarms.
CNN_THRESHOLDS = (0.5, 0.8, 0.9, 0.95, 0.98, 0.99)
for _th in CNN_THRESHOLDS:
    VETOES[f"cnn{round(_th * 100)}"] = lambda e, th=_th: (
        e["edge_d"] >= 0.25 and e.get("cnn", 1.0) >= th
    )
    VETOES[f"lean0+cnn{round(_th * 100)}"] = lambda e, th=_th: (
        VETOES["lean0"](e) and e.get("cnn", 1.0) >= th
    )


def _read(path: str) -> list[dict[str, Any]]:
    return [json.loads(ln) for ln in Path(path).read_text().splitlines() if ln.strip()]


def match(
    plan_json: str,
    observed: str,
    inverted: str,
    out: str,
    thresholds: tuple[float, ...] = (5, 5.5, 6, 7, 8, 9, 10, 12),
) -> dict[str, Any]:
    """Recall on PHT, false alarms upside down, completeness by injection."""
    p = json.loads(Path(plan_json).read_text())
    control = set(p["control"])
    refs = collections.defaultdict(list)
    for r in p["reference"]:
        refs[r["tic"]].append(r)
    obs = {f"{r['tic']}-{r['sector']}": r for r in _read(observed) if r["ok"]}
    inv = {f"{r['tic']}-{r['sector']}": r for r in _read(inverted) if r["ok"]}

    visible = []
    for k in p["pht_targets"]:
        r = obs.get(k)
        if r is None:
            continue
        m = r["meta"]
        for ref in refs[r["tic"]]:
            half = max((ref["duration_h"] or 6.0) / 48.0, 0.05)
            for tr in reference_times(ref, m["t_min"], m["t_max"]):
                if not has_data(m["segments"], tr, half):
                    continue
                fc = min(
                    r.get("forced", []), key=lambda x: abs(x["t"] - tr), default={}
                )
                tol = max(half, 0.2)
                hits = [e for e in r["events"] if abs(e["t0"] - tr) <= tol]
                visible.append(
                    {
                        "key": k,
                        "ctoi": ref["ctoi"],
                        "kind": ref["kind"],
                        "toi": ref["toi"],
                        "t": round(tr, 4),
                        "ref_dur_h": ref["duration_h"],
                        "ref_depth_ppm": ref["depth_ppm"],
                        "best": max(hits, key=lambda e: e["snr"]) if hits else None,
                        "forced_snr": fc.get("snr"),
                        "forced_dur_h": fc.get("dur_h"),
                    }
                )
    by_ctoi: dict[str, list[dict[str, Any]]] = collections.defaultdict(list)
    for v in visible:
        by_ctoi[v["ctoi"]].append(v)

    def recall(kind: str, T: float, veto: str) -> dict[str, Any]:
        ok_ = VETOES[veto]
        cs = [c for c, vs in by_ctoi.items() if vs[0]["kind"] == kind]
        found = [
            c
            for c in cs
            if any(
                v["best"] and v["best"]["snr"] >= T and ok_(v["best"])
                for v in by_ctoi[c]
            )
        ]
        n = len(cs)
        return {"n": n, "found": len(found), "ci95": wilson(len(found), n)}

    def rate(rows: dict[str, Any], T: float, veto: str) -> dict[str, Any]:
        ok_ = VETOES[veto]
        ks = [k for k in control if k in rows]
        hit = [
            k for k in ks if any(e["snr"] >= T and ok_(e) for e in rows[k]["events"])
        ]
        return {"n": len(ks), "with_event": len(hit), "ci95": wilson(len(hit), len(ks))}

    table = [
        {
            "veto": veto,
            "snr": T,
            "pht_single": recall("single", T, veto),
            "pht_periodic": recall("periodic", T, veto),
            "control_inverted": rate(inv, T, veto),
            "control_observed": rate(obs, T, veto),
        }
        for veto in VETOES
        for T in thresholds
    ]
    inj = [x for k in control if k in obs for x in obs[k].get("inj", [])]
    comp: dict[str, Any] = {}
    for veto, ok_ in VETOES.items():
        for T in thresholds:
            rows = []
            for lo, hi in ((300, 1000), (1000, 3000), (3000, 10000)):
                sel = [x for x in inj if lo <= x["depth_ppm"] < hi]
                k_ = sum(
                    1
                    for x in sel
                    if x["snr"] is not None
                    and x["snr"] >= T
                    and (x.get("event") is None or ok_(x["event"]))
                )
                rows.append({"depth_ppm": f"{lo}-{hi}", "n": len(sel), "recovered": k_})
            comp[f"{veto}@{T:g}"] = rows
    body = {
        "plan": os.path.basename(plan_json),
        "reference_with_data": {
            "events": len(visible),
            "ctois": len(by_ctoi),
            "single": sum(1 for vs in by_ctoi.values() if vs[0]["kind"] == "single"),
            "periodic": sum(
                1 for vs in by_ctoi.values() if vs[0]["kind"] == "periodic"
            ),
        },
        "table": table,
        "completeness": comp,
        "injections": len(inj),
        "events": visible,
    }
    Path(out).write_text(json.dumps(body, indent=1))
    return {k: v for k, v in body.items() if k != "events"}


# ---------------------------------------------------------------- CLI


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=(__doc__ or "").split("\n\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("plan")
    s.add_argument(
        "--ctoi", required=True, help="ExoFOP CTOI table (download_ctoi.php CSV)"
    )
    s.add_argument(
        "--manifest-dir", required=True, help="directory of manifest-sNNNN.json"
    )
    s.add_argument("--tce-dir", required=True, help="directory of sNNNN_tcestats.csv")
    s.add_argument("--runs-dir", required=True)
    s.add_argument(
        "--control-runs", required=True, help="per-sector sample run, {N} = sector"
    )
    s.add_argument("--sectors", required=True, help="e.g. 1-13")
    s.add_argument("--out", required=True)
    s = sub.add_parser("fetch")
    s.add_argument("--plan", required=True)
    s.add_argument("--lc-dir", required=True)
    s.add_argument("--threads", type=int, default=16)
    s = sub.add_parser("search")
    s.add_argument("--plan", required=True)
    s.add_argument("--lc-dir", required=True)
    s.add_argument("--out", required=True)
    s.add_argument("--workers", type=int, default=8)
    s.add_argument(
        "--inverted", action="store_true", help="search 2 - flux (false alarms)"
    )
    s.add_argument(
        "--trials", type=int, default=5, help="injections per control light curve"
    )
    s.add_argument("--floor", type=float, default=FLOOR_SNR)
    s = sub.add_parser("match")
    s.add_argument("--plan", required=True)
    s.add_argument("--observed", required=True)
    s.add_argument("--inverted", required=True)
    s.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    if a.cmd == "plan":
        r = plan(
            a.ctoi,
            a.manifest_dir,
            a.tce_dir,
            a.runs_dir,
            a.control_runs,
            parse_sectors(a.sectors),
            a.out,
        )
    elif a.cmd == "fetch":
        r = fetch(a.plan, a.lc_dir, a.threads)
    elif a.cmd == "search":
        r = search(a.plan, a.lc_dir, a.out, a.workers, a.inverted, a.trials, a.floor)
    else:
        r = match(a.plan, a.observed, a.inverted, a.out)
        r["table"] = [
            f"{x['veto']:<9} SNR {x['snr']:>4}: "
            f"PHT single {x['pht_single']['found']}/{x['pht_single']['n']}  "
            f"periodic {x['pht_periodic']['found']}/{x['pht_periodic']['n']}  "
            f"inverted {x['control_inverted']['with_event']}/{x['control_inverted']['n']}  "
            f"observed {x['control_observed']['with_event']}/{x['control_observed']['n']}"
            for x in r["table"]
        ]
    print(json.dumps(r, indent=1))
    failed = a.cmd in ("fetch", "search") and bool(r.get("failed"))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
