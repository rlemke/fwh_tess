"""Flares in TESS 2-minute light curves, and whether a star's flare rate changes.

Pilot for "activity cycles from flare rates" (docs/experiments.md, "Flare rates
of nearby M dwarfs: pilot"). Four stages, each a subcommand::

    python -m tesstransit.flares pick    --stars stars.json --seli-dir SELI \
        --manifest-dir LC --out pilot_stars.json
    python -m tesstransit.flares fetch   --plan pilot_stars.json --lc-dir LC_PILOT
    python -m tesstransit.flares search  --lc-dir LC_PILOT --out pilot_out.json
    python -m tesstransit.flares search  --lc-dir LC_PILOT --out pilot_inv.json --inverted --trials 0
    python -m tesstransit.flares compare --plan pilot_stars.json --seli-dir SELI \
        --observed pilot_out.json --inverted pilot_inv.json --out pilot_cmp.json

SELI holds Tables 2 and 3 of Seli et al. 2025 (Zenodo record 14179313).

The detector, one sector at a time:

1. Drop hard-flagged cadences (bitmask 175: attitude tweak, safe mode, coarse
   and Earth point, momentum dump, manual exclude). Bit 512 (impulsive
   outlier) is KEPT: SPOC sets it on flare peaks.
2. Trend = running median (3 h) of the points not yet called flare, iterated
   three times so a flare does not lift its own baseline. A fast rotator
   (Lomb-Scargle power > 0.2 at P < 2 d) first has a 3-harmonic fit of its
   rotation removed per ~7-day stretch.
3. Noise = robust scatter of the residual in 0.5-day bins, interpolated.
4. A candidate = >= 3 consecutive cadences above 3 sigma; its extent grows
   back while > 1 sigma and forward until 2 points fall below 0.5 sigma.
5. A flare = a candidate peaking in the first 35% of its extent
   (MAX_RISE_FRAC): flares rise fast and decay slowly.
6. ED (s) = the integral of the relative residual over the extent.

Without step 2's rotation fit, stars spinning in 0.3-0.5 d with 5-10%
peak-to-peak made 1,399 "flares" upside down in the pilot (the median cannot
follow the swing, so rotation maxima clear 3 sigma); with it and step 5, 113,
against 8,698 the right way up. One star's rate change at p = 3e-4 vanished
with the fix.

False alarms are measured the same way as the transit search's: the light
curve upside down (2 - flux) through the same detector (search --inverted).
Completeness is measured by injecting Davenport et al. (2014) flares into the
real flux (search --trials).
"""

from __future__ import annotations

import argparse
import collections
import csv
import glob
import itertools
import json
import os
import random
import sys
import time
from multiprocessing import Pool
from pathlib import Path
from typing import Any

import numpy as np

HARD_BITS = 1 | 2 | 4 | 8 | 32 | 128
CAD_D = 2.0 / 1440.0
MAX_RISE_FRAC = 0.35
FAST_POWER = 0.2
FAST_MAX_PERIOD_D = 2.0


def load_flux(path: str | Path) -> tuple[int, int, np.ndarray, np.ndarray, np.ndarray]:
    """(tic, sector, time, flux / median, quality) from a SPOC _lc.fits."""
    from astropy.io import fits

    with fits.open(path) as h:
        d = h[1].data
        t = np.asarray(d["TIME"], float)
        f = np.asarray(d["PDCSAP_FLUX"], float)
        q = np.asarray(d["QUALITY"], np.int64)
        sec = int(h[0].header["SECTOR"])
        tic = int(h[0].header["TICID"])
    ok = np.isfinite(t) & np.isfinite(f) & ((q & HARD_BITS) == 0)
    if ok.sum() < 100:
        raise ValueError(f"{Path(path).name}: only {ok.sum()} usable cadences")
    t, f, q = t[ok], f[ok], q[ok]
    return tic, sec, t, f / np.median(f), q


def crowding(path: str | Path) -> tuple[float, float]:
    """(CROWDSAP, FLFRCSAP) of a SPOC light curve.

    PDCSAP removes (1 - CROWDSAP) of the median aperture flux as other stars'
    light, so a flare's ED in PDCSAP units scales as 1 / CROWDSAP. When a TIC
    update changes CROWDSAP between sectors (TIC 294750180: 0.48 -> 0.71 from
    sector 39), PDCSAP EDs jump with it; ED * CROWDSAP, relative to all the
    light in the aperture, does not.
    """
    from astropy.io import fits

    with fits.open(path) as h:
        hd = h[1].header
        return float(hd.get("CROWDSAP") or 1.0), float(hd.get("FLFRCSAP") or 1.0)


def rotation(t: np.ndarray, f: np.ndarray) -> tuple[float, float]:
    """Lomb-Scargle period (0.1-13 d) and its peak power."""
    from astropy.timeseries import LombScargle

    fr = np.linspace(1 / 13, 1 / 0.1, 20000)
    pw = LombScargle(t, f).power(fr)
    k = int(np.argmax(pw))
    return float(1 / fr[k]), float(pw[k])


def harmonic_model(
    t: np.ndarray,
    f: np.ndarray,
    keep: np.ndarray,
    period: float,
    nh: int = 3,
    seg_days: float = 7.0,
) -> np.ndarray:
    """nh harmonics of the period plus a line, fitted to the kept points per stretch."""
    model = np.ones(len(t))
    edges = np.arange(t.min(), t.max() + seg_days, seg_days)
    ph = 2 * np.pi * t / period
    for a, b in itertools.pairwise(edges):
        m = (t >= a) & (t < b + 1e-9)
        mk = m & keep
        if mk.sum() < 50:
            continue
        cols = [np.ones(len(t)), t - (a + b) / 2]
        for h in range(1, nh + 1):
            cols += [np.sin(h * ph), np.cos(h * ph)]
        x = np.vstack(cols).T
        c, *_ = np.linalg.lstsq(x[mk], f[mk], rcond=None)
        model[m] = x[m] @ c
    return model


def masked_running_median(
    t: np.ndarray, f: np.ndarray, keep: np.ndarray, win: float
) -> np.ndarray:
    """Median of the kept points within +-win/2 (by time) of every point."""
    tk, fk = t[keep], f[keep]
    lo = np.searchsorted(tk, t - win / 2)
    hi = np.searchsorted(tk, t + win / 2, side="right")
    out = np.array(
        [np.median(fk[a:b]) if b - a >= 5 else np.nan for a, b in zip(lo, hi)]
    )
    bad = ~np.isfinite(out)
    if bad.any() and (~bad).any():
        out[bad] = np.interp(t[bad], t[~bad], out[~bad])
    return out


def local_sigma(
    t: np.ndarray, r: np.ndarray, keep: np.ndarray, binw: float = 0.5
) -> np.ndarray:
    """Robust (MAD) scatter of r in binw-day bins, interpolated to every point."""
    idx = np.digitize(t, np.arange(t.min(), t.max() + binw, binw))
    cen, sig = [], []
    for k in np.unique(idx):
        m = (idx == k) & keep
        if m.sum() >= 30:
            x = r[m]
            cen.append(t[m].mean())
            sig.append(1.4826 * np.median(np.abs(x - np.median(x))))
    if not cen:
        x = r[keep]
        return np.full(len(t), 1.4826 * np.median(np.abs(x - np.median(x))))
    return np.interp(t, cen, sig)


def find_candidates(
    t: np.ndarray,
    f: np.ndarray,
    q: np.ndarray | None = None,
    n_sig: float = 3.0,
    n_min: int = 3,
    win: float = 0.125,
    iters: int = 3,
    rot: bool = True,
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    """Every brightening that passes steps 1-4 (see the module docstring).

    Each carries rise_frac; is_flare() applies step 5.
    """
    keep = np.ones(len(t), bool)
    period, power = rotation(t, f) if rot else (float("nan"), 0.0)
    fast = rot and power > FAST_POWER and period < FAST_MAX_PERIOD_D
    gap = np.r_[True, np.diff(t) > 1.5 * CAD_D]
    found: list[dict[str, Any]] = []
    sig = np.ones(len(t))
    for _ in range(iters):
        if fast:
            hm = harmonic_model(t, f, keep, period)
            trend = hm * masked_running_median(t, f / hm, keep, win)
        else:
            trend = masked_running_median(t, f, keep, win)
        r = f / trend - 1.0
        sig = local_sigma(t, r, keep)
        z = r / sig
        hot = z > n_sig
        found = []
        i, n = 0, len(t)
        while i < n:
            if not hot[i]:
                i += 1
                continue
            j = i
            while j + 1 < n and hot[j + 1] and not gap[j + 1]:
                j += 1
            if j - i + 1 < n_min:
                i = j + 1
                continue
            a = i
            while a - 1 >= 0 and not gap[a] and z[a - 1] > 1.0 and i - a < 5:
                a -= 1
            b, low = j, 0
            while b + 1 < n and not gap[b + 1] and t[b + 1] - t[j] < 1.0:
                b += 1
                low = low + 1 if z[b] < 0.5 else 0
                if low >= 2:
                    b -= 2
                    break
            pk = a + int(np.argmax(r[a : b + 1]))
            found.append(
                {
                    "t_start": float(t[a]),
                    "t_stop": float(t[b]),
                    "t_peak": float(t[pk]),
                    "amp": float(r[pk]),
                    "z_peak": float(z[pk]),
                    "ed": float(np.sum(r[a : b + 1]) * CAD_D * 86400.0),
                    "n_pts": int(b - a + 1),
                    "n_hot": int(j - i + 1),
                    "q512": bool(q is not None and (q[a : b + 1] & 512).any()),
                }
            )
            i = b + 1
        keep = np.ones(len(t), bool)
        for fl in found:
            dur = fl["t_stop"] - fl["t_start"]
            keep &= ~(
                (t >= fl["t_start"] - 3 * CAD_D)
                & (t <= fl["t_stop"] + max(dur, 10 * CAD_D))
            )
    found.sort(key=lambda x: x["t_start"])
    merged: list[dict[str, Any]] = []
    for fl in found:
        if merged and fl["t_start"] <= merged[-1]["t_stop"] + 2 * CAD_D:
            m = merged[-1]
            if fl["amp"] > m["amp"]:
                m.update(t_peak=fl["t_peak"], amp=fl["amp"], z_peak=fl["z_peak"])
            m["t_stop"] = max(m["t_stop"], fl["t_stop"])
            m["ed"] += fl["ed"]
            m["n_pts"] += fl["n_pts"]
            m["q512"] = m["q512"] or fl["q512"]
        else:
            merged.append(dict(fl))
    for m in merged:
        m["rise_frac"] = float(
            (m["t_peak"] - m["t_start"]) / max(m["t_stop"] - m["t_start"], CAD_D)
        )
    meta = {
        "t_obs_d": float(len(t) * CAD_D),
        "n_cad": len(t),
        "sigma_med": float(np.median(sig)),
        "p_rot": period,
        "ls_power": power,
        "fast": bool(fast),
    }
    return merged, meta


def is_flare(c: dict[str, Any]) -> bool:
    """Step 5: the candidate peaks early in its extent."""
    return c["rise_frac"] <= MAX_RISE_FRAC


def davenport(t: np.ndarray, tpeak: float, fwhm: float, amp: float) -> np.ndarray:
    """Davenport et al. (2014) classical flare template, relative flux."""
    x = (t - tpeak) / fwhm
    y = np.zeros_like(t)
    r = (x > -1) & (x <= 0)
    y[r] = 1 + 1.941 * x[r] - 0.175 * x[r] ** 2 - 2.246 * x[r] ** 3 - 1.125 * x[r] ** 4
    d = x > 0
    y[d] = 0.6890 * np.exp(-1.600 * x[d]) + 0.3030 * np.exp(-0.2783 * x[d])
    return amp * y


def inject_and_recover(
    t: np.ndarray,
    f: np.ndarray,
    q: np.ndarray,
    real: list[dict[str, Any]],
    rng: np.random.Generator,
    trials: int = 5,
    per: int = 8,
) -> list[dict[str, Any]]:
    """Inject per flares per trial into the real flux and run the detector.

    Peaks >= 0.5 d apart, off gaps and off the real flares; amplitude
    log-uniform 1e-3..0.3, FWHM log-uniform 2..60 min.
    """
    out: list[dict[str, Any]] = []
    avoid = [(x["t_start"] - 0.05, x["t_stop"] + 0.1) for x in real]
    for _ in range(trials):
        times: list[float] = []
        tries = 0
        while len(times) < per and tries < 500:
            tries += 1
            tp = float(rng.uniform(t.min() + 0.3, t.max() - 0.3))
            if any(a <= tp <= b for a, b in avoid) or any(
                abs(tp - x) < 0.5 for x in times
            ):
                continue
            if np.min(np.abs(t - tp)) > CAD_D:
                continue
            times.append(tp)
        amps = 10 ** rng.uniform(-3, -0.5, len(times))
        fwhm = 10 ** rng.uniform(np.log10(2 / 1440), np.log10(60 / 1440), len(times))
        model = np.zeros_like(t)
        for tp, a, w in zip(times, amps, fwhm):
            model += davenport(t, tp, w, a)
        found, _ = find_candidates(t, f * (1 + model), q)
        found = [x for x in found if is_flare(x)]
        for tp, a, w in zip(times, amps, fwhm):
            ed_true = float(np.sum(davenport(t, tp, w, a)) * CAD_D * 86400)
            hit = [
                x
                for x in found
                if x["t_start"] - 2 * CAD_D <= tp <= x["t_stop"] + CAD_D
            ]
            out.append(
                {
                    "amp": float(a),
                    "fwhm_min": float(w * 1440),
                    "ed_true": ed_true,
                    "rec": bool(hit),
                    "ed_rec": float(hit[0]["ed"]) if hit else None,
                }
            )
    return out


# ---------------------------------------------------------------- stages


def _search_one(job: tuple[str, bool, int]) -> dict[str, Any]:
    path, inverted, trials = job
    t0 = time.time()
    tic, sec, t, f, q = load_flux(path)
    cands, meta = find_candidates(t, 2.0 - f if inverted else f, q)
    meta["crowdsap"], meta["flfrcsap"] = crowding(path)
    t_find = time.time() - t0
    inj: list[dict[str, Any]] = []
    if trials:
        real = [x for x in cands if is_flare(x)]
        inj = inject_and_recover(
            t, f, q, real, np.random.default_rng(tic * 1000 + sec), trials
        )
    return {
        "tic": tic,
        "sector": sec,
        "candidates": cands,
        "meta": meta,
        "inj": inj,
        "sec_find": round(t_find, 2),
        "sec_total": round(time.time() - t0, 2),
    }


def search(
    lc_dir: str, out: str, workers: int, inverted: bool, trials: int
) -> dict[str, Any]:
    """Run the detector (and injections) on every light curve in lc_dir."""
    paths = sorted(glob.glob(os.path.join(lc_dir, "*_lc.fits")))
    if not paths:
        raise FileNotFoundError(f"no *_lc.fits under {lc_dir}")
    t0 = time.time()
    with Pool(workers) as p:
        res = p.map(_search_one, [(x, inverted, trials) for x in paths], chunksize=2)
    Path(out).write_text(json.dumps(res))
    return {
        "light_curves": len(res),
        "wall_s": round(time.time() - t0, 1),
        "cpu_find_s": round(sum(r["sec_find"] for r in res), 1),
        "cpu_total_s": round(sum(r["sec_total"] for r in res), 1),
        "candidates": sum(len(r["candidates"]) for r in res),
        "flares": sum(1 for r in res for x in r["candidates"] if is_flare(x)),
    }


def _read_seli(
    seli_dir: str,
) -> tuple[dict[int, dict[str, str]], dict[tuple[int, int], list]]:
    with open(os.path.join(seli_dir, "Table2_flaring_star_catalog.csv")) as fh:
        stars = {int(r["TIC"]): r for r in csv.DictReader(fh)}
    flares: dict[tuple[int, int], list] = collections.defaultdict(list)
    for name, has_ed in (
        ("Table3_flare_catalog.csv", True),
        ("Table3_flare_catalog_not_extracted.csv", False),
    ):
        with open(os.path.join(seli_dir, name)) as fh:
            for r in csv.DictReader(fh):
                # Seli et al. give ED in MINUTES (their Table 3 header); ours
                # is seconds. Reading theirs as seconds put every bin 60x off.
                ed = 60.0 * float(r["ED"]) if has_ed else None
                flares[(int(r["TIC"]), int(r["sector"]))].append(
                    (float(r["peak_time"]), ed)
                )
    return stars, flares


def pick(
    stars_json: str,
    seli_dir: str,
    manifest_dir: str,
    out: str,
    n_rich: int,
    n_modest: int,
    n_control: int,
    seed: int,
) -> dict[str, Any]:
    """The pilot sample: Seli's most-flaring stars, a random modest set, and
    stars Seli lists with no flare (a check for false detections)."""
    stars = set(json.loads(Path(stars_json).read_text()))
    seli_stars, seli_flares = _read_seli(seli_dir)
    n_fl = collections.Counter()
    for (tic, _), v in seli_flares.items():
        n_fl[tic] += len(v)
    secs: dict[int, list[int]] = collections.defaultdict(list)
    keys: dict[str, str] = {}
    for s in range(1, 200):
        mp = Path(manifest_dir) / f"manifest-s{s:04d}.json"
        if not mp.exists():
            continue
        for k, v in json.loads(mp.read_text())["targets"].items():
            if int(k) in stars:
                secs[int(k)].append(s)
                keys[f"{k}-{s}"] = v
    rnd = random.Random(seed)
    inseli = sorted((s for s in stars if s in seli_stars), key=lambda s: (-n_fl[s], s))
    rich = inseli[:n_rich]
    modest = rnd.sample([s for s in inseli[n_rich:] if len(secs[s]) >= 3], n_modest)
    # Seli searched sectors 1-69: a control must have been observed there
    pool = sorted(
        s
        for s in stars
        if s not in seli_stars
        and len(secs[s]) >= 3
        and all(x <= 69 for x in secs[s][:3])
    )
    control = rnd.sample(pool, n_control)
    chosen = rich + modest + control
    plan = {
        "rich": rich,
        "modest": modest,
        "control": control,
        "sectors": {s: secs[s] for s in chosen},
        "keys": {k: v for k, v in keys.items() if int(k.split("-")[0]) in chosen},
    }
    Path(out).write_text(json.dumps(plan))
    return {"stars": len(chosen), "star_sectors": sum(len(secs[s]) for s in chosen)}


def select(
    stars_json: str,
    manifest_dir: str,
    out: str,
    min_seasons: int = 4,
    min_per_season: int = 3,
    min_bp_rp: float = 1.8,
) -> dict[str, Any]:
    """A long-baseline sample: stars with enough seasons to test for change.

    stars_json is a list of TIC IDs or of dicts with "tic" (and "bp_rp", used
    when present to keep M dwarfs). A star is kept if at least min_seasons of
    its seasons (see seasons) have min_per_season sectors: with fewer, the
    season test cannot see a change of tens of percent (docs/experiments.md).
    """
    rows = json.loads(Path(stars_json).read_text())
    stars = set()
    for x in rows:
        if isinstance(x, dict):
            c = x.get("bp_rp")
            if c not in (None, "") and float(c) < min_bp_rp:
                continue
            stars.add(int(x["tic"]))
        else:
            stars.add(int(x))
    secs: dict[int, list[int]] = collections.defaultdict(list)
    keys: dict[str, str] = {}
    for s in range(1, 200):
        mp = Path(manifest_dir) / f"manifest-s{s:04d}.json"
        if not mp.exists():
            continue
        for k, v in json.loads(mp.read_text())["targets"].items():
            if int(k) in stars:
                secs[int(k)].append(s)
                keys[f"{k}-{s}"] = v
    chosen = sorted(
        t
        for t, v in secs.items()
        if sum(
            1
            for c in collections.Counter(seasons(sorted(v))).values()
            if c >= min_per_season
        )
        >= min_seasons
    )
    plan = {
        "sample": chosen,
        "sectors": {t: sorted(secs[t]) for t in chosen},
        "keys": {k: v for k, v in keys.items() if int(k.split("-")[0]) in set(chosen)},
    }
    Path(out).write_text(json.dumps(plan))
    return {"stars": len(chosen), "star_sectors": len(plan["keys"])}


def fetch(plan_json: str, lc_dir: str, threads: int) -> dict[str, Any]:
    """Download every light curve the plan names (reused when already there)."""
    from concurrent.futures import ThreadPoolExecutor

    from botocore.exceptions import BotoCoreError, ClientError

    from ._lightcurve import fetch_lc, s3_client

    plan = json.loads(Path(plan_json).read_text())
    client = s3_client()
    jobs = [
        (int(k.split("-")[0]), int(k.split("-")[1]), v) for k, v in plan["keys"].items()
    ]
    t0 = time.time()
    failed: list[str] = []

    def one(j: tuple[int, int, str]) -> int:
        try:
            return fetch_lc(client, j[0], j[1], Path(lc_dir), key=j[2]).stat().st_size
        except (
            OSError,
            ValueError,
            BotoCoreError,
            ClientError,
        ) as e:  # reported, never dropped
            failed.append(f"TIC {j[0]} s{j[1]}: {e}")
            return 0

    with ThreadPoolExecutor(threads) as ex:
        sizes = list(ex.map(one, jobs))
    return {
        "requested": len(jobs),
        "fetched": len(jobs) - len(failed),
        "bytes": sum(sizes),
        "seconds": round(time.time() - t0, 1),
        "failed": failed,
    }


def _ed_bin(e: float | None) -> str:
    if e is None:
        return "no ED"
    for hi, name in ((1, "<1"), (3, "1-3"), (10, "3-10"), (30, "10-30")):
        if e < hi:
            return name
    return ">=30"


def _ed50(inj: list[dict[str, Any]]) -> float | None:
    """Smallest ED where >= 50% of injections in [ED, 3 ED) are recovered."""
    e = np.array([i["ed_true"] for i in inj])
    rr = np.array([i["rec"] for i in inj])
    for thr in np.logspace(-1.5, 2.5, 41):
        m = (e >= thr) & (e < thr * 3)
        if m.sum() >= 4 and rr[m].mean() >= 0.5:
            return float(thr)
    return None


def _aperture_units(r: dict[str, Any]) -> dict[str, Any]:
    """A sector's flares and injections with ED scaled by CROWDSAP (see crowding)."""
    c = r["meta"].get("crowdsap", 1.0)
    return {
        **r,
        "flares": [{**x, "ed": x["ed"] * c} for x in r["flares"]],
        "inj": [
            {
                **i,
                "ed_true": i["ed_true"] * c,
                "ed_rec": None if i["ed_rec"] is None else i["ed_rec"] * c,
            }
            for i in r["inj"]
        ],
    }


def _near(x: dict[str, Any], tp: float) -> bool:
    return x["t_start"] - 3 * CAD_D <= tp <= x["t_stop"] + 3 * CAD_D


def _fit_recovery(
    injs: list[list[dict[str, Any]]], e_min: float
) -> tuple[np.ndarray, float, float]:
    """Per-sector P(found, measured ED >= e_min | true ED) for one star.

    p_i(E) = ceil * sigmoid(k * (log10 E - m_i)): one midpoint m_i per
    sector, the slope k and the ceiling shared by the star's sectors (40
    injections cannot pin a slope per sector). Fit by maximum likelihood.
    "Found" means what the search keeps: a candidate passing the shape test
    whose measured ED clears e_min, so ED measurement error is folded in.
    """
    from scipy.optimize import minimize

    xs = [np.log10([i["ed_true"] for i in inj]) for inj in injs]
    ys = [
        np.array([bool(i["rec"]) and (i["ed_rec"] or 0) >= e_min for i in inj], float)
        for inj in injs
    ]
    m0 = np.log10(e_min)

    def nll(p: np.ndarray) -> float:
        k, c, ms = np.exp(p[0]), 1 / (1 + np.exp(-p[1])), p[2:]
        tot = 0.0
        for x, y, m in zip(xs, ys, ms):
            q = np.clip(c / (1 + np.exp(-k * (x - m))), 1e-9, 1 - 1e-9)
            tot -= float(np.sum(y * np.log(q) + (1 - y) * np.log(1 - q)))
        # weak pull of each midpoint to the star's mean: a sector whose
        # injections all land on one side otherwise runs off to infinity
        return tot + 0.5 * float(np.sum((ms - ms.mean()) ** 2)) / 0.5**2

    p0 = np.r_[np.log(4.0), 3.0, np.full(len(injs), m0)]
    bounds = [(np.log(0.5), np.log(30.0)), (-3.0, 8.0)] + [(-2.0, 4.0)] * len(injs)
    r = minimize(nll, p0, method="L-BFGS-B", bounds=bounds)
    return r.x[2:], float(np.exp(r.x[0])), float(1 / (1 + np.exp(-r.x[1])))


def _sector_weights(
    mids: np.ndarray, k: float, ceil: float, e_min: float, alpha: float
) -> np.ndarray:
    """Fraction of a power-law FFD's flares above e_min each sector keeps.

    The true FFD is N(>E) ~ E**-alpha; integrate p_i(E) dN over true ED and
    divide by N(>e_min). Measured ED scatters both ways, so the integral starts
    a decade below e_min.
    """
    lne = np.linspace(np.log(e_min / 10), np.log(e_min * 1e3), 400)
    dn = alpha * np.exp(-alpha * (lne - np.log(e_min))) * (lne[1] - lne[0])
    x = lne / np.log(10)
    p = ceil / (1 + np.exp(-k * (x[None, :] - mids[:, None])))
    return (p * dn[None, :]).sum(axis=1)


def _g_stat(n: np.ndarray, expo: np.ndarray) -> float:
    """Poisson deviance of counts n against a constant rate times exposure."""
    mu = n.sum() * expo / expo.sum()
    t = np.where(n > 0, n * np.log(np.where(n > 0, n, 1) / mu), 0.0)
    return float(2 * np.sum(t - (n - mu)))


def weighted_rate_test(
    rs: list[dict[str, Any]],
    e_min: float,
    alpha: float,
    rng: np.random.Generator,
    boot: int = 200,
    draws: int = 10,
) -> dict[str, Any]:
    """Is the rate of flares above e_min constant once completeness is allowed for?

    Expected count in sector i = R * T_i * w_i, w_i from the sector's own
    injections (_fit_recovery, _sector_weights). Statistic: Poisson deviance.
    p by simulation, conditional on the total: counts drawn multinomially from
    the fitted exposures, the statistic recomputed with exposures refitted to
    injections resampled with replacement, so the noise of 40 injections a
    sector is in the null distribution, not just the Poisson noise.
    """
    injs = [r["inj"] for r in rs]
    tt = np.array([r["meta"]["t_obs_d"] for r in rs])
    n = np.array([sum(1 for x in r["flares"] if x["ed"] >= e_min) for r in rs])
    mids, k, ceil = _fit_recovery(injs, e_min)
    w = _sector_weights(mids, k, ceil, e_min, alpha)
    expo = tt * w
    g = _g_stat(n, expo)
    sims = []
    pr = expo / expo.sum()
    for _ in range(boot):
        bi = [[inj[j] for j in rng.integers(0, len(inj), len(inj))] for inj in injs]
        mb, kb, cb = _fit_recovery(bi, e_min)
        eb = tt * _sector_weights(mb, kb, cb, e_min, alpha)
        for _ in range(draws):
            sims.append(_g_stat(rng.multinomial(n.sum(), pr), eb))
    sims_a = np.array(sims)
    return {
        "e_min": round(e_min, 1),
        "alpha": round(alpha, 2),
        "counts": n.tolist(),
        "completeness": [round(float(x), 2) for x in w],
        "rate_per_d_corrected": round(float(n.sum() / expo.sum()), 3),
        "G": round(g, 1),
        "p": float(f"{(1 + np.sum(sims_a >= g)) / (1 + len(sims_a)):.2g}"),
    }


def seasons(sectors: list[int], gap: int = 4) -> list[int]:
    """Season index per sector: a new season after a jump of more than gap sectors."""
    out, k = [], 0
    for i, s in enumerate(sectors):
        if i and s - sectors[i - 1] > gap:
            k += 1
        out.append(k)
    return out


def season_test(
    counts: list[int],
    completeness: list[float],
    t_obs: list[float],
    sectors: list[int],
    rng: np.random.Generator,
    perms: int = 20000,
) -> dict[str, Any] | None:
    """Do seasons differ by more than the star's own sector-to-sector scatter?

    Corrected rate per sector r = n / (T w). Statistic: the exposure-weighted
    between-season variance of r over the within-season variance (one-way
    ANOVA F). Its null is from permuting sectors between seasons, so whatever
    makes sectors scatter (flare bursts, active regions, completeness error)
    is in the null; only structure on the scale of a season or longer is not.
    Also a trend: the weighted slope of r against sector, by permutation.
    None if fewer than two seasons have two sectors each.
    """
    n = np.asarray(counts, float)
    e = np.asarray(t_obs, float) * np.asarray(completeness, float)
    r = n / e
    g = np.asarray(seasons(sectors))
    keep = np.isin(g, [k for k in set(g.tolist()) if np.sum(g == k) >= 2])
    if len(set(g[keep].tolist())) < 2:
        return None
    r, e, g, s = r[keep], e[keep], g[keep], np.asarray(sectors, float)[keep]
    labels = sorted(set(g.tolist()))

    def f_stat(gg: np.ndarray) -> float:
        mu = np.sum(e * r) / e.sum()
        between = within = 0.0
        for k in labels:
            m = gg == k
            mk = np.sum(e[m] * r[m]) / e[m].sum()
            between += e[m].sum() * (mk - mu) ** 2
            within += float(np.sum(e[m] * (r[m] - mk) ** 2))
        return float(between / (len(labels) - 1) / (within / (len(r) - len(labels))))

    def slope(rr: np.ndarray) -> float:
        x = s - np.sum(e * s) / e.sum()
        return float(np.sum(e * x * rr) / np.sum(e * x * x))

    f0, b0 = f_stat(g), slope(r)
    fs = np.array([f_stat(rng.permutation(g)) for _ in range(perms)])
    bs = np.array([slope(rng.permutation(r)) for _ in range(perms)])
    mean = float(np.sum(e * r) / e.sum())
    return {
        "seasons": [
            {
                "sectors": f"{int(s[g == k].min())}-{int(s[g == k].max())}",
                "n_sectors": int(np.sum(g == k)),
                "rate_per_d": round(
                    float(np.sum(n[keep][g == k]) / e[g == k].sum()), 3
                ),
            }
            for k in labels
        ],
        "F": round(f0, 2),
        "p_season": float(f"{(1 + np.sum(fs >= f0)) / (1 + perms):.2g}"),
        "trend_per_100_sectors": round(100 * b0 / mean, 3),
        "p_trend": float(f"{(1 + np.sum(np.abs(bs) >= abs(b0))) / (1 + perms):.2g}"),
    }


def _alpha_mle(eds: list[float], cut: float) -> tuple[float, int]:
    """Cumulative FFD slope above cut (Clauset et al. 2009 MLE)."""
    e = np.array([x for x in eds if x >= cut])
    if len(e) < 10:
        return 1.0, len(e)
    return float(np.clip(len(e) / np.sum(np.log(e / cut)), 0.3, 3.0)), len(e)


def compare(
    plan_json: str,
    seli_dir: str | None,
    observed: str,
    inverted: str,
    out: str,
    min_sectors: int = 5,
    min_flares: int = 10,
    boot: int = 200,
) -> dict[str, Any]:
    """Seli agreement, false alarms, completeness and constant-rate tests."""
    from scipy.stats import chi2

    plan = json.loads(Path(plan_json).read_text())
    obs = json.loads(Path(observed).read_text())
    inv = json.loads(Path(inverted).read_text())
    groups = [g for g in ("rich", "modest", "control", "sample") if g in plan]
    group = {s: g for g in groups for s in plan[g]}
    seli = _read_seli(seli_dir)[1] if seli_dir else {}
    for rows in (obs, inv):
        for r in rows:
            r["flares"] = [x for x in r["candidates"] if is_flare(x)]
    res: dict[str, Any] = {}

    # 1. against Seli et al. 2025 (sectors 1-69 only: what they searched);
    # skipped without --seli-dir
    rec: dict[str, list[int]] = collections.defaultdict(lambda: [0, 0])
    ours: dict[str, list[int]] = collections.defaultdict(lambda: [0, 0])
    counts: dict[str, list[int]] = collections.defaultdict(lambda: [0, 0, 0])
    for r in obs if seli_dir else []:
        if r["sector"] > 69:
            continue
        s_fl = seli.get((r["tic"], r["sector"]), [])
        for tp, e in s_fl:
            b = rec[_ed_bin(e)]
            b[0] += any(_near(x, tp) for x in r["flares"])
            b[1] += 1
        for x in r["flares"]:
            b = ours[_ed_bin(x["ed"])]
            b[0] += any(_near(x, tp) for tp, _ in s_fl)
            b[1] += 1
        c = counts[group[r["tic"]]]
        c[0] += 1
        c[1] += len(s_fl)
        c[2] += len(r["flares"])
    res["seli_flares_we_recover_by_seli_ED"] = {
        k: f"{a}/{b}" for k, (a, b) in sorted(rec.items())
    }
    res["our_flares_seli_has_by_our_ED"] = {
        k: f"{a}/{b}" for k, (a, b) in sorted(ours.items())
    }
    res["counts_s1_69"] = {
        g: {"star_sectors": a, "seli": b, "ours": c} for g, (a, b, c) in counts.items()
    }

    # 2. false alarms: the same detector upside down
    def by_ed(rows: list[dict[str, Any]], g: str) -> dict[str, int]:
        c = collections.Counter(
            _ed_bin(x["ed"]) for r in rows if group[r["tic"]] == g for x in r["flares"]
        )
        return dict(sorted(c.items()))

    res["flares_by_ED"] = {
        g: {"observed": by_ed(obs, g), "inverted": by_ed(inv, g)} for g in groups
    }

    # 3. completeness from injections
    sig = {(r["tic"], r["sector"]): r["meta"]["sigma_med"] for r in obs}
    amp_sig = np.array(
        [i["amp"] / sig[(r["tic"], r["sector"])] for r in obs for i in r["inj"]]
    )
    recd = np.array([i["rec"] for r in obs for i in r["inj"]])
    if len(recd):
        res["recovery_by_amp_over_sigma"] = {
            f"{lo}-{hi}": f"{recd[(amp_sig >= lo) & (amp_sig < hi)].mean():.0%}"
            for lo, hi in ((0, 3), (3, 5), (5, 10), (10, 30), (30, float("inf")))
        }
    bystar: dict[int, list[dict[str, Any]]] = collections.defaultdict(list)
    for r in obs:
        bystar[r["tic"]].append(r)
    spread = []
    for rs in bystar.values():
        v = [x for x in (_ed50(r["inj"]) for r in rs) if x]
        if len(v) >= 3:
            spread.append(max(v) / min(v))
    if spread:
        res["ED50_max_over_min_within_a_star"] = {
            "stars": len(spread),
            "median": round(float(np.median(spread)), 1),
            "max": round(float(max(spread)), 1),
        }

    # 4. constant-rate test: flares above 3x the star's worst-sector ED50.
    # From here on ED is relative to all the light in the aperture
    # (_aperture_units), so a change of CROWDSAP between sectors is not read
    # as a change of flare rate.
    bystar = collections.defaultdict(list)
    for r in obs:
        bystar[r["tic"]].append(_aperture_units(r))
    tests = []
    for tic, rs in sorted(bystar.items()):
        if len(rs) < min_sectors:
            continue
        v = [x for x in (_ed50(r["inj"]) for r in rs) if x]
        if not v:
            continue
        cut = 3 * max(v)
        rs = sorted(rs, key=lambda r: r["sector"])
        n = np.array([sum(1 for x in r["flares"] if x["ed"] >= cut) for r in rs])
        tt = np.array([r["meta"]["t_obs_d"] for r in rs])
        if n.sum() < min_flares:
            continue
        mu = n.sum() / tt.sum() * tt
        x2 = float(np.sum((n - mu) ** 2 / mu))
        tests.append(
            {
                "tic": tic,
                "group": group[tic],
                "sectors": [r["sector"] for r in rs],
                "ed_cut": round(cut, 1),
                "counts": n.tolist(),
                "rate_per_d": round(float(n.sum() / tt.sum()), 3),
                "chi2": round(x2, 1),
                "p": float(f"{chi2.sf(x2, len(rs) - 1):.2g}"),
            }
        )
    res["constant_rate_test"] = tests

    # 5. the same, but each sector weighted by its own completeness, which
    # lets the cut come down from 3x the worst sector's ED50 to the star's
    # median ED50 (primary) and 2x it (check). alpha from flares above the
    # old cut, where every sector is complete; varied by +-0.3 as a check.
    rng = np.random.default_rng(20261130)
    wtests = []
    for x in tests:
        rs = sorted(bystar[x["tic"]], key=lambda r: r["sector"])
        v = [e for e in (_ed50(r["inj"]) for r in rs) if e]
        alpha, n_a = _alpha_mle([f["ed"] for r in rs for f in r["flares"]], x["ed_cut"])
        e_med = float(np.median(v))
        row: dict[str, Any] = {
            "tic": x["tic"],
            "alpha": round(alpha, 2),
            "alpha_from_n": n_a,
            "p_3x_worst": x["p"],
        }
        for name, e_min, a in (
            ("median_ed50", e_med, alpha),
            ("2x_median_ed50", 2 * e_med, alpha),
            ("median_ed50_alpha-0.3", e_med, alpha - 0.3),
            ("median_ed50_alpha+0.3", e_med, alpha + 0.3),
        ):
            b = boot if name == "median_ed50" else max(boot // 4, 20)
            row[name] = weighted_rate_test(rs, e_min, max(a, 0.2), rng, boot=b)
        wtests.append(row)
    res["completeness_weighted_test"] = wtests

    # 6. long-term change against the star's own sector scatter
    stests = []
    for x in wtests:
        rs = sorted(bystar[x["tic"]], key=lambda r: r["sector"])
        m = x["median_ed50"]
        st = season_test(
            m["counts"],
            m["completeness"],
            [r["meta"]["t_obs_d"] for r in rs],
            [r["sector"] for r in rs],
            rng,
        )
        if st:
            stests.append({"tic": x["tic"], **st})
    res["season_test"] = stests
    Path(out).write_text(json.dumps(res, indent=1))
    return res


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=(__doc__ or "").split("\n\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("pick")
    p.add_argument("--stars", required=True, help="JSON list of TIC IDs to draw from")
    p.add_argument("--seli-dir", required=True)
    p.add_argument(
        "--manifest-dir", required=True, help="directory of manifest-sNNNN.json"
    )
    p.add_argument("--out", required=True)
    p.add_argument("--rich", type=int, default=30)
    p.add_argument("--modest", type=int, default=10)
    p.add_argument("--control", type=int, default=10)
    p.add_argument("--seed", type=int, default=7)
    p = sub.add_parser("select")
    p.add_argument(
        "--stars", required=True, help="JSON list of TIC IDs or of {tic, bp_rp}"
    )
    p.add_argument("--manifest-dir", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--min-seasons", type=int, default=4)
    p.add_argument("--min-per-season", type=int, default=3)
    p.add_argument(
        "--min-bp-rp", type=float, default=1.8, help="M dwarfs: BP-RP >= 1.8"
    )
    p = sub.add_parser("fetch")
    p.add_argument("--plan", required=True)
    p.add_argument("--lc-dir", required=True)
    p.add_argument("--threads", type=int, default=16)
    p = sub.add_parser("search")
    p.add_argument("--lc-dir", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--workers", type=int, default=8)
    p.add_argument(
        "--inverted", action="store_true", help="search 2 - flux (false alarms)"
    )
    p.add_argument(
        "--trials",
        type=int,
        default=25,
        help=(
            "injection trials per sector (8 flares each); 5 was too few: the "
            "ED50 spread within a star fell from 3.2x to 2.0x going to 25"
        ),
    )
    p = sub.add_parser("compare")
    p.add_argument("--plan", required=True)
    p.add_argument(
        "--seli-dir", help="Seli et al. 2025 tables; omit to skip that check"
    )
    p.add_argument("--observed", required=True)
    p.add_argument("--inverted", required=True)
    p.add_argument("--out", required=True)
    p.add_argument(
        "--boot",
        type=int,
        default=200,
        help="injection resamples for the weighted test (x10 count draws)",
    )
    a = ap.parse_args(argv)
    if a.cmd == "pick":
        r = pick(
            a.stars,
            a.seli_dir,
            a.manifest_dir,
            a.out,
            a.rich,
            a.modest,
            a.control,
            a.seed,
        )
    elif a.cmd == "select":
        r = select(
            a.stars,
            a.manifest_dir,
            a.out,
            a.min_seasons,
            a.min_per_season,
            a.min_bp_rp,
        )
    elif a.cmd == "fetch":
        r = fetch(a.plan, a.lc_dir, a.threads)
    elif a.cmd == "search":
        r = search(a.lc_dir, a.out, a.workers, a.inverted, a.trials)
    else:
        r = compare(a.plan, a.seli_dir, a.observed, a.inverted, a.out, boot=a.boot)
        r["constant_rate_test"] = [
            f"TIC {x['tic']} p={x['p']}" for x in r["constant_rate_test"]
        ]
        r["completeness_weighted_test"] = [
            f"TIC {x['tic']} p={x['median_ed50']['p']} (2x: {x['2x_median_ed50']['p']})"
            for x in r["completeness_weighted_test"]
        ]
        r["season_test"] = [
            f"TIC {x['tic']} seasons={len(x['seasons'])} p={x['p_season']} "
            f"trend={x['trend_per_100_sectors']} p={x['p_trend']}"
            for x in r["season_test"]
        ]
    print(json.dumps(r, indent=1))
    return 1 if a.cmd == "fetch" and r["failed"] else 0


if __name__ == "__main__":
    sys.exit(main())
