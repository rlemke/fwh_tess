"""The stricter cut: from unclaimed signals to the few worth a look.

`unclaimed.py` lists signals no catalogue claims. Measured on the sector-60
FFI run, those are as a group what noise and stellar variability produce
(experiments.md, "A stricter cut"). This takes them, star by star, through the
tests a planet passes and noise or a binary star does not, in this order:

1. **noise**: SDE at least --min-sde. 30 leaves ~27 noise stars expected in a
   sector of 145,000 quiet stars, 40 about 1.5 (fit to 1,400 upside-down stars).
2. **upside down**: the star's own light curve, inverted and searched again,
   gives no signal. Variability makes bumps as well as dips; a transit does not.
3. **shape** (`vet.eb_like`): odd and even transits agree, no secondary
   eclipse, not V-shaped.
4. **no brightening at phase 0.5**: a dimming half an orbit later of more than
   30% of the depth is not tested by the shape tests, which count only dips.
4b. **no variation at the period**: the light curve BEFORE pre-whitening,
   transits masked, fitted with sinusoids at P, P/2 and 2P. A star that varies
   at the signal's period by more than the depth is a variable (ellipsoidal,
   spots, pulsation), and the "transit" is what pre-whitening left of it: on
   sector 61 HIP 33425 varies by 2% at 0.81 d and gave a 240 ppm dip. The
   bar is 5x the depth, not 1x: on 17 known planets and PCs the ratio reached
   3.0 (spots and leftover systematics, not the planet).
5. **Gaia** (`gaiabin`): Gaia DR3 does not already know the star as a binary
   at this period, nor see its velocity vary by more than 20 km/s.
6. **size**: the TIC radius and the depth, corrected for the neighbours'
   light, give a companion of at most 2 Jupiter radii. A star with no TIC
   radius FAILS: an untested size is not a small one. The TIC leaves the radius
   out mostly for giants (on sector 61, an M giant at 843 pc with M_K -5.9 went
   through untested); the row says "giant" when the TIC class or M_K < 1 says
   so, else "no radius".
6b. **orbit size**: Kepler's law with the TIC mass and radius puts the orbit
   at least 1.8 star radii out. Of the 159 known transiting planets with a
   period under a day (Exoplanet Archive, 2027-01-01), the tightest orbit is
   2.08 radii by the same arithmetic (TOI-2431 b); the survivors of sectors
   64 and 65, a 0.71 d and a 0.30 d signal on hot stars, were at 1.4, where a
   planet of their size would be torn apart and pulsation, ellipsoidal
   variation or a blended binary are what is left. The mass is the TIC's,
   else from its logg and radius; a star with neither FAILS, as for size.
7. **repeat**: the same period (or 1/2, 2, 1/3, 3x it) comes back in another
   sector searched on its own.
8. **pixels** (`pixels.check_signal`): a TESScut cube of the signal's sector,
   every transit stacked into one difference image and fitted with each TIC
   star within 4 pixels at once, does not put the dip on a neighbour. Asked
   only about the stars that reach it (a cube is tens of seconds to fetch).
   An unclear fit passes and an untested star fails (`pixels.on_target`). Of
   sector 60-63's survivors checked by eye, most were a neighbour's eclipse.

Each star is reported with the step it failed.

Two stages: `check` downloads each star's light curves and runs the
light-curve tests (slow: about a minute per star with every other sector);
`funnel` adds the TIC, Gaia and the pixels and applies the cut (minutes, and
re-runnable with another --min-sde from the same checks).

    python -m tesstransit.cut check --unclaimed unclaimed.csv \
        --results RUN/results.jsonl --sector 60 --min-sde 30 --out checks.jsonl
    python -m tesstransit.cut funnel --checks checks.jsonl --min-sde 30 \
        --csv survivors.csv --json funnel.json
"""

from __future__ import annotations

import argparse
import csv
import io
import json
import math
from collections.abc import Callable, Iterable
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import asdict, fields, replace
from pathlib import Path
from typing import Any

from . import gaiabin
from . import pixels as px

ALIASES = (1.0, 2.0, 0.5, 3.0, 1 / 3)
REPEAT_TOL = 0.005
MAX_RP_RJ = 2.0
# Orbit over star radius, least allowed (see 6b above).
MIN_A_RS = 1.8
BRIGHTEN_FRAC = 0.3
# Variation at the period, peak to peak, over the depth. Measured 2026-12-27
# on the 17 TOI planets and PCs the sector-60/61 FFI runs found again: 0.04 to
# 3.0 (three above 1, all PCs); HIP 33425, a variable, about 80.
VAR_FRAC = 5.0
VAR_MIN_SNR = 5.0
GIANT_MK = 1.0  # absolute K brighter than this: not a dwarf
RSUN_RJ = 9.731
GM_SUN = 1.32712440018e20  # m^3 s^-2
R_SUN_M = 6.957e8
LOGG_SUN = 4.438


def same_period(p: float, q: float, tol: float = REPEAT_TOL) -> bool:
    return any(abs(p - q * a) / (q * a) < tol for a in ALIASES)


# --- check: the light-curve tests, per star -------------------------------

_client: Any = None


def _s3() -> Any:
    global _client
    if _client is None:
        from . import _lightcurve as lc

        _client = lc.s3_client()
    return _client


def _key(tic: int, sector: int, source: str) -> str:
    from . import _lightcurve as lc
    from . import ffi

    return (
        ffi.lc_key(tic, sector)
        if source == "ffi"
        else lc.find_lc_key(_s3(), tic, sector)
    )


def _exists(tic: int, sector: int, source: str) -> bool:
    from botocore.exceptions import ClientError

    from . import _lightcurve as lc

    try:
        _s3().head_object(Bucket=lc.BUCKET, Key=_key(tic, sector, source))
        return True
    except (ClientError, FileNotFoundError):
        return False


def _load(tic: int, sector: int, workdir: Path, source: str) -> Any:
    from . import _lightcurve as lc

    p = lc.fetch_lc(_s3(), tic, sector, workdir, key=_key(tic, sector, source))
    c = lc.load_lc(p)
    p.unlink()
    return c


def check_star(
    tic: int,
    sig: dict[str, Any],
    cfgd: dict[str, Any],
    sector: int,
    others: Iterable[int],
    workdir: str,
    source: str = "ffi",
) -> dict[str, Any]:
    """Shape tests and an upside-down search in the signal's sector, and a
    search of every other sector the star has a light curve in."""
    import numpy as np

    from . import _search as sr
    from . import vet as vt

    known = {f.name for f in fields(sr.SearchConfig)}
    cfg = sr.SearchConfig(
        **{
            k: tuple(v) if isinstance(v, list) else v
            for k, v in cfgd.items()
            if k in known
        }
    )
    wd = Path(workdir)
    out: dict[str, Any] = {"tic_id": tic, "sector": sector, "sig": sig}
    try:
        c = _load(tic, sector, wd, source)
        flat, _, _ = sr.flatten(c.time, c.flux, cfg)
        ok = np.isfinite(flat)
        v = vt.vet(
            c.time[ok],
            flat[ok],
            sig["period_days"],
            sig["epoch_btjd"],
            sig["duration_hours"] / 24,
        )
        out["vet"] = asdict(v)
        p2p, vsnr = period_variation(
            c.time,
            c.flux,
            sig["period_days"],
            sig["epoch_btjd"],
            sig["duration_hours"] / 24,
        )
        out["var"] = {"p2p_ppm": p2p, "snr": vsnr}
        out["fails"] = vt.eb_like(v, sig["depth_ppm"])
        inv = sr.search(c.time, c.flux, tic, sector, replace(cfg, invert_flux=True))
        out["inv"] = [(s.period_days, s.sde) for s in inv.signals]
        out["inv_same"] = any(same_period(p, sig["period_days"]) for p, _ in out["inv"])
        other: dict[str, Any] = {}
        for s in others:
            if s == sector or not _exists(tic, s, source):
                continue
            try:
                cs = _load(tic, s, wd, source)
                r = sr.search(cs.time, cs.flux, tic, s, cfg)
                m = [
                    (x.period_days, x.sde, x.snr)
                    for x in r.signals
                    if same_period(x.period_days, sig["period_days"])
                ]
                other[str(s)] = {"match": m, "n_signals": len(r.signals)}
            except Exception as exc:  # noqa: BLE001 — recorded per sector, never swallowed
                other[str(s)] = {"error": f"{type(exc).__name__}: {exc}"[:200]}
        out["other"] = other
        out["ok"] = True
    except Exception as exc:  # noqa: BLE001 — recorded per star, never swallowed
        out["ok"] = False
        out["error"] = f"{type(exc).__name__}: {exc}"[:300]
    return out


def period_variation(
    t: Any, f: Any, period: float, epoch: float, dur: float, gap: float = 0.5
) -> tuple[float, float]:
    """Peak-to-peak (ppm) and SNR of the variation at the signal's period in a
    light curve that has NOT been pre-whitened.

    Transits (1.5 durations) are masked, so a box's own harmonics do not count.
    Sinusoids at P, P/2 and 2P are fitted together with a quadratic per
    segment (data split at gaps longer than gap days); a frequency whose period
    exceeds half the longest segment is left out, since the quadratic would
    absorb it. The noise on the peak-to-peak is 2 sigma sqrt(2/N), as for one
    sinusoid's amplitude."""
    import numpy as np

    t = np.asarray(t, float)
    f = np.asarray(f, float)
    ok = np.isfinite(t) & np.isfinite(f)
    t, f = t[ok], f[ok]
    f = f / np.median(f) - 1.0
    ph = np.abs((t - epoch + period / 2) % period - period / 2)
    keep = ph > 0.75 * dur
    t, f = t[keep], f[keep]
    if len(t) < 50:
        return float("nan"), 0.0
    cuts = np.flatnonzero(np.diff(t) > gap) + 1
    seg = np.zeros(len(t), int)
    for c in cuts:
        seg[c:] += 1
    cols = []
    spans = []
    for s in range(seg.max() + 1):
        m = seg == s
        lo, hi = t[m].min(), t[m].max()
        spans.append(hi - lo)
        x = np.where(m, (t - (lo + hi) / 2) / max(hi - lo, 1e-3), 0.0)
        cols += [m.astype(float), x, x * x]
    periods = [p for p in (period, period / 2, 2 * period) if p <= max(spans) / 2]
    if not periods:
        return float("nan"), 0.0
    n_trend = len(cols)
    for p in periods:
        w = 2 * np.pi * (t - epoch) / p
        cols += [np.sin(w), np.cos(w)]
    a = np.vstack(cols).T
    coef, *_ = np.linalg.lstsq(a, f, rcond=None)
    resid = f - a @ coef
    grid = np.linspace(0, 2 * period, 400)
    model = np.zeros_like(grid)
    for i, p in enumerate(periods):
        w = 2 * np.pi * grid / p
        model += coef[n_trend + 2 * i] * np.sin(w) + coef[n_trend + 2 * i + 1] * np.cos(
            w
        )
    p2p = float(model.max() - model.min())
    sigma = 2 * float(np.std(resid)) * math.sqrt(2 / len(t))
    return p2p * 1e6, (p2p / sigma if sigma > 0 else 0.0)


def filter_run(src: Path, dst: Path, min_sde: float) -> int:
    """The no-TCE stars of a sample run whose best signal has SDE >= min_sde,
    written as a run of their own (results.jsonl, matches.csv, summary.json),
    so the unclaimed step reads only the stars the cut can take.

    A star with a TCE is left out: SPOC already claims something on it, and
    the FFI sample's TCE stars are there to measure recovery, not to search
    for new signals. A failed search (`ok` false) is left out. The summary
    says what was kept (`scope`, `sample.quiet_stars`), so the run reads as
    what it is. Returns the number of stars kept."""
    dst.mkdir(parents=True, exist_ok=True)
    with (src / "matches.csv").open(newline="") as fh:
        rows = list(csv.DictReader(fh))
    group = {int(r["tic_id"]): r["group"] for r in rows}
    keep: set[int] = set()
    with (
        (src / "results.jsonl").open() as fin,
        (dst / "results.jsonl").open("w") as out,
    ):
        for line in fin:
            d = json.loads(line)
            if not d.get("ok"):
                continue
            t = int(d["tic_id"])
            if group.get(t) != "quiet":
                continue
            sigs = d["result"].get("signals") or []
            if max((s["sde"] for s in sigs), default=0) >= min_sde:
                keep.add(t)
                out.write(line)
    with (dst / "matches.csv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()) if rows else ["tic_id"])
        w.writeheader()
        w.writerows(r for r in rows if int(r["tic_id"]) in keep)
    s = json.loads((src / "summary.json").read_text())
    s["scope"] = f"no-TCE stars whose best signal has SDE >= {min_sde}"
    s.setdefault("sample", {})
    s["sample"]["quiet_stars"] = len(keep)
    s["sample"]["tce_stars"] = 0
    (dst / "summary.json").write_text(json.dumps(s))
    return len(keep)


def strongest(unclaimed_csv: Path, min_sde: float) -> dict[int, dict[str, Any]]:
    """Each star's strongest unclaimed signal of tier A or B at min_sde, and of
    tier C when the upside-down control never searched the star ("not run").
    Pile-ups (S) and stars whose inverted search found a period (C, D) are
    already out. An unsearched star is not clean, but it is not out either:
    the cut runs its own upside-down search on every star (check_star), so
    leaving it out would only skip the test. On sector 61 the control covered
    5 of the 1,110 stars at SDE >= 30."""
    best: dict[int, dict[str, Any]] = {}
    with unclaimed_csv.open() as fh:
        for r in csv.DictReader(fh):
            untested = r["tier"] == "C" and r.get("upside_down") == "not run"
            if (r["tier"] not in ("A", "B") and not untested) or float(
                r["sde"]
            ) < min_sde:
                continue
            s: dict[str, Any] = {
                k: float(r[k])
                for k in (
                    "period_days",
                    "epoch_btjd",
                    "duration_hours",
                    "depth_ppm",
                    "snr",
                    "sde",
                )
            }
            s["n_transits"] = int(r["n_transits"])
            t = int(r["tic_id"])
            if t not in best or s["sde"] > best[t]["sde"]:
                best[t] = s
    return best


def config_of_summary(summary: dict[str, Any]) -> dict[str, Any]:
    """The run's search setting from its summary.json: the same as each
    result's (checked on the sector-60 FFI run), without reading 300 MB."""
    if "search_config" not in summary:
        raise ValueError("summary.json has no search_config")
    return summary["search_config"]


def search_config(results: Path) -> dict[str, Any]:
    """The run's own search setting, from its first good result."""
    with results.open() as fh:
        for line in fh:
            d = json.loads(line)
            if d.get("ok"):
                return d["result"]["config"]
    raise ValueError(f"{results}: no successful result to take the search setting from")


# --- funnel: TIC, Gaia and the cut ----------------------------------------


def tic_rows(tics: list[int]) -> dict[int, dict[str, Any]]:
    rows = gaiabin.mast_tic(
        tics, "ID,ra,dec,Tmag,Teff,logg,rad,mass,contratio,Kmag,d,lumclass"
    )
    return {int(x["ID"]): x for x in rows}


def radius_rj(
    depth_ppm: float, r_star: float | None, contratio: float | None
) -> float | None:
    """Companion radius from the depth, undiluted by the neighbours' light."""
    if not r_star:
        return None
    return math.sqrt(depth_ppm * 1e-6 * (1 + (contratio or 0))) * r_star * RSUN_RJ


def star_mass(tic: dict[str, Any]) -> float | None:
    """Solar masses: the TIC mass, else from logg and the radius, else None."""
    m = tic.get("mass")
    if m is not None and m > 0:
        return float(m)
    g, r = tic.get("logg"), tic.get("rad")
    if g is not None and r:
        return 10 ** (g - LOGG_SUN) * r * r
    return None


def a_over_rs(
    period_days: float, m_star: float | None, r_star: float | None
) -> float | None:
    """Orbit radius over star radius by Kepler's third law (companion mass neglected)."""
    if not m_star or not r_star:
        return None
    p = period_days * 86400.0
    a = (GM_SUN * m_star * p * p / (4 * math.pi**2)) ** (1 / 3)
    return a / (r_star * R_SUN_M)


def size_note(tic: dict[str, Any]) -> str:
    """Why a star has no radius test: "" when it has a TIC radius."""
    if tic.get("rad"):
        return ""
    if str(tic.get("lumclass") or "").upper() == "GIANT":
        return "giant (TIC class)"
    k, d = tic.get("Kmag"), tic.get("d")
    if k is not None and d and d > 0:
        mk = k - 5 * math.log10(d / 10)
        if mk < GIANT_MK:
            return f"giant (M_K {mk:.1f})"
    return "no radius"


def row(check: dict[str, Any], tic: dict[str, Any] | None) -> dict[str, Any]:
    s = check["sig"]
    x = tic or {}
    r: dict[str, Any] = {
        "tic": check["tic_id"],
        "P": s["period_days"],
        "sde": s["sde"],
        "snr": s["snr"],
        "depth": s["depth_ppm"],
        "dur": s["duration_hours"],
        "Tmag": x.get("Tmag"),
        "Teff": x.get("Teff"),
        "Rs": x.get("rad"),
        "cr": x.get("contratio"),
        "ok": bool(check.get("ok")),
        "T0": s.get("epoch_btjd"),
        "sector": check.get("sector"),
        "ra": x.get("ra"),
        "dec": x.get("dec"),
    }
    if not r["ok"]:
        r["error"] = check.get("error")
        return r
    v = check["vet"]
    r["inv"] = "same" if check["inv_same"] else ("other" if check["inv"] else "nothing")
    r["fails"] = "+".join(check["fails"])
    r["sec_ppm"] = v["secondary_ppm"]
    r["oe"] = v["odd_even_sigma"]
    r["shape"] = v["shape_ratio"]
    r["Rp_RJ"] = radius_rj(s["depth_ppm"], r["Rs"], r["cr"])
    r["size"] = size_note(x)
    r["Ms"] = star_mass(x)
    r["a_Rs"] = a_over_rs(s["period_days"], r["Ms"], r["Rs"])
    var = check.get("var") or {}
    r["var_p2p"] = var.get("p2p_ppm")
    r["var_snr"] = var.get("snr")
    if r["var_p2p"] is None:
        r["var_note"] = "not measured"
    elif math.isnan(r["var_p2p"]):
        r["var_note"] = "untestable"
    else:
        r["var_note"] = ""
    other = check.get("other", {})
    r["n_other"] = sum("error" not in o for o in other.values())
    r["hit"] = ",".join(k for k, o in other.items() if o.get("match"))
    r["n_hit"] = len(r["hit"].split(",")) if r["hit"] else 0
    r["n_other_errors"] = sum("error" in o for o in other.values())
    return r


Step = tuple[str, Callable[[dict[str, Any]], bool]]


def _no_variation(r: dict[str, Any]) -> bool:
    """Not a significant variation larger than VAR_FRAC x depth.

    A check written before this test (no var at all) fails: not measured is not
    clean. NaN is different: the test cannot be applied, because the period is
    longer than half the longest segment (on a ~27-day sector, above ~6.5 d)
    or too few points are left. Failing those would drop every long-period
    signal for a reason that has nothing to do with the star (it dropped 180 of
    sector 61's 182 on the first run), so they pass and the row says
    "untestable"."""
    p2p, snr = r.get("var_p2p"), r.get("var_snr")
    if p2p is None:
        return False
    if math.isnan(p2p):
        return True
    return not (p2p > VAR_FRAC * r["depth"] and (snr or 0) >= VAR_MIN_SNR)


def steps(min_sde: float) -> list[Step]:
    return [
        (f"SDE >= {min_sde:g}", lambda r: r["sde"] >= min_sde),
        ("upside down finds nothing on the star", lambda r: r["inv"] == "nothing"),
        ("shape tests pass (odd/even, secondary, V shape)", lambda r: not r["fails"]),
        (
            "no brightening at phase 0.5",
            lambda r: not (r["sec_ppm"] < -BRIGHTEN_FRAC * r["depth"]),
        ),
        ("no variation at the period larger than the depth", _no_variation),
        ("Gaia DR3: not a known binary", lambda r: r.get("gaia") not in gaiabin.DROP),
        (
            f"radius <= {MAX_RP_RJ:g} R_J (a star with no radius fails)",
            lambda r: r["Rp_RJ"] is not None and r["Rp_RJ"] <= MAX_RP_RJ,
        ),
        (
            f"orbit >= {MIN_A_RS:g} star radii (a star with no mass fails)",
            lambda r: r.get("a_Rs") is not None and r["a_Rs"] >= MIN_A_RS,
        ),
        ("found again at the same period in another sector", lambda r: r["n_hit"] > 0),
        (
            "pixels: the dip is not on a neighbour (TESScut)",
            lambda r: r.get("pix_ok") is True,
        ),
    ]


GAIA_STEP = 5  # index in steps(): Gaia is asked only about stars that reach it
PIX_STEP = 9  # ... and the pixels only about the last few


def pix_stars(rows: list[dict[str, Any]], dest: str | Path) -> list[dict[str, Any]]:
    """`pixels.check_many` on scratch for the rows that reach the pixel step."""
    return px.check_many(
        [{k: r[k] for k in ("tic", "ra", "dec", "sector", "P", "T0")}
         | {"dur_h": r["dur"]} for r in rows],
        dest,
    )  # fmt: skip


def _pixels_on_scratch(rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
    import shutil
    import tempfile

    d = tempfile.mkdtemp(prefix="tess-pix-")
    try:
        return pix_stars(rows, d)
    finally:
        shutil.rmtree(d, ignore_errors=True)


def _pix_evidence(rec: dict[str, Any]) -> str:
    if rec.get("error"):
        return rec["error"]
    if "peak_snr" not in rec:
        return ""
    nb = rec.get("neighbour")
    on = f"target z {rec.get('target_z')}"
    if nb:
        on += (
            f"; neighbour TIC {nb['tic']} z {round(nb['z'], 1)} "
            f"({nb['sep_arcsec']} arcsec, a {nb['depth_pct']}% eclipse)"
        )
    return (
        f"s{rec.get('sector')}: {on}; missing light peaks at SNR "
        f"{rec['peak_snr']}, {rec['offset_arcsec']} arcsec from the target"
    )


def funnel(
    rows: list[dict[str, Any]],
    min_sde: float,
    gaia: Callable[[list[tuple[int, float]]], list[dict[str, Any]]] | None = None,
    pixels: Callable[[list[dict[str, Any]]], list[dict[str, Any]]] | None = None,
) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    """Apply the cut. Returns the count after each step and every row, with
    `cut_at` the step it failed (None for a survivor). Stars whose light
    curve could not be checked are counted apart, never silently dropped."""
    gaia = gaia or gaiabin.run
    pixels = pixels or _pixels_on_scratch
    live = [r for r in rows if r["ok"]]
    for r in rows:
        if not r["ok"]:
            r["cut_at"] = "not checked"
    counts = [
        {"step": "checked", "stars": len(live), "not_checked": len(rows) - len(live)}
    ]
    for i, (name, keep) in enumerate(steps(min_sde)):
        if i == GAIA_STEP and live:
            got = {g["tic_id"]: g for g in gaia([(r["tic"], r["P"]) for r in live])}
            for r in live:
                g = got.get(r["tic"], {})
                r["gaia"] = g.get("verdict")
                r["gaia_evidence"] = "; ".join(g.get("evidence", []))
        if i == PIX_STEP and live:
            got = {g["tic_id"]: g for g in pixels(live)}
            for r in live:
                g = got.get(r["tic"], {"error": "no pixel record"})
                r["pix"] = "error" if g.get("error") else g.get("verdict")
                r["pix_evidence"] = _pix_evidence(g)
                r["pix_ok"] = px.on_target(g)
        kept = []
        for r in live:
            if keep(r):
                kept.append(r)
            else:
                r["cut_at"] = name
        live = kept
        counts.append({"step": name, "stars": len(live)})
    for r in live:
        r["cut_at"] = None
    return counts, rows


COLS = [
    "tic", "P", "sde", "snr", "depth", "dur", "Rp_RJ", "Tmag", "Teff", "Rs", "Ms", "a_Rs", "cr",
    "inv", "oe", "shape", "var_p2p", "var_snr", "var_note", "size", "gaia", "gaia_evidence",
    "n_other", "n_hit", "hit", "pix", "pix_evidence", "cut_at",
]  # fmt: skip


def run_funnel(
    checks: list[dict[str, Any]], min_sde: float
) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    """`check` records -> TIC lookup -> the cut."""
    tic = tic_rows(sorted({c["tic_id"] for c in checks}))
    return funnel([row(c, tic.get(c["tic_id"])) for c in checks], min_sde)


def csv_text(rows: list[dict[str, Any]]) -> str:
    """Every star, survivors first, then by SDE."""
    buf = io.StringIO()
    w = csv.DictWriter(buf, fieldnames=COLS, extrasaction="ignore", lineterminator="\n")
    w.writeheader()
    for r in sorted(rows, key=lambda r: (r["cut_at"] is not None, -r["sde"])):
        w.writerow(r)
    return buf.getvalue()


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=(__doc__ or "").split("\n\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("check", help="light-curve tests per star (slow)")
    c.add_argument(
        "--unclaimed", type=Path, required=True, help="unclaimed.py --csv output"
    )
    c.add_argument(
        "--results", type=Path, required=True, help="the run's results.jsonl"
    )
    c.add_argument("--sector", type=int, required=True)
    c.add_argument("--min-sde", type=float, default=30.0)
    c.add_argument("--sectors", default="36-81", help="other sectors to search, A-B")
    c.add_argument("--source", choices=["ffi", "spoc"], default="ffi")
    c.add_argument("--workdir", type=Path, required=True)
    c.add_argument("--workers", type=int, default=8)
    c.add_argument(
        "--out", type=Path, required=True, help="JSONL; stars in it are skipped"
    )
    f = sub.add_parser("funnel", help="TIC + Gaia + the cut")
    f.add_argument("--checks", type=Path, required=True)
    f.add_argument("--min-sde", type=float, default=30.0)
    f.add_argument(
        "--csv", type=Path, required=True, help="every star and the step it failed"
    )
    f.add_argument("--json", type=Path, required=True, help="counts per step")
    a = ap.parse_args(argv)

    if a.cmd == "check":
        best = strongest(a.unclaimed, a.min_sde)
        cfgd = search_config(a.results)
        lo, hi = (int(x) for x in a.sectors.split("-"))
        done: set[int] = set()
        if a.out.exists():
            done = {json.loads(line)["tic_id"] for line in a.out.open()}
        todo = [t for t in best if t not in done]
        print(f"{len(best)} stars, {len(todo)} to check", flush=True)
        a.workdir.mkdir(parents=True, exist_ok=True)
        with ProcessPoolExecutor(a.workers) as ex, a.out.open("a") as fh:
            futs = [
                ex.submit(
                    check_star, t, best[t], cfgd, a.sector, range(lo, hi + 1),
                    str(a.workdir), a.source,
                )
                for t in todo
            ]  # fmt: skip
            for i, fu in enumerate(as_completed(futs), 1):
                fh.write(json.dumps(fu.result(), default=float) + "\n")
                fh.flush()
                if i % 20 == 0:
                    print(f"{i} / {len(todo)}", flush=True)
        return 0

    checks = [json.loads(line) for line in a.checks.open()]
    counts, rows = run_funnel(checks, a.min_sde)
    a.json.write_text(
        json.dumps({"min_sde": a.min_sde, "steps": counts}, indent=1) + "\n"
    )
    a.csv.write_text(csv_text(rows))
    for s in counts:
        print(f"{s['step']:<52} {s['stars']:>5}")
    for r in rows:
        if r["cut_at"] is None:
            print(
                f"  TIC {r['tic']}  P {r['P']:.5f} d  repeats in {r['hit']}  Gaia: {r['gaia']}"
            )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
