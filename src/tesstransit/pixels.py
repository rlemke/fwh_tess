"""Difference images: is the dip on the target star?

A dip in the light curve is the flux summed over an aperture of pixels. If the
star that dims is a neighbour whose light leaks into the aperture, the pixels
that lose light are centred on the NEIGHBOUR. The difference image (mean of
the out-of-event frames minus mean of the in-event frames, per pixel) shows
where the light went missing; its centroid is compared with the target's
position from the TIC.

Inputs are SPOC target pixel files (`*_tp.fits`), which sit next to the light
curve in MAST's public bucket. A star with only full-frame-image light curves
has no pixel file: `fetch_tesscut` cuts the same kind of cube out of the FFIs
(MAST TESScut), `load_tesscut` reads it with a circular aperture, and
`detrend_cube` removes the scattered-light trends a raw FFI cube carries,
which otherwise outweigh a transit (measured on TIC 16422993, sector 60: the
undetrended difference image put the 2,700 ppm dip at 3 sigma). Neighbours
come from the TIC by a cone search on MAST.

Usage::

    python -m tesstransit.pixels fetch --pairs TIC:SECTOR ... --dest DIR
"""

from __future__ import annotations

import argparse
import json
import urllib.parse
import urllib.request
from pathlib import Path
from typing import Any

import numpy as np

from . import _lightcurve as lc

PIX_ARCSEC = 21.0
IN_FRAC = 0.8  # in-event frames: the middle 80% of the duration
GAP_FRAC = 0.75  # out-of-event frames start this many durations from mid-event
OUT_DURS = 1.5  # ... and extend this many durations further, on each side


def find_tp_key(client: Any, tic: int, sector: int) -> str:
    prefix = lc.target_prefix(tic, sector)
    resp = client.list_objects_v2(Bucket=lc.BUCKET, Prefix=prefix)
    keys = [o["Key"] for o in resp.get("Contents", []) if o["Key"].endswith("_tp.fits")]
    if len(keys) != 1:
        raise FileNotFoundError(f"TIC {tic} sector {sector}: {len(keys)} pixel files")
    return keys[0]


def fetch_tp(client: Any, tic: int, sector: int, dest: str | Path) -> Path:
    """Download one target pixel file; reused when the size matches."""
    key = find_tp_key(client, tic, sector)
    out = Path(dest) / key.rsplit("/", 1)[1]
    size = client.head_object(Bucket=lc.BUCKET, Key=key)["ContentLength"]
    if out.exists() and out.stat().st_size == size:
        return out
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = out.with_suffix(".part")
    client.download_file(lc.BUCKET, key, str(tmp))
    tmp.replace(out)
    return out


TESSCUT = "https://mast.stsci.edu/tesscut/api/v0.1/astrocut"


def fetch_tesscut(
    tic: int, ra: float, dec: float, sector: int, dest: str | Path, size: int = 15
) -> Path:
    """A size x size pixel cube cut from one sector's FFIs; reused if present."""
    import io
    import zipfile

    out = Path(dest) / f"tesscut-{tic}-s{sector}.fits"
    if out.exists():
        return out
    q = urllib.parse.urlencode(
        {"ra": ra, "dec": dec, "y": size, "x": size, "sector": sector}
    )
    req = urllib.request.Request(
        f"{TESSCUT}?{q}", headers={"User-Agent": "tesstransit"}
    )
    with urllib.request.urlopen(req, timeout=600) as fh:
        z = zipfile.ZipFile(io.BytesIO(fh.read()))
    names = [n for n in z.namelist() if n.endswith(".fits")]
    if len(names) != 1:
        raise FileNotFoundError(f"TIC {tic} sector {sector}: {len(names)} cutouts")
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = out.with_suffix(".part")
    tmp.write_bytes(z.read(names[0]))
    tmp.replace(out)
    return out


def load_tesscut(
    path: str | Path, ra: float, dec: float, ap_radius: float = 1.5
) -> dict[str, Any]:
    """A TESScut cube in `load_tp`'s form. TESScut has no SPOC aperture, so
    the aperture is the pixels within ap_radius of the target."""
    from astropy.io import fits
    from astropy.wcs import WCS

    with fits.open(path) as h:
        d = h[1].data
        t = np.asarray(d["TIME"], float)
        cube = np.asarray(d["FLUX"], float)
        q = np.asarray(d["QUALITY"], np.int64)
        w = WCS(h[2].header)
    ok = (q == 0) & np.isfinite(t) & np.all(np.isfinite(cube), axis=(1, 2))
    x, y = w.world_to_pixel_values(ra, dec)
    yy, xx = np.mgrid[0 : cube.shape[1], 0 : cube.shape[2]]
    return {
        "t": t[ok],
        "cube": cube[ok],
        "aperture": np.hypot(xx - x, yy - y) <= ap_radius,
        "wcs": w,
        "target_xy": (float(x), float(y)),
        "ra": ra,
        "dec": dec,
    }


def detrend_cube(
    t: np.ndarray, cube: np.ndarray, in_event: np.ndarray, window_d: float = 1.0
) -> np.ndarray:
    """Each pixel minus its running median over window_d, level kept.

    In-event frames are interpolated over before the median is taken, so the
    trend under a transit comes from the frames around it and the dip survives.
    """
    from scipy.ndimage import median_filter

    win = round(window_d / float(np.median(np.diff(t)))) | 1
    flat = cube.reshape(len(t), -1)
    out = np.empty_like(flat)
    for j in range(flat.shape[1]):
        s = flat[:, j].copy()
        if in_event.any():
            s[in_event] = np.interp(t[in_event], t[~in_event], s[~in_event])
        out[:, j] = flat[:, j] - median_filter(s, win, mode="nearest") + np.median(s)
    return out.reshape(cube.shape)


def tp_path(dest: str | Path, tic: int, sector: int) -> Path | None:
    hits = sorted(Path(dest).glob(f"*-s{sector:04d}-{tic:016d}-*_tp.fits"))
    return hits[0] if hits else None


def load_tp(path: str | Path) -> dict[str, Any]:
    """Frames, times, aperture mask and the target's pixel position."""
    from astropy.io import fits
    from astropy.wcs import WCS

    with fits.open(path) as h:
        d = h[1].data
        t = np.asarray(d["TIME"], float)
        cube = np.asarray(d["FLUX"], float)
        q = np.asarray(d["QUALITY"], np.int64)
        ap = np.asarray(h[2].data, np.int64)
        w = WCS(h[2].header)
        ra, dec = float(h[0].header["RA_OBJ"]), float(h[0].header["DEC_OBJ"])
        col0, row0 = int(h[1].header["1CRV4P"]), int(h[1].header["2CRV4P"])
    ok = (q == 0) & np.isfinite(t) & np.all(np.isfinite(cube), axis=(1, 2))
    x, y = w.world_to_pixel_values(ra, dec)
    return {
        "t": t[ok],
        "cube": cube[ok],
        "aperture": (ap & 2) > 0,
        "wcs": w,
        "target_xy": (float(x), float(y)),
        "ra": ra,
        "dec": dec,
        "origin": (col0, row0),
    }


def difference(
    tp: dict[str, Any], t0: float, dur: float, period: float | None = None
) -> dict[str, Any] | None:
    """Out-minus-in image, its per-pixel SNR, and where the missing light is.

    With a period, every transit in the file is stacked: frames are taken by
    their time from the nearest predicted mid-transit.
    """
    t, cube = tp["t"], tp["cube"]
    dt = (
        np.abs(t - t0)
        if not period
        else np.abs((t - t0 + period / 2) % period - period / 2)
    )
    i_in = dt < IN_FRAC * dur / 2
    i_out = (dt > GAP_FRAC * dur) & (dt < (GAP_FRAC + OUT_DURS) * dur)
    if i_in.sum() < 5 or i_out.sum() < 10:
        return None
    out_m, in_m = cube[i_out].mean(0), cube[i_in].mean(0)
    # per-pixel noise from the out-of-event scatter, scaled to each mean
    sd = cube[i_out].std(0, ddof=1)
    err = sd * np.sqrt(1 / i_in.sum() + 1 / i_out.sum())
    diff = out_m - in_m
    snr = np.where(err > 0, diff / err, 0.0)
    ap = tp["aperture"]
    depth_ap = float(diff[ap].sum() / out_m[ap].sum())
    # The peak is taken in SIGNIFICANCE, not in flux: a bright neighbour's own
    # noise and variability make the largest absolute differences even when
    # the dip is elsewhere. The centroid weights the positive difference over
    # the 3x3 pixels around that peak.
    pk = np.unravel_index(int(np.argmax(snr)), snr.shape)
    y0, y1 = max(pk[0] - 1, 0), min(pk[0] + 2, diff.shape[0])
    x0, x1 = max(pk[1] - 1, 0), min(pk[1] + 2, diff.shape[1])
    sub = np.clip(diff[y0:y1, x0:x1], 0, None)
    yy, xx = np.mgrid[y0:y1, x0:x1]
    cx = float((sub * xx).sum() / sub.sum()) if sub.sum() > 0 else float("nan")
    cy = float((sub * yy).sum() / sub.sum()) if sub.sum() > 0 else float("nan")
    tx, ty = tp["target_xy"]
    off = float(np.hypot(cx - tx, cy - ty))
    return {
        "out": out_m,
        "diff": diff,
        "snr": snr,
        "n_in": int(i_in.sum()),
        "n_out": int(i_out.sum()),
        "depth_aperture_ppm": round(depth_ap * 1e6, 1),
        "peak_snr": round(float(snr.max()), 1),
        "diff_centroid": (round(cx, 2), round(cy, 2)),
        "offset_px": round(off, 2),
        "offset_arcsec": round(off * PIX_ARCSEC, 1),
        "peak_on_target_pixel": bool(
            round(tx) == int(pk[1]) and round(ty) == int(pk[0])
        ),
    }


def _gauss(shape: tuple[int, int], x: float, y: float, s: float) -> np.ndarray:
    yy, xx = np.mgrid[0 : shape[0], 0 : shape[1]]
    return np.exp(-((xx - x) ** 2 + (yy - y) ** 2) / (2 * s * s))


def psf_width(tp: dict[str, Any], out: np.ndarray) -> float:
    """Gaussian sigma (pixels) of the target in the out-of-event image."""
    from scipy.optimize import least_squares

    tx, ty = tp["target_xy"]
    ny, nx = out.shape
    yy, xx = np.mgrid[0:ny, 0:nx]
    m = (np.abs(xx - tx) <= 2.5) & (np.abs(yy - ty) <= 2.5)

    def r(p: np.ndarray) -> np.ndarray:
        a, x, y, s, c = p
        return (a * _gauss(out.shape, x, y, s) + c - out)[m]

    p0 = [float(out[m].max()), tx, ty, 0.8, float(np.median(out))]
    sol = least_squares(
        r,
        p0,
        bounds=(
            [0, tx - 1, ty - 1, 0.3, -np.inf],
            [np.inf, tx + 1, ty + 1, 3.0, np.inf],
        ),
    )
    return float(sol.x[3])


MERGE_PX = 1.0  # stars closer than a pixel are one source: a fit cannot split them
MAX_SOURCES = 8


def joint_fit(
    tp: dict[str, Any],
    d: dict[str, Any],
    stars: list[dict[str, Any]],
    target_tic: int,
    sigma: float,
    radius: float = 4.0,
) -> list[dict[str, Any]]:
    """Fit the difference image with a point source at EVERY candidate star at once.

    Fitting one star at a time misleads when two things dim at once: a
    neighbour's own eclipse that happens to overlap the event is the most
    significant feature, so it wins, and the target's smaller dip goes
    unexplained (measured: CTOI 355881602.01, sector 89, a 0.5-d binary 3 px
    away). Fitted together, each star gets its own amplitude.

    Stars are those within `radius` pixels of the target, brightest
    MAX_SOURCES; a star within MERGE_PX of a brighter one is merged into it
    (a fit cannot tell them apart, and the result names both). Each star's
    amplitude is turned into the eclipse depth it implies for that star,
    using the target's out-of-event aperture flux scaled by magnitude; this is
    approximate (the aperture misses part of the target's light).
    """
    diff, snr = d["diff"], d["snr"]
    with np.errstate(invalid="ignore", divide="ignore"):
        err = np.where(snr != 0, np.abs(diff / snr), np.nan)
    err = np.where(np.isfinite(err) & (err > 0), err, np.nanmedian(err))
    tx, ty = tp["target_xy"]
    ny, nx = diff.shape
    tm = next(s["tmag"] for s in stars if s["tic"] == target_tic)
    cand = sorted(
        (
            s
            for s in stars
            if np.hypot(s["x"] - tx, s["y"] - ty) <= radius
            and -0.5 <= s["x"] <= nx - 0.5
            and -0.5 <= s["y"] <= ny - 0.5
        ),
        key=lambda s: (s["tic"] != target_tic, s["tmag"]),
    )
    src: list[dict[str, Any]] = []
    for s in cand:
        near = next(
            (q for q in src if np.hypot(q["x"] - s["x"], q["y"] - s["y"]) < MERGE_PX),
            None,
        )
        if near is not None:
            near["merged"].append(s["tic"])
        elif len(src) < MAX_SOURCES:
            src.append({**s, "merged": []})
    yy, xx = np.mgrid[0:ny, 0:nx]
    m = np.hypot(xx - tx, yy - ty) <= radius + 1.5
    cols = [_gauss(diff.shape, s["x"], s["y"], sigma)[m] for s in src]
    A = np.stack([*cols, np.ones(m.sum())], 1) / err[m][:, None]
    b = diff[m] / err[m]
    coef, *_ = np.linalg.lstsq(A, b, rcond=None)
    cov = np.linalg.pinv(A.T @ A)
    se = np.sqrt(np.clip(np.diag(cov), 0, None))
    red = float(np.sum((A @ coef - b) ** 2) / max(m.sum() - len(coef), 1))
    se = se * np.sqrt(max(red, 1.0))
    f_ap = float(d["out"][tp["aperture"]].sum())
    vol = 2 * np.pi * sigma * sigma
    out = []
    for i, s in enumerate(src):
        flux = f_ap * 10 ** (-0.4 * (s["tmag"] - tm))
        out.append(
            {
                "tic": s["tic"],
                "tmag": s["tmag"],
                "merged": s["merged"],
                "is_target": s["tic"] == target_tic,
                "sep_arcsec": round(
                    float(np.hypot(s["x"] - tx, s["y"] - ty)) * PIX_ARCSEC, 1
                ),
                "z": round(float(coef[i] / se[i]), 1) if se[i] > 0 else 0.0,
                "depth_pct": round(float(100 * coef[i] * vol / flux), 2),
                "depth_err_pct": round(float(100 * se[i] * vol / flux), 2),
            }
        )
    return out


def verdict(fit: list[dict[str, Any]], z_min: float = 3.0) -> str:
    """'target', 'neighbour', 'both' or 'unclear', from a joint fit.

    A neighbour counts only if its implied eclipse is physical (under 100%).
    """
    tgt = next((f for f in fit if f["is_target"]), None)
    on_t = tgt is not None and tgt["z"] >= z_min
    nbs = [
        f
        for f in fit
        if not f["is_target"] and f["z"] >= z_min and f["depth_pct"] < 100
    ]
    if on_t and not nbs:
        return "target"
    if on_t:
        return "both"
    return "neighbour" if nbs else "unclear"


def tic_neighbours(
    ra: float, dec: float, radius_arcmin: float = 2.0
) -> list[dict[str, Any]]:
    """TIC stars within the radius (MAST cone search), brightest first."""
    req = {
        "service": "Mast.Catalogs.Tic.Cone",
        "params": {"ra": ra, "dec": dec, "radius": radius_arcmin / 60},
        "format": "json",
        "columns": "ID,ra,dec,Tmag",
        "pagesize": 2000,
    }
    body = ("request=" + urllib.parse.quote(json.dumps(req))).encode()
    r = urllib.request.Request(
        "https://mast.stsci.edu/api/v0/invoke",
        data=body,
        headers={
            "Content-type": "application/x-www-form-urlencoded",
            "User-Agent": "tesstransit",
        },
    )
    with urllib.request.urlopen(r, timeout=60) as fh:
        rows = json.loads(fh.read())["data"]
    out = [
        {"tic": int(x["ID"]), "ra": x["ra"], "dec": x["dec"], "tmag": x["Tmag"]}
        for x in rows
        if x.get("Tmag") is not None
    ]
    return sorted(out, key=lambda x: x["tmag"])


# --- one signal, one sector: the test the cut applies ---------------------


def _epoch(t: np.ndarray, f: np.ndarray, p: float, dur: float, guess: float) -> float:
    """The mid-transit time near guess where the aperture dips deepest.

    The search's epoch comes from a differently built light curve, and the
    stacked difference image needs the in-transit frames, not frames beside
    them, so the epoch is refitted on the cube's own aperture flux."""
    best: tuple[float, float] | None = None
    for t0 in np.arange(guess - 0.1 * p, guess + 0.1 * p, min(0.002, dur / 10)):
        ph = np.abs((t - t0 + p / 2) % p - p / 2)
        i = ph < dur / 2 * 0.8
        if i.sum() < 5:
            continue
        d = float(np.median(f[~i]) - f[i].mean())
        if best is None or d > best[1]:
            best = (float(t0), d)
    return best[0] if best else guess


def check_signal(
    tic: int,
    ra: float,
    dec: float,
    sector: int,
    period: float,
    t0: float,
    dur_d: float,
    dest: str | Path,
    neighbours: list[dict[str, Any]] | None = None,
) -> dict[str, Any]:
    """Is the dip on the target? One TESScut cube, every transit in it stacked.

    The cube's aperture flux is flattened (transits masked) to refit the
    epoch, the cube is detrended per pixel, and the out-minus-in image is
    fitted with every TIC star within 4 pixels at once (`joint_fit`).
    Returns the fit's verdict and where the missing light is."""
    from scipy.ndimage import median_filter

    tp = load_tesscut(fetch_tesscut(tic, ra, dec, sector, dest), ra, dec)
    t = tp["t"]
    raw = tp["cube"][:, tp["aperture"]].sum(1)
    win = round(1.0 / float(np.median(np.diff(t)))) | 1
    near = t0 + round((float(np.median(t)) - t0) / period) * period
    ep = _epoch(t, raw / median_filter(raw, win, mode="nearest"), period, dur_d, near)
    mask = np.abs((t - ep + period / 2) % period - period / 2) < dur_d
    if mask.any() and (~mask).any():
        fill = raw.copy()
        fill[mask] = np.interp(t[mask], t[~mask], raw[~mask])
        ep = _epoch(
            t, raw / median_filter(fill, win, mode="nearest"), period, dur_d, ep
        )
        mask = np.abs((t - ep + period / 2) % period - period / 2) < dur_d
    tp["cube"] = detrend_cube(t, tp["cube"], mask)
    nb = neighbours if neighbours is not None else tic_neighbours(ra, dec, 3.0)
    stars = []
    for n in nb:
        sx, sy = tp["wcs"].world_to_pixel_values(n["ra"], n["dec"])
        stars.append({**n, "x": float(sx), "y": float(sy)})
    d = difference(tp, ep, dur_d, period)
    if d is None:
        return {"tic_id": tic, "sector": sector, "verdict": "too few frames"}
    fit = joint_fit(tp, d, stars, tic, psf_width(tp, d["out"]))
    top = [
        {k: f.get(k) for k in ("tic", "z", "depth_pct", "sep_arcsec")} for f in fit[:3]
    ]
    tgt = next((f for f in fit if f["is_target"]), None)
    nbs = [
        f for f in fit if not f["is_target"] and f["z"] >= 3.0 and f["depth_pct"] < 100
    ]
    nb = max(nbs, key=lambda f: f["z"]) if nbs else None
    return {
        "tic_id": tic,
        "sector": sector,
        "verdict": verdict(fit),
        "target_z": None if tgt is None else round(float(tgt["z"]), 1),
        "neighbour": None
        if nb is None
        else {k: nb.get(k) for k in ("tic", "z", "depth_pct", "sep_arcsec")},
        "t0": round(ep, 5),
        "peak_snr": d["peak_snr"],
        "offset_arcsec": d["offset_arcsec"],
        "peak_on_target_pixel": d["peak_on_target_pixel"],
        "depth_aperture_ppm": d["depth_aperture_ppm"],
        "top": top,
    }


def on_target(rec: dict[str, Any]) -> bool:
    """The cut's reading of a `check_signal` record: False drops the star.

    Only a fit that puts a physical eclipse on a neighbour, and none on the
    target, drops a star. An "unclear" fit passes: a shallow transit is often
    below the pixel noise, and where the brightest missing light falls is not
    evidence on its own (FFI cubes carry scattered light and bright
    neighbours' noise). Measured 2026-12-30 on 64 TOIs the FFI search found
    again in sectors 60-63: holding an unclear fit with missing light at SNR
    >= 5 more than 2 pixels away against the star dropped 6 of 22 planet
    candidates; dropping only "neighbour" drops none of 25 planets and
    candidates, 7 of 39 false positives, and 6 of the 7 cut survivors that
    were ruled out by eye. A star whose pixels could not be tested fails:
    untested is not on target."""
    return rec.get("verdict") in ("target", "both", "unclear") and not rec.get("error")


def check_many(
    stars: list[dict[str, Any]], dest: str | Path, tries: int = 3
) -> list[dict[str, Any]]:
    """`check_signal` for each {tic, ra, dec, sector, P, T0, dur_h}; a star
    that fails every try is returned with its error, never dropped."""
    import time

    out = []
    for s in stars:
        err = None
        for i in range(tries):
            try:
                rec = check_signal(
                    int(s["tic"]), s["ra"], s["dec"], int(s["sector"]),
                    s["P"], s["T0"], s["dur_h"] / 24, dest,
                )  # fmt: skip
                out.append(rec)
                break
            except Exception as exc:  # noqa: BLE001 - kept on the record below
                err = f"{type(exc).__name__}: {exc}"[:300]
                time.sleep(10 * (i + 1))
        else:
            out.append({"tic_id": int(s["tic"]), "sector": s["sector"], "error": err})
    return out


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=(__doc__ or "").split("\n\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    f = sub.add_parser("fetch")
    f.add_argument("--pairs", nargs="+", required=True, help="TIC:SECTOR")
    f.add_argument("--dest", required=True)
    a = ap.parse_args(argv)
    client = lc.s3_client()
    bad = 0
    for p in a.pairs:
        tic, sec = (int(x) for x in p.split(":"))
        try:
            print(fetch_tp(client, tic, sec, a.dest), flush=True)
        except FileNotFoundError as e:
            bad += 1
            print(f"MISSING {e}", flush=True)
    return 1 if bad else 0


if __name__ == "__main__":
    raise SystemExit(main())
