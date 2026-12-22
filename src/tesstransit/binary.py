"""Two kinds of eclipse on one period: times, depths, and what they imply.

For an eclipsing binary the primary (deeper) and secondary eclipses share a
period. Their phase separation measures e cos(omega) and their duration
ratio e sin(omega) (Sterne 1940; Winn 2010 eqs. 16 and 33 for the duration
approximation):

    dphi = 1/2 + (1/pi) [ atan(x / sqrt(1 - e^2)) + x sqrt(1 - e^2) / (1 - y^2) ]
    D_sec / D_pri ~ (1 + y) / (1 - y)

with x = e cos(omega), y = e sin(omega). A secondary away from phase 0.5
needs an eccentric orbit; |x| is a lower bound on e.

Each eclipse is fitted on its own (trapezoid on a quadratic baseline, raw
normalised flux within 1 d), then one linear ephemeris with a common period
and separate primary and secondary zero points is fitted to all times.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any

import numpy as np
from scipy.optimize import brentq, least_squares

from .singles import load

WIN_D = 1.0


def trapezoid(
    t: np.ndarray, t0: float, depth: float, t14: float, f23: float
) -> np.ndarray:
    """Flat-bottomed dip: total duration t14, flat part f23 * t14."""
    x = np.abs(t - t0)
    t23 = f23 * t14
    m = np.zeros_like(t)
    m[x <= t23 / 2] = depth
    edge = (x > t23 / 2) & (x < t14 / 2)
    m[edge] = depth * (t14 / 2 - x[edge]) / max((t14 - t23) / 2, 1e-6)
    return m


def fit_eclipse(
    t: np.ndarray, f: np.ndarray, t0: float, dur_d: float
) -> dict[str, Any]:
    """Trapezoid + quadratic baseline, by least squares, with 1-sigma errors."""
    m = np.abs(t - t0) < WIN_D
    tt, ff = t[m], f[m]
    oot = np.abs(tt - t0) > dur_d
    base = np.polyfit(tt[oot] - t0, ff[oot], 2)
    dep0 = max(
        float(np.polyval(base, 0) - ff[np.abs(tt - t0) < dur_d / 4].mean()), 1e-5
    )

    def model(p: np.ndarray) -> np.ndarray:
        tc, dep, t14, f23, a, b, c = p
        return (a + b * (tt - t0) + c * (tt - t0) ** 2) * (
            1 - trapezoid(tt, tc, dep, t14, f23)
        )

    p0 = np.array([t0, dep0, dur_d, 0.6, base[2], base[1], base[0]])
    lo = [t0 - dur_d, 0, dur_d / 4, 0.0, -np.inf, -np.inf, -np.inf]
    hi = [t0 + dur_d, 1, dur_d * 3, 0.99, np.inf, np.inf, np.inf]
    r = least_squares(lambda p: model(p) - ff, p0, bounds=(lo, hi), x_scale="jac")
    res = r.fun
    s2 = float(np.sum(res**2) / max(len(res) - len(p0), 1))
    try:
        cov = np.linalg.inv(r.jac.T @ r.jac) * s2
        err = np.sqrt(np.diag(cov))
    except np.linalg.LinAlgError:
        err = np.full(len(p0), np.nan)
    return {
        "t0": float(r.x[0]),
        "t0_err": float(err[0]),
        "depth_ppm": float(r.x[1] * 1e6),
        "depth_err_ppm": float(err[1] * 1e6),
        "t14_h": float(r.x[2] * 24),
        "t14_err_h": float(err[2] * 24),
        "f23": float(r.x[3]),
        "rms_ppm": float(np.sqrt(s2) * 1e6),
        "n": int(m.sum()),
    }


def ephemeris(
    pri: list[dict[str, Any]], sec: list[dict[str, Any]], p_guess: float
) -> dict[str, Any]:
    """One period, two zero points, weighted least squares; O-C per eclipse."""
    t_ref = pri[0]["t0"]
    rows, y, w, kind = [], [], [], []
    for k, evs in enumerate((pri, sec)):
        z = evs[0]["t0"]
        for e in evs:
            n = round((e["t0"] - z) / p_guess)
            rows.append([1.0 - k, float(k), float(n)])
            y.append(e["t0"] - t_ref)
            w.append(1 / max(e["t0_err"], 1e-5) ** 2)
            kind.append(k)
    A, yv, W = np.array(rows), np.array(y), np.diag(w)
    cov = np.linalg.inv(A.T @ W @ A)
    x = cov @ A.T @ W @ yv
    oc = yv - A @ x
    chi2 = float(oc @ W @ oc)
    dof = max(len(yv) - 3, 1)
    scale = max(1.0, np.sqrt(chi2 / dof))
    err = np.sqrt(np.diag(cov)) * scale
    P = float(x[2])
    dphi = ((x[1] - x[0]) / P) % 1.0
    return {
        "P": P,
        "P_err": float(err[2]),
        "T_pri": float(x[0] + t_ref),
        "T_pri_err": float(err[0]),
        "T_sec": float(x[1] + t_ref),
        "T_sec_err": float(err[1]),
        "dphi": float(dphi),
        "dphi_err": float(np.hypot(err[0], err[1]) / P),
        "oc_min": [round(float(v) * 1440, 1) for v in oc],
        "chi2_dof": round(chi2 / dof, 2),
    }


def phase_sep(x: float, y: float) -> float:
    """Secondary-minus-primary phase for e cos w = x, e sin w = y (Sterne)."""
    e2 = x * x + y * y
    s = np.sqrt(1 - e2)
    return 0.5 + (np.arctan(x / s) + x * s / (1 - y * y)) / np.pi


def solve_ecc(dphi: float, dur_ratio: float) -> dict[str, float]:
    """e cos w from the phase separation, e sin w from the duration ratio."""
    y = (dur_ratio - 1) / (dur_ratio + 1)
    # phase_sep is monotonic in x on the allowed range
    lim = np.sqrt(max(1 - y * y, 1e-9)) * 0.999999
    x = brentq(lambda v: phase_sep(v, y) - dphi, -lim, lim)
    e = float(np.hypot(x, y))
    return {
        "ecosw": float(x),
        "esinw": float(y),
        "e": e,
        "omega_deg": float(np.degrees(np.arctan2(y, x)) % 360),
    }


def analyse(
    lc_paths: list[Path],
    primaries: list[float],
    secondaries: list[float],
    dur_d: float,
    p_guess: float,
) -> dict[str, Any]:
    lcs = [load(p) for p in lc_paths]

    def fit_all(times: list[float]) -> list[dict[str, Any]]:
        out = []
        for t0 in times:
            lc = next((x for x in lcs if x["t"][0] < t0 < x["t"][-1]), None)
            if lc is not None:
                out.append(
                    {"sector": lc["sector"], **fit_eclipse(lc["t"], lc["f"], t0, dur_d)}
                )
        return out

    pri, sec = fit_all(primaries), fit_all(secondaries)
    eph = ephemeris(pri, sec, p_guess)
    dpri = np.average(
        [e["t14_h"] for e in pri], weights=[1 / e["t14_err_h"] ** 2 for e in pri]
    )
    dsec = np.average(
        [e["t14_h"] for e in sec], weights=[1 / e["t14_err_h"] ** 2 for e in sec]
    )
    ecc = solve_ecc(eph["dphi"], float(dsec / dpri))
    # spread from the phase error alone (the duration ratio is the weaker input)
    lo = solve_ecc(eph["dphi"] - eph["dphi_err"], float(dsec / dpri))
    hi = solve_ecc(eph["dphi"] + eph["dphi_err"], float(dsec / dpri))
    return {
        "primary": pri,
        "secondary": sec,
        "ephemeris": eph,
        "t14_pri_h": float(dpri),
        "t14_sec_h": float(dsec),
        "orbit": ecc,
        "ecosw_range": sorted([lo["ecosw"], hi["ecosw"]]),
    }


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=(__doc__ or "").split("\n\n")[0])
    ap.add_argument("--lc", nargs="+", required=True)
    ap.add_argument("--primary", nargs="+", type=float, required=True)
    ap.add_argument("--secondary", nargs="+", type=float, required=True)
    ap.add_argument("--dur-h", type=float, required=True)
    ap.add_argument("--period", type=float, required=True, help="initial guess")
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    r = analyse([Path(p) for p in a.lc], a.primary, a.secondary, a.dur_h / 24, a.period)
    Path(a.out).write_text(json.dumps(r, indent=1))
    print(
        json.dumps(
            {
                k: r[k]
                for k in ("ephemeris", "t14_pri_h", "t14_sec_h", "orbit", "ecosw_range")
            },
            indent=1,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
