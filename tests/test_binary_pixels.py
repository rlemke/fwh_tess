"""Eclipsing-binary geometry and difference images."""

import numpy as np

from tesstransit import binary as bi
from tesstransit import pixels as px


def test_circular_orbit_secondary_at_half_phase() -> None:
    assert abs(bi.phase_sep(0.0, 0.0) - 0.5) < 1e-12


def test_solve_ecc_round_trip() -> None:
    x, y = 0.4, 0.1
    dphi = bi.phase_sep(x, y)
    r = bi.solve_ecc(dphi, (1 + y) / (1 - y))
    assert abs(r["ecosw"] - x) < 1e-6 and abs(r["esinw"] - y) < 1e-9


def test_fit_eclipse_recovers_time_and_depth() -> None:
    rng = np.random.default_rng(1)
    t = np.arange(0, 2, 2 / 1440)
    f = 1 - bi.trapezoid(t, 1.0, 5e-3, 4 / 24, 0.5) + rng.normal(0, 5e-4, len(t))
    r = bi.fit_eclipse(t, f, 1.01, 4 / 24)
    assert abs(r["t0"] - 1.0) < 3 * r["t0_err"] + 1e-3
    assert abs(r["depth_ppm"] - 5000) < 4 * r["depth_err_ppm"]


def test_ephemeris_recovers_period_and_phase() -> None:
    P, tp, ts = 50.0, 100.0, 140.0
    pri = [{"t0": tp + n * P, "t0_err": 1e-3} for n in (0, 1, 20)]
    sec = [{"t0": ts + n * P, "t0_err": 1e-3} for n in (-1, 3, 15)]
    e = bi.ephemeris(pri, sec, 50.01)
    assert abs(e["P"] - P) < 1e-6 and abs(e["dphi"] - 0.8) < 1e-6


def test_difference_image_points_at_the_dimming_pixel() -> None:
    rng = np.random.default_rng(2)
    t = np.arange(0, 3, 2 / 1440)
    cube = 1000 + rng.normal(0, 1, (len(t), 9, 9))
    cube[:, 4, 4] += 5000
    cube[np.abs(t - 1.5) < 2 / 24, 2, 6] -= 50  # a neighbour dims
    tp = {
        "t": t,
        "cube": cube,
        "aperture": np.zeros((9, 9), bool),
        "target_xy": (4.0, 4.0),
    }
    tp["aperture"][3:6, 3:6] = True
    d = px.difference(tp, 1.5, 4 / 24)
    assert d is not None
    assert abs(d["diff_centroid"][0] - 6) < 0.3 and abs(d["diff_centroid"][1] - 2) < 0.3
    assert d["offset_px"] > 2
