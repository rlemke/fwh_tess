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


def _stamp(
    dims: dict[tuple[int, int], float], seed: int = 3
) -> tuple[dict, list[dict]]:
    """9x9 stamp: target at (4, 4), neighbour at (6, 2); pixel dips at event."""
    rng = np.random.default_rng(seed)
    t = np.arange(0, 3, 2 / 1440)
    g = px._gauss((9, 9), 4, 4, 0.7) * 20000 + px._gauss((9, 9), 6, 2, 0.7) * 2000
    cube = 100 + g[None] + rng.normal(0, 3, (len(t), 9, 9))
    ev = np.abs(t - 1.5) < 2 / 24
    for (x, y), frac in dims.items():
        amp = 20000 if (x, y) == (4, 4) else 2000
        cube[ev] -= frac * amp * px._gauss((9, 9), x, y, 0.7)
    ap = np.zeros((9, 9), bool)
    ap[3:6, 3:6] = True
    tp = {"t": t, "cube": cube, "aperture": ap, "target_xy": (4.0, 4.0)}
    stars = [
        {"tic": 1, "tmag": 10.0, "x": 4.0, "y": 4.0},
        {"tic": 2, "tmag": 12.5, "x": 6.0, "y": 2.0},
    ]
    return tp, stars


def test_joint_fit_keeps_the_target_dip_when_a_neighbour_also_dims() -> None:
    tp, stars = _stamp({(4, 4): 0.005, (6, 2): 0.15})
    d = px.difference(tp, 1.5, 4 / 24)
    fit = {f["tic"]: f for f in px.joint_fit(tp, d, stars, 1, 0.7)}
    assert fit[1]["z"] > 5 and fit[2]["z"] > 5
    assert px.verdict(list(fit.values())) == "both"


def test_joint_fit_puts_a_neighbour_eclipse_on_the_neighbour() -> None:
    tp, stars = _stamp({(6, 2): 0.05})
    d = px.difference(tp, 1.5, 4 / 24)
    fit = px.joint_fit(tp, d, stars, 1, 0.7)
    assert px.verdict(fit) == "neighbour"


def test_period_stacks_every_transit() -> None:
    rng = np.random.default_rng(5)
    t = np.arange(0, 6, 2 / 1440)  # predicted mid-times 1, 3, 5 only
    cube = 1000 + rng.normal(0, 1, (len(t), 9, 9))
    for tc in (1.0, 3.0, 5.0):
        cube[np.abs(t - tc) < 2 / 24, 4, 4] -= 2
    ap = np.zeros((9, 9), bool)
    ap[3:6, 3:6] = True
    tp = {"t": t, "cube": cube, "aperture": ap, "target_xy": (4.0, 4.0)}
    one = px.difference(tp, 1.0, 4 / 24)
    all3 = px.difference(tp, 1.0, 4 / 24, period=2.0)
    assert one is not None and all3 is not None
    assert abs(all3["n_in"] - 3 * one["n_in"]) <= 3  # float edges
    assert all3["snr"][4, 4] > 1.4 * one["snr"][4, 4]
