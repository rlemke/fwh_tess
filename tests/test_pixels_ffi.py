"""The FFI path of the pixel check: detrending a raw cube keeps the dip."""

from __future__ import annotations

import numpy as np

from tesstransit import pixels as px


def _cube():
    t = np.arange(0, 10, 200 / 86400 * 6)  # 20-min frames over 10 days
    trend = 1000 + 300 * np.sin(t / 3)  # scattered light, every pixel
    cube = np.tile(trend[:, None, None], (1, 5, 5)).astype(float)
    star = np.zeros((5, 5))
    star[2, 2] = 5000.0
    cube += star
    dip = np.abs(t - 5.0) < 0.1
    cube[dip, 2, 2] -= 5000 * 0.01
    return t, cube, dip


def test_detrending_removes_the_trend_and_keeps_the_dip():
    t, cube, dip = _cube()
    d = px.detrend_cube(t, cube, dip)
    out = ~dip & (np.abs(t - 5.0) < 1.0)
    # a running median leaves the curvature: under 1% of the 600-count swing
    assert np.ptp(d[~dip, 0, 0]) < 6.0
    depth = d[out, 2, 2].mean() - d[dip, 2, 2].mean()
    assert abs(depth - 50.0) < 2.0


def test_the_difference_image_then_finds_the_dip_on_the_star():
    t, cube, dip = _cube()
    tp = {"t": t, "cube": px.detrend_cube(t, cube, dip),
          "aperture": np.zeros((5, 5), bool), "target_xy": (2.0, 2.0)}  # fmt: skip
    tp["aperture"][2, 2] = True
    rng = np.random.default_rng(1)
    tp["cube"] = tp["cube"] + rng.normal(0, 1.0, tp["cube"].shape)
    d = px.difference(tp, 5.0, 0.25)
    assert d is not None and d["peak_on_target_pixel"]
    assert d["peak_snr"] > 10
