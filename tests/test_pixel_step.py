"""The cut's pixel step on a synthetic cube: where the dip is decides."""

from __future__ import annotations

import numpy as np
import pytest

from tesstransit import pixels as px


class _PixelSky:
    """A WCS stand-in: a star's (ra, dec) ARE its pixel (x, y)."""

    def world_to_pixel_values(self, ra, dec):
        return float(ra), float(dec)


def _gauss(x, y, s=1.0, n=15):
    yy, xx = np.mgrid[0:n, 0:n]
    g = np.exp(-((xx - x) ** 2 + (yy - y) ** 2) / (2 * s * s))
    return g / g.sum()


def _tp(dip_on: str, P=2.0, t0=1.3, dur=0.15, depth=0.02):
    rng = np.random.default_rng(3)
    t = np.arange(0, 27, 200 / 86400)  # 200-s frames, one sector
    target, nb = _gauss(7, 7), _gauss(10, 7)  # 3 px (63") apart
    in_tr = np.abs((t - t0 + P / 2) % P - P / 2) < dur / 2
    ft = np.full(t.size, 50000.0)
    fn = np.full(t.size, 30000.0)
    (ft if dip_on == "target" else fn)[in_tr] *= 1 - depth
    cube = ft[:, None, None] * target + fn[:, None, None] * nb + 200.0
    cube = cube + rng.normal(0, 5.0, cube.shape)
    yy, xx = np.mgrid[0:15, 0:15]
    tp = {"t": t, "cube": cube, "aperture": np.hypot(xx - 7, yy - 7) <= 1.5,
          "wcs": _PixelSky(), "target_xy": (7.0, 7.0), "ra": 7.0, "dec": 7.0}  # fmt: skip
    stars = [{"tic": 1, "ra": 7.0, "dec": 7.0, "tmag": 10.0},
             {"tic": 2, "ra": 10.0, "dec": 7.0, "tmag": 10.55}]  # fmt: skip
    return tp, stars


@pytest.mark.parametrize("dip_on, expect", [("target", True), ("neighbour", False)])
def test_check_signal_reads_where_the_light_went_missing(monkeypatch, dip_on, expect):
    tp, stars = _tp(dip_on)
    monkeypatch.setattr(px, "fetch_tesscut", lambda *a, **k: "cube.fits")
    monkeypatch.setattr(px, "load_tesscut", lambda *a, **k: tp)
    rec = px.check_signal(1, 7.0, 7.0, 63, 2.0, 1.31, 0.15, "/x", neighbours=stars)
    assert px.on_target(rec) is expect, rec
    assert rec["verdict"] == ("target" if expect else "neighbour")


def test_on_target_rules():
    assert px.on_target({"verdict": "both"})
    assert px.on_target({"verdict": "unclear", "peak_snr": 40, "offset_arcsec": 150})
    assert not px.on_target({"verdict": "neighbour"})
    assert not px.on_target({"verdict": "too few frames"})
    assert not px.on_target({"error": "URLError: timed out"})


def test_check_many_keeps_a_star_that_keeps_failing(monkeypatch):
    def boom(*a, **k):
        raise OSError("TESScut down")

    monkeypatch.setattr(px, "check_signal", boom)
    monkeypatch.setattr("time.sleep", lambda s: None)
    star = {
        "tic": 5,
        "ra": 1.0,
        "dec": 2.0,
        "sector": 63,
        "P": 1.0,
        "T0": 0.5,
        "dur_h": 2.0,
    }
    (rec,) = px.check_many([star], "/x")
    assert rec == {"tic_id": 5, "sector": 63, "error": "OSError: TESScut down"}
