"""The single-transit classifier: views, scalars and a training smoke test."""

import numpy as np
import pytest

from tesstransit import classify as cl
from tesstransit.singles import trapezoid


def _lc(seed: int = 0) -> dict:
    rng = np.random.default_rng(seed)
    t = np.arange(1325.0, 1340.0, cl.CAD_D)
    return {
        "t": t,
        "f": 1 + 4e-4 * rng.standard_normal(len(t)),
        "bkg": 0.01 + 1e-4 * rng.standard_normal(len(t)),
        "c1": 100 + 0.01 * rng.standard_normal(len(t)),
        "c2": 200 + 0.01 * rng.standard_normal(len(t)),
    }


def _event(t0: float, dur_h: float = 6.0, depth_ppm: float = 3000.0) -> dict:
    return {
        "t0": t0,
        "dur_h": dur_h,
        "depth_ppm": depth_ppm,
        "snr": 12.0,
        "edge_d": 3.0,
        "dbic": 25.0,
        "alt": "ramp",
        "bkg_t": 0.5,
    }


def test_views_put_a_transit_at_minus_one_in_the_middle() -> None:
    lc = _lc()
    f = lc["f"] * (1 - trapezoid(lc["t"], 1332.0, 0.25, 3e-3))
    loc, wide, s = cl.views_of(lc, f, _event(1332.0))
    assert loc.shape == (len(cl.CHANNELS), cl.N_LOCAL)
    assert wide.shape == (len(cl.CHANNELS), cl.N_WIDE)
    assert s.shape == (len(cl.SCALARS),)
    mid = loc[0, cl.N_LOCAL // 2 - 3 : cl.N_LOCAL // 2 + 3].mean()
    assert -1.2 < mid < -0.8
    assert abs(loc[0, :8].mean()) < 0.2  # out of transit: zero
    assert loc[4].min() > 0.9  # no gap: every bin full


def test_a_gap_shows_in_the_fill_channel() -> None:
    lc = _lc()
    keep = ~((lc["t"] > 1332.2) & (lc["t"] < 1332.6))
    lc = {k: v[keep] for k, v in lc.items()}
    loc, _, _ = cl.views_of(lc, lc["f"], _event(1332.0))
    assert loc[4].min() == 0.0


def test_missing_model_comparison_is_its_own_feature() -> None:
    a = cl.scalars({**_event(1.0), "dbic": None})
    b = cl.scalars({**_event(1.0), "dbic": 0.0})
    i = cl.SCALARS.index("has_dbic")
    assert a[i] == 0.0 and b[i] == 1.0


def test_auc() -> None:
    y = np.array([0, 0, 1, 1], bool)
    assert cl._auc(y, np.array([0.1, 0.2, 0.8, 0.9])) == 1.0
    assert cl._auc(y, np.array([0.9, 0.8, 0.2, 0.1])) == 0.0


def test_training_separates_transits_from_steps() -> None:
    pytest.importorskip("torch")
    rng = np.random.default_rng(1)
    rows = []
    for i in range(160):
        lc = _lc(i)
        t0 = float(rng.uniform(1328, 1337))
        pos = i % 2 == 0
        if pos:
            f = lc["f"] * (1 - trapezoid(lc["t"], t0, 0.25, 3e-3))
        else:  # a downward step: not a transit
            f = lc["f"] - 3e-3 * (lc["t"] > t0)
        rows.append(("pos" if pos else "neg", i, cl.views_of(lc, f, _event(t0))))
    V = {
        "local": np.stack([r[2][0] for r in rows]),
        "wide": np.stack([r[2][1] for r in rows]),
        "scal": np.stack([r[2][2] for r in rows]),
        "kind": np.array([r[0] for r in rows]),
        "tic": np.array([r[1] for r in rows]),
    }
    idx = np.arange(len(rows))
    net, _ = cl._fit(V, idx[:120], idx[120:140], seed=0, epochs=15)
    s = cl._predict([net], {k: v[140:] for k, v in V.items()})
    assert cl._auc(V["kind"][140:] == "pos", s) > 0.9
