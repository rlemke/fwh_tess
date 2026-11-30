"""The flare detector on synthetic light curves: it finds flares, measures
their ED, and does not turn a fast rotator's swing into flares upside down."""

import numpy as np

from tesstransit import flares as F


def _curve(seed=1, rot_amp=0.0, period=0.4):
    rng = np.random.default_rng(seed)
    t = 1000 + np.arange(0, 20, F.CAD_D)
    f = 1 + rot_amp * np.sin(2 * np.pi * t / period) + rng.normal(0, 1e-3, len(t))
    return t, f


def test_finds_injected_flares():
    t, f = _curve()
    peaks = [1003.0, 1008.0, 1013.0]
    model = sum(F.davenport(t, p, 10 / 1440, 0.02) for p in peaks)
    fl = [c for c in F.find_candidates(t, f * (1 + model))[0] if F.is_flare(c)]
    assert all(any(abs(c["t_peak"] - p) < 3 * F.CAD_D for c in fl) for p in peaks)
    assert len(fl) <= len(peaks) + 1


def test_ed_close_to_truth():
    t, f = _curve()
    m = F.davenport(t, 1005.0, 15 / 1440, 0.03)
    true = float(np.sum(m) * F.CAD_D * 86400)
    fl = [c for c in F.find_candidates(t, f * (1 + m))[0] if F.is_flare(c)]
    assert len(fl) == 1
    assert 0.7 * true < fl[0]["ed"] < 1.1 * true


def test_fast_rotator_upside_down_is_quiet():
    t, f = _curve(rot_amp=0.04, period=0.35)
    cands, meta = F.find_candidates(t, 2.0 - f)
    assert meta["fast"]
    assert sum(F.is_flare(c) for c in cands) <= 1


def test_injection_records_every_flare():
    t, f = _curve()
    q = np.zeros(len(t), np.int64)
    inj = F.inject_and_recover(t, f, q, [], np.random.default_rng(0), trials=1, per=4)
    assert len(inj) == 4
    assert all(i["rec"] for i in inj if i["amp"] > 0.03)
