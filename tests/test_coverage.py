"""Coverage check: periods ruled out by data at predicted transits."""

import numpy as np

from tesstransit import coverage as cv
from tesstransit.candidate import binned, shared_period


def _sector(
    t0: float, t1: float, dips: list[tuple[float, float]], seed: int = 0
) -> dict:
    rng = np.random.default_rng(seed)
    t = np.arange(t0, t1, cv.CAD_D)
    f = 1 + rng.normal(0, 3e-4, len(t))
    for tc, dep in dips:
        f[np.abs(t - tc) < 2 / 24] -= dep
    return {
        "sector": 1,
        "t": t,
        "flat": f,
        "sd": 3e-4 / np.sqrt(4 / 24 / cv.CAD_D),
        "cs": np.concatenate([[0.0], np.cumsum(f)]),
    }


def test_flat_data_rule_out_a_period() -> None:
    s = _sector(100, 130, [(105, 2e-3)])
    r = cv.test_period([s], 10.0, 105.0, 4 / 24, 2e-3, [105.0])
    assert r["covered"] == 2 and r["ruled_out"]


def test_true_period_is_kept() -> None:
    s = _sector(100, 130, [(105, 2e-3), (115, 2e-3), (125, 2e-3)])
    r = cv.test_period([s], 10.0, 105.0, 4 / 24, 2e-3, [105.0])
    assert r["covered"] == 2 and not r["ruled_out"]


def test_a_much_deeper_dip_rules_out() -> None:
    s = _sector(100, 125, [(105, 2e-3), (115, 9e-3)])
    r = cv.test_period([s], 10.0, 105.0, 4 / 24, 2e-3, [105.0])
    assert r["ruled_out"] and r["too_deep"]


def test_gap_leaves_period_allowed() -> None:
    s = _sector(100, 110, [(105, 2e-3)])
    r = cv.test_period([s], 30.0, 105.0, 4 / 24, 2e-3, [105.0])
    assert r["covered"] == 0 and not r["ruled_out"]


def test_shared_period_finds_secondary() -> None:
    cov = {"events": [0.0, 100.0], "dur_h": 4.0, "allowed": [{"P": 100.0}, {"P": 50.0}]}
    others = [{"t0": 8.0}, {"t0": 58.0}, {"t0": 208.0}]
    P, p0, grp = shared_period(cov, others)
    assert P == 50.0 and abs(p0 - 8.0) < 1e-9 and len(grp) == 3


def test_binned_keeps_gaps() -> None:
    t = np.r_[np.arange(0, 1, 0.01), np.arange(3, 4, 0.01)]
    tb, _ = binned(t, np.ones_like(t), 0.1)
    assert np.max(np.diff(tb)) > 1.5
