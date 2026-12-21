"""Single-transit detector (singles.py) on synthetic light curves."""

import numpy as np

from tesstransit import singles


def _lc(seed=0, noise=500e-6):
    rng = np.random.default_rng(seed)
    t = np.arange(1325.0, 1352.0, singles.CAD_D)
    gap = (t > 1338.0) & (t < 1339.0)  # the mid-sector downlink
    t = t[~gap]
    f = 1 + noise * rng.standard_normal(len(t)) + 0.002 * np.sin(2 * np.pi * t / 6.0)
    return t, f


def test_finds_one_injected_transit_at_its_time():
    t, f = _lc()
    f = f * (1 - singles.trapezoid(t, 1345.3, 6 / 24, 3000e-6))
    ev, meta = singles.detect(t, f)
    assert ev and abs(ev[0]["t0"] - 1345.3) < 0.1
    assert 3 <= ev[0]["dur_h"] <= 12
    assert ev[0]["snr"] > 20
    assert len(meta["segments"]) == 2


def test_long_transit_is_not_fitted_away():
    t, f = _lc(1)
    f = f * (1 - singles.trapezoid(t, 1330.0, 16 / 24, 1500e-6))
    ev, _ = singles.detect(t, f)
    assert ev and abs(ev[0]["t0"] - 1330.0) < 0.2 and ev[0]["dur_h"] >= 8


def test_noise_alone_stays_below_ten():
    t, f = _lc(2)
    ev, _ = singles.detect(t, f)
    assert not ev or ev[0]["snr"] < 10


def test_event_on_a_gap_edge_is_flagged():
    t, f = _lc(3)
    f = f * (
        1 - singles.trapezoid(t, 1339.02, 6 / 24, 5000e-6)
    )  # straddles the gap end
    ev, _ = singles.detect(t, f)
    near = [e for e in ev if abs(e["t0"] - 1339.02) < 0.3]
    assert near and all(e["edge_d"] < 0.25 for e in near)
    assert all(not singles.VETOES["edge"](e) for e in near)


def test_background_regression_separates_a_scattered_light_dip():
    t, f = _lc(5, noise=300e-6)
    rng = np.random.default_rng(9)
    bkg = 0.01 + 2e-4 * rng.standard_normal(len(t))
    bump = 4000e-6 * np.exp(-0.5 * ((t - 1344.0) / 0.1) ** 2)  # scattered light
    bkg = bkg + bump
    fake = f - bump  # over-subtracted: the flux dips by what the background rose
    d = 6 / 24
    kept, bt = singles.background_regression(t, fake, bkg, 1344.0, d, 3000e-6)
    assert abs(bt) > 3 and kept < 0.5
    real = f * (1 - singles.trapezoid(t, 1344.0, d, 3000e-6))
    kept, bt = singles.background_regression(t, real, bkg - bump, 1344.0, d, 3000e-6)
    assert kept > 0.8


def test_model_compare_prefers_transit_for_a_transit_and_step_for_a_step():
    t, f = _lc(6, noise=400e-6)
    d = 6 / 24
    tr = f * (1 - singles.trapezoid(t, 1344.0, d, 3000e-6))
    m = singles.model_compare(t, tr, 1344.0, d)
    assert m["dbic"] > 10 and m["dbic_null"] > 10
    step = f - 3000e-6 * (t >= 1343.95)
    m = singles.model_compare(t, step, 1344.0, d)
    assert m["dbic"] < 0 and m["alt"] in ("step", "ramp")
    flare = f + 20000e-6 * np.where(t >= 1344.0, np.exp(-(t - 1344.0) / 0.05), 0)
    m = singles.model_compare(t, 2 - flare, 1344.03, 2 / 24)
    assert m["dbic"] < 0 and m["alt"] == "ramp"


def test_reference_times_and_visibility():
    ref = {"epoch_btjd": 1300.0, "period_days": 10.0}
    assert singles.reference_times(ref, 1325, 1352) == [1330.0, 1340.0, 1350.0]
    assert singles.reference_times(
        {"epoch_btjd": 1340.0, "period_days": None}, 1325, 1352
    ) == [1340.0]
    segs = [[1325.0, 1338.0], [1339.0, 1352.0]]
    assert singles.has_data(segs, 1330.0, 0.1)
    assert not singles.has_data(segs, 1338.0, 0.1)


def test_is_pht():
    assert singles.is_pht({"User": "eisner", "Notes": ""})
    assert singles.is_pht({"User": "x", "Notes": "PHT candidate, single transit"})
    assert singles.is_pht({"User": "x", "Notes": "found by Planet Hunters TESS"})
    assert not singles.is_pht({"User": "x", "Notes": "phtometry"})


def test_injection_recovers_a_deep_transit():
    t, f = _lc(4)
    out = singles.inject_and_recover(t, f, np.random.default_rng(1), 3, 5.0)
    assert len(out) == 3
    deep = [x for x in out if x["depth_ppm"] > 3000]
    assert all(x["snr"] and x["snr"] > 8 for x in deep)
