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


def _synthetic_star(rng, rates, mids, k=4.0, alpha=1.0, e_min=5.0, n_inj=200):
    """Sectors with a known flare rate and known completeness p_i(E)."""
    rs = []
    for rate, m in zip(rates, mids):
        p = lambda e, m=m: 0.95 / (1 + np.exp(-k * (np.log10(e) - m)))
        e_inj = 10 ** rng.uniform(-1, 3, n_inj)
        inj = [
            {"ed_true": e, "rec": bool(rng.random() < p(e)), "ed_rec": e} for e in e_inj
        ]
        # true flares above e_min / 10 from N(>E) ~ E**-alpha, kept with p(E)
        lo = e_min / 10
        n_true = rng.poisson(rate * 20.0 * 10**alpha)
        eds = lo * rng.random(n_true) ** (-1 / alpha)
        flares = [{"ed": e} for e in eds if rng.random() < p(e)]
        rs.append({"meta": {"t_obs_d": 20.0}, "inj": inj, "flares": flares})
    return rs


def test_weighted_rate_test_allows_for_completeness():
    rng = np.random.default_rng(3)
    mids = [0.3, 0.9, 0.5, 1.1, 0.4, 0.8]  # ED50 varies 6x between sectors
    flat = _synthetic_star(rng, [1.0] * 6, mids)
    r = F.weighted_rate_test(flat, 5.0, 1.0, rng, boot=20)
    assert r["p"] > 0.01
    # the naive test on the same counts sees the completeness as a rate change
    n = np.array(r["counts"])
    assert F._g_stat(n, np.ones(6)) > 1.5 * F._g_stat(n, np.array(r["completeness"]))
    varying = _synthetic_star(rng, [1.0, 1.0, 1.0, 2.5, 2.5, 2.5], mids)
    assert F.weighted_rate_test(varying, 5.0, 1.0, rng, boot=20)["p"] < 0.01


def test_aperture_units_scale_ed_by_crowdsap():
    r = {
        "meta": {"crowdsap": 0.5},
        "flares": [{"ed": 10.0}],
        "inj": [
            {"ed_true": 4.0, "rec": True, "ed_rec": 3.0},
            {"ed_true": 2.0, "rec": False, "ed_rec": None},
        ],
    }
    s = F._aperture_units(r)
    assert s["flares"][0]["ed"] == 5.0
    assert s["inj"][0]["ed_true"] == 2.0 and s["inj"][0]["ed_rec"] == 1.5
    assert s["inj"][1]["ed_rec"] is None
    assert r["flares"][0]["ed"] == 10.0


def test_seasons_split_on_gaps():
    assert F.seasons([1, 2, 3, 13, 28, 29, 61]) == [0, 0, 0, 1, 2, 2, 3]


def test_season_test_separates_long_term_change_from_sector_scatter():
    rng = np.random.default_rng(5)
    sectors = list(range(1, 11)) + list(range(28, 38)) + list(range(61, 71))
    w = rng.uniform(0.4, 0.9, 30)
    t = np.full(30, 20.0)
    burst = np.exp(rng.normal(0, 0.3, 30))  # sector-to-sector scatter, no seasons
    flat = rng.poisson(1.5 * t * w * burst)
    r = F.season_test(flat.tolist(), w.tolist(), t.tolist(), sectors, rng, perms=2000)
    assert r["p_season"] > 0.05
    step = np.repeat([1.0, 2.0, 1.0], 10)
    varying = rng.poisson(1.5 * t * w * burst * step)
    r = F.season_test(
        varying.tolist(), w.tolist(), t.tolist(), sectors, rng, perms=2000
    )
    assert r["p_season"] < 0.01
    assert [s["n_sectors"] for s in r["seasons"]] == [10, 10, 10]
    assert F.season_test([5, 6], [0.5, 0.5], [20, 20], [1, 40], rng) is None
