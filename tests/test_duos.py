"""Pairing single events across sectors."""

from tesstransit import duos


def _e(t0, depth=1000.0, dur=6.0, snr=8.0, cnn=0.9):
    return {
        "t0": t0,
        "depth_ppm": depth,
        "dur_h": dur,
        "snr": snr,
        "edge_d": 3.0,
        "cnn": cnn,
    }


def test_pairs_need_another_sector_and_a_similar_event() -> None:
    ev = [
        (5, _e(1450.0)),
        (5, _e(1460.0)),
        (32, _e(2178.0, depth=1500)),
        (33, _e(2220.0, depth=5000)),
    ]
    got = duos.pairs(ev, 0.5)
    assert {(a, b) for a, _, b, _ in got} == {(5, 32)}


def test_low_classifier_score_breaks_a_pair() -> None:
    ev = [(5, _e(1450.0)), (32, _e(2178.0, cnn=0.1))]
    assert duos.pairs(ev, 0.5) == []


def test_ephemeris() -> None:
    toi = {"P": 10.0, "T": 1000.0, "D": 4.0}
    assert duos.on_ephemeris(toi, 1500.05)
    assert not duos.on_ephemeris(toi, 1505.0)


def test_common_periods_keep_only_what_every_gap_allows() -> None:
    # transits at 0, 727.7, 1455.4, 2183.1: a 727.7 d period and its divisors
    ps = duos.common_periods([0.0, 727.7, 1455.4, 2183.1], 0.25, p_min=100)
    assert ps[0] == 727.7
    assert all(abs(727.7 / p - round(727.7 / p)) < 1e-3 for p in ps)
    # one inconsistent gap rules out the long period
    assert 727.7 not in duos.common_periods([0.0, 727.7, 1500.0], 0.25, p_min=100)
