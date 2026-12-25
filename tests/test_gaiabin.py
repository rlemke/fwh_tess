"""What Gaia DR3 already knows about a star, and when it drops a signal."""

from __future__ import annotations

from tesstransit import gaiabin as gb


def _g(**kw):
    return {"source_id": 1, "ra": 10.0, "dec": 20.0, "phot_g_mean_mag": 11.0,
            "eclipse_periods": [], "orbits": [], **kw}  # fmt: skip


def test_an_eclipse_at_half_or_twice_the_period_matches():
    """Gaia's eclipse period can be the orbit or half of it (TIC 264028071:
    1/1.0237 d against our 0.97583 d)."""
    assert gb.matches(0.97583, 1 / 1.0237)
    assert gb.matches(2.0, 1.0) and gb.matches(2.0, 4.0)
    assert not gb.matches(2.0, 3.0)
    assert not gb.matches(2.0, None)


def test_an_orbit_at_the_signal_period_drops_it():
    """TIC 241172889: SB1 at 12.7122 d, our signal at 12.71561 d."""
    v = gb.judge(12.71561, _g(orbits=[{"type": "SB1", "period": 12.7122}]))
    assert v["verdict"] == "binary at this period"
    assert v["verdict"] in gb.DROP


def test_an_orbit_at_another_period_is_kept():
    v = gb.judge(3.0, _g(orbits=[{"type": "SB1", "period": 40.0}]))
    assert v["verdict"] == "other companion sign"
    assert v["verdict"] not in gb.DROP


def _rv(**kw):
    base = {"rv_chisq_pvalue": 0.001, "rv_renormalised_gof": 8.0,
            "rv_nb_transits": 20.0, "rv_amplitude_robust": 150.0}  # fmt: skip
    return _g(**{**base, **kw})


def test_a_large_varying_velocity_drops_whatever_the_period():
    assert gb.judge(0.66, _rv())["verdict"] == "velocity varies"


def test_velocity_needs_every_part_of_the_test():
    """Katz et al. (2023): p <= 0.01, gof > 4, >= 10 visits; and an amplitude
    no planet could give. The neighbour of TIC 16422993 has p = 0.0005 and
    72 km/s but gof 3.0: not counted."""
    assert not gb.rv_varies(_rv(rv_renormalised_gof=3.0))
    assert not gb.rv_varies(_rv(rv_chisq_pvalue=0.2))
    assert not gb.rv_varies(_rv(rv_nb_transits=9.0))
    assert not gb.rv_varies(_rv(rv_amplitude_robust=5.0))
    assert not gb.rv_varies(_g())


def test_a_flagged_neighbour_flags_but_keeps():
    near = [_g(source_id=2, ruwe=2.2)]
    v = gb.judge(2.698, _g(ruwe=1.09), near)
    assert v["verdict"] == "near a binary"
    assert "RUWE 2.2" in v["evidence"][0]
    assert v["verdict"] not in gb.DROP


def test_a_quiet_neighbour_changes_nothing():
    assert (
        gb.judge(2.0, _g(), [_g(source_id=2, ruwe=1.0)])["verdict"] == "nothing known"
    )


def test_neighbours_that_could_not_be_looked_up_are_said_so():
    v = gb.judge(2.0, _g(), None)
    assert v["verdict"] == "nothing known"
    assert v["evidence"] == ["neighbours not checked"]


def test_neighbours_are_split_per_target_and_cut_by_distance(monkeypatch):
    """One query for several targets; each keeps only its own close sources."""
    rows = [
        {"source_id": "2", "ra": "10.002", "dec": "20.0", "phot_g_mean_mag": "12.0"},  # 6.8"
        {"source_id": "3", "ra": "10.02", "dec": "20.0", "phot_g_mean_mag": "12.0"},  # 68"
        {"source_id": "4", "ra": "50.0", "dec": "-5.0", "phot_g_mean_mag": "15.5"},  # 4 mag fainter
        {"source_id": "1", "ra": "10.0", "dec": "20.0", "phot_g_mean_mag": "11.0"},  # itself
    ]  # fmt: skip
    monkeypatch.setattr(gb, "tap", lambda q: rows)
    got = gb.neighbours([_g(), _g(source_id=9, ra=50.0, dec=-5.0)])
    assert got == {1: [2], 9: []}


def test_a_failed_neighbour_query_is_none_not_empty(monkeypatch):
    def boom(q):
        raise RuntimeError("503")

    monkeypatch.setattr(gb, "tap", boom)
    assert gb.neighbours([_g()]) == {1: None}


def test_no_gaia_source_is_reported_not_cleared():
    assert gb.judge(2.0, None)["verdict"] == "not in Gaia"


def test_a_dr2_id_that_changed_is_followed_to_dr3(monkeypatch):
    """TIC v8 carries DR2 ids; TIC 144098584's is not a DR3 source."""
    calls = []

    def fetch(ids):
        calls.append(list(ids))
        return {s: (_g(source_id=s) if s == 30 else {"source_id": s,
                "eclipse_periods": [], "orbits": []}) for s in ids}  # fmt: skip

    monkeypatch.setattr(gb, "gaia_ids", lambda tics: {7: 20})
    monkeypatch.setattr(gb, "fetch", fetch)
    monkeypatch.setattr(gb, "dr3_ids", lambda dr2: {20: 30})
    monkeypatch.setattr(
        gb, "neighbours", lambda srcs: {s["source_id"]: [] for s in srcs}
    )
    (r,) = gb.run([(7, 2.0)])
    assert r["gaia_dr3"] == 30 and r["verdict"] == "nothing known"
    assert calls == [[20], [30]]


def test_mast_asks_again_while_the_query_is_executing(monkeypatch):
    answers = iter([
        '{"status": "EXECUTING", "msg": ""}',
        '{"status": "COMPLETE", "data": [{"ID": 7, "GAIA": "20"}]}',
    ])  # fmt: skip
    monkeypatch.setattr(gb, "_post", lambda url, data: next(answers))
    monkeypatch.setattr(gb.time, "sleep", lambda s: None)
    assert gb.gaia_ids([7]) == {7: 20}


def test_a_mast_error_is_raised_with_its_message(monkeypatch):
    import pytest

    monkeypatch.setattr(
        gb, "_post", lambda url, data: '{"status": "ERROR", "msg": "bad column"}'
    )
    with pytest.raises(RuntimeError, match="bad column"):
        gb.gaia_ids([7])


def test_dr3_ids_takes_the_closest_match(monkeypatch):
    rows = [
        {"dr2_source_id": "20", "dr3_source_id": "31", "angular_distance": "0.9", "magnitude_difference": "0.0"},
        {"dr2_source_id": "20", "dr3_source_id": "30", "angular_distance": "0.1", "magnitude_difference": "0.4"},
    ]  # fmt: skip
    monkeypatch.setattr(gb, "tap", lambda q: rows)
    assert gb.dr3_ids([20]) == {20: 30}
