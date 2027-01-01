"""The stricter cut: each step, and the order Gaia is asked in."""

from __future__ import annotations

import math

from tesstransit import cut


def _check(tic=1, sde=35.0, P=3.0, depth=2000.0, inv=(), inv_same=False, fails=(),
           sec_ppm=0.0, other=None, ok=True, var=None):  # fmt: skip
    c = {
        "tic_id": tic,
        "sig": {"period_days": P, "epoch_btjd": 1.0, "duration_hours": 3.0,
                "depth_ppm": depth, "snr": 20.0, "sde": sde},
        "ok": ok,
    }  # fmt: skip
    if not ok:
        return {**c, "error": "OSError: no light curve"}
    return {
        **c,
        "vet": {"secondary_ppm": sec_ppm, "odd_even_sigma": 0.5, "shape_ratio": 0.9},
        "inv": list(inv),
        "inv_same": inv_same,
        "fails": list(fails),
        "var": var if var is not None else {"p2p_ppm": 100.0, "snr": 2.0},
        "other": other if other is not None else {"73": {"match": [[P, 30, 20]]}},
    }


TIC = {"rad": 1.0, "mass": 1.0, "contratio": 0.0}


def _pix(verdicts=None):
    """A pixel test that says each star's verdict (default: on target)."""
    asked = []

    def fake(rows):
        asked.extend(r["tic"] for r in rows)
        out = []
        for r in rows:
            v = (verdicts or {}).get(r["tic"], "target")
            out.append(
                {
                    "tic_id": r["tic"],
                    "sector": r["sector"],
                    **({"error": v} if v.startswith("OSError") else {"verdict": v}),
                }
            )
        return out  # fmt: skip

    fake.asked = asked
    return fake


def _run(checks, min_sde=30.0, gaia=None, pix=None):
    asked = []

    def fake(stars):
        asked.extend(stars)
        return [{"tic_id": t, **(gaia or {}).get(t, {"verdict": "nothing known", "evidence": []})}
                for t, _ in stars]  # fmt: skip

    counts, rows = cut.funnel(
        [cut.row(c, TIC) for c in checks], min_sde, gaia=fake, pixels=pix or _pix()
    )
    return counts, {r["tic"]: r for r in rows}, asked


def test_every_star_is_cut_at_the_first_step_it_fails():
    checks = [
        _check(1),
        _check(2, sde=25.0),
        _check(3, inv=[(1.7, 12.0)]),
        _check(4, fails=["odd_even"]),
        _check(5, sec_ppm=-1000.0),
        _check(6, depth=60000.0),  # 2.4 R_J on a 1 R_sun star
        _check(7, other={"73": {"match": [], "n_signals": 1}}),
    ]
    counts, rows, _ = _run(checks)
    assert rows[1]["cut_at"] is None
    assert rows[2]["cut_at"].startswith("SDE")
    assert rows[3]["cut_at"].startswith("upside down")
    assert rows[4]["cut_at"].startswith("shape")
    assert rows[5]["cut_at"].startswith("no brightening")
    assert rows[6]["cut_at"].startswith("radius")
    assert rows[7]["cut_at"].startswith("found again")
    # the variation step (after phase 0.5) passes all three that reach it
    assert [c["stars"] for c in counts] == [7, 6, 5, 4, 3, 3, 3, 2, 2, 1, 1]


def test_gaia_drops_a_known_binary_and_is_asked_only_about_survivors():
    gaia = {1: {"verdict": "binary at this period", "evidence": ["SB1 3.0010 d"]},
            8: {"verdict": "near a binary", "evidence": ["Gaia DR3 9: RUWE 2.2"]}}  # fmt: skip
    _, rows, asked = _run(
        [_check(1), _check(8), _check(3, inv=[(1.7, 12.0)])], gaia=gaia
    )
    assert (
        rows[1]["cut_at"].startswith("Gaia")
        and rows[1]["gaia_evidence"] == "SB1 3.0010 d"
    )
    assert rows[8]["cut_at"] is None and rows[8]["gaia"] == "near a binary"
    assert [t for t, _ in asked] == [1, 8]  # star 3 was already out


def test_a_star_that_could_not_be_checked_is_counted_apart():
    counts, rows, _ = _run([_check(1), _check(2, ok=False)])
    assert counts[0] == {"step": "checked", "stars": 1, "not_checked": 1}
    assert rows[2]["cut_at"] == "not checked"


def test_failed_sectors_are_not_counted_as_observed():
    r = cut.row(
        _check(other={"40": {"error": "x"}, "41": {"match": [], "n_signals": 0}}), TIC
    )
    assert (r["n_other"], r["n_hit"], r["n_other_errors"]) == (1, 0, 1)


def test_radius_is_undiluted_by_neighbour_light():
    """TIC 16422993: 2,694 ppm, R* 2.958, 31% contamination -> 1.71 R_J."""
    assert abs(cut.radius_rj(2694.0, 2.95799, 0.3106267) - 1.71) < 0.01
    assert cut.radius_rj(2694.0, None, 0.3) is None


def test_a_repeat_may_be_at_a_simple_multiple():
    assert cut.same_period(2.69799, 2.70217 / 2 * 2)
    assert cut.same_period(6.0, 2.0)  # 3x
    assert not cut.same_period(2.7, 2.8)


def test_strongest_takes_tiers_a_and_b_and_the_highest_sde(tmp_path):
    p = tmp_path / "u.csv"
    head = (
        "tier,tic_id,period_days,epoch_btjd,duration_hours,depth_ppm,snr,sde,n_transits"
    )
    rows = [
        head,
        "B,1,3.0,1.0,2.0,500,10,31,5",
        "B,1,1.5,1.0,2.0,500,10,45,9",
        "S,2,3.0,1.0,2.0,500,10,50,5",
        "B,3,3.0,1.0,2.0,500,10,20,5",
    ]
    p.write_text("".join(f"{r}\n" for r in rows))
    best = cut.strongest(p, 30.0)
    assert list(best) == [1] and best[1]["sde"] == 45.0


def test_strongest_takes_a_star_the_upside_down_control_never_searched(tmp_path):
    """Tier C for "not run" goes in (the cut searches it upside down itself);
    tier C for a period found upside down stays out."""
    p = tmp_path / "u.csv"
    head = "tier,tic_id,period_days,epoch_btjd,duration_hours,depth_ppm,snr,sde,n_transits,upside_down"
    rows = [
        head,
        "C,1,3.0,1.0,2.0,500,10,31,5,not run",
        "C,2,3.0,1.0,2.0,500,10,40,5,other period",
        "D,3,3.0,1.0,2.0,500,10,40,5,same period",
        "X,4,3.0,1.0,2.0,2000000,10,40,5,not run",
        "B,5,3.0,1.0,2.0,500,10,35,5,nothing",
    ]
    p.write_text("".join(f"{r}\n" for r in rows))
    assert sorted(cut.strongest(p, 30.0)) == [1, 5]


def _lc(amp=0.0, depth=2000e-6, P=0.81, dur=3 / 24, seed=1):
    import numpy as np

    rng = np.random.default_rng(seed)
    t = np.concatenate([np.arange(2950, 2962, 1 / 144), np.arange(2963, 2976, 1 / 144)])
    f = 1 + amp * np.sin(2 * np.pi * t / P) + rng.normal(0, 1e-3, len(t))
    ph = np.abs((t - 2950.1 + P / 2) % P - P / 2)
    f[ph < dur / 2] -= depth
    return t, f * 1e4  # PDCSAP-like level: the function normalises


def test_a_variable_star_varies_at_the_period_by_more_than_the_depth():
    """HIP 33425 on sector 61: ~2% peak to peak at 0.81 d, a 240 ppm 'transit'."""
    t, f = _lc(amp=0.01, depth=240e-6)
    p2p, snr = cut.period_variation(t, f, 0.81, 2950.1, 3 / 24)
    assert 19000 < p2p < 21000 and snr > 100


def test_a_transit_alone_is_not_variation():
    """The transit is masked, so its own harmonics do not count."""
    t, f = _lc(amp=0.0, depth=5000e-6)
    p2p, snr = cut.period_variation(t, f, 0.81, 2950.1, 3 / 24)
    assert p2p < 0.1 * 5000 and snr < cut.VAR_MIN_SNR


def test_the_variation_step_drops_a_variable_and_an_unmeasured_star():
    rows = [
        cut.row(_check(tic=1), TIC),
        cut.row(
            _check(tic=2, depth=240.0, var={"p2p_ppm": 20000.0, "snr": 300.0}), TIC
        ),
        cut.row(_check(tic=3, var={}), TIC),  # a check from before the test
        cut.row(_check(tic=4, depth=240.0, var={"p2p_ppm": 600.0, "snr": 2.0}), TIC),
        cut.row(_check(tic=5, P=12.5, var={"p2p_ppm": float("nan"), "snr": 0.0}), TIC),
    ]
    _, out = cut.funnel(rows, 30.0, gaia=lambda s: [], pixels=_pix())
    by = {r["tic"]: r["cut_at"] for r in out}
    assert by[1] is None and by[4] is None  # 4: 2.5x the depth, below the bar
    assert by[2] == by[3] == "no variation at the period larger than the depth"
    assert by[5] is None  # a period too long to test passes, marked so
    notes = {r["tic"]: r["var_note"] for r in out}
    assert notes[3] == "not measured" and notes[5] == "untestable" and notes[1] == ""


def test_a_star_with_no_radius_fails_the_size_step_and_says_why():
    giant = {"rad": None, "Kmag": 3.745, "d": 843.23, "lumclass": None}
    rows = [
        cut.row(_check(tic=1), TIC),
        cut.row(_check(tic=2), giant),
        cut.row(_check(tic=3), {"rad": None, "lumclass": "GIANT"}),
        cut.row(_check(tic=4), {"rad": None}),
    ]
    _, out = cut.funnel(rows, 30.0, gaia=lambda s: [], pixels=_pix())
    by = {r["tic"]: r for r in out}
    assert by[1]["cut_at"] is None
    for t in (2, 3, 4):
        assert by[t]["cut_at"].startswith("radius")
    assert by[2]["size"] == "giant (M_K -5.9)"
    assert by[3]["size"] == "giant (TIC class)" and by[4]["size"] == "no radius"


def test_a_period_too_long_for_the_segments_is_untestable_not_variable():
    t, f = _lc(amp=0.0, depth=3000e-6, P=14.0, dur=4 / 24)
    p2p, snr = cut.period_variation(t, f, 14.0, 2950.1, 4 / 24)
    assert (
        math.isnan(p2p) and snr == 0.0
    )  # NaN: even P/2 = 7 d is over half a 13 d segment


def test_the_pixel_step_drops_a_neighbour_and_an_untested_star_only():
    checks = [_check(t) for t in (1, 2, 3, 4)] + [_check(5, sde=20.0)]
    pix = _pix({2: "neighbour", 3: "unclear", 4: "OSError: TESScut timed out"})
    counts, rows, _ = _run(checks, pix=pix)
    assert rows[1]["cut_at"] is None and rows[1]["pix"] == "target"
    assert rows[2]["cut_at"].startswith("pixels") and rows[2]["pix"] == "neighbour"
    assert rows[3]["cut_at"] is None  # a shallow dip below the pixel noise passes
    assert rows[4]["cut_at"].startswith("pixels") and rows[4]["pix"] == "error"
    assert "TESScut timed out" in rows[4]["pix_evidence"]
    assert sorted(pix.asked) == [1, 2, 3, 4]  # never asked about star 5 (SDE 20)
    assert counts[-1] == {
        "step": "pixels: the dip is not on a neighbour (TESScut)",
        "stars": 2,
    }


def test_a_star_the_pixel_test_returned_nothing_for_fails():
    _, rows, _ = _run([_check(1)], pix=lambda rows: [])
    assert rows[1]["cut_at"].startswith("pixels") and rows[1]["pix"] == "error"


def test_pix_stars_passes_the_signal_the_cube_needs(monkeypatch):
    got = []
    monkeypatch.setattr(
        cut.px, "check_many", lambda stars, dest: got.extend(stars) or []
    )
    r = cut.row({**_check(7), "sector": 63}, {**TIC, "ra": 10.0, "dec": -5.0})
    cut.pix_stars([r], "/tmp/x")
    assert got == [{"tic": 7, "ra": 10.0, "dec": -5.0, "sector": 63, "P": 3.0,
                    "T0": 1.0, "dur_h": 3.0}]  # fmt: skip


def test_orbit_size_drops_a_tight_orbit_and_keeps_the_tightest_known_planet():
    # TOI-2431 b, the tightest of the 159 known planets under a day: 2.08 radii
    assert math.isclose(cut.a_over_rs(0.22419578, 0.661, 0.651), 2.08, abs_tol=0.01)
    hot = {"rad": 1.54489, "mass": 1.6, "contratio": 0.0}  # sector 65's survivor
    assert cut.a_over_rs(0.30028, hot["mass"], hot["rad"]) < cut.MIN_A_RS
    rows = [cut.row(_check(1, P=0.30028, depth=630.0, other={"36": {"match": [[0.30028, 30, 20]]}}), hot),
            cut.row(_check(2, P=0.22419578, other={"36": {"match": [[0.22419578, 30, 20]]}}),
                    {"rad": 0.651, "mass": 0.661, "contratio": 0.0})]  # fmt: skip
    _, got = cut.funnel(rows, 30.0, gaia=lambda s: [{"tic_id": t, "verdict": "nothing known"} for t, _ in s], pixels=_pix())  # fmt: skip
    by = {r["tic"]: r for r in got}
    assert by[1]["cut_at"].startswith("orbit") and by[2]["cut_at"] is None


def test_a_star_with_no_mass_fails_the_orbit_step_and_logg_stands_in():
    assert cut.star_mass({"rad": 1.0, "logg": 4.438}) == 1.0
    assert cut.star_mass({"rad": 1.0}) is None
    r = cut.row(_check(1), {"rad": 1.0, "contratio": 0.0})
    _, got = cut.funnel([r], 30.0, gaia=lambda s: [{"tic_id": t, "verdict": "nothing known"} for t, _ in s], pixels=_pix())  # fmt: skip
    assert got[0]["cut_at"].startswith("orbit")
