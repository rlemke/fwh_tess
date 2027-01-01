"""tess.workflows.CutSignals end to end in memory, light curves and Gaia faked."""

from __future__ import annotations

import csv
import json
from pathlib import Path

import pytest

from tesstransit import cut, gaiabin, pixels
from tesstransit import handlers as h

from ._drive import run

UNCLAIMED = """tier,tic_id,period_days,epoch_btjd,duration_hours,depth_ppm,snr,sde,n_transits
B,1,3.0,2940.0,3.0,2000,30,40,8
B,1,1.5,2940.0,3.0,2000,30,32,16
B,2,4.0,2940.0,3.0,2000,30,35,6
B,3,5.0,2940.0,3.0,2000,30,33,5
S,4,6.0,2940.0,3.0,2000,30,50,4
B,5,7.0,2940.0,3.0,2000,30,25,4
"""


def _fake_check(tic, sig, cfgd, sector, others, workdir, source="ffi"):
    assert cfgd == {"sde_threshold": 7.0} and sector == 60 and source == "ffi"
    assert list(others) == [72, 73]
    rec = {
        "tic_id": tic, "sector": sector, "sig": sig, "ok": True,
        "vet": {"secondary_ppm": 0.0, "odd_even_sigma": 0.3, "shape_ratio": 0.9},
        "fails": [], "inv": [], "inv_same": False,
        "var": {"p2p_ppm": 100.0, "snr": 2.0},
        "other": {"73": {"match": [[sig["period_days"], 30.0, 20.0]], "n_signals": 1}},
    }  # fmt: skip
    if tic == 2:
        rec["inv"] = [(4.0, 12.0)]  # variability: bumps as well as dips
    if tic == 3:
        return {
            "tic_id": tic,
            "sector": sector,
            "sig": sig,
            "ok": False,
            "error": "OSError: x",
        }
    return rec


@pytest.fixture
def inputs(tmp_path, monkeypatch):
    monkeypatch.setattr(cut, "check_star", _fake_check)
    monkeypatch.setattr(
        cut,
        "tic_rows",
        lambda tics: {t: {"rad": 1.0, "mass": 1.0, "contratio": 0.0} for t in tics},
    )
    monkeypatch.setattr(
        gaiabin, "run",
        lambda stars: [{"tic_id": t, "verdict": "nothing known", "evidence": []} for t, _ in stars],
    )  # fmt: skip
    monkeypatch.setattr(
        pixels, "check_many",
        lambda stars, dest: [{"tic_id": s["tic"], "sector": s["sector"], "verdict": "target"}
                             for s in stars],
    )  # fmt: skip
    (tmp_path / "unclaimed.csv").write_text(UNCLAIMED)
    src = tmp_path / "ffi-s60"
    src.mkdir()
    (src / "summary.json").write_text(
        json.dumps({"search_config": {"sde_threshold": 7.0}})
    )
    return {
        "unclaimed_path": str(tmp_path / "unclaimed.csv"), "run_dir": str(src),
        "sector": 60, "work_dir": str(tmp_path / "work"), "chunk_size": 2,
        "sectors_from": 72, "sectors_to": 73, "workers": 1,
    }  # fmt: skip


def test_cut_signals_plans_checks_each_chunk_once_and_funnels(inputs):
    out, ran = run("tess.workflows.CutSignals", inputs, dict(h._DISPATCH))
    # stars 1, 2, 3 at SDE >= 30 (4 is a pile-up, 5 too weak): two chunks
    assert ran.count("tess.cut.CheckChunk") == 2
    assert out["stars"] == 3 and out["checked"] == 2 and out["not_checked"] == 1
    assert out["survivors"] == [1]
    text = Path(out["csv_path"]).read_text()
    rows = {int(r["tic"]): r for r in csv.DictReader(text.splitlines())}
    assert rows[1]["P"] == "3.0"  # the star's strongest signal, not its alias
    assert rows[2]["cut_at"].startswith("upside down")
    assert rows[3]["cut_at"] == "not checked"
    steps = json.loads(Path(out["json_path"]).read_text())["steps"]
    assert steps[-2] == {
        "step": "found again at the same period in another sector",
        "stars": 1,
    }
    assert steps[-1] == {
        "step": "pixels: the dip is not on a neighbour (TESScut)",
        "stars": 1,
    }
    assert rows[1]["pix"] == "target"


def test_funnel_refuses_a_star_checked_twice_or_missing(inputs, tmp_path):
    plan = h.handle_cut_plan({**inputs, "label": "c"})
    one = h.handle_cut_check_chunk({"chunk_path": plan["chunks"][0], "workers": 1,
                                    "sectors_from": 72, "sectors_to": 73})  # fmt: skip
    with pytest.raises(ValueError, match="checked twice"):
        h.handle_cut_funnel({"plan_path": plan["plan_path"],
                             "checks_paths": [one["checks_path"]] * 2})  # fmt: skip
    with pytest.raises(ValueError, match="no check"):
        h.handle_cut_funnel(
            {"plan_path": plan["plan_path"], "checks_paths": [one["checks_path"]]}
        )
