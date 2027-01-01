"""tess.workflows.CutSector end to end in memory: the real filter, unclaimed and
TCE-mirroring code over a synthetic sector run; the network, light curves, the
TIC, Gaia and TESScut faked."""

from __future__ import annotations

import csv
import json
from pathlib import Path

import pytest

from tesstransit import cut, gaiabin, pixels
from tesstransit import handlers as h

from ._drive import run

SECTOR = 60


def _sig(p, sde):
    return {"period_days": p, "epoch_btjd": 2940.0, "duration_hours": 3.0,
            "depth_ppm": 2000.0, "snr": 30.0, "sde": sde, "n_transits": 8}  # fmt: skip


def _run(
    d: Path, stars: dict[int, tuple[str, bool, list]], quiet_with_signal: int
) -> None:
    d.mkdir(parents=True)
    with (d / "matches.csv").open("w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["tic_id", "group"])
        for t, (g, _, _) in stars.items():
            w.writerow([t, g])
    with (d / "results.jsonl").open("w") as fh:
        for t, (_, ok, sigs) in stars.items():
            fh.write(
                json.dumps({"tic_id": t, "ok": ok, "result": {"signals": sigs}}) + "\n"
            )
    (d / "summary.json").write_text(json.dumps({
        "search_config": {"sde_threshold": 7.0},
        "sample": {"quiet_stars": sum(1 for g, _, _ in stars.values() if g == "quiet"),
                   "tce_stars": sum(1 for g, _, _ in stars.values() if g == "tce")},
        "quiet_group": {"stars_with_any_signal": quiet_with_signal},
    }))  # fmt: skip


INDEX = (
    '<a href="tess2018-s0001-s0001_dvr-tcestats.csv">'
    '<a href="tess2020-s0001-s0001_dvr-tcestats.csv">'
    '<a href="tess2021-s0001-s0013_dvr-tcestats.csv">'
)
TCE = "ticid,tce_period\n5,9.0\n"
CATALOGUES = {
    "toi": "TIC,Full TOI ID,TOI Disposition,Orbital Period (days) Value\n2,100.01,PC,4.0\n",
    "ctoi": "TIC ID|CTOI|Period (days)\n7|7.01|2.0\n",
    "planets": "pl_name,tic_id,pl_orbper,ttv_flag\nX b,TIC 8,5.0,0\n",
}


@pytest.fixture
def sector(tmp_path, monkeypatch):
    work = tmp_path / "work"
    _run(work / f"s{SECTOR}-sample-ffi", {
        1: ("quiet", True, [_sig(3.0, 40.0)]),   # unclaimed: the one to cut
        2: ("quiet", True, [_sig(4.0, 35.0)]),   # a TOI at 4.0 d claims it
        3: ("tce", True, [_sig(6.0, 50.0)]),     # TCE star: never filtered in
        4: ("quiet", True, [_sig(7.0, 20.0)]),   # below SDE 30
        5: ("quiet", False, [_sig(8.0, 45.0)]),  # failed search
    }, quiet_with_signal=3)  # fmt: skip
    _run(work / f"s{SECTOR}-sample-ffi-inv", {1: ("quiet", True, [])}, 0)
    (work / "ffi").mkdir()
    (work / "ffi" / f"s{SECTOR:04d}_ffi_tcestats.csv").write_text(
        "ticid,tce_period\n9,1.0\n"
    )

    fetched: list[str] = []

    def fake_fetch(url, timeout=300):
        fetched.append(url)
        return (INDEX if url == h.TCE_INDEX else TCE).encode()

    monkeypatch.setattr(h, "_fetch", fake_fetch)

    def http_fetch(p):
        key = ("toi" if p["url"].endswith("tois.csv")
               else "ctoi" if "ctoi" in p["url"] else "planets")  # fmt: skip
        Path(p["dest"]).parent.mkdir(parents=True, exist_ok=True)
        Path(p["dest"]).write_text(CATALOGUES[key])
        return {"path": p["dest"], "reused": False}

    def check(tic, sig, cfgd, sec, others, workdir, source="ffi"):
        return {
            "tic_id": tic, "sector": sec, "sig": sig, "ok": True,
            "vet": {"secondary_ppm": 0.0, "odd_even_sigma": 0.3, "shape_ratio": 0.9},
            "fails": [], "inv": [], "inv_same": False,
            "var": {"p2p_ppm": 100.0, "snr": 2.0},
            "other": {"73": {"match": [[sig["period_days"], 30.0, 20.0]], "n_signals": 1}},
        }  # fmt: skip

    monkeypatch.setattr(cut, "check_star", check)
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
    handlers = {**h._DISPATCH, "fw.http.Fetch": http_fetch}
    inputs = {"sector": SECTOR, "work_dir": str(work), "sectors_from": 72,
              "sectors_to": 73, "workers": 1}  # fmt: skip
    return work, handlers, inputs, fetched


def test_cut_sector_runs_the_whole_recipe(sector):
    work, handlers, inputs, _ = sector
    out, ran = run("tess.workflows.CutSector", inputs, handlers)
    assert ran.count("fw.http.Fetch") == 3
    assert ran.index("tess.cut.Unclaimed") < ran.index("tess.cut.Plan")
    cut_dir = work / f"cut-s{SECTOR}"
    # the filtered run: the two no-TCE stars at SDE >= 30 that searched fine
    filt = cut_dir / f"ffi-s{SECTOR}-sde30"
    kept = [
        json.loads(x)["tic_id"]
        for x in (filt / "results.jsonl").read_text().splitlines()
    ]
    assert kept == [1, 2]
    assert json.loads((filt / "summary.json").read_text())["sample"] == {
        "quiet_stars": 2,
        "tce_stars": 0,
    }
    # unclaimed: the TOI claims star 2, so only star 1 is left
    rows = list(csv.DictReader(Path(out["unclaimed_path"]).read_text().splitlines()))
    assert [(r["tic_id"], r["tier"], r["upside_down"]) for r in rows] == [
        ("1", "B", "nothing")
    ]
    assert out["unclaimed_path"] == str(cut_dir / "unclaimed.csv")
    assert out["candidates"] == 1
    # and the cut ran on it, under cut-s60/sde30
    assert out["stars"] == 1 and out["checked"] == 1 and out["survivors"] == [1]
    assert out["csv_path"] == str(cut_dir / "sde30" / "cut.csv")


def test_tce_tables_newest_stamp_and_fetched_once(sector, tmp_path):
    _, _, _, fetched = sector
    dest = tmp_path / "tce"
    one = h.handle_tce_tables({"dest_dir": str(dest)})
    assert one == {"dir": str(dest), "tables": 2, "fetched": 2}
    assert sorted(p.name for p in dest.glob("*.csv")) == [
        "s0001-s0013_tcestats.csv",
        "s0001_tcestats.csv",
    ]
    assert (
        (dest / "s0001_tcestats.csv.url")
        .read_text()
        .strip()
        .endswith("tess2020-s0001-s0001_dvr-tcestats.csv")
    )
    n = len(fetched)
    again = h.handle_tce_tables({"dest_dir": str(dest)})
    assert again["fetched"] == 0 and len(fetched) == n + 1  # the listing only


def test_filter_refuses_a_sector_with_no_control(sector):
    work, _, _, _ = sector
    import shutil

    shutil.rmtree(work / f"s{SECTOR}-sample-ffi-inv")
    with pytest.raises(FileNotFoundError, match="upside-down control"):
        h.handle_cut_filter_sample({"sector": SECTOR, "work_dir": str(work)})
