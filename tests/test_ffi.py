"""FFI (TESS-SPOC) manifest and DV-XML TCE reading: offline, no network."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from tesstransit import _match as mt
from tesstransit import ffi, pilot

XML = b"""<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<dv:dvTargetResults ticId="10550307" xmlns:dv="http://www.nasa.gov/2018/TESS/DV">
  <dv:planetResults planetNumber="1">
    <dv:allTransitsFit fullConvergence="true" modelFitSnr="272.4">
      <dv:modelParameters>
        <dv:modelParameter name="transitEpochBtjd" value="2825.8998"/>
        <dv:modelParameter name="orbitalPeriodDays" value="3.25"/>
        <dv:modelParameter name="transitDurationHours" value="2.5"/>
        <dv:modelParameter name="transitDepthPpm" value="9400"/>
      </dv:modelParameters>
    </dv:allTransitsFit>
    <dv:planetCandidate observedTransitCount="8" maxMultipleEventSigma="40.1"
        orbitalPeriodInDays="3.2499" epochTjd="2825.90"
        trialTransitPulseDurationInHours="2.0" suspectedEclipsingBinary="false"/>
  </dv:planetResults>
  <dv:planetResults planetNumber="2">
    <dv:allTransitsFit fullConvergence="false" modelFitSnr="771.1">
      <dv:modelParameters>
        <dv:modelParameter name="transitEpochBtjd" value="2826.5084"/>
        <dv:modelParameter name="orbitalPeriodDays" value="7.1"/>
        <dv:modelParameter name="transitDurationHours" value="3.77"/>
      </dv:modelParameters>
    </dv:allTransitsFit>
    <dv:planetCandidate observedTransitCount="3" orbitalPeriodInDays="7.1001"
        epochTjd="2826.5069" trialTransitPulseDurationInHours="3.0"/>
  </dv:planetResults>
</dv:dvTargetResults>
"""


def test_lc_key_has_no_timestamp() -> None:
    assert ffi.lc_key(10549228, 56) == (
        "mast/hlsp/tess-spoc/s0056/target/0000/0000/1054/9228/"
        "hlsp_tess-spoc_tess_phot_0000000010549228-s0056_tess_v1_lc.fits"
    )
    with pytest.raises(ValueError):
        ffi.lc_key(0, 56)


def test_converged_fit_is_used() -> None:
    one = ffi.tces_from_dvr_xml(XML, 56)[0]
    assert one["tce_fit_source"] == "all"
    assert (one["tce_period"], one["tce_time0bt"], one["tce_duration"]) == (
        3.25,
        2825.8998,
        2.5,
    )
    assert one["tce_model_snr"] == pytest.approx(272.4)
    assert one["tce_num_transits"] == "8"


def test_unconverged_fit_falls_back_to_the_search_like_spoc() -> None:
    """SPOC's own table uses the search epoch, trial pulse and no SNR here."""
    two = ffi.tces_from_dvr_xml(XML, 56)[1]
    assert two["tce_fit_source"] == "search"
    assert (two["tce_period"], two["tce_time0bt"], two["tce_duration"]) == (
        7.1001,
        2826.5069,
        3.0,
    )
    assert two["tce_model_snr"] == ""


def test_tce_csv_round_trips_through_the_matcher() -> None:
    rows = ffi.tces_from_dvr_xml(XML, 56)
    tces = mt.parse_tce_csv(ffi.tce_csv(rows, 56, "test"))
    assert [(t.tic_id, t.planet_num) for t in tces] == [(10550307, 1), (10550307, 2)]
    assert tces[1].snr is None


class _Pages:
    def __init__(self, keys: list[str]) -> None:
        self.keys = keys

    def get_paginator(self, _name: str) -> _Pages:
        return self

    def paginate(self, **_kw: object) -> list[dict[str, list[dict[str, str]]]]:
        return [{"Contents": [{"Key": k} for k in self.keys]}]


def test_list_sector_keeps_single_sector_dv_only() -> None:
    base = "mast/hlsp/tess-spoc/s0056/target/0000/0000/1054/9228/"
    stem = base + "hlsp_tess-spoc_tess_phot_0000000010549228-"
    lcs, dvr = ffi.list_sector(
        _Pages(
            [
                stem + "s0056_tess_v1_lc.fits",
                stem + "s0056_tess_v1_tp.fits",
                stem + "s0056-s0056_tess_v1_dvr.xml",
                stem + "s0056-s0069_tess_v1_dvr.xml",
            ]
        ),
        56,
    )
    assert lcs == {10549228: stem + "s0056_tess_v1_lc.fits"}
    assert dvr == {10549228: stem + "s0056-s0056_tess_v1_dvr.xml"}


def test_parse_tois_reads_both_layouts() -> None:
    mast = "TIC,Full TOI ID,TOI Disposition,Orbital Period (days) Value,Public Comment\n1,100.01,PC,3.5,x\n"
    exofop = (
        "TIC ID,TOI,TESS Disposition,TFOPWG Disposition,Period (days),Comments,Detection\n"
        "1,100.01,PC,CP,3.5,x,QLP\n2,200.01,FP,,,y,SPOC\n"
    )
    a = pilot.parse_tois(mast)[1][0]
    b = pilot.parse_tois(exofop)
    assert a["toi"] == b[1][0]["toi"] == "100.01"
    assert b[1][0]["disposition"] == "CP" and b[1][0]["detection"] == "QLP"
    assert b[2][0]["disposition"] == "FP" and b[2][0]["period_days"] is None


# ---------------------------------------------------------------------------
# tess.source.FFITargets and tess.workflows.FFISector
# ---------------------------------------------------------------------------


def _row(
    tic: int, n: int, period: float, epoch: float, snr: float
) -> dict[str, object]:
    return {
        "tceid": f"{tic:011d}-{n:02d}-ffi-s0001", "ticid": tic, "tce_plnt_num": n,
        "tce_period": period, "tce_time0bt": epoch, "tce_duration": 3.0,
        "tce_depth": 1500, "tce_model_snr": snr, "tce_num_transits": 7,
        "tce_max_mult_ev": snr, "tce_fit_source": "all", "tce_eb_suspected": "false",
    }  # fmt: skip


@pytest.fixture
def ffi_source(tmp_path, monkeypatch):
    """Sector 1: FFI light curves for STARS; star 5 also has a 2-minute one."""
    from tesstransit import _lightcurve as lc
    from tesstransit import handlers as h

    from .test_workflow import STARS

    calls = {"list": 0}

    def list_sector(client, sector):
        calls["list"] += 1
        return {t: f"ffi-{t}" for t in STARS}, {42: "dv-42", 77: "dv-77"}

    def fetch_tces(client, dvr, sector, workers=32):
        rows = [_row(42, 1, 3.7, 1326.1, 40.0), _row(77, 1, 2.0, 1325.9, 12.0)]
        return rows, dict(calls.get("fail", {}))

    monkeypatch.setattr(ffi, "list_sector", list_sector)
    monkeypatch.setattr(ffi, "fetch_tces", fetch_tces)
    monkeypatch.setattr(lc, "s3_client", lambda: None)
    two_min = tmp_path / "lc" / "manifest-s0001.json"
    two_min.parent.mkdir()
    two_min.write_text('{"sector": 1, "targets": {"5": "2min-5"}}')
    return h, calls, two_min


def test_ffi_targets_leaves_out_2min_stars_and_is_kept(ffi_source, tmp_path):
    h, calls, two_min = ffi_source
    params = {
        "sector": 1,
        "dest_dir": str(tmp_path / "ffi"),
        "exclude_path": str(two_min),
    }
    out = h.handle_ffi_targets(params)
    targets = json.loads(Path(out["path"]).read_text())["targets"]
    assert "5" not in targets and targets["42"] == "ffi-42"
    assert out["stars"] == 6 and out["tces"] == 2
    tces = mt.parse_tce_csv(Path(out["tce_path"]).read_text())
    assert {t.tic_id for t in tces} == {42, 77}
    assert h.handle_ffi_targets(params) == out and calls["list"] == 1


def test_ffi_targets_fails_on_an_unreadable_dv_report(ffi_source, tmp_path):
    h, calls, _two_min = ffi_source
    calls["fail"] = {77: "ReadTimeoutError: x"}
    with pytest.raises(RuntimeError, match="1 DV report"):
        h.handle_ffi_targets({"sector": 1, "dest_dir": str(tmp_path / "ffi")})
    assert not (tmp_path / "ffi" / "manifest-s0001.json").exists()


def test_ffi_targets_refuses_its_own_manifest_as_the_exclusion(ffi_source, tmp_path):
    h, _calls, _ = ffi_source
    dest = tmp_path / "ffi"
    with pytest.raises(ValueError, match="FFI manifest itself"):
        h.handle_ffi_targets({
            "sector": 1, "dest_dir": str(dest),
            "exclude_path": str(dest / "manifest-s0001.json"),
        })  # fmt: skip


def test_ffi_sector_runs_planets_sample_and_an_upside_down_control(
    ffi_source, tmp_path, monkeypatch
):
    from ._drive import run
    from .test_workflow import TOI_CSV, _fake_search

    h, _calls, two_min = ffi_source
    monkeypatch.setattr(pilot, "_search_one", _fake_search)
    (tmp_path / "tois.csv").write_text(TOI_CSV)
    handlers = {
        **h._DISPATCH,
        "fw.http.Fetch": lambda p: {"path": str(tmp_path / "tois.csv"), "sha256": "x"},
        "tess.source.Targets": lambda p: {"path": str(two_min), "stars": 1},
    }
    out, ran = run(
        "tess.workflows.FFISector",
        {"sector": 1, "work_dir": str(tmp_path / "work"), "n_tce": 2, "n_quiet": 3,
         "n_control": 4, "seed": 1, "chunk_size": 2, "workers": 1,
         "set": ["min_snr_red=7.1"]},
        handlers,
    )  # fmt: skip
    assert ran.count("tess.source.FFITargets") == 1
    assert out["ffi_stars"] == 6 and out["ffi_tces"] == 2 and out["failed"] == 0
    sample = json.loads(Path(out["sample"].split("=")[-1], "summary.json").read_text())
    control = json.loads(
        Path(out["control"].split("=")[-1], "summary.json").read_text()
    )
    assert sample["sample"]["tce_stars"] == 2 and sample["sample"]["quiet_stars"] == 3
    # n_tce = 0 stays 0: the control is no-TCE stars only, upside down.
    assert control["sample"]["tce_stars"] == 0 and control["sample"]["quiet_stars"] == 4
    assert control["search_config"]["invert_flux"] is True
    assert sample["search_config"]["min_snr_red"] == 7.1
    assert (
        "5"
        not in json.loads(
            Path(tmp_path / "work" / "ffi" / "manifest-s0001.json").read_text()
        )["targets"]
    )
