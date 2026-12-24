"""FFI (TESS-SPOC) manifest and DV-XML TCE reading: offline, no network."""

from __future__ import annotations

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
