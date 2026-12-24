"""TESS-SPOC full-frame-image (FFI) light curves: manifest and SPOC FFI TCEs.

The SPOC pipeline also makes light curves from the full-frame images, for up
to 160,000 stars per sector (every 2-minute target, plus H <= 10, d < 100 pc
and T <= 13.5; Caldwell et al. 2020). MAST mirrors them as a high-level
science product in the same public bucket as the 2-minute data::

    s3://stpubdata/mast/hlsp/tess-spoc/s0056/target/0000/0000/1054/9228/
        hlsp_tess-spoc_tess_phot_0000000010549228-s0056_tess_v1_lc.fits
        ..._tp.fits
        ...-s0056-s0056_tess_v1_dvr.xml      (only where SPOC found a TCE)

The light-curve file has the same columns as a 2-minute one (PDCSAP_FLUX,
QUALITY, ...), so ``_lightcurve.load_lc`` reads it unchanged, and the search
takes its cadence from the data (200 s from sector 56, 600 s in sectors
27-55, 1800 s before).

What this module adds is the two inputs the pilot and the workflows key on:

- a **manifest** ``{tic_id: key}`` in the format of ``_manifest``, taken from a
  listing of the bucket (a light curve on disk proves the star was processed;
  the target list only names candidates), optionally limited to stars
  WITHOUT a 2-minute light curve, which the 2-minute search already covered;
- a **TCE table** in the column format of SPOC's ``*_dvr-tcestats.csv``.
  SPOC runs its planet search on the FFI light curves from sector 36 on
  (minimum pulse 2 h in sectors 36-47, 0.5 h from 48), but publishes no
  table: the TCEs are only in each star's DV results XML. They are read from
  there.

⚠️ TCE fields follow the published 2-minute tables exactly: the
``allTransitsFit`` model parameters when that fit converged, otherwise the
search's own period and epoch with the trial pulse duration and no model SNR
(SPOC writes -1 there). Checked against SPOC's sector 56 2-minute table on
58 TCEs from 40 stars converted from their DV XML: identical for the 49
converged fits, and the same fallback for the 9 that did not.
``tce_fit_source`` (``all`` / ``search``) records which.
"""

from __future__ import annotations

import argparse
import csv
import io
import json
import re
import sys
import time
import xml.etree.ElementTree as ET
from collections.abc import Iterable
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Any

from . import _lightcurve as lc
from . import _manifest as mf

PREFIX = "mast/hlsp/tess-spoc"
_NAME = re.compile(
    r"hlsp_tess-spoc_tess_phot_(\d{16})-s(\d{4})(?:-s(\d{4}))?_tess_v1_(.+)$"
)
_NS = {"dv": "http://www.nasa.gov/2018/TESS/DV"}

TCE_COLUMNS = [
    "tceid", "ticid", "tce_plnt_num", "tce_period", "tce_time0bt", "tce_duration",
    "tce_depth", "tce_model_snr", "tce_num_transits", "tce_max_mult_ev",
    "tce_fit_source", "tce_eb_suspected",
]  # fmt: skip


def lc_key(tic_id: int, sector: int) -> str:
    """The FFI light curve's key; unlike a 2-minute name it has no timestamp."""
    if tic_id <= 0 or sector <= 0:
        raise ValueError(f"bad TIC {tic_id} / sector {sector}")
    t = f"{tic_id:016d}"
    return (
        f"{PREFIX}/s{sector:04d}/target/{t[0:4]}/{t[4:8]}/{t[8:12]}/{t[12:16]}/"
        f"hlsp_tess-spoc_tess_phot_{t}-s{sector:04d}_tess_v1_lc.fits"
    )


def list_sector(client: Any, sector: int) -> tuple[dict[int, str], dict[int, str]]:
    """``(light curves, single-sector DV XMLs)``, each ``{tic_id: key}``.

    Multi-sector DV files (``-s0056-s0069``) live under their own prefix and
    are not listed here. Raises on a duplicate light curve, as the 2-minute
    manifest does.
    """
    lcs: dict[int, str] = {}
    dvr: dict[int, str] = {}
    prefix = f"{PREFIX}/s{sector:04d}/target/"
    for page in client.get_paginator("list_objects_v2").paginate(
        Bucket=lc.BUCKET, Prefix=prefix
    ):
        for obj in page.get("Contents", []):
            key = obj["Key"]
            m = _NAME.search(key.rsplit("/", 1)[1])
            if not m:
                continue
            tic, s0, s1, kind = int(m.group(1)), int(m.group(2)), m.group(3), m.group(4)
            if s0 != sector:
                raise ValueError(f"key {key} is under sector {sector} but names {s0}")
            if kind == "lc.fits":
                if tic in lcs:
                    raise ValueError(f"TIC {tic} has two FFI light curves in {sector}")
                lcs[tic] = key
            elif kind == "dvr.xml" and s1 is not None and int(s1) == sector:
                dvr[tic] = key
    return lcs, dvr


def _params(fit: ET.Element | None) -> dict[str, float]:
    if fit is None:
        return {}
    box = fit.find("dv:modelParameters", _NS)
    if box is None:
        return {}
    out: dict[str, float] = {}
    for p in box.findall("dv:modelParameter", _NS):
        try:
            out[p.attrib["name"]] = float(p.attrib["value"])
        except (KeyError, ValueError):
            continue
    return out


def _usable(fit: ET.Element | None, par: dict[str, float]) -> bool:
    return (
        fit is not None
        and fit.attrib.get("fullConvergence") == "true"
        and par.get("orbitalPeriodDays", 0) > 0
        and par.get("transitDurationHours", 0) > 0
    )


def tces_from_dvr_xml(body: bytes, sector: int) -> list[dict[str, Any]]:
    """The TCEs in one DV results XML, as rows of :data:``TCE_COLUMNS``."""
    root = ET.fromstring(body)
    tic = int(root.attrib["ticId"])
    rows: list[dict[str, Any]] = []
    for pr in root.findall("dv:planetResults", _NS):
        n = int(pr.attrib["planetNumber"])
        cand = pr.find("dv:planetCandidate", _NS)
        c = cand.attrib if cand is not None else {}
        source = "search"
        snr: float | None = None
        par: dict[str, float] = {}
        fit = pr.find("dv:allTransitsFit", _NS)
        p = _params(fit)
        if fit is not None and _usable(fit, p):
            source, par = "all", p
            snr = (
                float(fit.attrib["modelFitSnr"])
                if "modelFitSnr" in fit.attrib
                else None
            )
        if source == "search":
            par = {
                "orbitalPeriodDays": float(c.get("orbitalPeriodInDays", "nan")),
                "transitEpochBtjd": float(c.get("epochTjd", "nan")),
                "transitDurationHours": float(
                    c.get("trialTransitPulseDurationInHours", "nan")
                ),
            }
        if not par.get("orbitalPeriodDays", 0) > 0:
            continue  # no period at all: nothing to match against
        rows.append(
            {
                "tceid": f"{tic:011d}-{n:02d}-ffi-s{sector:04d}",
                "ticid": tic,
                "tce_plnt_num": n,
                "tce_period": par["orbitalPeriodDays"],
                "tce_time0bt": par["transitEpochBtjd"],
                "tce_duration": par["transitDurationHours"],
                "tce_depth": par.get("transitDepthPpm", ""),
                "tce_model_snr": "" if snr is None else snr,
                "tce_num_transits": c.get("observedTransitCount", ""),
                "tce_max_mult_ev": c.get("maxMultipleEventSigma", ""),
                "tce_fit_source": source,
                "tce_eb_suspected": c.get("suspectedEclipsingBinary", ""),
            }
        )
    return rows


def tce_csv(rows: Iterable[dict[str, Any]], sector: int, note: str) -> str:
    buf = io.StringIO()
    buf.write(f"# SPOC FFI TCEs for sector {sector}, read from per-target DV XML\n")
    buf.write(f"# {note}\n")
    w = csv.DictWriter(buf, fieldnames=TCE_COLUMNS)
    w.writeheader()
    for r in rows:
        w.writerow(r)
    return buf.getvalue()


def fetch_tces(
    client: Any, dvr: dict[int, str], sector: int, workers: int = 32
) -> tuple[list[dict[str, Any]], dict[int, str]]:
    """Every TCE in the given DV XMLs; a file that fails is returned, not dropped."""

    def one(item: tuple[int, str]) -> tuple[int, list[dict[str, Any]] | str]:
        tic, key = item
        try:
            body = client.get_object(Bucket=lc.BUCKET, Key=key)["Body"].read()
            return tic, tces_from_dvr_xml(body, sector)
        except Exception as exc:  # noqa: BLE001 -- recorded per file, never dropped
            return tic, f"{type(exc).__name__}: {exc}"

    rows: list[dict[str, Any]] = []
    failed: dict[int, str] = {}
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for tic, res in pool.map(one, sorted(dvr.items())):
            if isinstance(res, str):
                failed[tic] = res
            else:
                rows.extend(res)
    rows.sort(key=lambda r: (r["ticid"], r["tce_plnt_num"]))
    return rows, failed


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=(__doc__ or "").split("\n\n")[0])
    ap.add_argument("--sector", type=int, required=True)
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument(
        "--exclude-manifest",
        type=Path,
        help="a 2-minute manifest: leave its stars out of the FFI manifest",
    )
    ap.add_argument("--workers", type=int, default=32)
    args = ap.parse_args(argv)
    if args.sector < 36:
        print(
            f"sector {args.sector}: SPOC ran no FFI planet search before sector 36, "
            "so the TCE table will be empty",
            file=sys.stderr,
        )
    args.out_dir.mkdir(parents=True, exist_ok=True)
    client = lc.s3_client()
    t0 = time.time()
    lcs, dvr = list_sector(client, args.sector)
    t_list = time.time() - t0
    excluded: set[int] = set()
    if args.exclude_manifest:
        excluded = set(mf.parse(args.exclude_manifest.read_text(), args.sector))
    keep = {t: k for t, k in lcs.items() if t not in excluded}
    name = f"manifest-s{args.sector:04d}.json"
    (args.out_dir / name).write_text(mf.dumps(args.sector, keep))
    (args.out_dir / f"manifest-s{args.sector:04d}-all.json").write_text(
        mf.dumps(args.sector, lcs)
    )
    rows, failed = fetch_tces(client, dvr, args.sector, args.workers)
    in_keep = sum(r["ticid"] in keep for r in rows)
    note = f"{len(rows)} TCEs on {len(dvr)} stars; {in_keep} on stars in {name}"
    (args.out_dir / f"s{args.sector:04d}_ffi_tcestats.csv").write_text(
        tce_csv(rows, args.sector, note)
    )
    sources: dict[str, int] = {}
    for r in rows:
        sources[r["tce_fit_source"]] = sources.get(r["tce_fit_source"], 0) + 1
    summary = {
        "sector": args.sector,
        "ffi_light_curves": len(lcs),
        "with_2min_light_curve": len(set(lcs) & excluded),
        "in_manifest": len(keep),
        "stars_with_tce": len(dvr),
        "tces": len(rows),
        "tces_in_manifest": in_keep,
        "tce_fit_source": sources,
        "dv_failed": failed,
        "seconds": {"list": round(t_list), "total": round(time.time() - t0)},
    }
    (args.out_dir / f"ffi-s{args.sector:04d}-summary.json").write_text(
        json.dumps(summary, indent=2)
    )
    print(json.dumps(summary, indent=2))
    return 0 if not failed else 1


if __name__ == "__main__":
    sys.exit(main())
