"""Pixel checks for every Planet Hunters candidate the single-event search detects.

For each PHT CTOI, the detected events at PHT's times (SNR >= 5, away from
sector edges; the strongest per sector, at most four sectors) get a difference
image fitted jointly at the target and its catalogued neighbours
(`candidate.pixel_checks`).

The window uses PHT's duration where PHT gives one, and the search box's
otherwise. The box comes from a 2-24 h grid. On 241 events, 19 verdicts
changed between the two, and two "neighbour" calls were artefacts of a 16-24 h
box on a 3-17 h event.

    python -m tesstransit.pixcheck plan  --runs RUNS --out DIR
    python -m tesstransit.pixcheck fetch --out DIR --tp TP_DIR
    python -m tesstransit.pixcheck fit   --runs RUNS --out DIR --tp TP_DIR
    python -m tesstransit.pixcheck summary --out DIR --ctois CSV --tois CSV
"""

from __future__ import annotations

import argparse
import collections
import csv
import glob
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Any

from .singles import _read, reference_times

MIN_SNR = 5.0
MIN_EDGE_D = 0.25
MAX_SECTORS = 4


def load(
    runs: str,
) -> tuple[dict[str, Any], dict[tuple[int, int], Any], dict[int, list]]:
    ref: dict[str, Any] = {}
    meta: dict[tuple[int, int], Any] = {}
    ev: dict[int, list] = collections.defaultdict(list)
    for run in sorted(glob.glob(f"{runs}/pht-s*")):
        ref.update(
            {
                r["ctoi"]: r
                for r in json.loads(Path(run, "plan.json").read_text())["reference"]
            }
        )
        for r in _read(f"{run}/observed-cm.jsonl"):
            if r.get("ok"):
                meta[(r["tic"], r["sector"])] = r["meta"]
                ev[r["tic"]].extend({**e, "sector": r["sector"]} for e in r["events"])
    return ref, meta, ev


def events_for(
    r: dict[str, Any], meta: dict[tuple[int, int], Any], events: list[dict[str, Any]]
) -> list[dict[str, Any]]:
    """Detected events at the CTOI's times, one per sector, strongest first."""
    half = max((r["duration_h"] or 6) / 48, 0.2)
    best: dict[int, dict[str, Any]] = {}
    for e in events:
        m = meta.get((r["tic"], e["sector"]))
        if not m or e["snr"] < MIN_SNR or e["edge_d"] < MIN_EDGE_D:
            continue
        if not any(
            abs(e["t0"] - x) <= half for x in reference_times(r, m["t_min"], m["t_max"])
        ):
            continue
        if e["sector"] not in best or e["snr"] > best[e["sector"]]["snr"]:
            best[e["sector"]] = {
                **e,
                "dur_h": r["duration_h"] or e["dur_h"],
                "dur_src": "pht" if r["duration_h"] else "box",
            }
    return sorted(best.values(), key=lambda e: -e["snr"])[:MAX_SECTORS]


def plan(runs: str) -> dict[str, dict[str, Any]]:
    ref, meta, ev = load(runs)
    out = {}
    for k, r in ref.items():
        evs = events_for(r, meta, ev[r["tic"]])
        if evs:
            out[k] = {"tic": r["tic"], "kind": r["kind"], "events": evs}
    return out


def overall(verdicts: list[str]) -> str:
    """One label per CTOI from its per-event verdicts."""
    v = set(verdicts)
    if not v:
        return "no image"
    if "neighbour" in v and "target" not in v:
        return "neighbour"
    if "target" in v and "neighbour" not in v:
        return "target" if "both" not in v else "target+both"
    if "both" in v:
        return "both"
    return "unclear" if v == {"unclear"} else "mixed"


def fit(p: dict[str, dict[str, Any]], tp_dir: str, out: Path) -> dict[str, Any]:
    from .candidate import pixel_checks

    res: dict[str, Any] = {}
    for k, c in sorted(p.items()):
        od = out / k
        od.mkdir(parents=True, exist_ok=True)
        try:
            rows = pixel_checks(c["tic"], c["events"], tp_dir, od)
        except (OSError, ValueError) as e:  # a catalogue timeout: go on
            res[k] = {**c, "error": repr(e)[:200]}
            print(f"{k} ERROR {e!r}"[:160], flush=True)
            continue
        per = []
        for r in rows:
            tg = next((f for f in r["fit"] if f["is_target"]), None)
            per.append(
                {
                    "sector": r["event"]["sector"],
                    "t0": r["event"]["t0"],
                    "snr": r["event"]["snr"],
                    "dur_h": r["event"]["dur_h"],
                    "dur_src": r["event"]["dur_src"],
                    "verdict": r["verdict"],
                    "depth_aperture_ppm": r["d"]["depth_aperture_ppm"],
                    "target": tg
                    and {x: tg.get(x) for x in ("depth_pct", "z", "merged")},
                    "neighbours": [
                        {
                            x: f.get(x)
                            for x in ("tic", "tmag", "sep_arcsec", "depth_pct", "z")
                        }
                        for f in r["fit"]
                        if not f["is_target"] and f["z"] >= 3
                    ],
                }
            )
        res[k] = {
            "tic": c["tic"],
            "kind": c["kind"],
            "events": per,
            "overall": overall([e["verdict"] for e in per]),
        }
        print(k, " ".join(f"S{e['sector']}:{e['verdict']}" for e in per), flush=True)
    return res


def status(ctois_csv: str, tois_csv: str) -> dict[str, str]:
    """CTOI -> confirmed / FP / TOI candidate / CTOI only."""
    with open(ctois_csv) as fh:
        ct = list(csv.DictReader(ln for ln in fh if not ln.startswith("#")))
    with open(tois_csv) as fh:
        disp = {r["TOI"]: r.get("TFOPWG Disposition", "") for r in csv.DictReader(fh)}
    out = {}
    for r in ct:
        toi = (r.get("Promoted to TOI") or "").strip()
        d = disp.get(toi, "")
        out[r["CTOI"]] = (
            "confirmed"
            if d in ("CP", "KP")
            else "FP"
            if d == "FP"
            else "TOI candidate"
            if toi
            else "CTOI only"
        )
    return out


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=(__doc__ or "").split("\n\n")[0])
    ap.add_argument("cmd", choices=["plan", "fetch", "fit", "summary"])
    ap.add_argument("--runs")
    ap.add_argument("--out", required=True)
    ap.add_argument("--tp")
    ap.add_argument("--ctois")
    ap.add_argument("--tois")
    a = ap.parse_args(argv)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    if a.cmd in ("plan", "fit"):
        p = plan(a.runs)
        (out / "plan.json").write_text(json.dumps(p, indent=1))
        n = sum(len(c["events"]) for c in p.values())
        print(f"{len(p)} CTOIs, {n} events")
        if a.cmd == "fit":
            (out / "results.json").write_text(
                json.dumps(fit(p, a.tp, out), indent=1, default=str)
            )
    elif a.cmd == "fetch":
        from . import _lightcurve as lc
        from . import pixels as px

        p = json.loads((out / "plan.json").read_text())
        pairs = sorted(
            {(c["tic"], e["sector"]) for c in p.values() for e in c["events"]}
        )

        def one(tp: tuple[int, int]) -> str | None:
            try:
                px.fetch_tp(lc.s3_client(), *tp, a.tp)
                return None
            except FileNotFoundError as e:
                return str(e)

        with ThreadPoolExecutor(8) as ex:
            bad = [m for m in ex.map(one, pairs) if m]
        print(f"{len(pairs) - len(bad)} pixel files, {len(bad)} missing")
        print("\n".join(bad))
    else:
        res = json.loads((out / "results.json").read_text())
        st = status(a.ctois, a.tois)
        tab: dict[str, collections.Counter] = collections.defaultdict(
            collections.Counter
        )
        for k, v in res.items():
            tab[st.get(k, "CTOI only")][v.get("overall", "error")] += 1
        for g in ("confirmed", "TOI candidate", "CTOI only", "FP"):
            print(
                f"{g:>14}: " + ", ".join(f"{o} {n}" for o, n in sorted(tab[g].items()))
            )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
