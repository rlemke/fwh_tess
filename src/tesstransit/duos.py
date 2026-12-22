"""Single events that repeat in another sector: pairs, their chance rate, and periods.

A Planet Hunters single event is one dip in one sector. If the star is
observed again (TESS revisits a field roughly every two years), the same
planet transits again. This module pairs the detector's events across a
star's sectors and checks three things:

* **chance**: the same pairing on the UPSIDE-DOWN search of the same stars,
  where no pair can be a transit;
* **truth where it exists**: when a TOI with a period now sits on the star,
  whether BOTH events of a pair fall on its ephemeris;
* **what is left**: pairs on stars with no periodic TOI, with the periods the
  gaps allow (gap / n for each gap, kept only where they agree).

Pairing rule: different sectors, depth within a factor 2, duration within a
factor 1.5, SNR >= 5, past the edge veto, classifier score >= --cnn on both.
Usage::

    python -m tesstransit.duos --tois tois.csv --out duos.json RUN [RUN ...]

where each RUN has observed-cm.jsonl / inverted-cm.jsonl (singles + classify
+ commonmode output) and plan.json.
"""

from __future__ import annotations

import argparse
import collections
import csv
import itertools
import json
from pathlib import Path
from typing import Any

from .singles import _read, reference_times

MIN_SNR = 5.0


def read_tois(path: str) -> dict[int, list[dict[str, Any]]]:
    """TOIs by TIC, from the ExoFOP CSV (epoch in BTJD)."""
    out: dict[int, list[dict[str, Any]]] = collections.defaultdict(list)
    with open(path) as fh:
        rows = [ln for ln in fh if not ln.startswith("#")]
    for r in csv.DictReader(rows):
        # two layouts: the TOI release table and ExoFOP's download_toi.php
        def col(*names: str, r: dict[str, str] = r) -> str:
            return next((r[n] for n in names if n in r), "") or ""

        try:
            P = float(col("Orbital Period (days) Value", "Period (days)") or 0)
            T = float(col("Orbital Epoch Value", "Epoch (BJD)") or 0)
            D = float(col("Transit Duration (hours) Value", "Duration (hours)") or 0)
        except ValueError:
            continue
        if T > 2400000:
            T -= 2457000
        toi = col("Full TOI ID", "TOI")
        out[int(col("TIC", "TIC ID"))].append({"toi": toi, "P": P, "T": T, "D": D})
    return out


def passes(e: dict[str, Any], cnn: float) -> bool:
    return e["snr"] >= MIN_SNR and e["edge_d"] >= 0.25 and e.get("cnn", 1.0) >= cnn


def similar(a: dict[str, Any], b: dict[str, Any]) -> bool:
    return (
        0.5 <= a["depth_ppm"] / b["depth_ppm"] <= 2
        and 2 / 3 <= a["dur_h"] / b["dur_h"] <= 1.5
    )


def on_ephemeris(toi: dict[str, Any], t: float, tol_d: float = 0.25) -> bool:
    if toi["P"] <= 0:
        return False
    n = (t - toi["T"]) / toi["P"]
    return abs(n - round(n)) * toi["P"] <= max(tol_d, toi["D"] / 48)


def common_periods(
    times: list[float], dur_d: float, p_min: float = 1.0, n_max: int = 400
) -> list[float]:
    """Periods P >= p_min with every gap from the first event a multiple of P.

    The tolerance is a fraction of the duration per gap, so long baselines do
    not admit everything. Returned longest first (the alias list starts at the
    longest period the data allow).
    """
    ts = sorted(times)
    base = ts[-1] - ts[0]
    out = []
    for n in range(1, n_max + 1):
        P = base / n
        if P < p_min:
            break
        if all(
            abs((t - ts[0]) / P - round((t - ts[0]) / P)) * P <= 0.25 * dur_d
            for t in ts[1:]
        ):
            out.append(round(P, 3))
    return out


def pairs(
    events: list[tuple[int, dict[str, Any]]], cnn: float
) -> list[tuple[int, dict[str, Any], int, dict[str, Any]]]:
    g = [(s, e) for s, e in events if passes(e, cnn)]
    return [
        (s1, a, s2, b)
        for (s1, a), (s2, b) in itertools.combinations(g, 2)
        if s1 != s2 and similar(a, b)
    ]


def analyse(runs: list[str], tois_csv: str, cnn: float = 0.5) -> dict[str, Any]:
    tois = read_tois(tois_csv)
    ev: dict[str, dict[int, list]] = {
        "obs": collections.defaultdict(list),
        "inv": collections.defaultdict(list),
    }
    meta: dict[tuple[int, int], dict[str, Any]] = {}
    sectors: dict[int, set[int]] = collections.defaultdict(set)
    control: set[int] = set()
    refs: dict[str, dict[str, Any]] = {}
    for run in runs:
        p = json.loads(Path(run, "plan.json").read_text())
        control |= {int(k.split("-")[0]) for k in p["control"]}
        refs.update({r["ctoi"]: r for r in p["reference"]})
        for name, kind in (("observed", "obs"), ("inverted", "inv")):
            for r in _read(f"{run}/{name}-cm.jsonl"):
                if not r.get("ok"):
                    continue
                meta[(r["tic"], r["sector"])] = r["meta"]
                sectors[r["tic"]].add(r["sector"])
                ev[kind][r["tic"]].extend((r["sector"], e) for e in r["events"])
    by_tic = collections.defaultdict(list)
    for r in refs.values():
        by_tic[r["tic"]].append(r)

    def at_ref(tic: int, sec: int, t: float) -> str | None:
        m = meta.get((tic, sec))
        for r in by_tic.get(tic, []):
            half = max((r["duration_h"] or 6) / 48, 0.2)
            if m and any(
                abs(x - t) <= half for x in reference_times(r, m["t_min"], m["t_max"])
            ):
                return r["ctoi"]
        return None

    multi = [t for t in sectors if t not in control and len(sectors[t]) >= 2]
    chance = {
        c: sum(bool(pairs(ev["inv"][t], c)) for t in multi)
        for c in (0.1, 0.2, 0.3, 0.5, 0.8)
    }
    second: list[dict[str, Any]] = []
    for r in refs.values():
        if r["kind"] != "single":
            continue
        tic = r["tic"]
        hit = [
            (s, e)
            for s, e in ev["obs"].get(tic, [])
            if passes(e, cnn) and at_ref(tic, s, e["t0"]) == r["ctoi"]
        ]
        if not hit:
            continue
        s0, e0 = max(hit, key=lambda x: x[1]["snr"])
        others = [
            (s, e)
            for s, e in ev["obs"][tic]
            if s != s0
            and passes(e, cnn)
            and similar(e, e0)
            and not at_ref(tic, s, e["t0"])
        ]
        if not others:
            continue
        periodic = [x for x in tois.get(tic, []) if x["P"] > 0]
        rows = []
        for s, e in sorted(others, key=lambda x: x[1]["t0"]):
            fits = [
                x["toi"]
                for x in periodic
                if on_ephemeris(x, e0["t0"]) and on_ephemeris(x, e["t0"])
            ]
            rows.append(
                {
                    "sector": s,
                    "t0": e["t0"],
                    "depth_ppm": e["depth_ppm"],
                    "dur_h": e["dur_h"],
                    "snr": e["snr"],
                    "cnn": e.get("cnn"),
                    "on_toi": fits,
                    # a transit of ANOTHER planet on the star: on its ephemeris
                    # while the reference event is not
                    "other_toi": [
                        x["toi"]
                        for x in periodic
                        if on_ephemeris(x, e["t0"]) and x["toi"] not in fits
                    ],
                }
            )
        times = [e0["t0"]] + [x["t0"] for x in rows]
        second.append(
            {
                "ctoi": r["ctoi"],
                "tic": tic,
                "ref_sector": s0,
                "ref": {k: e0[k] for k in ("t0", "depth_ppm", "dur_h", "snr")},
                "others": rows,
                "periodic_tois": [x["toi"] for x in periodic],
                "periods_allowed": common_periods(times, e0["dur_h"] / 24)[:12],
            }
        )
    with_toi = [x for s in second if s["periodic_tois"] for x in s["others"]]
    return {
        "cnn": cnn,
        "stars_two_plus_sectors": len(multi),
        "chance_pairs_upside_down": chance,
        "second_events": second,
        "summary": {
            "singles_with_second_event": len(second),
            "second_events_on_periodic_toi_stars": len(with_toi),
            "of_those_on_its_ephemeris": sum(bool(x["on_toi"]) for x in with_toi),
            "singles_without_periodic_toi": sum(
                1 for s in second if not s["periodic_tois"]
            ),
        },
    }


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=(__doc__ or "").split("\n\n")[0])
    ap.add_argument("runs", nargs="+")
    ap.add_argument("--tois", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--cnn", type=float, default=0.5)
    a = ap.parse_args(argv)
    r = analyse(a.runs, a.tois, a.cnn)
    Path(a.out).write_text(json.dumps(r, indent=1))
    print(
        json.dumps(
            {
                k: r[k]
                for k in (
                    "stars_two_plus_sectors",
                    "chance_pairs_upside_down",
                    "summary",
                )
            },
            indent=1,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
