"""The stricter cut: from unclaimed signals to the few worth a look.

`unclaimed.py` lists signals no catalogue claims. Measured on the sector-60
FFI run, those are as a group what noise and stellar variability produce
(experiments.md, "A stricter cut"). This takes them, star by star, through the
tests a planet passes and noise or a binary star does not, in this order:

1. **noise**: SDE at least --min-sde. 30 leaves ~27 noise stars expected in a
   sector of 145,000 quiet stars, 40 about 1.5 (fit to 1,400 upside-down stars).
2. **upside down**: the star's own light curve, inverted and searched again,
   gives no signal. Variability makes bumps as well as dips; a transit does not.
3. **shape** (`vet.eb_like`): odd and even transits agree, no secondary
   eclipse, not V-shaped.
4. **no brightening at phase 0.5**: a dimming half an orbit later of more than
   30% of the depth is not tested by the shape tests, which count only dips.
5. **Gaia** (`gaiabin`): Gaia DR3 does not already know the star as a binary
   at this period, nor see its velocity vary by more than 20 km/s.
6. **size**: the TIC radius and the depth, corrected for the neighbours'
   light, give a companion of at most 2 Jupiter radii.
7. **repeat**: the same period (or 1/2, 2, 1/3, 3x it) comes back in another
   sector searched on its own.

Each star is reported with the step it failed. A star that survives is still
not a planet candidate until its pixels have been checked (`pixels`).

Two stages: `check` downloads each star's light curves and runs the
light-curve tests (slow: about a minute per star with every other sector);
`funnel` adds the TIC and Gaia and applies the cut (fast, and re-runnable
with another --min-sde from the same checks).

    python -m tesstransit.cut check --unclaimed unclaimed.csv \
        --results RUN/results.jsonl --sector 60 --min-sde 30 --out checks.jsonl
    python -m tesstransit.cut funnel --checks checks.jsonl --min-sde 30 \
        --csv survivors.csv --json funnel.json
"""

from __future__ import annotations

import argparse
import csv
import io
import json
import math
import urllib.parse
import urllib.request
from collections.abc import Callable, Iterable
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import asdict, fields, replace
from pathlib import Path
from typing import Any

from . import gaiabin

ALIASES = (1.0, 2.0, 0.5, 3.0, 1 / 3)
REPEAT_TOL = 0.005
MAX_RP_RJ = 2.0
BRIGHTEN_FRAC = 0.3
RSUN_RJ = 9.731


def same_period(p: float, q: float, tol: float = REPEAT_TOL) -> bool:
    return any(abs(p - q * a) / (q * a) < tol for a in ALIASES)


# --- check: the light-curve tests, per star -------------------------------

_client: Any = None


def _s3() -> Any:
    global _client
    if _client is None:
        from . import _lightcurve as lc

        _client = lc.s3_client()
    return _client


def _key(tic: int, sector: int, source: str) -> str:
    from . import _lightcurve as lc
    from . import ffi

    return (
        ffi.lc_key(tic, sector)
        if source == "ffi"
        else lc.find_lc_key(_s3(), tic, sector)
    )


def _exists(tic: int, sector: int, source: str) -> bool:
    from botocore.exceptions import ClientError

    from . import _lightcurve as lc

    try:
        _s3().head_object(Bucket=lc.BUCKET, Key=_key(tic, sector, source))
        return True
    except (ClientError, FileNotFoundError):
        return False


def _load(tic: int, sector: int, workdir: Path, source: str) -> Any:
    from . import _lightcurve as lc

    p = lc.fetch_lc(_s3(), tic, sector, workdir, key=_key(tic, sector, source))
    c = lc.load_lc(p)
    p.unlink()
    return c


def check_star(
    tic: int,
    sig: dict[str, Any],
    cfgd: dict[str, Any],
    sector: int,
    others: Iterable[int],
    workdir: str,
    source: str = "ffi",
) -> dict[str, Any]:
    """Shape tests and an upside-down search in the signal's sector, and a
    search of every other sector the star has a light curve in."""
    import numpy as np

    from . import _search as sr
    from . import vet as vt

    known = {f.name for f in fields(sr.SearchConfig)}
    cfg = sr.SearchConfig(
        **{
            k: tuple(v) if isinstance(v, list) else v
            for k, v in cfgd.items()
            if k in known
        }
    )
    wd = Path(workdir)
    out: dict[str, Any] = {"tic_id": tic, "sector": sector, "sig": sig}
    try:
        c = _load(tic, sector, wd, source)
        flat, _, _ = sr.flatten(c.time, c.flux, cfg)
        ok = np.isfinite(flat)
        v = vt.vet(
            c.time[ok],
            flat[ok],
            sig["period_days"],
            sig["epoch_btjd"],
            sig["duration_hours"] / 24,
        )
        out["vet"] = asdict(v)
        out["fails"] = vt.eb_like(v, sig["depth_ppm"])
        inv = sr.search(c.time, c.flux, tic, sector, replace(cfg, invert_flux=True))
        out["inv"] = [(s.period_days, s.sde) for s in inv.signals]
        out["inv_same"] = any(same_period(p, sig["period_days"]) for p, _ in out["inv"])
        other: dict[str, Any] = {}
        for s in others:
            if s == sector or not _exists(tic, s, source):
                continue
            try:
                cs = _load(tic, s, wd, source)
                r = sr.search(cs.time, cs.flux, tic, s, cfg)
                m = [
                    (x.period_days, x.sde, x.snr)
                    for x in r.signals
                    if same_period(x.period_days, sig["period_days"])
                ]
                other[str(s)] = {"match": m, "n_signals": len(r.signals)}
            except Exception as exc:  # noqa: BLE001 — recorded per sector, never swallowed
                other[str(s)] = {"error": f"{type(exc).__name__}: {exc}"[:200]}
        out["other"] = other
        out["ok"] = True
    except Exception as exc:  # noqa: BLE001 — recorded per star, never swallowed
        out["ok"] = False
        out["error"] = f"{type(exc).__name__}: {exc}"[:300]
    return out


def strongest(unclaimed_csv: Path, min_sde: float) -> dict[int, dict[str, Any]]:
    """Each star's strongest unclaimed signal of tier A or B at min_sde.
    Pile-ups (S) and stars whose inverted search found the period (C, D) are
    already out."""
    best: dict[int, dict[str, Any]] = {}
    with unclaimed_csv.open() as fh:
        for r in csv.DictReader(fh):
            if r["tier"] not in ("A", "B") or float(r["sde"]) < min_sde:
                continue
            s: dict[str, Any] = {
                k: float(r[k])
                for k in (
                    "period_days",
                    "epoch_btjd",
                    "duration_hours",
                    "depth_ppm",
                    "snr",
                    "sde",
                )
            }
            s["n_transits"] = int(r["n_transits"])
            t = int(r["tic_id"])
            if t not in best or s["sde"] > best[t]["sde"]:
                best[t] = s
    return best


def config_of_summary(summary: dict[str, Any]) -> dict[str, Any]:
    """The run's search setting from its summary.json: the same as each
    result's (checked on the sector-60 FFI run), without reading 300 MB."""
    if "search_config" not in summary:
        raise ValueError("summary.json has no search_config")
    return summary["search_config"]


def search_config(results: Path) -> dict[str, Any]:
    """The run's own search setting, from its first good result."""
    with results.open() as fh:
        for line in fh:
            d = json.loads(line)
            if d.get("ok"):
                return d["result"]["config"]
    raise ValueError(f"{results}: no successful result to take the search setting from")


# --- funnel: TIC, Gaia and the cut ----------------------------------------


def tic_rows(tics: list[int]) -> dict[int, dict[str, Any]]:
    req = {
        "service": "Mast.Catalogs.Filtered.Tic",
        "format": "json",
        "pagesize": 5000,
        "params": {
            "columns": "ID,ra,dec,Tmag,Teff,logg,rad,contratio",
            "filters": [{"paramName": "ID", "values": [str(t) for t in tics]}],
        },
    }
    body = urllib.parse.urlencode({"request": json.dumps(req)}).encode()
    r = urllib.request.Request(gaiabin.MAST, data=body, headers=gaiabin.UA)
    with urllib.request.urlopen(r, timeout=300) as fh:
        return {int(x["ID"]): x for x in json.loads(fh.read())["data"]}


def radius_rj(
    depth_ppm: float, r_star: float | None, contratio: float | None
) -> float | None:
    """Companion radius from the depth, undiluted by the neighbours' light."""
    if not r_star:
        return None
    return math.sqrt(depth_ppm * 1e-6 * (1 + (contratio or 0))) * r_star * RSUN_RJ


def row(check: dict[str, Any], tic: dict[str, Any] | None) -> dict[str, Any]:
    s = check["sig"]
    x = tic or {}
    r: dict[str, Any] = {
        "tic": check["tic_id"],
        "P": s["period_days"],
        "sde": s["sde"],
        "snr": s["snr"],
        "depth": s["depth_ppm"],
        "dur": s["duration_hours"],
        "Tmag": x.get("Tmag"),
        "Teff": x.get("Teff"),
        "Rs": x.get("rad"),
        "cr": x.get("contratio"),
        "ok": bool(check.get("ok")),
    }
    if not r["ok"]:
        r["error"] = check.get("error")
        return r
    v = check["vet"]
    r["inv"] = "same" if check["inv_same"] else ("other" if check["inv"] else "nothing")
    r["fails"] = "+".join(check["fails"])
    r["sec_ppm"] = v["secondary_ppm"]
    r["oe"] = v["odd_even_sigma"]
    r["shape"] = v["shape_ratio"]
    r["Rp_RJ"] = radius_rj(s["depth_ppm"], r["Rs"], r["cr"])
    other = check.get("other", {})
    r["n_other"] = sum("error" not in o for o in other.values())
    r["hit"] = ",".join(k for k, o in other.items() if o.get("match"))
    r["n_hit"] = len(r["hit"].split(",")) if r["hit"] else 0
    r["n_other_errors"] = sum("error" in o for o in other.values())
    return r


Step = tuple[str, Callable[[dict[str, Any]], bool]]


def steps(min_sde: float) -> list[Step]:
    return [
        (f"SDE >= {min_sde:g}", lambda r: r["sde"] >= min_sde),
        ("upside down finds nothing on the star", lambda r: r["inv"] == "nothing"),
        ("shape tests pass (odd/even, secondary, V shape)", lambda r: not r["fails"]),
        (
            "no brightening at phase 0.5",
            lambda r: not (r["sec_ppm"] < -BRIGHTEN_FRAC * r["depth"]),
        ),
        ("Gaia DR3: not a known binary", lambda r: r.get("gaia") not in gaiabin.DROP),
        (
            f"radius <= {MAX_RP_RJ:g} R_J",
            lambda r: r["Rp_RJ"] is None or r["Rp_RJ"] <= MAX_RP_RJ,
        ),
        ("found again at the same period in another sector", lambda r: r["n_hit"] > 0),
    ]


GAIA_STEP = 4  # index in steps(): Gaia is asked only about stars that reach it


def funnel(
    rows: list[dict[str, Any]],
    min_sde: float,
    gaia: Callable[[list[tuple[int, float]]], list[dict[str, Any]]] | None = None,
) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    """Apply the cut. Returns the count after each step and every row, with
    `cut_at` the step it failed (None for a survivor). Stars whose light
    curve could not be checked are counted apart, never silently dropped."""
    gaia = gaia or gaiabin.run
    live = [r for r in rows if r["ok"]]
    for r in rows:
        if not r["ok"]:
            r["cut_at"] = "not checked"
    counts = [
        {"step": "checked", "stars": len(live), "not_checked": len(rows) - len(live)}
    ]
    for i, (name, keep) in enumerate(steps(min_sde)):
        if i == GAIA_STEP and live:
            got = {g["tic_id"]: g for g in gaia([(r["tic"], r["P"]) for r in live])}
            for r in live:
                g = got.get(r["tic"], {})
                r["gaia"] = g.get("verdict")
                r["gaia_evidence"] = "; ".join(g.get("evidence", []))
        kept = []
        for r in live:
            if keep(r):
                kept.append(r)
            else:
                r["cut_at"] = name
        live = kept
        counts.append({"step": name, "stars": len(live)})
    for r in live:
        r["cut_at"] = None
    return counts, rows


COLS = [
    "tic", "P", "sde", "snr", "depth", "dur", "Rp_RJ", "Tmag", "Teff", "Rs", "cr",
    "inv", "oe", "shape", "gaia", "gaia_evidence", "n_other", "n_hit", "hit", "cut_at",
]  # fmt: skip


def run_funnel(
    checks: list[dict[str, Any]], min_sde: float
) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    """`check` records -> TIC lookup -> the cut."""
    tic = tic_rows(sorted({c["tic_id"] for c in checks}))
    return funnel([row(c, tic.get(c["tic_id"])) for c in checks], min_sde)


def csv_text(rows: list[dict[str, Any]]) -> str:
    """Every star, survivors first, then by SDE."""
    buf = io.StringIO()
    w = csv.DictWriter(buf, fieldnames=COLS, extrasaction="ignore", lineterminator="\n")
    w.writeheader()
    for r in sorted(rows, key=lambda r: (r["cut_at"] is not None, -r["sde"])):
        w.writerow(r)
    return buf.getvalue()


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=(__doc__ or "").split("\n\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("check", help="light-curve tests per star (slow)")
    c.add_argument(
        "--unclaimed", type=Path, required=True, help="unclaimed.py --csv output"
    )
    c.add_argument(
        "--results", type=Path, required=True, help="the run's results.jsonl"
    )
    c.add_argument("--sector", type=int, required=True)
    c.add_argument("--min-sde", type=float, default=30.0)
    c.add_argument("--sectors", default="36-81", help="other sectors to search, A-B")
    c.add_argument("--source", choices=["ffi", "spoc"], default="ffi")
    c.add_argument("--workdir", type=Path, required=True)
    c.add_argument("--workers", type=int, default=8)
    c.add_argument(
        "--out", type=Path, required=True, help="JSONL; stars in it are skipped"
    )
    f = sub.add_parser("funnel", help="TIC + Gaia + the cut")
    f.add_argument("--checks", type=Path, required=True)
    f.add_argument("--min-sde", type=float, default=30.0)
    f.add_argument(
        "--csv", type=Path, required=True, help="every star and the step it failed"
    )
    f.add_argument("--json", type=Path, required=True, help="counts per step")
    a = ap.parse_args(argv)

    if a.cmd == "check":
        best = strongest(a.unclaimed, a.min_sde)
        cfgd = search_config(a.results)
        lo, hi = (int(x) for x in a.sectors.split("-"))
        done: set[int] = set()
        if a.out.exists():
            done = {json.loads(line)["tic_id"] for line in a.out.open()}
        todo = [t for t in best if t not in done]
        print(f"{len(best)} stars, {len(todo)} to check", flush=True)
        a.workdir.mkdir(parents=True, exist_ok=True)
        with ProcessPoolExecutor(a.workers) as ex, a.out.open("a") as fh:
            futs = [
                ex.submit(
                    check_star, t, best[t], cfgd, a.sector, range(lo, hi + 1),
                    str(a.workdir), a.source,
                )
                for t in todo
            ]  # fmt: skip
            for i, fu in enumerate(as_completed(futs), 1):
                fh.write(json.dumps(fu.result(), default=float) + "\n")
                fh.flush()
                if i % 20 == 0:
                    print(f"{i} / {len(todo)}", flush=True)
        return 0

    checks = [json.loads(line) for line in a.checks.open()]
    counts, rows = run_funnel(checks, a.min_sde)
    a.json.write_text(
        json.dumps({"min_sde": a.min_sde, "steps": counts}, indent=1) + "\n"
    )
    a.csv.write_text(csv_text(rows))
    for s in counts:
        print(f"{s['step']:<52} {s['stars']:>5}")
    for r in rows:
        if r["cut_at"] is None:
            print(
                f"  TIC {r['tic']}  P {r['P']:.5f} d  repeats in {r['hit']}  Gaia: {r['gaia']}"
            )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
