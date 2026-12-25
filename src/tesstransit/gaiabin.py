"""Is the star already known to be a binary, at the signal's period?

A signal that passes every test on the light curve can still be an eclipsing
or spectroscopic binary that Gaia DR3 has already catalogued. Measured on the
sector-60 FFI run (experiments.md): of the four stars that passed the stricter
cut, Gaia had an orbit or an eclipse at our period for two and a 209 km/s
radial-velocity spread for a third.

For each star (TIC, signal period) this asks Gaia DR3, through its public TAP
service, for:

- **eclipses** (`vari_eclipsing_binary`): an eclipse frequency, read as a
  period. Gaia's eclipsing-binary period can be the orbital period or half of
  it, so both are tried.
- **orbits** (`nss_two_body_orbit`): a spectroscopic or astrometric orbit
  with a period.
- **radial velocities** (`gaia_source`): whether the star's velocity varies
  by Katz et al. (2023)'s test (p-value of a constant velocity <= 0.01,
  renormalised goodness of fit > 4, at least 10 visits), and by how much.
- **astrometry** (`ruwe`): a renormalised unit weight error above RUWE_MAX
  means the star's motion fits a single star badly, the usual sign of an
  unresolved companion (Belokurov et al. 2020). It flags, never drops.
- **neighbours**: other Gaia sources within one TESS pixel (21") and 3 mag
  of the target, with the same flags. A dip diluted from a neighbour this
  close cannot be told apart in TESS pixels.

The verdict, per star:

- `binary at this period`: an eclipse or orbit period matches the signal
  (or 1/2 or 2x it) within PERIOD_TOL. Dropped.
- `velocity varies`: the star's own velocity varies by more than
  RV_AMP_KMS. A planet moves its star by well under 1 km/s, so this is a
  stellar companion whatever its period. Dropped.
- `near a binary`: a neighbour within one pixel carries any binary flag.
  Kept, flagged: the dip may be the neighbour's.
- `other companion sign`: an orbit or eclipse at another period, or a high
  RUWE. Kept: a planet can orbit one star of a wide pair.
- `nothing known`: kept.

Gaia not knowing a star is not evidence that it is single: the eclipse and
orbit tables cover a small part of the sky's binaries (Gaia DR3 documentation,
chapters 10 and 11).

    python -m tesstransit.gaiabin --csv survivors.csv --out gaiabin.json
"""

from __future__ import annotations

import argparse
import csv
import io
import json
import math
import time
import urllib.parse
import urllib.request
from pathlib import Path
from typing import Any

GAIA_TAP = "https://gea.esac.esa.int/tap-server/tap/sync"
GAIA_TAP_ASYNC = "https://gea.esac.esa.int/tap-server/tap/async"
MAST = "https://mast.stsci.edu/api/v0/invoke"
UA = {"User-Agent": "tesstransit"}

PERIOD_TOL = 0.01  # Gaia periods from sparse sampling: 1%
HARMONICS = (0.5, 1.0, 2.0)
RV_AMP_KMS = 20.0
NEAR_ARCSEC = 21.0  # one TESS pixel
NEAR_DMAG = 3.0
RUWE_MAX = 1.4
DROP = ("binary at this period", "velocity varies")


def _post(url: str, data: dict[str, str], tries: int = 6) -> str:
    body = urllib.parse.urlencode(data).encode()
    err: OSError | None = None
    for i in range(tries):
        try:
            req = urllib.request.Request(url, data=body, headers=UA)
            with urllib.request.urlopen(req, timeout=120) as fh:
                return fh.read().decode()
        except OSError as e:  # URLError/HTTPError: the archive answers 503 now and then
            err = e
            time.sleep(15 * (i + 1))
    raise RuntimeError(f"{url}: {err}")


def _get(url: str, tries: int = 6) -> str:
    err: OSError | None = None
    for i in range(tries):
        try:
            with urllib.request.urlopen(
                urllib.request.Request(url, headers=UA), timeout=120
            ) as fh:
                return fh.read().decode()
        except OSError as e:
            err = e
            time.sleep(5 * (i + 1))
    raise RuntimeError(f"{url}: {err}")


_sync_ok = [True]


def _tap_async(query: str, wait_s: float = 900) -> str:
    """The same query as an asynchronous job. The archive's synchronous
    endpoint can answer 503 to every query for an hour (measured 2026-12-25)
    while the asynchronous one still takes jobs."""
    body = urllib.parse.urlencode(
        {
            "REQUEST": "doQuery",
            "LANG": "ADQL",
            "FORMAT": "csv",
            "PHASE": "RUN",
            "QUERY": query,
        }
    ).encode()
    req = urllib.request.Request(GAIA_TAP_ASYNC, data=body, headers=UA)
    with urllib.request.urlopen(req, timeout=120) as fh:
        job = fh.geturl()  # urllib follows the 303 to the job
    t_end = time.monotonic() + wait_s
    while time.monotonic() < t_end:
        phase = _get(f"{job}/phase").strip()
        if phase == "COMPLETED":
            return _get(f"{job}/results/result")
        if phase in ("ERROR", "ABORTED"):
            raise RuntimeError(f"{job}: {phase}: {_get(f'{job}/error')[:300]}")
        time.sleep(3)
    raise RuntimeError(f"{job}: not finished after {wait_s:.0f} s")


def tap(query: str) -> list[dict[str, str]]:
    data = {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": query}
    text = None
    if _sync_ok[0]:
        try:
            text = _post(GAIA_TAP, data, tries=2)
        except RuntimeError:
            _sync_ok[0] = False  # stay on async for the rest of the process
    if text is None:
        text = _tap_async(query)
    return list(csv.DictReader(io.StringIO(text)))


MAST_BATCH = 500


def mast_tic(tics: list[int], columns: str, tries: int = 12) -> list[dict[str, Any]]:
    """TIC rows for these ids from MAST, MAST_BATCH ids per request.

    MAST answers a request it has not finished with `status: EXECUTING` and
    no `data`; the client asks again. Read as a finished answer, that is a
    KeyError on 'data' (it failed the first fleet run's Funnel, 2026-12-25)."""
    out: list[dict[str, Any]] = []
    for i in range(0, len(tics), MAST_BATCH):
        req = {
            "service": "Mast.Catalogs.Filtered.Tic",
            "format": "json",
            "pagesize": MAST_BATCH,
            "params": {
                "columns": columns,
                "filters": [
                    {
                        "paramName": "ID",
                        "values": [str(t) for t in tics[i : i + MAST_BATCH]],
                    }
                ],
            },
        }
        for k in range(tries):
            ans = json.loads(_post(MAST, {"request": json.dumps(req)}))
            if ans.get("status") == "COMPLETE" and "data" in ans:
                out.extend(ans["data"])
                break
            if ans.get("status") not in (None, "EXECUTING"):
                raise RuntimeError(
                    f"MAST TIC query: {ans.get('status')}: {ans.get('msg')}"
                )
            time.sleep(5 * (k + 1))
        else:
            raise RuntimeError(f"MAST TIC query not finished after {tries} tries")
    return out


def gaia_ids(tics: list[int]) -> dict[int, int]:
    """TIC -> Gaia DR2 source id, from the TIC (v8 is built on DR2). DR2 and
    DR3 ids agree for almost every star; `run` maps the rest (`dr3_ids`)."""
    rows = mast_tic(tics, "ID,GAIA")
    return {int(r["ID"]): int(r["GAIA"]) for r in rows if r.get("GAIA")}


def _f(v: str | None) -> float | None:
    try:
        return float(v) if v not in (None, "") else None
    except ValueError:
        return None


BATCH = 50  # ids per query: the archive answers 503 more often to long lists


def fetch(sources: list[int]) -> dict[int, dict[str, Any]]:
    """Every flag this module reads, for each Gaia source."""
    out: dict[int, dict[str, Any]] = {}
    for i in range(0, len(sources), BATCH):
        out.update(_fetch(sources[i : i + BATCH]))
    return out


def _fetch(sources: list[int]) -> dict[int, dict[str, Any]]:
    ids = ",".join(str(s) for s in sources)
    out: dict[int, dict[str, Any]] = {
        s: {"source_id": s, "eclipse_periods": [], "orbits": []} for s in sources
    }
    for r in tap(
        "select source_id, ra, dec, phot_g_mean_mag, ruwe, rv_chisq_pvalue, "
        "rv_renormalised_gof, rv_nb_transits, rv_amplitude_robust, non_single_star "
        f"from gaiadr3.gaia_source where source_id in ({ids})"
    ):
        out[int(r["source_id"])].update(
            {k: _f(v) for k, v in r.items() if k != "source_id"}
        )
    for r in tap(
        "select source_id, frequency from gaiadr3.vari_eclipsing_binary "
        f"where source_id in ({ids})"
    ):
        fr = _f(r["frequency"])
        if fr:
            out[int(r["source_id"])]["eclipse_periods"].append(1 / fr)
    for r in tap(
        "select source_id, nss_solution_type, period from gaiadr3.nss_two_body_orbit "
        f"where source_id in ({ids})"
    ):
        out[int(r["source_id"])]["orbits"].append(
            {"type": r["nss_solution_type"], "period": _f(r["period"])}
        )
    for r in tap(
        "select source_id, best_class_name from gaiadr3.vari_classifier_result "
        f"where source_id in ({ids})"
    ):
        out[int(r["source_id"])]["class"] = r["best_class_name"]
    return out


NEAR_BATCH = 25  # circles per query


def neighbours(srcs: list[dict[str, Any]]) -> dict[int, list[int] | None]:
    """Gaia sources within one TESS pixel and NEAR_DMAG of each target.

    One query per NEAR_BATCH targets (an OR of circles): one query per star
    drew 503s from the archive within a few dozen. A batch that still fails
    gives None for its targets, reported as "neighbours not checked", never as
    no neighbours.
    """
    srcs = [
        s
        for s in srcs
        if s.get("ra") is not None and s.get("phot_g_mean_mag") is not None
    ]
    out: dict[int, list[int] | None] = {}
    r_deg = NEAR_ARCSEC / 3600
    for i in range(0, len(srcs), NEAR_BATCH):
        part = srcs[i : i + NEAR_BATCH]
        where = " or ".join(
            f"1 = contains(point('ICRS', ra, dec), circle('ICRS', {s['ra']}, {s['dec']}, {r_deg}))"
            for s in part
        )
        g_max = max(s["phot_g_mean_mag"] for s in part) + NEAR_DMAG
        try:
            rows = tap(
                "select source_id, ra, dec, phot_g_mean_mag from gaiadr3.gaia_source "
                f"where ({where}) and phot_g_mean_mag < {g_max}"
            )
        except RuntimeError:
            out.update({s["source_id"]: None for s in part})
            continue
        for s in part:
            cosd = math.cos(math.radians(s["dec"]))
            out[s["source_id"]] = [
                int(r["source_id"])
                for r in rows
                if int(r["source_id"]) != s["source_id"]
                and (_f(r["phot_g_mean_mag"]) or 99) < s["phot_g_mean_mag"] + NEAR_DMAG
                and math.hypot(
                    ((_f(r["ra"]) or 0) - s["ra"]) * cosd,
                    (_f(r["dec"]) or 0) - s["dec"],
                )
                <= r_deg
            ]
    return out


def matches(p_signal: float, p_gaia: float | None, tol: float = PERIOD_TOL) -> bool:
    if not p_gaia or p_gaia <= 0:
        return False
    return any(abs(p_gaia * k / p_signal - 1) <= tol for k in HARMONICS)


def rv_varies(g: dict[str, Any]) -> bool:
    """Katz et al. (2023) variability test, plus an amplitude no planet gives."""
    p, gof, n = (
        g.get(k) for k in ("rv_chisq_pvalue", "rv_renormalised_gof", "rv_nb_transits")
    )
    amp = g.get("rv_amplitude_robust")
    return (
        p is not None
        and gof is not None
        and n is not None
        and amp is not None
        and p <= 0.01
        and gof > 4
        and n >= 10
        and amp > RV_AMP_KMS
    )


def periods(g: dict[str, Any]) -> list[tuple[str, float]]:
    out = [("eclipse", p) for p in g.get("eclipse_periods", [])]
    out += [(o["type"], o["period"]) for o in g.get("orbits", []) if o.get("period")]
    return out


def flagged(g: dict[str, Any]) -> list[str]:
    """Every sign of a companion Gaia shows, whatever the period."""
    why = [f"{kind} {p:.4f} d" for kind, p in periods(g)]
    if rv_varies(g):
        why.append(f"velocity varies by {g['rv_amplitude_robust']:.0f} km/s")
    if g.get("class") in ("ECL", "RS"):
        why.append(f"classified {g['class']}")
    if (g.get("non_single_star") or 0) > 0:
        why.append("non_single_star")
    if (g.get("ruwe") or 0) > RUWE_MAX:
        why.append(f"RUWE {g['ruwe']:.1f}")
    return why


def judge(
    p_signal: float,
    g: dict[str, Any] | None,
    near: list[dict[str, Any]] | None = (),
) -> dict[str, Any]:
    """The verdict for one signal, and the evidence for it. `near` None means
    the neighbours could not be looked up, which the evidence says."""
    if g is None:
        return {"verdict": "not in Gaia", "evidence": []}
    if near is None:
        v = judge(p_signal, g, [])
        return {**v, "evidence": [*v["evidence"], "neighbours not checked"]}
    hit = [f"{kind} {p:.4f} d" for kind, p in periods(g) if matches(p_signal, p)]
    if hit:
        return {"verdict": "binary at this period", "evidence": hit}
    if rv_varies(g):
        return {
            "verdict": "velocity varies",
            "evidence": [
                f"{g['rv_amplitude_robust']:.0f} km/s over {int(g['rv_nb_transits'])} visits"
            ],
        }
    nb = [(n["source_id"], flagged(n)) for n in near]
    nb = [f"Gaia DR3 {s}: {', '.join(w)}" for s, w in nb if w]
    if nb:
        return {"verdict": "near a binary", "evidence": nb}
    own = flagged(g)
    if own:
        return {"verdict": "other companion sign", "evidence": own}
    return {"verdict": "nothing known", "evidence": []}


def dr3_ids(dr2: list[int]) -> dict[int, int]:
    """DR2 -> DR3 for sources whose id changed: the closest DR3 match in
    `dr2_neighbourhood` (Torra et al. 2021), by distance then magnitude."""
    ids = ",".join(str(s) for s in dr2)
    best: dict[int, tuple[float, float, int]] = {}
    for r in tap(
        "select dr2_source_id, dr3_source_id, angular_distance, magnitude_difference "
        f"from gaiadr3.dr2_neighbourhood where dr2_source_id in ({ids})"
    ):
        k = (
            _f(r["angular_distance"]) or 0.0,
            abs(_f(r["magnitude_difference"]) or 0.0),
        )
        d2 = int(r["dr2_source_id"])
        if d2 not in best or k < best[d2][:2]:
            best[d2] = (*k, int(r["dr3_source_id"]))
    return {d2: v[2] for d2, v in best.items()}


def run(stars: list[tuple[int, float]]) -> list[dict[str, Any]]:
    ids = gaia_ids([t for t, _ in stars])
    info = fetch(sorted(set(ids.values())))
    moved = [s for s, g in info.items() if g.get("ra") is None]
    if moved:
        remap = dr3_ids(moved)
        ids = {t: remap.get(s, s) for t, s in ids.items()}
        info = {k: v for k, v in info.items() if k not in moved}
        info.update(fetch(sorted(set(remap.values()))) if remap else {})
    near_ids = neighbours(list(info.values()))
    flat = sorted({n for v in near_ids.values() if v for n in v})
    near_info = fetch(flat) if flat else {}
    out = []
    for tic, p in stars:
        s = ids.get(tic)
        g = info.get(s) if s is not None else None
        if g is not None and g.get("ra") is None:
            g = None  # the DR2 id is not a DR3 source
        nid = near_ids.get(s, []) if s is not None else []
        near = None if nid is None else [near_info[n] for n in nid if n in near_info]
        out.append(
            {"tic_id": tic, "period_days": p, "gaia_dr3": s, **judge(p, g, near)}
        )
    return out


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=(__doc__ or "").split("\n\n")[0])
    ap.add_argument(
        "--csv",
        type=Path,
        required=True,
        help="columns tic (or tic_id) and P (or period_days)",
    )
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args(argv)
    with a.csv.open() as fh:
        rows = list(csv.DictReader(fh))
    stars = [
        (int(r.get("tic") or r["tic_id"]), float(r.get("P") or r["period_days"]))
        for r in rows
    ]
    res = run(stars)
    a.out.write_text(json.dumps(res, indent=1) + "\n")
    for r in res:
        print(
            f"TIC {r['tic_id']:>11} {r['period_days']:9.5f} d  {r['verdict']:24} {'; '.join(r['evidence'])}"
        )
    kept = sum(r["verdict"] not in DROP for r in res)
    print(f"{kept} of {len(res)} kept")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
