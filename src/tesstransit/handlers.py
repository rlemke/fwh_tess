"""Facetwork handlers for the ``tess`` facets.

Each handler is a thin step over the same code the command-line tools run, so
a workflow run and a CLI run over the same inputs produce the same files. The
split is the one the CLIs already had internally:

1. ``tess.source.TCETable`` / ``tess.source.Targets`` -- a sector's SPOC TCE
   table and the stars it observed at 2-minute cadence.
2. ``tess.Plan`` -- choose the stars (every TOI star, or a TCE/no-TCE sample)
   and cut them into chunks.
3. ``tess.SearchChunk`` -- search one chunk; the fan-out runs these.
4. ``tess.MatchSector`` -- gather the chunks into ``results.jsonl`` and run the
   CLI's matcher over it (``--reuse``), which writes the run directory.
5. ``tess.BuildSite`` -- the results page over finished run directories,
   including the stitched and two-year stitched sections.

The checks on a finished run are one step each, over the CLI tools that made
them: ``tess.check.Inject`` (injection-recovery, ``inject.py``),
``tess.check.Vet`` (shape tests, ``vet.py``) and ``tess.check.Timing``
(transit timing, ``ttv.py``). Each localizes its inputs, runs the CLI's
``main`` and uploads what it wrote, so the files are the CLI's own.

The stricter cut (``tesstransit.cut``) on a sector's unclaimed signals:
``tess.cut.Plan`` (each star's strongest signal, in chunks),
``tess.cut.CheckChunk`` (the light-curve tests, per chunk) and
``tess.cut.Funnel`` (TIC, Gaia DR3 and the cut, one CSV row per star).

The stitched search (``tesstransit.multisector``) has the same shape:
``tess.source.StitchTCETable`` (SPOC's multi-sector table), ``tess.stitch.Plan``
(eligible stars, the sample, chunks), ``tess.stitch.SearchChunk`` (each star
fetched once and searched as observed AND upside down) and
``tess.stitch.Match`` (one run directory per pass, as the CLI writes them).

⚠️ Paths may be local or ``s3://``. Work happens on local scratch; inputs are
localized and outputs uploaded, so no step depends on a disk another host
cannot see. A chunk's results are rewritten whole by every attempt, so a
re-run (at-least-once delivery) replaces rather than duplicates them.
"""

from __future__ import annotations

import contextlib
import io
import json
import os
import re
import shutil
import tempfile
import time
import urllib.request
from collections.abc import Callable, Iterator
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import replace
from pathlib import Path
from typing import Any

from . import _lightcurve as lc
from . import _manifest as mf
from . import _match as mt
from . import _search as sr

TCE_INDEX = "https://archive.stsci.edu/missions/tess/catalogs/tce/"
RUN_FILES = ("results.jsonl", "matches.csv", "tois.csv", "summary.json")


def _say(params: dict[str, Any]) -> Callable[..., None]:
    cb = params.get("_step_log")
    return cb if callable(cb) else (lambda *a, **k: None)


def _store() -> Any:
    from facetwork.domains.storage import domain_storage

    return domain_storage("tess")


def _remote(path: str) -> bool:
    from facetwork.domains.storage import is_remote

    return is_remote(path)


def _join(base: str, *parts: str) -> str:
    return "/".join([base.rstrip("/"), *parts])


def _read(path: str) -> str:
    return _store().read_text(path)


def _write(path: str, body: str) -> None:
    _store().write_text(path, body)


def _exists(path: str) -> bool:
    return _store().exists(path)


@contextlib.contextmanager
def _scratch() -> Iterator[Path]:
    root = os.environ.get("FW_LOCAL_SCRATCH") or None
    d = Path(tempfile.mkdtemp(prefix="fw-tess-", dir=root))
    try:
        yield d
    finally:
        shutil.rmtree(d, ignore_errors=True)


def _pull(path: str, into: Path) -> Path:
    """A local copy of one file: the path itself when local."""
    if not _remote(path):
        return Path(path)
    local = into / Path(path).name
    local.write_bytes(_store().read_bytes(path))
    return local


def _pull_run(run_dir: str, into: Path) -> Path:
    """A local copy of a run directory (just the files the next step reads)."""
    if not _remote(run_dir):
        return Path(run_dir)
    local = into / Path(run_dir.rstrip("/")).name
    local.mkdir(parents=True, exist_ok=True)
    for name in RUN_FILES:
        src = _join(run_dir, name)
        if _exists(src):
            (local / name).write_bytes(_store().read_bytes(src))
    return local


def _push_dir(local: Path, dest: str) -> None:
    if not _remote(dest) and Path(dest).resolve() == local.resolve():
        return
    for f in local.iterdir():
        if f.is_file():
            _store().write_bytes(_join(dest, f.name), f.read_bytes())


def _cfg(
    prewhiten: bool, invert: bool = False, overrides: list[str] | None = None
) -> sr.SearchConfig:
    # Same rule as the CLIs: pre-whitening is on unless switched off; `invert`
    # is `pilot --invert` and `overrides` its `--set FIELD=VALUE`.
    cfg = sr.SearchConfig(
        prewhiten_max_period_days=1.5 if prewhiten else 0.0, invert_flux=invert
    )
    cfg = cfg.override([str(p) for p in overrides or []])
    cfg.validate()
    return cfg


def _beating(params: dict[str, Any], fn: Callable[[], Any], what: str) -> Any:
    """Run ``fn`` (a CLI ``main``) while heartbeating once a minute.

    The CLIs' process pools give no hook to beat from, and a check over a few
    hundred stars runs longer than a lease, so the CLI runs on a thread and the
    step beats beside it. A cancelled run stops the beats, not the pool: the
    pool finishes its current stars and the step then fails as cancelled.
    """
    import threading

    ctx = _ctx(params)
    box: dict[str, Any] = {}

    def target() -> None:
        try:
            box["value"] = fn()
        except BaseException as exc:  # noqa: BLE001 - re-raised on the step's thread
            box["error"] = exc

    t = threading.Thread(target=target, name=f"tess-{what}", daemon=True)
    t0 = time.time()
    t.start()
    while t.is_alive():
        t.join(timeout=60)
        if t.is_alive() and ctx is not None:
            ctx.raise_if_cancelled()
            ctx.heartbeat(progress_message=f"{what}: {time.time() - t0:.0f}s")
    if "error" in box:
        raise box["error"]
    return box.get("value")


def _manifests(lc_dir: str, sectors: list[int], into: Path) -> Path:
    """A local light-curve dir holding the named sectors' manifests.

    The CLIs read ``manifest-sNNNN.json`` from their ``--workdir`` and fetch
    light curves into it, so it must be local scratch even when the manifests
    live in the object store."""
    into.mkdir(parents=True, exist_ok=True)
    for s in sectors:
        src = _join(lc_dir, _manifest_name(s))
        if not _exists(src):
            raise FileNotFoundError(f"no manifest for sector {s} at {src}")
        (into / _manifest_name(s)).write_text(_read(src))
    return into


def _count(params: dict[str, Any], key: str, default: int) -> int:
    # Not `int(params.get(key) or default)`: 0 is a real count (a no-TCE-only
    # control has n_tce = 0), and `or` turned it into the default.
    v = params.get(key)
    return default if v is None or v == "" else int(v)


def _run_dir(work_dir: str, sector: int, kind: str, label: str) -> str:
    return _join(work_dir, f"s{sector}-{kind}" + (f"-{label}" if label else ""))


def _manifest_name(sector: int) -> str:
    return f"manifest-s{sector:04d}.json"


def _fetch(url: str, timeout: int = 300) -> bytes:
    req = urllib.request.Request(url, headers={"User-Agent": "facetwork-tess/0.1"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.read()


# ---------------------------------------------------------------------------
# sources
# ---------------------------------------------------------------------------


def tce_url(sector: int, index_html: str, last: int | None = None) -> str:
    """The single-sector DV TCE table for ``sector`` from MAST's directory page.

    ⚠️ The file name carries a processing stamp (``tess<stamp>-s0001-s0001``)
    that cannot be derived, so it is read from the listing. If SPOC ever
    reprocesses a sector there are two; the newest stamp wins, and which one
    was used is returned with the table.
    """
    last = sector if last is None else last
    pat = re.compile(rf'href="(tess(\d+)-s{sector:04d}-s{last:04d}_dvr-tcestats\.csv)"')
    found = sorted(pat.findall(index_html), key=lambda m: m[1])
    if not found:
        what = (f"single-sector TCE table for sector {sector}" if last == sector
                else f"multi-sector TCE table for sectors {sector}-{last}")  # fmt: skip
        raise ValueError(f"no {what} at {TCE_INDEX}")
    return TCE_INDEX + found[-1][0]


def handle_tce_table(params: dict[str, Any]) -> dict[str, Any]:
    say = _say(params)
    sector = int(params["sector"])
    dest = _join(str(params["dest_dir"]), f"s{sector:04d}_tcestats.csv")
    url = tce_url(sector, _fetch(TCE_INDEX).decode())
    marker = dest + ".url"
    # A stamped TCE table never changes; a new stamp is a new URL.
    if _exists(dest) and _exists(marker) and _read(marker).strip() == url:
        say(f"sector {sector}: TCE table current ({url})")
    else:
        say(f"sector {sector}: fetching {url}")
        _write(dest, _fetch(url).decode())
        _write(marker, url + "\n")
    n = len(mt.parse_tce_csv(_read(dest)))
    return {"path": dest, "url": url, "tces": n}


def handle_targets(params: dict[str, Any]) -> dict[str, Any]:
    say = _say(params)
    sector = int(params["sector"])
    dest = _join(str(params["dest_dir"]), _manifest_name(sector))
    if _exists(dest):
        targets = mf.parse(_read(dest), sector, dest)
    else:
        t0 = time.time()
        targets = mf.list_sector(lc.s3_client(), sector)
        _write(dest, mf.dumps(sector, targets))
        say(
            f"sector {sector}: listed {len(targets):,} light curves ({time.time() - t0:.0f}s)"
        )
    return {"path": dest, "stars": len(targets)}


def handle_ffi_targets(params: dict[str, Any]) -> dict[str, Any]:
    """A sector's TESS-SPOC full-frame-image stars and SPOC's FFI TCEs.

    Writes ``manifest-sNNNN.json`` (FFI light curves of stars WITHOUT a
    2-minute one when ``exclude_path`` names the 2-minute manifest) and
    ``sNNNN_ffi_tcestats.csv`` (read from the per-star DV XML reports, since
    SPOC publishes no FFI TCE table) into ``dest_dir``. Listed once, then kept.

    ⚠️ ``dest_dir`` must not be where the 2-minute manifests live: both use
    the same file name, and a search reads whichever it finds.
    ⚠️ A DV report that cannot be read fails the step rather than writing a
    TCE table with stars missing from it.
    """
    from . import ffi

    say = _say(params)
    sector = int(params["sector"])
    dest_dir = str(params["dest_dir"])
    exclude_path = str(params.get("exclude_path") or "")
    dest = _join(dest_dir, _manifest_name(sector))
    tce_dest = _join(dest_dir, f"s{sector:04d}_ffi_tcestats.csv")
    summary_path = _join(dest_dir, f"ffi-s{sector:04d}-summary.json")
    if exclude_path and exclude_path == dest:
        raise ValueError("exclude_path is the FFI manifest itself")
    if sector < 36:
        say(f"sector {sector}: SPOC ran no FFI planet search before sector 36; "
            "the TCE table will be empty", level="warning")  # fmt: skip
    if not (_exists(dest) and _exists(tce_dest) and _exists(summary_path)):

        def build() -> tuple[
            dict[int, str], dict[int, str], list[dict[str, Any]], dict[int, str]
        ]:
            client = lc.s3_client()
            lcs, dvr = ffi.list_sector(client, sector)
            rows, failed = ffi.fetch_tces(client, dvr, sector, 32)
            return lcs, dvr, rows, failed

        t0 = time.time()
        lcs, dvr, rows, failed = _beating(params, build, f"FFI listing s{sector}")
        if failed:
            first = next(iter(failed.items()))
            raise RuntimeError(
                f"sector {sector}: {len(failed)} DV report(s) unreadable, e.g. TIC "
                f"{first[0]}: {first[1]}"
            )
        excluded: set[int] = set()
        if exclude_path:
            excluded = set(mf.parse(_read(exclude_path), sector, exclude_path))
        keep = {t: k for t, k in lcs.items() if t not in excluded}
        in_keep = sum(r["ticid"] in keep for r in rows)
        note = (
            f"{len(rows)} TCEs on {len(dvr)} stars; {in_keep} on stars in the manifest"
        )
        _write(tce_dest, ffi.tce_csv(rows, sector, note))
        _write(dest, mf.dumps(sector, keep))
        _write(summary_path, json.dumps({
            "sector": sector,
            "ffi_light_curves": len(lcs),
            "with_2min_light_curve": len(set(lcs) & excluded),
            "in_manifest": len(keep),
            "stars_with_tce": len(dvr),
            "tces": len(rows),
            "tces_in_manifest": in_keep,
            "exclude_path": exclude_path,
            "seconds": round(time.time() - t0),
        }, indent=2))  # fmt: skip
        say(f"sector {sector}: {len(keep):,} FFI stars, {in_keep} TCEs on them "
            f"({time.time() - t0:.0f}s)")  # fmt: skip
    summary = json.loads(_read(summary_path))
    return {
        "path": dest,
        "tce_path": tce_dest,
        "summary_path": summary_path,
        "stars": int(summary["in_manifest"]),
        "tces": int(summary["tces_in_manifest"]),
    }


# ---------------------------------------------------------------------------
# plan -> search -> match
# ---------------------------------------------------------------------------


def handle_plan(params: dict[str, Any]) -> dict[str, Any]:
    from . import pilot, planets

    say = _say(params)
    sector = int(params["sector"])
    kind = str(params["kind"])
    size = int(params.get("chunk_size") or 50)
    if size < 1:
        raise ValueError("chunk_size must be at least 1")
    run_dir = _run_dir(
        str(params["work_dir"]), sector, kind, str(params.get("label") or "")
    )
    targets = mf.parse(
        _read(str(params["targets_path"])), sector, str(params["targets_path"])
    )
    tces = mt.parse_tce_csv(_read(str(params["tce_path"])))

    jobs: list[dict[str, Any]]
    if kind == "planets":
        sel = planets.select(sector, targets, tces, _read(str(params["toi_path"])))
        jobs = [
            {
                "tic_id": tic,
                "key": targets[tic],
                "forced": planets.forced_ephemerides(ts),
            }
            for tic, ts in sorted(sel.by_star.items())
        ]
        say(
            f"sector {sector}: {len(sel.all_tois)} TOIs list it, {len(jobs)} stars observed"
        )
    elif kind == "sample":
        with _scratch() as tmp:
            held = [
                _pull_run(str(r), tmp / f"h{i}")
                for i, r in enumerate(params.get("holdout_of") or [])
            ]
            exclude = pilot.stars_of(held)
        tce_stars, quiet, unobserved = pilot.select_sample(
            tces, targets, _count(params, "n_tce", 60), _count(params, "n_quiet", 40),
            int(params.get("seed") or 1), exclude,
        )  # fmt: skip
        jobs = [
            {"tic_id": t, "key": targets[t], "forced": []} for t in tce_stars + quiet
        ]
        say(f"sector {sector}: {len(tce_stars)} TCE stars + {len(quiet)} no-TCE; "
            f"{len(unobserved)} TCE stars with no light curve in the manifest")  # fmt: skip
    else:
        raise ValueError(f"kind must be 'planets' or 'sample', got {kind!r}")

    chunks = []
    for i in range(0, len(jobs), size):
        path = _join(run_dir, "chunks", f"c{i // size:04d}.json")
        _write(path, json.dumps({"sector": sector, "jobs": jobs[i : i + size]}))
        chunks.append(path)
    return {"chunks": chunks, "stars": len(jobs), "run_dir": run_dir}


def search_jobs(
    sector: int,
    jobs: list[dict[str, Any]],
    cfg: sr.SearchConfig,
    workdir: Path,
    workers: int,
) -> list[dict[str, Any]]:
    """Search each job's star (forcing its ephemerides), as the CLIs do."""
    from .pilot import _search_one

    def args(j: dict[str, Any]) -> tuple[Any, ...]:
        forced = [tuple(e) for e in j["forced"]] or None
        return (j["tic_id"], sector, j["key"], str(workdir), False, cfg, forced)

    if workers <= 1:
        return [_search_one(*args(j)) for j in jobs]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        futs = [pool.submit(_search_one, *args(j)) for j in jobs]
        return [f.result() for f in as_completed(futs)]


def handle_search_chunk(params: dict[str, Any]) -> dict[str, Any]:
    say = _say(params)
    chunk_path = str(params["chunk_path"])
    chunk = json.loads(_read(chunk_path))
    cfg = _cfg(
        bool(params.get("prewhiten", True)),
        bool(params.get("invert", False)),
        list(params.get("set") or []),
    )
    t0 = time.time()
    with _scratch() as tmp:
        records = search_jobs(
            int(chunk["sector"]),
            chunk["jobs"],
            cfg,
            tmp,
            int(params.get("workers") or 4),
        )
    records.sort(key=lambda r: r["tic_id"])
    dest = chunk_path.replace("/chunks/", "/parts/").removesuffix(".json") + ".jsonl"
    _write(dest, "".join(json.dumps(r) + "\n" for r in records))
    failed = [r for r in records if not r["ok"]]
    for r in failed:
        # ⚠️ Not a debug line: a failed star is missing from every result built on it.
        say(f"TIC {r['tic_id']} failed: {r['error']}", level="warning")
    say(f"{len(records)} stars in {time.time() - t0:.0f}s, {len(failed)} failed")
    return {"results_path": dest, "searched": len(records), "failed": len(failed)}


def handle_match_sector(params: dict[str, Any]) -> dict[str, Any]:
    from . import pilot, planets

    say = _say(params)
    sector = int(params["sector"])
    kind = str(params["kind"])
    run_dir = str(params["run_dir"])
    parts = [str(p) for p in params["results_paths"]]
    # A full-frame sector is ~3,000 parts and ~150,000 stars: reading and
    # matching them outlasts the 16-minute lease, so both run beside a heartbeat.
    # Without one the step was claimed four times over 64 minutes (S62,
    # 2026-12-28), each claim starting the merge again.
    records = _beating(
        params,
        lambda: [json.loads(ln) for p in parts for ln in _read(p).splitlines() if ln],
        f"read s{sector} {kind}: {len(parts)} parts",
    )
    records.sort(key=lambda r: r["tic_id"])
    if len({r["tic_id"] for r in records}) != len(records):
        raise ValueError(f"sector {sector} {kind}: a star appears in two chunks")

    with _scratch() as tmp:
        out = tmp / "run"
        out.mkdir()
        (out / "results.jsonl").write_text(
            "".join(json.dumps(r) + "\n" for r in records)
        )
        lcdir = tmp / "lc"
        lcdir.mkdir()
        shutil.copy(
            _pull(str(params["targets_path"]), tmp), lcdir / _manifest_name(sector)
        )
        argv = [
            "--sector", str(sector),
            "--tce-csv", str(_pull(str(params["tce_path"]), tmp)),
            "--toi-csv", str(_pull(str(params["toi_path"]), tmp)),
            "--workdir", str(lcdir), "--out", str(out), "--reuse",
        ]  # fmt: skip
        if not params.get("prewhiten", True):
            argv.append("--no-prewhiten")
        for pair in params.get("set") or []:
            argv += ["--set", str(pair)]
        if kind == "planets":
            if params.get("invert"):
                # planets.main has no --invert: an upside-down planet search
                # measures nothing the sample's control does not.
                raise ValueError("invert applies to kind 'sample' only")
            main = planets.main
        elif kind == "sample":
            main = pilot.main
            argv += ["--n-tce", str(_count(params, "n_tce", 60)),
                     "--n-quiet", str(_count(params, "n_quiet", 40)),
                     "--seed", str(int(params.get("seed") or 1))]  # fmt: skip
            if params.get("invert"):
                argv.append("--invert")
            for i, r in enumerate(params.get("holdout_of") or []):
                argv += ["--holdout-of", str(_pull_run(str(r), tmp / f"h{i}"))]
        else:
            raise ValueError(f"kind must be 'planets' or 'sample', got {kind!r}")
        with contextlib.redirect_stdout(io.StringIO()):
            rc = _beating(params, lambda: main(argv), f"match s{sector} {kind}")
        if rc:
            raise RuntimeError(f"sector {sector} {kind}: matcher exited {rc}")
        summary = json.loads((out / "summary.json").read_text())
        _push_dir(out, run_dir)

    failed = summary.get("failed") or summary.get("sample", {}).get("failed") or {}
    if kind == "planets":
        g = summary["outcomes"]["planet_like"]["tce_backed"]
        found = sum(v for k, v in g.items() if k.startswith("recovered"))
        say(
            f"sector {sector}: {found} of {sum(g.values())} planets SPOC detected found again"
        )
        site_arg = f"{sector}={run_dir}"
    else:
        g = summary["tce_group"]
        found = g.get("recovered", 0) + g.get("recovered_alias", 0)
        say(f"sector {sector}: {found} sample TCEs found again")
        site_arg = f"{sector}={params.get('sample_label') or 'Sample'}={run_dir}"
    if failed:
        say(f"sector {sector} {kind}: {len(failed)} star(s) failed", level="warning")
    return {
        "run_dir": run_dir,
        "summary_path": _join(run_dir, "summary.json"),
        "stars": len(records),
        "failed": len(failed),
        "found": found,
        "site_arg": site_arg,
    }


# ---------------------------------------------------------------------------
# stitched (multi-sector) search: plan -> search both passes -> match
# ---------------------------------------------------------------------------


def _ctx(params: dict[str, Any]) -> Any:
    try:
        from facetwork.runtime.handler_context import HandlerContext
    except ImportError:  # outside a runner (tests, a bare checkout)
        return None
    return HandlerContext.from_payload(params)


def _sectors(params: dict[str, Any]) -> list[int]:
    from .multisector import parse_sectors

    raw = params["sectors"]
    return parse_sectors(raw) if isinstance(raw, str) else sorted(int(s) for s in raw)


def handle_stitch_tce_table(params: dict[str, Any]) -> dict[str, Any]:
    """SPOC's multi-sector DV table covering ``sectors`` (first to last).

    ⚠️ The table is SPOC's search over first..last, every sector in between
    included; for alternate years that is wider than the stitch, which is
    the reference the CLI runs used too."""
    say = _say(params)
    secs = _sectors(params)
    first, last = secs[0], secs[-1]
    dest = _join(str(params["dest_dir"]), f"s{first:04d}-s{last:04d}_tcestats.csv")
    url = tce_url(first, _fetch(TCE_INDEX).decode(), last=last)
    marker = dest + ".url"
    if _exists(dest) and _exists(marker) and _read(marker).strip() == url:
        say(f"sectors {first}-{last}: TCE table current ({url})")
    else:
        say(f"sectors {first}-{last}: fetching {url}")
        _write(dest, _fetch(url).decode())
        _write(marker, url + "\n")
    return {"path": dest, "url": url, "tces": len(mt.parse_tce_csv(_read(dest)))}


def handle_stitch_plan(params: dict[str, Any]) -> dict[str, Any]:
    """Eligible stars, the sample, chunks, and ``plan.json`` for Match."""
    from . import multisector as ms
    from .pilot import stars_of

    say = _say(params)
    secs = _sectors(params)
    size = int(params.get("chunk_size") or 6)
    if size < 1:
        raise ValueError("chunk_size must be at least 1")
    min_sectors = int(params.get("min_sectors") or 18)
    label = str(params["label"])
    if not re.fullmatch(r"[A-Za-z0-9_.-]+", label):
        raise ValueError(f"label must be a plain name, got {label!r}")
    run_dir = _join(str(params["work_dir"]), label)
    manifests = {}
    for path in params["manifest_paths"]:
        m = re.search(r"manifest-s(\d{4})\.json$", str(path))
        if not m:
            raise ValueError(f"not a sector manifest: {path}")
        sec = int(m.group(1))
        manifests[sec] = mf.parse(_read(str(path)), sec, str(path))
    if sorted(manifests) != secs:
        raise ValueError(f"manifests cover {sorted(manifests)}, sectors are {secs}")
    stars = ms.eligible(manifests, min_sectors)
    tces = mt.parse_tce_csv(_read(str(params["tce_path"])))
    with _scratch() as tmp:
        held = [_pull_run(str(r), tmp / f"h{i}")
                for i, r in enumerate(params.get("holdout_of") or [])]  # fmt: skip
        paired = [_pull_run(str(r), tmp / f"p{i}")
                  for i, r in enumerate(params.get("sample_of") or [])]  # fmt: skip
        given = frozenset(int(t) for t in params.get("stars") or [])
        if given and (held or paired):
            raise ValueError(
                "stars is an explicit sample: no holdout_of or sample_of with it"
            )
        tce_stars, quiet, unobserved, dropped = ms.choose(
            stars, tces, int(params.get("n_tce") or 150),
            int(params.get("n_quiet") or 150), int(params.get("seed") or 1),
            stars_of(held), given or (stars_of(paired) if paired else None),
        )  # fmt: skip
    observed = ms.base_config(sectors=secs).override(list(params.get("set") or []))
    inverted = replace(observed, invert_flux=True)
    inverted.validate()
    sample = tce_stars + quiet
    chunks = []
    for i in range(0, len(sample), size):
        path = _join(run_dir, "chunks", f"c{i // size:04d}.json")
        jobs = [{"tic_id": t, "keys": {str(k): v for k, v in stars[t].items()}}
                for t in sample[i : i + size]]  # fmt: skip
        _write(path, json.dumps({"jobs": jobs}))
        chunks.append(path)
    plan = {
        "label": label,
        "run_dir": run_dir,
        "inverted_run_dir": run_dir + "-inv",
        "tce_path": str(params["tce_path"]),
        "tce_stars": tce_stars,
        "quiet": quiet,
        "bin_minutes": float(params.get("bin_minutes") or 10.0),
        "min_period_days": float(params.get("min_period_days") or 1.0),
        "configs": {"observed": observed.to_dict(), "inverted": inverted.to_dict()},
        "meta": {
            "sectors": secs,
            "min_sectors": min_sectors,
            "eligible_stars": len(stars),
            "bin_minutes": float(params.get("bin_minutes") or 10.0),
            "holdout_of": [str(r) for r in params.get("holdout_of") or []],
            "sample_of": [str(r) for r in params.get("sample_of") or []],
            "sample_of_not_eligible": dropped,
            "stars_given": len(given),
            "tce_stars_not_eligible": len(unobserved),
        },
    }
    plan_path = _join(run_dir, "plan.json")
    _write(plan_path, json.dumps(plan))
    say(f"{len(stars):,} stars with 2-min data in >= {min_sectors} of {len(secs)} sectors; "
        f"sample {len(tce_stars)} TCE + {len(quiet)} quiet in {len(chunks)} chunks")  # fmt: skip
    return {
        "plan_path": plan_path,
        "chunks": chunks,
        "stars": len(sample),
        "eligible": len(stars),
        "run_dir": run_dir,
    }


def _config(d: dict[str, Any]) -> sr.SearchConfig:
    fields = {f for f in sr.SearchConfig.__dataclass_fields__}
    kw = {
        k: (tuple(v) if isinstance(v, list) else v) for k, v in d.items() if k in fields
    }
    cfg = sr.SearchConfig(**kw)
    cfg.validate()
    return cfg


def handle_stitch_search_chunk(params: dict[str, Any]) -> dict[str, Any]:
    """Search one chunk's stars as observed and upside down.

    Each star's light curves are fetched once for both passes. A long step
    (a star is ~15 min per pass on one core), so it heartbeats every minute
    while the pool works and stops early when its run is terminated."""
    from concurrent.futures import FIRST_COMPLETED, wait

    from . import multisector

    search_star_passes = multisector.search_star_passes

    say = _say(params)
    ctx = _ctx(params)
    chunk_path = str(params["chunk_path"])
    run_dir = chunk_path.split("/chunks/")[0]
    plan = json.loads(_read(_join(run_dir, "plan.json")))
    cfgs = [_config(plan["configs"]["observed"]), _config(plan["configs"]["inverted"])]
    jobs = json.loads(_read(chunk_path))["jobs"]
    workers = max(1, int(params.get("workers") or 3))
    t0 = time.time()
    obs: list[dict[str, Any]] = []
    inv: list[dict[str, Any]] = []

    def beat() -> None:
        if ctx is None:
            return
        ctx.raise_if_cancelled()
        ctx.heartbeat(progress_message=f"{len(obs)}/{len(jobs)} stars")

    def args(j: dict[str, Any], tmp: Path) -> tuple[Any, ...]:
        return (int(j["tic_id"]), {int(k): v for k, v in j["keys"].items()}, str(tmp),
                False, cfgs, plan["bin_minutes"], plan["min_period_days"])  # fmt: skip

    with _scratch() as tmp:
        if workers <= 1:
            for j in jobs:
                o, i = search_star_passes(*args(j, tmp))
                obs.append(o)
                inv.append(i)
                beat()
        else:
            with ProcessPoolExecutor(
                max_workers=workers, initializer=multisector.one_thread
            ) as pool:
                pending = {pool.submit(search_star_passes, *args(j, tmp)) for j in jobs}
                try:
                    while pending:
                        done, pending = wait(
                            pending, timeout=60, return_when=FIRST_COMPLETED
                        )
                        for f in done:
                            o, i = f.result()
                            obs.append(o)
                            inv.append(i)
                        beat()
                except BaseException:
                    for f in pending:
                        f.cancel()
                    raise
    name = chunk_path.rsplit("/", 1)[1].removesuffix(".json") + ".jsonl"
    paths = []
    for recs, sub in ((obs, "parts"), (inv, "parts-inv")):
        recs.sort(key=lambda r: r["tic_id"])
        dest = _join(run_dir, sub, name)
        _write(dest, "".join(json.dumps(r) + "\n" for r in recs))
        paths.append(dest)
    failed = [r for r in obs if not r["ok"]]
    for r in failed:
        say(f"TIC {r['tic_id']} failed: {r['error']}", level="warning")
    say(
        f"{len(jobs)} stars x 2 passes in {time.time() - t0:.0f}s, {len(failed)} failed"
    )
    return {
        "results_path": paths[0],
        "inverted_path": paths[1],
        "searched": len(obs),
        "failed": len(failed),
    }


def handle_stitch_match(params: dict[str, Any]) -> dict[str, Any]:
    """Gather one pass's chunks and score it: the CLI's run directory."""
    from . import multisector as ms

    say = _say(params)
    plan = json.loads(_read(str(params["plan_path"])))
    inverted = bool(params.get("inverted", False))
    parts = [str(p) for p in params["results_paths"]]
    records = [json.loads(ln) for p in parts for ln in _read(p).splitlines() if ln]
    ids = [r["tic_id"] for r in records]
    if len(set(ids)) != len(ids):
        raise ValueError(f"{plan['label']}: a star appears in two chunks")
    expected = set(plan["tce_stars"]) | set(plan["quiet"])
    if set(ids) != expected:
        raise ValueError(
            f"{plan['label']}: {len(expected - set(ids))} planned stars have no "
            f"result, {len(set(ids) - expected)} results were not planned"
        )
    cfg = _config(plan["configs"]["inverted" if inverted else "observed"])
    run_dir = plan["inverted_run_dir"] if inverted else plan["run_dir"]
    meta = dict(plan["meta"])
    if inverted:
        meta["sample_of"] = [plan["run_dir"]]
    meta["seconds"] = {"workflow": True}
    with _scratch() as tmp:
        out = tmp / "run"
        summary = ms.write_run(
            out, records, plan["tce_stars"], plan["quiet"],
            mt.parse_tce_csv(_read(plan["tce_path"])),
            _read(str(params["toi_path"])) if params.get("toi_path") else None,
            cfg, meta,
        )  # fmt: skip
        _push_dir(out, run_dir)
    g = summary["tce_group"]
    found = g.get("recovered", 0) + g.get("recovered_alias", 0)
    q = summary["quiet_group"]["stars_with_any_signal"]
    failed = len(summary["sample"]["failed"])
    say(f"{plan['label']}{' upside down' if inverted else ''}: {found} of "
        f"{summary['tces_in_sample']} TCEs found, {q} of {len(plan['quiet'])} "
        f"quiet stars with a signal, {failed} failed")  # fmt: skip
    return {
        "run_dir": run_dir,
        "summary_path": _join(run_dir, "summary.json"),
        "stars": len(records),
        "failed": failed,
        "tce_found": found,
        "quiet_with_signal": q,
    }


# ---------------------------------------------------------------------------
# results page
# ---------------------------------------------------------------------------


def handle_build_site(params: dict[str, Any]) -> dict[str, Any]:
    from . import site

    say = _say(params)
    out_dir = str(params["out_dir"])
    with _scratch() as tmp:

        def local(arg: str) -> str:
            *head, run = arg.split("=")
            return "=".join(
                [*head, str(_pull_run(run, tmp / f"r{len(os.listdir(tmp))}"))]
            )

        argv = [
            "--workdir",
            str(_pull_lc(str(params["lc_dir"]), tmp)),
            "--out",
            str(tmp / "site"),
        ]
        for a in params["planets"]:
            argv += ["--planets", local(str(a))]
        for a in params["samples"]:
            argv += ["--sample", local(str(a))]
        for v in params.get("variants") or []:
            parts = str(v).split("|")
            if len(parts) != 5:
                raise ValueError(
                    f"variants: {v!r} is not name|detrending|planets-run|dev-run|holdout-run"
                )
            for i in (2, 3, 4):
                parts[i] = str(_pull_run(parts[i], tmp / f"r{len(os.listdir(tmp))}"))
            argv += ["--variant", "|".join(parts)]
        for flag, key in (
            ("--stitched", "stitched"),
            ("--long-stitched", "long_stitched"),
        ):
            for spec in params.get(key) or []:
                parts = str(spec).split("|")
                if len(parts) != 5:
                    raise ValueError(
                        f"{key}: {spec!r} is not label|settings|run|inverted-run|adopted"
                    )
                for i in (2, 3):
                    parts[i] = str(
                        _pull_run(parts[i], tmp / f"r{len(os.listdir(tmp))}")
                    )
                argv += [flag, "|".join(parts)]
        if params.get("default"):
            argv += ["--default", str(params["default"])]
        rc = site.main(argv)
        if rc:
            raise RuntimeError(f"site build exited {rc}")
        page = (tmp / "site" / "index.html").read_text()
    dest = _join(out_dir, "index.html")
    _write(dest, page)
    say(
        f"results page: {len(params['planets'])} planet runs, {len(params['samples'])} "
        f"samples, {len(params.get('stitched') or [])} stitched and "
        f"{len(params.get('long_stitched') or [])} two-year samples"
    )
    return {"output_dir": out_dir, "page_path": dest, "bytes": len(page.encode())}


def _pull_lc(lc_dir: str, tmp: Path) -> Path:
    """Manifests and sky-position caches; local when the lc dir is local."""
    if not _remote(lc_dir):
        Path(lc_dir).mkdir(parents=True, exist_ok=True)
        return Path(lc_dir)
    local = tmp / "lc"
    local.mkdir()
    for name in _store().list_dir(lc_dir):
        base = Path(name).name
        if base.startswith(("manifest-", "coords-")):
            (local / base).write_bytes(_store().read_bytes(_join(lc_dir, base)))
    return local


# ---------------------------------------------------------------------------
# checks on finished runs: injection-recovery, shape tests, transit timing
# ---------------------------------------------------------------------------


def _quiet_main(main: Callable[[list[str]], int], argv: list[str], what: str) -> None:
    with contextlib.redirect_stdout(io.StringIO()):
        rc = main(argv)
    if rc:
        raise RuntimeError(f"{what} exited {rc}")


def handle_inject(params: dict[str, Any]) -> dict[str, Any]:
    """``inject.py`` over one sample run: synthetic transits in its no-TCE stars.

    ``sample`` is the run in MatchSector's ``site_arg`` form
    (``SECTOR=LABEL=RUN_DIR``), so a sector run's output feeds it directly."""
    from . import inject

    say = _say(params)
    sector_s, _, rest = str(params["sample"]).partition("=")
    _, _, run = rest.partition("=")
    if not run:
        raise ValueError(
            f"sample must be SECTOR=LABEL=RUN_DIR, got {params['sample']!r}"
        )
    sector = int(sector_s)
    run_dir = _join(str(params["out_dir"]), Path(run.rstrip("/")).name + "-inject")
    tce_path = _join(str(params["tce_dir"]), f"s{sector:04d}_tcestats.csv")
    with _scratch() as tmp:
        lcdir = _manifests(str(params["lc_dir"]), [sector], tmp / "lc")
        out = tmp / "out"
        argv = [
            "--sector", str(sector),
            "--tce-csv", str(_pull(tce_path, tmp)),
            "--workdir", str(lcdir),
            "--sample-run", str(_pull_run(run, tmp / "sample")),
            "--out", str(out),
            "--per-star", str(int(params.get("per_star") or 6)),
            "--seed", str(int(params.get("seed") or 1)),
            "--workers", str(max(1, int(params.get("workers") or 8))),
        ]  # fmt: skip
        if not params.get("prewhiten", True):
            argv.append("--no-prewhiten")
        for pair in params.get("set") or []:
            argv += ["--set", str(pair)]
        if params.get("replay"):
            (tmp / "replay").mkdir()
            argv += ["--replay", str(_pull(str(params["replay"]), tmp / "replay"))]
        _beating(params, lambda: _quiet_main(inject.main, argv, "inject"), "inject")
        summary = json.loads((out / "summary.json").read_text())
        _push_dir(out, run_dir)
    found = summary["recovered"] + summary["recovered_alias"]
    failed = len(summary["failed"])
    say(f"sector {sector}: {found} of {summary['injections']} injected transits found "
        f"on {summary['stars']} no-TCE stars, {failed} failed")  # fmt: skip
    if failed:
        say(f"sector {sector}: {failed} injection(s) failed", level="warning")
    return {
        "run_dir": run_dir,
        "summary_path": _join(run_dir, "summary.json"),
        "injections": summary["injections"],
        "found": found,
        "failed": failed,
    }


def handle_vet(params: dict[str, Any]) -> dict[str, Any]:
    """``vet.py`` over planet runs (``SECTOR=RUN_DIR``, MatchSector's ``site_arg``)."""
    import csv

    from . import vet

    say = _say(params)
    specs = [str(p).partition("=") for p in params["planets"]]
    if not specs or any(not run for _, _, run in specs):
        raise ValueError("planets must be a non-empty list of SECTOR=RUN_DIR")
    out_dir = str(params["out_dir"])
    with _scratch() as tmp:
        lcdir = _manifests(str(params["lc_dir"]), sorted({int(s) for s, _, _ in specs}),
                           tmp / "lc")  # fmt: skip
        out = tmp / "out"
        argv = ["--runs", str(tmp), "--workdir", str(lcdir), "--out", str(out),
                "--workers", str(max(1, int(params.get("workers") or 8)))]  # fmt: skip
        for i, (s, _, run) in enumerate(specs):
            argv += ["--planets", f"{int(s)}={_pull_run(run, tmp / f'p{i}')}"]
        _beating(params, lambda: _quiet_main(vet.main, argv, "vet"), "vet")
        rows = list(csv.DictReader((out / "vet.csv").open()))
        _push_dir(out, out_dir)
    failed = sum(r["ok"] != "True" for r in rows)
    flagged = sum(bool(r.get("fails")) for r in rows if r["ok"] == "True")
    say(f"{len(rows)} signals vetted over {len(specs)} runs: {flagged} binary-like, "
        f"{failed} failed")  # fmt: skip
    return {
        "out_dir": out_dir,
        "csv_path": _join(out_dir, "vet.csv"),
        "signals": len(rows),
        "flagged": flagged,
        "failed": failed,
    }


def handle_timing(params: dict[str, Any]) -> dict[str, Any]:
    """``ttv.py``: each transit timed on the stitched light curve, O - C.

    Times the named TOIs (``tois``, from ``toi_path``) and/or every signal
    with at least ``min_transits`` transits in a stitched run (``from_run``)."""
    from . import ttv

    say = _say(params)
    secs = _sectors(params)
    tois = [str(t) for t in params.get("tois") or []]
    from_run = str(params.get("from_run") or "")
    if not tois and not from_run:
        raise ValueError("give tois (with toi_path), from_run, or both")
    if tois and not params.get("toi_path"):
        raise ValueError("tois need toi_path")
    out_dir = str(params["out_dir"])
    with _scratch() as tmp:
        lcdir = _manifests(str(params["lc_dir"]), secs, tmp / "lc")
        out = tmp / "out"
        argv = [
            "--sectors", ",".join(str(s) for s in secs),
            "--workdir", str(lcdir), "--out", str(out),
            "--min-transits", str(int(params.get("min_transits") or 4)),
            "--bin-minutes", str(float(params.get("bin_minutes") or 10.0)),
            "--workers", str(max(1, int(params.get("workers") or 8))),
        ]  # fmt: skip
        if tois:
            argv += ["--toi-csv", str(_pull(str(params["toi_path"]), tmp))]
            for t in tois:
                argv += ["--toi", t]
        if from_run:
            argv += ["--from-run", str(_pull_run(from_run, tmp / "run"))]
        _beating(params, lambda: _quiet_main(ttv.main, argv, "ttv"), "ttv")
        rows = [
            json.loads(ln) for ln in (out / "ttv.jsonl").read_text().splitlines() if ln
        ]
        _push_dir(out, out_dir)
    failed = sum(not r["ok"] for r in rows)
    timed = sum(1 for r in rows if r["ok"] and "chi2_dof" in r)
    say(f"{len(rows)} signals: {timed} timed (4+ transits), {failed} failed")
    return {
        "out_dir": out_dir,
        "jsonl_path": _join(out_dir, "ttv.jsonl"),
        "signals": len(rows),
        "timed": timed,
        "failed": failed,
    }


# ---------------------------------------------------------------------------
# the stricter cut on unclaimed signals: plan -> check each chunk -> funnel
# ---------------------------------------------------------------------------


def handle_cut_plan(params: dict[str, Any]) -> dict[str, Any]:
    """Each star's strongest unclaimed signal at `min_sde`, in chunks."""
    from . import cut

    say = _say(params)
    label = str(params.get("label") or "cut")
    if not re.fullmatch(r"[A-Za-z0-9_.-]+", label):
        raise ValueError(f"label must be a plain name, got {label!r}")
    size = int(params.get("chunk_size") or 10)
    if size < 1:
        raise ValueError("chunk_size must be at least 1")
    min_sde = float(params.get("min_sde") or 30.0)
    src_run = str(params["run_dir"])
    cfgd = cut.config_of_summary(json.loads(_read(_join(src_run, "summary.json"))))
    out = _join(str(params["work_dir"]), label)
    with _scratch() as tmp:
        best = cut.strongest(_pull(str(params["unclaimed_path"]), tmp), min_sde)
    tics = sorted(best)
    chunks = []
    for i in range(0, len(tics), size):
        path = _join(out, "chunks", f"c{i // size:04d}.json")
        _write(
            path,
            json.dumps(
                {"stars": [{"tic_id": t, "sig": best[t]} for t in tics[i : i + size]]}
            ),
        )
        chunks.append(path)
    plan = {
        "sector": int(params["sector"]),
        "min_sde": min_sde,
        "source_run": src_run,
        "unclaimed_path": str(params["unclaimed_path"]),
        "config": cfgd,
        "stars": tics,
    }
    plan_path = _join(out, "plan.json")
    _write(plan_path, json.dumps(plan))
    say(f"{len(tics)} stars at SDE >= {min_sde:g} in {len(chunks)} chunks")
    return {
        "plan_path": plan_path,
        "chunks": chunks,
        "stars": len(tics),
        "run_dir": out,
    }


def handle_cut_check_chunk(params: dict[str, Any]) -> dict[str, Any]:
    """`cut check` over one chunk: shape tests, the upside-down search and
    every other sector, per star. About a minute per star, so it heartbeats."""
    from concurrent.futures import FIRST_COMPLETED, wait

    from . import cut

    say = _say(params)
    ctx = _ctx(params)
    chunk_path = str(params["chunk_path"])
    out = chunk_path.split("/chunks/")[0]
    plan = json.loads(_read(_join(out, "plan.json")))
    stars = json.loads(_read(chunk_path))["stars"]
    lo, hi = int(params.get("sectors_from") or 36), int(params.get("sectors_to") or 81)
    source = str(params.get("source") or "ffi")
    if source not in ("ffi", "spoc"):
        raise ValueError(f"source is ffi or spoc, got {source!r}")
    workers = max(1, int(params.get("workers") or 4))
    t0 = time.time()
    recs: list[dict[str, Any]] = []

    def args(s: dict[str, Any], tmp: Path) -> tuple[Any, ...]:
        return (int(s["tic_id"]), s["sig"], plan["config"], plan["sector"],
                range(lo, hi + 1), str(tmp), source)  # fmt: skip

    def beat() -> None:
        if ctx is not None:
            ctx.raise_if_cancelled()
            ctx.heartbeat(progress_message=f"{len(recs)}/{len(stars)} stars")

    with _scratch() as tmp:
        if workers <= 1:  # in this process: one star at a time (and testable)
            for s in stars:
                recs.append(cut.check_star(*args(s, tmp)))
                beat()
        else:
            with ProcessPoolExecutor(max_workers=workers) as pool:
                pending = {pool.submit(cut.check_star, *args(s, tmp)) for s in stars}
                try:
                    while pending:
                        done, pending = wait(
                            pending, timeout=60, return_when=FIRST_COMPLETED
                        )
                        recs.extend(f.result() for f in done)
                        beat()
                except BaseException:
                    for f in pending:
                        f.cancel()
                    raise
    recs.sort(key=lambda r: r["tic_id"])
    dest = chunk_path.replace("/chunks/", "/checks/").removesuffix(".json") + ".jsonl"
    _write(dest, "".join(json.dumps(r, default=float) + "\n" for r in recs))
    failed = [r for r in recs if not r["ok"]]
    for r in failed:
        say(f"TIC {r['tic_id']} not checked: {r['error']}", level="warning")
    say(f"{len(recs)} stars in {time.time() - t0:.0f}s, {len(failed)} not checked")
    return {
        "checks_path": dest,
        "checked": len(recs) - len(failed),
        "failed": len(failed),
    }


def handle_cut_funnel(params: dict[str, Any]) -> dict[str, Any]:
    """Gather the chunks' checks, add the TIC, Gaia and the pixels, and apply
    the cut.

    The pixel step fetches a TESScut cube per remaining star (tens of seconds
    each), so the funnel heartbeats while it runs.

    ⚠️ Refuses a star checked twice and a planned star with no check."""
    from . import cut

    say = _say(params)
    plan_path = str(params["plan_path"])
    out = plan_path.rsplit("/", 1)[0]
    plan = json.loads(_read(plan_path))
    checks: list[dict[str, Any]] = []
    for p in params["checks_paths"]:
        checks.extend(
            json.loads(line) for line in _read(str(p)).splitlines() if line.strip()
        )
    seen = [c["tic_id"] for c in checks]
    dup = sorted({t for t in seen if seen.count(t) > 1})
    if dup:
        raise ValueError(f"stars checked twice: {dup[:10]}")
    missing = sorted(set(plan["stars"]) - set(seen))
    if missing:
        raise ValueError(
            f"{len(missing)} planned stars have no check, e.g. {missing[:10]}"
        )
    counts, rows = _beating(
        params,
        lambda: cut.run_funnel(checks, float(plan["min_sde"])),
        f"funnel {len(checks)} checks",
    )
    _write(
        _join(out, "checks.jsonl"),
        "".join(
            json.dumps(c) + "\n" for c in sorted(checks, key=lambda c: c["tic_id"])
        ),
    )
    csv_path, json_path = _join(out, "cut.csv"), _join(out, "cut.json")
    _write(csv_path, cut.csv_text(rows))
    _write(
        json_path,
        json.dumps({"min_sde": plan["min_sde"], "steps": counts}, indent=1) + "\n",
    )
    for s in counts:
        say(f"{s['step']}: {s['stars']}")
    surv = [r["tic"] for r in rows if r["cut_at"] is None]
    return {
        "csv_path": csv_path,
        "json_path": json_path,
        "survivors": surv,
        "checked": counts[0]["stars"],
        "not_checked": counts[0]["not_checked"],
    }


# ---------------------------------------------------------------------------
# registration
# ---------------------------------------------------------------------------


# ---------------------------------------------------------------------------
# from a finished sector run to the cut: catalogues, filter, unclaimed
# ---------------------------------------------------------------------------

_TCE_ANY = re.compile(r'href="(tess(\d+)-s(\d{4})-s(\d{4})_dvr-tcestats\.csv)"')


def tce_tables(index_html: str) -> dict[tuple[int, int], str]:
    """Every DV TCE table on MAST's listing, by (first, last) sector: the
    newest processing stamp of each, as a URL. First == last is a
    single-sector table."""
    newest: dict[tuple[int, int], tuple[int, str]] = {}
    for name, stamp, a, b in _TCE_ANY.findall(index_html):
        key = (int(a), int(b))
        if key not in newest or int(stamp) > newest[key][0]:
            newest[key] = (int(stamp), name)
    return {k: TCE_INDEX + v[1] for k, v in newest.items()}


def _tce_name(first: int, last: int) -> str:
    if first == last:
        return f"s{first:04d}_tcestats.csv"
    return f"s{first:04d}-s{last:04d}_tcestats.csv"


def handle_tce_tables(params: dict[str, Any]) -> dict[str, Any]:
    """Mirror every SPOC DV TCE table (single- and multi-sector) into dest_dir.

    The unclaimed step needs all of them: a signal is claimed if ANY table
    lists the star at that period. A table already there under the same URL
    is not fetched again (a stamped table never changes), so after the first
    run this costs one listing plus each newly released sector."""
    say = _say(params)
    dest_dir = str(params["dest_dir"])
    tables = tce_tables(_fetch(TCE_INDEX).decode())
    if not tables:
        raise ValueError(f"no TCE tables listed at {TCE_INDEX}")

    def fetch_missing() -> int:
        n = 0
        for (a, b), url in sorted(tables.items()):
            dest = _join(dest_dir, _tce_name(a, b))
            marker = dest + ".url"
            if _exists(dest) and _exists(marker) and _read(marker).strip() == url:
                continue
            _write(dest, _fetch(url).decode())
            _write(marker, url + "\n")
            n += 1
        return n

    fetched = _beating(params, fetch_missing, "TCE tables")
    say(f"{len(tables)} TCE tables listed, {fetched} fetched")
    return {"dir": dest_dir, "tables": len(tables), "fetched": fetched}


def _copy_run(run_dir: str, into: Path) -> Path:
    """The run's files under `into/<run name>`, wherever the run is."""
    local = into / Path(run_dir.rstrip("/")).name
    local.mkdir(parents=True, exist_ok=True)
    for name in RUN_FILES:
        src = _join(run_dir, name)
        if _exists(src):
            (local / name).write_bytes(_store().read_bytes(src))
    if not (local / "results.jsonl").exists():
        raise FileNotFoundError(f"no results.jsonl in {run_dir}")
    return local


def handle_cut_filter_sample(params: dict[str, Any]) -> dict[str, Any]:
    """A finished sample run's no-TCE stars at SDE >= min_sde (`cut.filter_run`).

    The run, its upside-down control and the cut's directory are named the way
    FFISector names them (`<work_dir>/s<N>-sample-<run_label>`, `...-inv`,
    `<work_dir>/cut-s<N>`), so the step needs only the sector."""
    from . import cut

    say = _say(params)
    sector = int(params["sector"])
    work = str(params["work_dir"])
    lab = str(params.get("run_label") or "ffi")
    thr = float(params.get("min_sde") or 30.0)
    src = _run_dir(work, sector, "sample", lab)
    ctl = _run_dir(work, sector, "sample", lab + "-inv")
    if not _exists(_join(ctl, "results.jsonl")):
        raise FileNotFoundError(f"no upside-down control run at {ctl}")
    cut_dir = _join(work, f"cut-s{sector}")
    dst = _join(cut_dir, f"{lab}-s{sector}-sde{thr:g}")
    with _scratch() as tmp:
        local = _copy_run(src, tmp / "in")
        out = tmp / "out"
        n = _beating(params, lambda: cut.filter_run(local, out, thr), "filter")
        _push_dir(out, dst)
    say(f"sector {sector}: {n} no-TCE stars at SDE >= {thr:g}")
    return {
        "run_dir": src, "control_dir": ctl, "filtered_dir": dst,
        "cut_dir": cut_dir, "stars": n,
    }  # fmt: skip


def handle_cut_unclaimed(params: dict[str, Any]) -> dict[str, Any]:
    """`unclaimed.py` over the filtered run and its control: every signal no
    TCE table, TOI, CTOI or confirmed planet claims. Writes unclaimed.csv
    (what tess.cut.Plan reads) and unclaimed.json into dest_dir."""
    from . import unclaimed

    say = _say(params)
    sector = int(params["sector"])
    dest = str(params["dest_dir"])
    with _scratch() as tmp:
        runs = tmp / "runs"
        obs = _copy_run(str(params["sample_dir"]), runs)
        inv = _copy_run(str(params["control_dir"]), runs)
        cats = tmp / "cats"
        cats.mkdir()
        for d in (str(params["tce_dir"]), str(params.get("ffi_tce_dir") or "")):
            if not d:
                continue
            for p in _store().list_dir(d):
                if p.endswith("_tcestats.csv"):
                    (cats / Path(p).name).write_bytes(_store().read_bytes(p))
        if not any(cats.iterdir()):
            raise FileNotFoundError(f"no TCE tables in {params['tce_dir']}")
        cat = {
            k: _pull(str(params[k]), tmp)
            for k in ("toi_path", "ctoi_path", "confirmed_path")
        }
        out_csv, out_json = tmp / "unclaimed.csv", tmp / "unclaimed.json"
        argv = [
            "--runs", str(runs), "--catalogs", str(cats),
            "--toi", str(cat["toi_path"]), "--ctoi", str(cat["ctoi_path"]),
            "--confirmed", str(cat["confirmed_path"]),
            "--sample", f"{sector}={obs.name}:{inv.name}",
            "--csv", str(out_csv), "--json", str(out_json),
        ]  # fmt: skip
        _beating(
            params,
            lambda: _quiet_main(unclaimed.main, argv, "unclaimed"),
            "unclaimed",
        )
        data = json.loads(out_json.read_text())
        csv_path, json_path = (
            _join(dest, "unclaimed.csv"),
            _join(dest, "unclaimed.json"),
        )
        _store().write_bytes(csv_path, out_csv.read_bytes())
        _store().write_bytes(json_path, out_json.read_bytes())
    say(
        f"{data['signals']} signals, {data['unclaimed_signals']} unclaimed, "
        f"{len(data['candidates'])} candidates over {len(data['tce_tables'])} TCE tables"
    )
    return {
        "csv_path": csv_path, "json_path": json_path, "signals": data["signals"],
        "unclaimed": data["unclaimed_signals"], "candidates": len(data["candidates"]),
        "tiers": data["tiers"],
    }  # fmt: skip


_DISPATCH: dict[str, Callable[[dict[str, Any]], dict[str, Any]]] = {
    "tess.source.TCETable": handle_tce_table,
    "tess.source.Targets": handle_targets,
    "tess.source.FFITargets": handle_ffi_targets,
    "tess.Plan": handle_plan,
    "tess.SearchChunk": handle_search_chunk,
    "tess.MatchSector": handle_match_sector,
    "tess.BuildSite": handle_build_site,
    "tess.source.StitchTCETable": handle_stitch_tce_table,
    "tess.stitch.Plan": handle_stitch_plan,
    "tess.stitch.SearchChunk": handle_stitch_search_chunk,
    "tess.stitch.Match": handle_stitch_match,
    "tess.check.Inject": handle_inject,
    "tess.check.Vet": handle_vet,
    "tess.check.Timing": handle_timing,
    "tess.cut.Plan": handle_cut_plan,
    "tess.cut.CheckChunk": handle_cut_check_chunk,
    "tess.cut.Funnel": handle_cut_funnel,
    "tess.source.TCETables": handle_tce_tables,
    "tess.cut.FilterSample": handle_cut_filter_sample,
    "tess.cut.Unclaimed": handle_cut_unclaimed,
}


def handle(payload: dict[str, Any]) -> dict[str, Any]:
    """RegistryRunner entrypoint: route on the facet name the runner supplies."""
    facet = payload.get("_facet_name", "")
    fn = _DISPATCH.get(facet)
    if fn is None:
        raise ValueError(f"no tess handler for facet {facet!r}")
    return fn(payload)


def register_handlers(runner: Any) -> None:
    """RegistryRunner registration -- one entrypoint per facet."""
    for facet_name in _DISPATCH:
        runner.register_handler(
            facet_name=facet_name,
            module_uri=f"file://{os.path.abspath(__file__)}",
            entrypoint="handle",
        )


def register_poller(poller: Any) -> None:
    for facet_name, fn in _DISPATCH.items():
        poller.register(facet_name, fn)
