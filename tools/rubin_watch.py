#!/usr/bin/env python3
"""Watch Rubin (LSST) alerts at the positions of flare-study stars.

Rubin's alert stream is public. A flare during one of Rubin's 30-second
exposures shows up as an alert at the star's position, which the Fink broker
serves without an account (https://api.lsst.fink-portal.org). This asks Fink
for every alert within RADIUS of each watched star, keeps the ones it has not
reported before, and reports new ones on stdout, in the log and (macOS) as a
notification.

Expect very little: at TIC 177036977's recent flare rate (~0.05 a day, each
lasting minutes) an exposure lands on a flare about 0.07% of the time, roughly
one flare in ten years of survey. The watch is free; that is the point.

    python tools/rubin_watch.py              # check now
    python tools/rubin_watch.py --install    # weekly launchd timer (Mon 09:40)
    python tools/rubin_watch.py --status     # last run, alerts so far
    python tools/rubin_watch.py --uninstall

Exit codes: 0 checked (new alerts or not), 2 could not query Fink.
State: ~/.facetwork/rubin-watch.json (override with FW_RUBIN_WATCH_STATE).
Standard library only.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import plistlib
import subprocess
import sys
import urllib.error
import urllib.parse
import urllib.request
from datetime import UTC, datetime
from pathlib import Path

API = "https://api.lsst.fink-portal.org/api/v1"
RADIUS_ARCSEC = 10.0
# Rubin's first alerts are later than this; Fink's own default is 2025-09-06.
START = "2025-06-01"
# Fink requires f:firstDiaSourceMjdTaiFink among the columns when filtering on dates.
CONE_COLUMNS = "r:diaObjectId,r:ra,r:dec,f:firstDiaSourceMjdTaiFink"
SOURCE_COLUMNS = (
    "r:diaSourceId,r:diaObjectId,r:midpointMjdTai,r:band,r:psfFlux,r:psfFluxErr"
)
MAX_OBJECTS = 100  # Fink's per-call limit
LABEL = "com.facetwork.rubin-watch"

# TIC v8 positions are epoch J2000; proper motions in mas/yr (pmRA includes cos dec).
STARS = [
    {
        "name": "TIC 177036977",
        "ra": 102.788429903737,
        "dec": -66.7021038868619,
        "epoch": 2000.0,
        "pmra": -23.8569,
        "pmdec": 110.915,
        "why": "flare rate fell 0.32 -> 0.05 a day over 2018-2025 (docs/experiments.md)",
    },
]


def state_path() -> Path:
    return Path(
        os.environ.get("FW_RUBIN_WATCH_STATE", "~/.facetwork/rubin-watch.json")
    ).expanduser()


def log_path() -> Path:
    return state_path().with_suffix(".log")


def load_state() -> dict:
    p = state_path()
    if p.exists():
        return json.loads(p.read_text())
    return {"seen": {}, "alerts": [], "last_ok": None, "last_error": None}


def save_state(state: dict) -> None:
    p = state_path()
    p.parent.mkdir(parents=True, exist_ok=True)
    tmp = p.with_suffix(".tmp")
    tmp.write_text(json.dumps(state, indent=1, sort_keys=True))
    tmp.replace(p)


def position_now(star: dict, year: float) -> tuple[float, float]:
    """The star's position now, moved along its proper motion."""
    dt = year - star["epoch"]
    dec = star["dec"] + star["pmdec"] * dt / 3.6e6
    ra = star["ra"] + star["pmra"] * dt / 3.6e6 / math.cos(math.radians(star["dec"]))
    return ra % 360.0, dec


def _get(path: str, params: dict) -> list[dict]:
    url = f"{API}/{path}?" + urllib.parse.urlencode(params)
    req = urllib.request.Request(url, headers={"User-Agent": "rubin-watch (fwh_tess)"})
    try:
        with urllib.request.urlopen(req, timeout=120) as resp:
            body = resp.read().decode()
    except urllib.error.HTTPError as exc:
        raise ValueError(
            f"{path}: HTTP {exc.code}: {exc.read().decode()[:300]}"
        ) from exc
    data = json.loads(body) if body.lstrip().startswith("[") else None
    if not isinstance(data, list):
        # Fink reports a bad request as a dict-like text with "status": "error"
        raise TypeError(f"{path}: unexpected answer from Fink: {body[:300]}")
    return data


def query(ra: float, dec: float) -> list[dict]:
    """Every Rubin detection (diaSource) of every alert object within the cone."""
    objects = _get(
        "conesearch",
        {
            "ra": f"{ra:.7f}",
            "dec": f"{dec:.7f}",
            "radius": str(RADIUS_ARCSEC),
            "startdate": START,
            "kind": "across",  # every object in the cone, not only those first seen after START
            "columns": CONE_COLUMNS,
            "n": str(MAX_OBJECTS),
        },
    )
    if len(objects) >= MAX_OBJECTS:
        raise ValueError(
            f"cone returned Fink's limit of {MAX_OBJECTS} objects; some would be missed"
        )
    if not objects:
        return []
    sep = {str(o["r:diaObjectId"]): o.get("v:separation_degree") for o in objects}
    rows = _get("sources", {"diaObjectId": ",".join(sep), "columns": SOURCE_COLUMNS})
    for row in rows:
        row["v:separation_degree"] = sep.get(str(row.get("r:diaObjectId")))
    return rows


def notify(title: str, text: str) -> None:
    if sys.platform != "darwin":
        return
    script = f"display notification {json.dumps(text)} with title {json.dumps(title)}"
    subprocess.run(["osascript", "-e", script], check=False, capture_output=True)


def log(line: str) -> None:
    stamp = datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ")
    with log_path().open("a") as fh:
        fh.write(f"{stamp} {line}\n")


def check() -> int:
    state = load_state()
    now = datetime.now(UTC)
    year = now.year + (now.timetuple().tm_yday - 0.5) / 365.25
    new: list[dict] = []
    try:
        for star in STARS:
            ra, dec = position_now(star, year)
            for row in query(ra, dec):
                key = str(row.get("r:diaSourceId"))
                if key in state["seen"]:
                    continue
                state["seen"][key] = star["name"]
                alert = {
                    "star": star["name"],
                    **{k.split(":", 1)[-1]: v for k, v in row.items()},
                }
                new.append(alert)
    except (urllib.error.URLError, TimeoutError, ValueError, TypeError) as exc:
        state["last_error"] = f"{now.isoformat(timespec='seconds')} {exc}"
        save_state(state)
        log(f"ERROR could not query Fink: {exc}")
        print(f"could not query Fink: {exc}", file=sys.stderr)
        return 2
    state["alerts"].extend(new)
    state["last_ok"] = now.isoformat(timespec="seconds")
    state["last_error"] = None
    save_state(state)
    if new:
        for a in new:
            line = (
                f"NEW {a['star']}: MJD {a.get('midpointMjdTai')} band {a.get('band')} "
                f"flux {a.get('psfFlux')} +- {a.get('psfFluxErr')} nJy "
                f'sep {3600 * float(a.get("separation_degree") or 0):.1f}" diaSource {a.get("diaSourceId")}'
            )
            print(line)
            log(line)
        notify(
            "Rubin watch",
            f"{len(new)} new Rubin alert(s) at {', '.join(sorted({a['star'] for a in new}))}",
        )
    else:
        print(
            f"no new alerts ({len(state['alerts'])} so far) for {', '.join(s['name'] for s in STARS)}"
        )
        log(f"ok, no new alerts ({len(state['alerts'])} so far)")
    return 0


def plist_path() -> Path:
    return Path(f"~/Library/LaunchAgents/{LABEL}.plist").expanduser()


def install() -> int:
    if sys.platform != "darwin":
        print(
            "--install writes a launchd timer (macOS); on Linux add a weekly cron line:",
            file=sys.stderr,
        )
        print(
            f"  40 9 * * 1 {sys.executable} {Path(__file__).resolve()}", file=sys.stderr
        )
        return 2
    state_path().parent.mkdir(parents=True, exist_ok=True)
    plist = {
        "Label": LABEL,
        # the interpreter running this, never a bare python3 (Xcode's 3.9 under launchd)
        "ProgramArguments": [sys.executable, str(Path(__file__).resolve())],
        "StartCalendarInterval": {"Weekday": 1, "Hour": 9, "Minute": 40},
        "RunAtLoad": False,
        "StandardOutPath": str(state_path().with_suffix(".out")),
        "StandardErrorPath": str(state_path().with_suffix(".out")),
    }
    p = plist_path()
    subprocess.run(
        ["launchctl", "bootout", f"gui/{os.getuid()}", str(p)],
        check=False,
        capture_output=True,
    )
    p.write_bytes(plistlib.dumps(plist))
    subprocess.run(["launchctl", "bootstrap", f"gui/{os.getuid()}", str(p)], check=True)
    print(f"installed {p}: every Monday 09:40 local, log {log_path()}")
    return 0


def uninstall() -> int:
    p = plist_path()
    subprocess.run(
        ["launchctl", "bootout", f"gui/{os.getuid()}", str(p)],
        check=False,
        capture_output=True,
    )
    if p.exists():
        p.unlink()
    print(f"removed {p}")
    return 0


def status() -> int:
    state = load_state()
    print(
        f"timer:      {'installed' if plist_path().exists() else 'not installed'} ({plist_path()})"
    )
    print(f"last ok:    {state['last_ok'] or 'never'}")
    if state["last_error"]:
        print(f"last error: {state['last_error']}")
    print(f"alerts:     {len(state['alerts'])}")
    for a in state["alerts"][-10:]:
        print(
            f"  {a['star']} MJD {a.get('midpointMjdTai')} {a.get('band')} flux {a.get('psfFlux')}"
        )
    for star in STARS:
        print(f"watching:   {star['name']} ({star['why']})")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    g = ap.add_mutually_exclusive_group()
    g.add_argument("--install", action="store_true")
    g.add_argument("--uninstall", action="store_true")
    g.add_argument("--status", action="store_true")
    args = ap.parse_args()
    if args.install:
        return install()
    if args.uninstall:
        return uninstall()
    if args.status:
        return status()
    return check()


if __name__ == "__main__":
    sys.exit(main())
