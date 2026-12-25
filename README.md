# fwh_tess

An independent transit re-search of TESS 2-minute light curves, compared
against the SPOC pipeline's single-sector Threshold Crossing Events (TCEs).

The question is reproduction, not discovery: does a different, fully declared
search over the **same** light curves recover SPOC's detections, and where the
two disagree, is the cause the method, the data, or a defect?

⚠️ SPOC searches with TPS (a wavelet-based matched filter, 7.1σ MES); this
package uses Box Least Squares. Some disagreement is expected from the method
alone. Signals with no TCE are **unvetted** and are never reported as planets.

## Status

Sectors 1–108 searched (every sector released by 2026-11-23); new sectors
are searched as MAST releases them (`fw svc tess-update`). Of the planets and candidates
SPOC detected in the same sector, **682 of 707 (96.5%)** are found again in
sectors 1–13, **670 of 696 (96.3%)** in sectors 14–26, **1,341 of 1,383
(97.0%)** in sectors 27–39, **1,923 of 1,957 (98.3%)** in sectors 40–55
and **2,734 of 2,797 (97.7%)** in sectors 56–108; all but the first year
were searched with nothing tuned on them. Two years stitched together (SDE 18) find **22 of 22** planets and
candidates in range over three samples, with an upside-down false-alarm rate
of 4.6%. Signals found here that no catalogue
claims are listed, with the tests that sort them from the expected false
alarms, in [docs/unclaimed.md](docs/unclaimed.md); none is claimed as a
planet. The results page shows sectors 1–108:
<https://rlemke.github.io/facetwork-maps/space/tess-sector1/>.

A Facetwork domain (`tess`): every command-line tool has an FFL workflow that
runs the same code, so either way gives the same files (checked tool by tool
in [docs/workflows.md](docs/workflows.md), and the published page rebuilds
from its runs byte for byte).

## FFL at a glance

```ffl
namespace demo {
    workflow OneSector(work_dir: String = "/data/tess") => (found: Long, run_dir: String) andThen {
        tois    = fw.http.Fetch(url = "https://archive.stsci.edu/missions/tess/catalogs/toi/tois.csv",
                                dest = $.work_dir ++ "/tois.csv", max_age_hours = 24.0)
        tces    = tess.source.TCETable(sector = 1, dest_dir = $.work_dir)
        stars   = tess.source.Targets(sector = 1, dest_dir = $.work_dir ++ "/lc")
        planets = tess.workflows.SectorRun(sector = 1, work_dir = $.work_dir,
                                           targets_path = stars.path, tce_path = tces.path,
                                           toi_path = tois.path)
        yield OneSector(found = planets.found, run_dir = planets.run_dir)
    }
}
```

| Workflow | Stands for |
|---|---|
| `tess.workflows.SectorRun` | `pilot` (`kind = "sample"`, with `invert = true` its upside-down control) or `planets` (`kind = "planets"`) for one sector |
| `SearchSectors` / `FalseAlarms` | both kinds for many sectors / their upside-down controls |
| `StitchedSample` | `multisector`: a stitched sample as observed and upside down, one chunk per step, spread over the fleet |
| `Completeness` | `inject`: injection-recovery in a sample's no-TCE stars |
| `VetPlanets` | `vet`: shape tests on the recovered planets and binaries |
| `TimeTOIs` | `ttv`: transit timing on the stitched light curve |
| `BuildPage` / `BuildResults` | `site`: the page over finished runs / search first, then the page |
| `tess.publish.PublishPage` / `PublishResults` | the same, then published (`tess_site.ffl`, needs fwh_census_us) |

Full gallery: [`docs/ffl-examples.md`](docs/ffl-examples.md).

## Data (measured 2026-11-04)

| What | Where |
|---|---|
| Light curves | `s3://stpubdata/tess/public/tid/s00NN/<TIC split 4/4/4/4>/` — MAST's public copy, anonymous reads. Sector 1: 15,889 `_lc.fits`, 32.4 GB |
| TCE reference | `https://archive.stsci.edu/missions/tess/catalogs/tce/<stamp>-s00NN-s00NN_dvr-tcestats.csv` — sector 1: 1,457 TCEs on 971 stars. ⚠️ duration is in **hours** |

Light curves are streamed and can be discarded: only per-star results are kept.

Each experiment and what it changed is in [docs/experiments.md](docs/experiments.md);
which workflow stands for which tool, and how the published page is rebuilt,
in [docs/workflows.md](docs/workflows.md).
Every term, field and outcome — ours and SPOC's `tce_*` columns — is defined in
[docs/definitions.md](docs/definitions.md).

## Layout

| Module | |
|---|---|
| `_lightcurve.py` | locate / fetch / load one light curve; the quality mask is counted, not hidden |
| `_search.py` | spline detrend (knots by BIC, pre-whitening below 1.5 d) + iterative BLS, durations capped by period (Kepler's law); every parameter in `SearchConfig`, which travels with the result |
| `_manifest.py` | which stars the sector observed, from the bucket itself |
| `pilot.py` | `python -m tesstransit.pilot` — stratified sample → search → match |
| `inject.py` | `python -m tesstransit.inject` — synthetic transits into the real light curves of a sample run's no-TCE stars → search → recovered or not |
| `flares.py` | `python -m tesstransit.flares` — flares in each sector (rotation removed, shape test), upside-down false alarms, injected completeness, and a constant-rate test per star against Seli et al. 2025 (pilot) |
| `multisector.py` | `python -m tesstransit.multisector` — each sector flattened, then stitched and searched as one light curve (1 d to half the baseline), scored against SPOC's multi-sector TCEs |
| `vet.py` | `python -m tesstransit.vet` — odd/even, secondary-eclipse and V-shape tests at a signal's ephemeris; thresholds measured on recovered CP/KP planets vs EB TOIs |
| `ttv.py` | `python -m tesstransit.ttv` — each transit timed on the stitched light curve, O − C against the best fixed period |
| `unclaimed.py` | `python -m tesstransit.unclaimed` — every signal in the runs checked against every TCE (single- and multi-sector), TOI, community TOI and confirmed planet; the unclaimed ones sorted by their own upside-down search and by repeats in independent sectors, shared-period pile-ups set aside; writes `docs/unclaimed.md` + `docs/data/unclaimed.csv` |
| `cut.py` | `python -m tesstransit.cut check` / `funnel` — the stricter cut on unclaimed signals: SDE, the star's own upside-down search, shape tests, brightening at phase 0.5, Gaia DR3 known binaries, radius, and a repeat in another sector; every star reported with the step it failed |
| `gaiabin.py` | `python -m tesstransit.gaiabin` — what Gaia DR3 already knows: eclipse and orbit periods, radial-velocity variability, RUWE, for the star and its neighbours within one TESS pixel; drops a signal at a known binary period or with a velocity no planet gives |
| `planets.py` | `python -m tesstransit.planets` — every TOI in the sector → search → match against the TOI, with each ephemeris forced on our flux |
| `site.py` | `python -m tesstransit.site` — the stand-alone results page (per-sector figures, period–depth chart, sky map, experiments, and with `--stitched` the 13-sector stitched samples and with `--long-stitched` the two-year ones, each with its upside-down false-alarm rate) from finished runs of any number of sectors; published at rlemke.github.io/facetwork-maps/space/tess-sector1/ |
| `_match.py` | the TCE table and the matching rules: `recovered` / `recovered_alias` / `missed` (with a cause) / `unmatched` |
| `handlers.py` | the Facetwork steps (`tess.source.*`, `tess.Plan`/`SearchChunk`/`MatchSector`/`BuildSite`, `tess.stitch.*`, `tess.check.Inject`/`Vet`/`Timing`), each a thin layer over the modules above |
| `ffl/tess.ffl` | the facets and every workflow in the table above; `ffl/tess_site.ffl` adds `PublishResults` and `PublishPage` (needs fwh_census_us) |
| `domain.py` | the `facetwork.domains` entry point, kept apart so the search runs without Facetwork |

## The false-alarm rate is measured

Searching the same light curves turned upside down (`pilot --invert`) turns
every transit into a brightening, so whatever the inverted search still
reports is a false alarm. Over the 520 no-TCE sample stars of sectors 1–13, at
the current cut (SDE 11, SNR 7.1): **13.5% (10.8–16.7%) give a false alarm**.
The normal search gives a signal on 12.7% of the same stars, so signals on
stars without a TCE are, as a group, what false alarms alone produce. Most are
periodic variability under a day that survives pre-whitening, not white
noise, and a stricter cut costs planets faster than it removes them (SDE 14,
measured with the earlier three-term pre-whitening: 9.8% false alarms, 92.9%
of planets). Sectors 14–26, untuned, give the same picture: 11.3%
(8.9–14.4%) upside down against 11.7% as observed. Sectors 27–39 agree
(17.9% upside down, 15.6% observed); the higher rate there is a change in
which stars got 2-minute cadence, not in the data. Sectors 40–55 give 14.4%
upside down (13.9% observed), but not evenly: 10.0% in sectors 40–51 and
27.5% in sectors 52–55. As in year 3 that is the targets: the same stars do
as badly in earlier sectors. Details:
`docs/experiments.md`.

## Completeness is measured

Synthetic transits injected into the real light curves of the same 520 no-TCE
stars (`python -m tesstransit.inject`, 6 per star, 3,120 in all) and searched
with the unchanged pipeline. Depth is set from an **expected SNR** (the
white-noise SNR from the star's own scatter), drawn from 4 to 40.

| | 50% found at | 90% found at | found, expected SNR ≥ 20 |
|---|---|---|---|
| all stars | SNR 9.4 | SNR 19.7 | 92.0% |
| stars without fast variability (82%) | SNR 7.9 | SNR 11.7 | 99.0% |
| pulsating stars, pre-whitened (18%) | SNR 24.7 | SNR 56.2 | 57.9% |

On ordinary stars the search does what its SNR 7.1 threshold promises. On
pulsating stars the residual red noise buries the transit. Pre-whitening up
to ten periodicities down to 0.01 d (tuned on these injections; it was three
down to 0.05 d) raised strong transits found there from 48% to 58% with the
same planets found and no change on other stars. Details: `docs/experiments.md`.

## Planet or eclipsing binary?

`vet.py` applies three standard shape tests to a signal: alternating
odd/even depths, an eclipse at phase 0.5, and a V-shaped dip. Each needs a
size as well as a significance. The thresholds were measured on the TOIs
sectors 1-13 recovered, and held up tuned on odd sectors and tested on
even ones:

| | flagged as binary-like |
|---|---|
| confirmed or known planets (CP, KP) | 10 of 405 (2.5%) |
| TOIs dispositioned EB | 76 of 267 (28%) |
| planet candidates (PC) | 19 of 385 (4.9%) |
| signals on stars with no TCE | 18 of 105 (17%) |

Most EB TOIs pass because they are diluted background binaries, which look
like planets in shape and need a centroid test. Details: `docs/experiments.md`.

## Searching all thirteen sectors at once

`multisector.py` flattens each sector, stitches the year of data and
searches 1 d to half the baseline. In a pilot of 200 stars (150 with a TCE
from SPOC's sectors 1-13 search, 50 without), with at least nine sectors
each, it found all 9 TOIs in the sample, including TOI 700.02 (37.4 d),
713.01 (36.0 d) and 705.01 (47.0 d). A single sector holds at most one
transit of any of these.

At the single-sector thresholds it is not usable. Inverted, it put a
signal on 22 of the 50 stars without a TCE, because it tries 15 times as many
periods and a pair of noise dips is easy to line up. Three transits and SDE
15 looked like a fix on that pilot (3 of 50) but failed a fresh sample (8 of
50). What works is a per-transit test: with the two strongest transits left
out, the rest must still show the dip at SNR 3. Together with SDE 13, which
is now the stitched search's default, a third sample fixed in advance put an
inverted signal on 3 of its 50 stars without a TCE, and kept all 9 in-grid
planet TOIs (including TOI 1209.01 at 40.7 d). ⚠️ On 250 more stars without a
TCE, chosen fresh, the inverted rate is 10.4% (7.2-14.8%), lower than a
single sector's 14% but not clearly so. Half of these false alarms are 1-2.5 d
stellar variability, found at the same period in both directions. The other
half are long-period signals whose events sit at data-segment edges. A trim of
the segment edges plus a both-directions test, fixed in advance, kept every
planet TOI on a fresh sample but still flagged 21 of 250 (8.4%), so neither is
on by default. Nor is a variability veto (a signal is rejected when, with its
transits masked, a two-sided wave at a harmonic of its period is at least
half its depth): fixed in advance, it flagged 17 of 250 (6.8%) against the
15 allowed. So the stitched false-alarm rate stands at about 7-10%: treat a
stitched signal on a star with no TCE as unvetted. The two planets that
sample missed (TOI 810.02 at 90.8 d, TOI 6902.01 at 36.4 d) are not missed
for their 9-11 h transits: 810.02 is in the data but falls below the SDE 13
cut, and 6902.01's transits on a very bright star are as large as the
detrending residuals. Details:
`docs/experiments.md`.

## Two years stitched together

No star has 2-minute data in two consecutive years (TESS looked south in
year 1 and north in year 2), so a longer stitch joins alternate years:
sectors 1-13 + 27-39 or 14-26 + 40-55. The baseline is about three years and
the search runs to half of it, roughly three times the trial periods of one
year, so stitches spanning at least 14 sector numbers require **SDE 18**
instead of 13 (chosen on a paired sample, then fixed). Three samples drawn
after that, each searched as observed and upside down:

| sample | sectors | planets in range found | no-TCE stars with a signal, observed | upside down |
|---|---|---|---|---|
| South A | 1-13 + 27-39 | 1/1 | 5/100 | 7/100 |
| North A | 14-26 + 40-55 | 6/6 | 0/99 | 0/99 |
| South B | 1-13 + 27-39 | 15/15 | 9/149 | 9/149 |

Pooled: 22 of 22 planets and candidates in range found (the longest TOI
791.01 at 139.3 d), and an upside-down rate of 16/348 = 4.6% (2.8-7.3%).
Stars whose light curves cannot be read (negative median PDCSAP flux) are left
out of both the star and the planet counts.

South B ran as `tess.workflows.StitchedSample` on the Facetwork fleet: 100
chunks of 3 stars over six hosts, 21.8 h. The median star took 950-1,010 s per pass on one fast host
and 2,600-3,500 s on the fleet's mix, so a sample of this size is fleet work. The
search workers cap BLAS at one thread each (`multisector.one_thread`), which
keeps the hosts from oversubscribing but does not make a star faster.

South A was then searched three more times on the fleet, as hosts' CPUs were
booked per chunk and chunks were steered to the fast hosts. The signals were
the same as the CLI run every time, apart from SDE in the first or second
decimal. The wall clock was 12.3-14.9 h, against 11.3 h on the fastest host
alone, so for 140 stars one fast host is enough
([experiments.md](docs/experiments.md#the-stitched-search-on-the-fleet-2026-11-17-to-11-20)).

## Tests

```bash
pip install -e '.[dev]'
pytest
```

No test touches the network.
