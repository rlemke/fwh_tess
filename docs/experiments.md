# Experiment log

Every change to the search, and what it did, measured on the SAME sample:
sector 1, 60 TCE stars spread evenly over SPOC's SNR range (87 TCEs) + 40
seeded-random stars with no TCE (`python -m tesstransit.pilot --sector 1`,
`--seed 1`). Terms are defined in [definitions.md](definitions.md).

⚠️ Every threshold below was chosen while looking at this sample. Its numbers
are a development record, not a result: a threshold must be confirmed on a
sample it was not tuned on before it is quoted.

| Pilot | Change | Recovered | Alias | Outside grid | Not detected | Exhausted | No-TCE stars with a signal | s/star (8 workers) |
|---|---|---|---|---|---|---|---|---|
| 1 | Baseline: 1-d running median, BLS 0.5–13 d, durations 1–8 h, SNR ≥ 7.1, SDE ≥ 7 | 14 | 13 | 35 | 23 | 2 | 7 / 40 | 6.8 |
| — | Matcher fix: direct matches before aliases (TIC 350479101) | 14 | 13 | 35 | 23 | 2 | — | — |
| 2 | Duration capped by period (Kepler's law, ρ ≥ 0.1 ρ☉); grid to 0.25 d, + 0.5 h | **26** | 4 | 33 | 18 | 6 | **2 / 40** | 4.8 |
| 3 | Periods to 26 d, ≥ 2 transits with data; SDE on detrended periodogram, ≥ 11 | **32** | 4 | **0** | 34 | 17 | 8 / 40 | 6.4 |
| 4 | Per-transit veto (events other than the strongest ≥ SNR 3, red-noise σ) | 32 | 3 | 0 | 41 | 11 | 8 / 40 | 7.5 |
| 5 | Veto bug fixed: event depth from the out-of-transit mean, not 1.0 | 32 | 4 | 0 | 36 | 15 | 8 / 40 | 7.7 |
| 6a | Biweight (wotan) instead of running median, fixed 1-d window | 31 | 4 | 0 | 38 | 14 | 7 / 40 | 5.8 |
| 6b | Running median, one window per trial duration (3×) | 27 | 5 | 0 | 41 | 14 | 8 / 40 | 16.2 |
| 6c | Biweight, one window per trial duration (3×) | 27 | 6 | 0 | 43 | 11 | 7 / 40 | 15.2 |

**Current default: pilot 5** (running median, fixed 1-day window).

## What each step taught

1. **The grid decided more than the search.** The 13-day cap excluded 40% of
   TCEs before anything was searched: SPOC reports two-transit TCEs out to
   ~24 d.
2. **An 8-hour box every 0.5–1.1 days is not a transit.** Most early
   no-TCE "signals" were in transit 30–65% of the time. A physical duration
   cap removed them and, as a side effect, moved 10 eclipsing binaries from
   an alias to their true period.
3. **SNR alone accepts noise; SDE must be detrended.** On white noise the best
   of ~10⁷ boxes reaches SNR 6.4–7.8. Raw BLS power rises with period, so a
   plain SDE marked a real 2-transit planet (SNR 49) at 6.5.
4. **White-noise calibration does not transfer.** On real light curves the
   SDE gate failed both ways: no-TCE signals at SDE 11–76, missed TCEs whose
   best peak had SNR 10–75 but SDE 5.6–10.9.
5. **The veto is correct but is not what limits false alarms.** The no-TCE
   signals are consistent across events (the dip is present without the
   strongest event, SNR 3.9–9.5). Its first version vetoed real eclipsing
   binaries — a baseline bug, caught because the pilot recorded every veto.
6. **Detrending method barely matters; a per-duration window hurts.** A 3×
   window is safe for a box that matches the transit, but transits are
   longer than the box that finds them: four of five lost TCEs were 4–8 h
   transits at 10–14 d previously found with 3–4 h boxes. And the short-period
   no-TCE signals (TIC 260239272 at 0.356 d, 276936458 at 0.460 d) survived a
   6-hour window — evidence they are real periodic stars that SPOC did not
   turn into TCEs, not leftover variability. Unvetted either way.

## Operational

- Pilots 6b/6c first ran during a network loss: 33 and 100 of 100 fetches
  failed with `EndpointConnectionError`. Each failure was recorded per star,
  so the runs were visibly invalid rather than silently short. The S3 client
  now retries 10× with backoff; both were re-run clean.

## Hold-out check (2026-11-04)

Same configuration as pilot 5, on a sample sharing **no** stars with it
(`--seed 2 --holdout-of runs/pilot5-veto-fixed`): 60 TCE stars, one drawn
per SNR bin (91 TCEs), + 40 new no-TCE stars.

| Sample | In-grid TCEs | Recovered (incl. alias) | Not detected | Exhausted | No-TCE stars with a signal |
|---|---|---|---|---|---|
| Development (pilot 5) | 87 | 36 (41%) | 36 | 15 | 8 / 40 |
| Hold-out | 86 | 34 (40%) | 37 | 15 | 7 / 40 |

The development numbers hold on unseen stars: no sign that the tuning fitted
the sample. The hold-out's no-TCE signals are of the same kind — short
periods (0.29–2.1 d), many transits, some plainly eclipsing binaries (TIC
220507474: 6,939 ppm every 0.963 d).

## Why TCEs are missed

From what each search recorded (strongest rejected peak, vetoes, signals):

| Class | Development | Hold-out |
|---|---|---|
| Never the strongest peak | 29 | 29 |
| Found at the TCE's period, rejected by the SDE gate | 4 | 2 |
| A signal within 3% of the period but outside the match tolerance | 3 | 6 |

Thresholds are not the main limit. Of the 29 development misses that were never
the strongest peak, 20 have periods of 10–24 d (two or three transits), 6 have
durations above 8 h — beyond the longest box searched (**182 of 1,457
sector-1 TCEs are longer than 8 h**, 92 longer than 12 h) — and 3 have a SPOC
model SNR below 7.1.

## What became of the TCEs: the TOI catalogue

TCEs are unvetted detections. Joining each to the TOI catalogue (same star,
period within 1%, alias-aware):

| Outcome | Development | Hold-out |
|---|---|---|
| Recovered | 36 — 2 TOIs (1 CP, 1 KP) | 34 — 4 TOIs (3 CP, 1 EB) |
| Not detected | 36 — 1 TOI (PC: TOI 119.01) | 37 — 0 TOIs |
| Search exhausted | 15 — 0 TOIs | 15 — 0 TOIs |

**Every confirmed or known planet in both samples (5 of 5 CP/KP) was
recovered. Of 73 not-detected TCEs, 1 became a TOI.** Most of what the search
misses are TCEs SPOC's own vetting never promoted. ⚠️ "No TOI" is not proof of
a false alarm (vetting also uses later sectors), and seven TOIs are far too
few to quote a planet recovery rate — the sample was drawn across TCE SNR, not
across planets. Recovery against TCEs measures pipeline agreement; recovery
against TOIs is what bears on planets, and needs a sample built for it.

## Planet sample: every sector-1 TOI (2026-11-04)

`python -m tesstransit.planets --sector 1` — pilot-5 configuration, no tuning.
445 TOIs list sector 1; **230 are on 186 stars with a 2-minute light curve**,
and all 186 were searched (0 failures, 143 s on 8 workers). Each TOI is
matched against its own ephemeris and measured at it ("forced") on our
detrended flux; outcomes are defined in [definitions.md §3.6](definitions.md).

| Planet-like TOIs (CP, KP, PC) | n | Recovered | Missed, in data | Weak in sector | Outside grid / single |
|---|---|---|---|---|---|
| SPOC made a sector-1 TCE | 64 | **59 (92%)** | 5 | 0 | 0 |
| No sector-1 TCE | 138 | 3 | 1 | 84 | 45 + 5 |

**Against planets, the search recovers 92% of what SPOC detected in the same
sector, against 41% of raw TCEs.** CP + KP: 36 of 38; PC: 23 of 26. Of 28
EB / V / IS TOIs, 14 recovered (1 as an alias), 9 weak, 5 outside the grid.

The five TCE-backed misses:

| TOI | SPOC SNR | Forced SNR (ours) | Outcome | Reading |
|---|---|---|---|---|
| 200.01 (DS Tuc Ab, CP) | 25.4 | 0.9 | weak_after_detrend | Young, active star; the 1-day median leaves variability that swamps a 3.3 h transit. Our search reported three rotation residues at SNR 85–144 instead. |
| 140.01 (PC) | 11.5 | 2.8 | weak_after_detrend | A 1.12 d variable on the same star (SNR 55) dominates the noise. |
| 119.01 (PC) | 8.0 | 5.7 | weak_after_detrend | Near threshold in both pipelines. |
| 210.01 (PC) | 7.9 | 6.8 | weak_after_detrend | Near threshold in both pipelines. |
| 139.01 (CP) | 10.5 | 7.2 | not_detected | Two transits; our strongest peak was 14.3 d. |

So the remaining planet losses are **stellar variability, not the grid or the
thresholds**: the two clear ones are active or variable stars where SPOC's
detrending keeps a transit ours erases. That points at detrending that models
the star (e.g. a GP or iterative masked fit) rather than at the search.

Without a sector-1 TCE, almost nothing is in the sector-1 data — 84 of 88
in-grid TOIs are weak in the sector by our own forced measurement, which is
why SPOC needed more sectors for them. Of the 4 that are not, we recovered
3 that SPOC's sector-1 run did not make TCEs for (TOI 209.01, 487.02,
708.01, at our SNR ≥ 7.1 though forced 5.7–7.0 — near threshold) and missed
TOI 174.01 (CP, 2 transits, forced 11.3), which SPOC also missed in sector 1.

⚠️ Caveats. The forced SNR is measured at the known ephemeris, an upper bound
for a blind search. "Weak in sector" uses OUR noise model, which is the thing
that failed on DS Tuc; only where SPOC detected the TOI in this sector can a
low forced SNR be called our loss. 52 signals on these stars match no TOI;
they are unvetted. One sector, 64 TCE-backed planet-like TOIs: a 92% rate has
a binomial 1σ of about ±3.4 points.

### Two bugs the planet sample found

1. **Matcher epoch drift.** `_alias_of` wrapped the raw epoch offset by our
   period; with a TOI epoch ~350 orbits away, a 0.01% period difference
   became hours. Hot Jupiters found at SNR 340 were "not detected" (15 of 64
   TCE-backed TOIs). The reference epoch is now propagated with its own
   period first. Re-matching pilot 5 and the hold-out gives identical counts,
   as expected for in-sector TCE epochs.
2. **Catalogue ephemerides don't always reach back.** TOI 121.01's
   ephemeris, propagated 50 orbits, lands 12.4 h from transits both
   pipelines found. TCE-backed TOIs now use SPOC's in-sector epoch with the
   TOI period; others keep the catalogue epoch with its propagated
   uncertainty reported (1 of 151 exceeds the match tolerance).

## Detrending that follows the star (2026-11-05)

Each variant scored on all three samples: TCE-backed planet-like TOIs
(planet sample), TCEs recovered incl. alias and no-TCE stars with a signal
(development and hold-out samples).

| Variant | Planets (of 64) | Planet-sample signals matching no TOI | Dev: TCEs / no-TCE stars with signal | Hold-out: TCEs / no-TCE | s/star |
|---|---|---|---|---|---|
| Pilot 5: 1-day running median | 59 | 52 | 36 / 8 | 34 / 7 | 7.7 |
| **7a: clipped cubic spline, knots 0.5–3 d by BIC per star** | **61** | **29** | 34 / **4** | 35 / **5** | 5.1 |
| 7b: 7a + a 0.25–0.4 d knot layer for ≤ 2 h boxes on stars at the 0.5 d floor | 61 | 29 | 35 / 4 | 34 / 5 | 4.4 |

**New default: 7a.** Planets +2 net (gained DS Tuc Ab at SNR 59, 139.01,
210.01; lost 4186.01), false alarms on no-TCE stars roughly halved, and
signals on TOI stars that match no TOI down 44%. TCE agreement is flat
(dev −2, neither a TOI; hold-out +3 −2).

- **DS Tuc Ab** shows why: the 1-day median left flat-bottomed residuals ~1%
  deep on a 2.85 d, 2% rotation; the 0.5 d spline leaves ~0.2% wiggles, and
  the forced SNR went 0.9 → 7.1.
- **4186.01** was not eaten by the detrend (forced 13.4 → 11.1); an unrelated
  11 d peak (SNR 14) outranked its two transits. A near-threshold swap.
- **7b was dropped, and its code removed.** On TOI 140.01's star (a 1.12 d,
  0.25% oscillation) the flexible layer does expose the transit (forced 3.1
  → 7.9 at 0.3 d knots), but the stiff layer's residual harmonics at 0.887 d
  took all three signal slots first. And the 0.5 d floor is hit on 28–40% of
  stars, not a few: the layer added trials everywhere for no measured gain.
  Fixing 140.01 means not searching the stiff layer on such stars, which
  re-opens the long-transit loss of 6b/6c.
- On white noise the spline default keeps the noise peaks of the three
  test seeds below SNR 7.1 (5.3–6.6, vs 7.2–7.8 with the median).

Remaining TCE-backed planet misses with 7a: 140.01 (above), 119.01 (SPOC SNR
8.0, ours 6.5), 4186.01.

## Sector 2: the first sector nothing was tuned on (2026-11-05)

Spline default (7a), unchanged. `python -m tesstransit.planets --sector 2`
and `python -m tesstransit.pilot --sector 2` (seed 1: 60 TCE stars across
SPOC's SNR range + 40 random no-TCE stars). SPOC's sector-2 table: 1,062
TCEs on 726 stars; 15,994 2-minute light curves. 0 failed stars in either run.

| | Sector 1 | Sector 2 |
|---|---|---|
| TCE-backed planet-like TOIs recovered | 61 / 64 (95%) | **61 / 62 (98%)** |
| Confirmed + known planets among them | 38 / 38 | **40 / 40** |
| Planet-like TOIs with no sector TCE, recovered | 5 | **15** |
| TCE sample recovered (incl. alias) | 34 / 87 | 53 / 87 |
| No-TCE stars with a signal | 4 / 40 | 6 / 40 (10 signals) |
| Signals on TOI stars matching no TOI | 29 | 40 |

**Planet recovery holds on unseen data.** The one TCE-backed miss is TOI
214.01 (PC, 18.6 d, two transits, forced SNR 7.7; SPOC 8.4): near threshold
in both pipelines.

**TCE recovery is not comparable between sectors.** Sector 1's sample has a
median TCE period of 10.7 d (48 of 87 above 10 d); sector 2's 5.7 d (29 of
87). Short periods mean many transits. Sector 1, the mission's first, carries
many long-period TCEs that vetting discarded; the rate measures the
reference as much as the search.

**Fifteen planet candidates SPOC made no sector-2 TCE for were found** at
our SNR 7.6–13 (forced 5.0–11.4), five of them confirmed planets (125.02,
178.03, 206.01, 220.01, 237.01). SPOC reached these only by combining
sectors. A chance match is implausible (period within 0.5% AND transits
within half a duration), but these sit near threshold, where the search's
optimistic SNR (best of many trials) is largest.

### A bug the second sector found

`_tce_backed` paired each TOI with the FIRST TCE within 1% of any alias.
On L 98-59 (TOI 175) it gave planet d (7.4507 d) planet c's TCE (3.6905 d;
2x is 0.94% off) while d's own TCE (7.451 d) went unused, so d was scored
against c's transit times: "missed, weak after detrend", forced SNR 1.3,
for a planet SPOC found at SNR 23.7. Backing is now assigned per star like
the matcher (direct first, closest period, each TCE once, 0.5%). It changed
one TOI per sector: 175.02 is now recovered; in sector 1, 184.01 (an EB)
moved from a direct to an alias match. Sector 1's headline is unchanged.

## Sectors 1–13: the first year of the southern sky (2026-11-05)

Spline default, no further tuning; sectors 3–13 run back to back on 8
workers in 37 minutes. Per sector: every TOI listing it on a 2-minute star,
plus one TCE sample (60 TCE stars across SPOC's SNR range + 40 random no-TCE
stars). One star failed of ~4,000 (sector 4, TIC 300038935: median PDCSAP
flux negative, refused at load rather than searched).

| Sector | Planet TOIs SPOC detected, found | CP + KP | No-sector-TCE planets in data, found | TCE sample | No-TCE stars with a signal |
|---|---|---|---|---|---|
| 1 | 61 / 64 | 38 / 38 | 5 / 6 | 34 / 87 | 4 / 40 |
| 2 | 61 / 62 | 40 / 40 | 15 / 16 | 53 / 87 | 6 / 40 |
| 3 | 33 / 36 | 22 / 23 | 5 / 6 | 49 / 82 | 4 / 40 |
| 4 | 43 / 47 | 26 / 28 | 8 / 12 | 47 / 80 | 9 / 40 |
| 5 | 47 / 52 | 31 / 32 | 11 / 12 | 53 / 90 | 7 / 40 |
| 6 | 46 / 50 | 32 / 35 | 7 / 8 | 52 / 83 | 7 / 40 |
| 7 | 47 / 47 | 27 / 27 | 5 / 6 | 54 / 92 | 10 / 40 |
| 8 | 34 / 35 | 18 / 19 | 9 / 9 | 57 / 83 | 7 / 40 |
| 9 | 76 / 78 | 36 / 36 | 4 / 4 | 50 / 83 | 6 / 40 |
| 10 | 64 / 68 | 29 / 33 | 6 / 7 | 48 / 95 | 6 / 40 |
| 11 | 46 / 47 | 25 / 26 | 10 / 11 | 38 / 85 | 7 / 40 |
| 12 | 47 / 47 | 17 / 17 | 12 / 12 | 44 / 75 | 14 / 40 |
| 13 | 71 / 74 | 28 / 29 | 7 / 7 | 51 / 78 | 5 / 40 |

Pooled, with Wilson 95% intervals:

| Measure | Count | Rate | 95% interval |
|---|---|---|---|
| Planet-like TOIs SPOC detected in the same sector | 676 / 707 | **95.6%** | 93.8–96.9% |
| Confirmed + known planets among them | 369 / 383 | **96.3%** | 94.0–97.8% |
| Planet TOIs with no sector TCE, strong enough in the sector | 104 / 116 | 89.7% | 82.8–94.0% |
| TCE sample (in the period range) | 630 / 1,100 | 57.3% | 54.3–60.2% |
| No-TCE stars with a signal (unvetted) | 92 / 520 | 17.7% | 14.7–21.2% |

Sector 1–2's 100% on confirmed planets did not hold: 14 of 383 were missed
over the year. The rate is now measured to about ±2 points.

### The 31 TCE-backed planet misses

| Cause | Misses | Examples |
|---|---|---|
| Fast stellar variability (< 1 d) the 0.5 d knot floor cannot follow; its residual takes the signal slots and swamps the transit | ~10 | 1066.01 (KP, 13,793 ppm, forced 2.7: a 0.63 d variable), 6551.01, 540.01 (twice), 837.01, 140.01 |
| Near threshold in both pipelines (forced SNR ≲ 8.5, SPOC ≲ 9) | ~12 | 214.01, 697.01, 536.01, 1080.01 |
| Reached, then refused by the SDE gate | ≥ 2 | 216.02 (CP, TTV pair in resonance: best peak SNR 42 at a 4.27 d blend of both planets, SDE 8.3 < 11) |
| Multi-planet star: signal slots used up first | 2 | 561.01, 175.03 (L 98-59 b) |
| Other / not yet diagnosed | ~5 | 179.01 (forced 12.6), 1233.01 (forced 11.4; a peak at 14.16 d was rejected) |

The first two dominate, and only the first is a fixable loss: variability
faster than ~1 day needs either a variability model (a periodogram-driven
sinusoid fit, or a GP) or a knot floor tied to the trial duration, which
pilots 6b/6c and 7b showed costs long transits. Counts are from an automatic
classification and need a per-star look before quoting.

## Pre-whitening fast stellar variability, sectors 1–13 (2026-11-05)

`--prewhiten` (off by default): before the spline, divide out up to three
Lomb-Scargle periodicities faster than 1.5 d, each only if significant (FAP <
1e-4) and two-sided in the folded data (brightest-bin rise ≥ 0.3 × faintest-bin
dip), so transits and eclipses, which only dim the star, are left in. Same
stars as the default runs.

| Sectors 1–13 | Default (spline) | Pre-whitened |
|---|---|---|
| Planet-like TOIs SPOC detected, found | **676 / 707 (95.6%, 93.8–96.9)** | 657 / 707 (92.9%, 90.8–94.6) |
| Confirmed + known | 369 / 383 | 368 / 383 |
| No-TCE stars with a signal | 92 / 520 (17.7%) | **44 / 520 (8.5%)** |
| TCE sample | 630 / 1,100 | 487 / 1,093 |
| EB / V / IS TOIs found | 281 | 244 |
| Signals on TOI stars matching no TOI | 491 | 348 |

**Rejected as a default.** It did what it was built for: 10 planets gained, all
on fast variables (1066.01, 837.01, 540.01 twice, 4325.01, 4180.01, 140.01,
179.01, 4364.01, 175.03). But it lost 29, including pi Men c (144.01, sector 8)
and TOI 407.01 in five sectors, for a net −19.

Why, from the losses:

- **It fires on stars that barely vary.** On TOI 396's bright, quiet star it
  removed 40–50 ppm terms that only just pass the false-alarm test, which was
  enough to push 180–233 ppm planets under threshold.
- **The two-sidedness test does not separate.** A real win (1066.01's 0.63 d
  variable) scored 0.43; a loss (4181.01, a 24,380 ppm dip every 0.6 d,
  probably an EB) scored 0.48. No threshold keeps one and drops the other.
- **The fit absorbs part of the transit** on variable stars (407.01: forced
  SNR 14 → 5.8): clipping individual low points does not protect a transit
  whose depth is comparable to the per-point scatter.
- **It removes what SPOC also reports**: contact binaries and short-period
  variables are TCEs and EB/V TOIs, so agreement drops (630 → 487 TCEs).

What it does well, it does very well: no-TCE stars with a signal halve (92 →
44), and stray signals on TOI stars fall 29%. A variant worth testing gates
it on amplitude relative to the noise (so quiet stars are left alone) and
masks the strongest BLS events before fitting; or use it as a second pass only
on stars where the default leaves a sub-day variability peak.

### Version 2: gated, with transit masking (2026-11-05)

Pre-whitening only while the hour-binned spline residual scatters ≥ 2× white
noise, and the variability fit refitted without stretches dipping below 3σ in
1-hour running means (b29d381). Same stars, sectors 1–13.

| Sectors 1–13 | Default (spline) | Pre-whitening v1 | **Pre-whitening v2** |
|---|---|---|---|
| Planet-like TOIs SPOC detected, found | 676 / 707 (95.6%) | 657 (92.9%) | **682 / 707 (96.5%, 94.8–97.6)** |
| Confirmed + known | 369 / 383 | 368 | **373 / 383** |
| No-TCE stars with a signal | 92 / 520 (17.7%) | 44 (8.5%) | 70 / 520 (13.5%) |
| EB / V / IS TOIs found | 281 | 244 | 280 |
| Signals on TOI stars matching no TOI | 491 | 348 | 410 |
| TCE sample | 630 / 1,100 | 487 | 539 / 1,097 |

**Planets: 8 gained, 2 lost (+6).** Gained, all on fast variables: 140.01,
540.01 (twice), 865.01, 4325.01, 4180.01, 837.01, 1066.01. Lost: TOI 252.01 in
sectors 2 and 11, a 1.002 d planet on a star varying at 0.998 d, which no
periodicity filter can separate. The gate restored every v1 loss checked.

**The TCE-sample drop is SPOC's false alarms, not planets.** All 109 TCEs v2
stops recovering never became TOIs, and 107 have periods under 1.5 d (median
0.36 d): stellar variability SPOC flagged and its vetters rejected. 18 TCEs
were gained, one a known planet. EB/V TOIs are unchanged (281 → 280).

The planet gain is small next to the interval (+0.9 points, intervals
overlap), but it is paired, same stars, and every gain and loss has a
mechanism. A sign test on 8 gained vs 2 lost gives p ≈ 0.055 (one-sided).

**Adopted as the default (2026-11-06).** `tesstransit.pilot` and
`tesstransit.planets` now pre-whiten by default with the spline
(`--no-prewhiten` turns it off; the median and biweight detrenders ignore
it). `SearchConfig` itself still defaults to off, so library callers opt in
with `prewhiten_max_period_days=1.5`. The published page and dashboard show
the v2 runs, as scorecard variant 7c. Its sector-1 hold-out (seed 2, same
stars as `holdout-spline7a`) found 30 of 86 TCEs against 7a's 35, and
signals on 2 of 40 no-TCE stars against 5, the same trade as sectors 1-13.

## FFL workflow reproduces the CLI runs (2026-11-06)

`tess.workflows.BuildResults` over sectors 1-13, run in memory with the real
handlers and the real search (8 workers per chunk, chunks of 50), against the
same TOI catalogue copy as the published runs: 85 chunks, each searched once,
46 minutes. Against the CLI's pre-whitened runs:

- 25 of 26 run directories are identical: `tois.csv` / `matches.csv`,
  `results.jsonl` (timings aside) and `summary.json`.
- The 26th, sector 4's planets, differs only in the text of one error: TIC
  300038935 (negative median PDCSAP flux) fails in both, but the message
  carried the local scratch path. Errors now name only the file.
- The page's embedded data is identical: 3,149 TOI rows, the sector 2-13 TCE
  sample rows, and the scorecard. Sector 1 matches the published development
  sample; the published page also shows a hold-out, which `BuildResults` does
  not run.

## False-alarm rate from inverted light curves (2026-11-06)

The thresholds (SDE 11, SNR 7.1) were set on synthetic white noise. To
measure the false-alarm rate on real TESS noise, the 1,300 sample stars of
sectors 1-13 (the same stars, seeds and pre-whitened search as `s{N}-pilot-pw2`)
were searched again with the flux inverted (`2 - flux`, `pilot --invert`, Kepler
DR25's test). A transit becomes a brightening that a dip search cannot find,
so every inverted signal is a false alarm. 1,298 stars searched; ~1 min per
sector of 100 stars.

**No-TCE stars: 73 of 520 (14.0%, 11.3-17.3%) give an inverted signal; the
normal search gives a signal on 70 of the same 520 (13.5%, 10.8-16.7%).** The
rates are the same, so the no-TCE signals are, as a group, what false alarms
alone produce. They also look alike: under 1 day for 87 of 122 inverted and
98 of 118 normal signals, with many transits each. That is periodic stellar
variability surviving pre-whitening, not white noise, which a threshold
cannot separate from a transit.

**Stars with a deep real signal are not neutral under inversion.** Inverted,
75% of TCE stars give a signal. Of those, 81 match a TCE's ephemeris and all
81 are TCEs that never became TOIs (variability SPOC flagged). Recovered
planets show the mechanism: every one whose period reappears inverted is deep
(4,000-37,000 ppm: TOI 418.01, 187.01, 507.01, 656.01, 781.01, 1084.01 ...),
and the inverted signal sits at P, P/2 or P/3, wider and much shallower -- the
flattening around the inverted transit, now a large bump, leaves dips beside
it. Eclipsing binaries do the same. So the false-alarm rate is taken from the
no-TCE stars only.

**A stricter cut costs planets faster than it removes false alarms**
(false alarms per no-TCE star, inverted | planets SPOC detected in the sector,
found again; recovery at each cut from the matched signal and every signal
ranked above it):

| cut | false alarms | planets |
|---|---|---|
| SDE 11, SNR 7.1 (current) | 14.0% | 682 / 707 (96.5%) |
| SDE 12 | 11.9% | 676 (95.6%) |
| SDE 13 | 10.8% | 667 (94.3%) |
| SDE 14 | 9.8% | 657 (92.9%) |
| SDE 16 | 8.1% | 639 (90.4%) |
| SDE 20 | 5.4% | 593 (83.9%) |
| SDE 11, SNR 10 | 10.4% | 634 (89.7%) |

The current cut is kept. Looser cuts cannot be scored from these runs (a
signal the current cut rejected was never matched), but they only add false
alarms: 16.0% at SDE 10, 21.5% at SDE 9.

**A symmetry veto was tried and rejected.** Dropping a normal signal whose
period (or 2x, 1/2, 3x, 1/3) also appears in the same star's inverted search
would remove 46% of no-TCE signals, but also 10 of 57 recovered planet signals in the
sample (18%), all deep hot Jupiters, for the reason above.

**For a full-sector run** this means about 14% of the ~16,000 stars per sector
-- some 2,200 -- will report a signal that is a false alarm. Those signals
stay unvetted; separating them needs a shape test (odd/even depths, secondary
eclipse, transit shape), not a stricter threshold.

## Completeness from injected transits (2026-11-06)

`python -m tesstransit.inject` puts ONE synthetic transit into the real
PDCSAP flux of a star, before detrending, and searches it with the unchanged
pipeline (pre-whitening on). The stars are the 520 no-TCE stars of the
`s{N}-pilot-pw2` samples, 6 independent injections each: 3,120 searches, none
failed, ~70 s per sector on 12 workers. Per injection: period log-uniform
0.5-13 d (at least two transits on data), impact parameter 0-0.9, the duration
a Sun-like star gives, a trapezoidal shape, and an **expected SNR**
log-uniform 4-40 that sets the depth from the star's own scatter
(`depth = snr * sigma / sqrt(n_in)`, `sigma` the MAD of the detrended,
un-injected flux). Recovered = matched at the injected period and epoch, or
an alias, with the TCE-matching tolerances (43 of 1,887 were aliases).

**Recovery by expected SNR** (all stars | stars the normal search did NOT
pre-whiten, 82% of injections):

| expected SNR | all | without fast variability |
|---|---|---|
| 4-6 | 3.7% | 4.3% |
| 6-7 | 18.4% | 22.1% |
| 7-8 | 43.3% | 51.2% |
| 8-10 | 56.0% | 68.8% |
| 10-12 | 75.0% | 92.7% |
| 12-15 | 76.8% | 91.3% |
| 15-20 | 83.3% | 98.7% |
| 20-40 | 90.1% | 98.8% |

A logistic fit puts 50% at SNR 7.9 and 90% at 11.8 for ordinary stars (all
stars: 9.6 and 21.2). The search's measured SNR on a recovered injection is
0.95 of the expected (16-84%: 0.84-1.09), so the 7.1 threshold sits at an
expected SNR of ~7.5, where the curve crosses 50%: on white-ish noise the
pipeline loses almost nothing to detrending. Period, impact parameter, number
of transits and duration barely matter above SNR 15 (84-92% in every bin; 2
transits 84%, 20+ 90%).

**The 10% loss at high SNR is the pulsating stars.** Of 92 injections missed
at expected SNR >= 20, 83 are on the 93 stars (18%) whose normal search
removed a periodicity; on every other star 9 of 775 are missed. Measured at
the injected ephemeris with red-noise uncertainties, a sample of those misses
has SNR 2-13 (median ~5) against an expected 20-40: the white-noise SNR
overstates what can be detected on a pulsator, and the search stops on the
star's own variability first (74 of 92 stop below threshold). In 6 of 25
checked, the search had the right period at SNR > 7.1 but SDE 7-11: the
pulsations widen the periodogram, so the SDE cut is what rejects them.

**Pre-whitening helps on exactly those stars.** The same 558 injections on the
93 pre-whitened stars, searched with it on and off: at expected SNR >= 20,
48% found with it, 36% without. At SNR >= 15 it rescues 35 injections and
loses 7 (3 of them where a removed period is a sub-harmonic of the injected
one); where both find the transit the SNR is the same (median ratio 1.01).

**So**: on the ~80% of stars without fast variability the search is complete
to ~99% above expected SNR 15 and at the level its threshold promises. On
pulsating stars completeness is about half even for strong transits, and a
better treatment of their variability (a fuller pre-whitening, or a red-noise
aware SDE) is the lever, not a lower threshold, which the false-alarm test
shows is already spent on the same stars.

## Pre-whitening v3: more terms, faster periods (2026-11-06)

The injections showed pulsating stars are where completeness is lost, so the
pre-whitening was tuned on them, then checked on everything. `--set
FIELD=VALUE` (on `pilot`, `planets` and `inject`) overrides any `SearchConfig`
field, and `inject --replay` re-searches the identical injected transits, so
each variant is paired with the default star by star.

**Screen** (69 no-TCE stars whose default search used all three terms, 414
injections, the same stars inverted, and the 18 TCE-backed planets on
pre-whitened stars): ten terms instead of three found 68 of 171 injections at
expected SNR >= 15 against 52; adding periods down to 0.01 d (delta Scuti
modes under an hour) gave 73; lowering the gate to 1.5 gave 74 with false
alarms 23 -> 17 of 69. Twenty terms or fifteen gained nothing over ten.
Extending the period range to 3 d lost 2 of the 18 planets and was dropped.

**Full check, sectors 1-13**, both candidates against the default (pw2):

| | Default | pwA: 10 terms, 0.01 d, gate 1.5 | **pwB: 10 terms, 0.01 d** |
|---|---|---|---|
| planets (TCE-backed TOIs) | 682/707 | 681 (+2 −3) | **682 (+1 −1)** |
| false alarms (inverted, 520 no-TCE stars) | 73 (14.0%) | 57 (11.0%) | 70 (13.5%) |
| signals on no-TCE stars (normal search) | 70 | 53 | 66 |
| pilot TCEs recovered | 539/1097 | 519/1098 | 536/1099 |
| injections found, pulsators, SNR >= 15 | 88/229 | 115 (+38 −11) | **112 (+31 −7)** |
| injections found, other stars, SNR >= 15 | 1064/1077 | 1058 (+2 −8) | **1065 (+1 −0)** |
| planet run wall time | 25 min | 25 min | 25 min |

The lower gate removes more false alarms, but it also starts pre-whitening
quieter stars: 8 injections lost on ordinary stars, a planet net lost, and 8 of
its 36 lost pilot TCEs are on stars only it pre-whitens, often at the TCE's own
period (0.604 d TCE, 0.6035 d term removed). pwB keeps the gate at 2, so it
changes only stars already pre-whitened, and is the new default
(`prewhiten_max_terms=10`, `prewhiten_min_period_days=0.01`). Every pilot TCE
either variant loses is a non-TOI signal at 0.25-1.4 d, i.e. variability or a
contact binary that the pre-whitening now removes as intended.

Completeness with the new default (groups as above, by the default run's
pre-whitening):

| | 50% found at | 90% found at | found, expected SNR >= 20 |
|---|---|---|---|
| all stars | SNR 9.4 (was 9.6) | SNR 19.7 (21.2) | 92.0% (90.1%) |
| stars without fast variability | 7.9 (7.9) | 11.7 (11.8) | 99.0% (98.8%) |
| pulsating stars | 24.7 (28.8) | 56.2 (60.6) | 57.9% (47.8%) |

Pulsators remain the weak spot: ~40% of strong transits on them are still
missed. What is left is not periodic enough to fit with sinusoids
(amplitude-modulated modes, beating) and needs a red-noise-aware detection
statistic rather than more terms.

## Red-noise-aware power (2026-11-06; kept off)

`red_noise_power` divides each trial duration's BLS power and SNR by beta^2
and beta, beta being the scatter of the flux binned to that duration over
the white-noise prediction (Pont et al. 2006), so a box the length of a
pulsation residue no longer looks significant. Screened on the 69 no-TCE
stars whose default search used every pre-whitening term (414 injections,
the same stars inverted, 18 TCE-backed planets), with v3 pre-whitening:

| | strong injections found (SNR >= 15, of 171) | false alarms (of 69) | planets (of 18) | s / search |
|---|---|---|---|---|
| default | 73 | 20 | 14 | 2.4 |
| red-noise power | 68 (+2 −7) | 13 | 14 | 8.0 |
| red-noise power, SDE 9 | 68 | 16 | 14 | 8.8 |
| red-noise power, SNR 6 | 76 | 18 | 15 | 8.7 |

Measured honestly, the transits still missed on pulsators are weak: scaling
the significance by the red noise cuts false alarms by a third and finds no
more of them. Lowering the cut to SNR 6 to compensate is a wash inside the
counting noise, at 3.6x the run time, and would loosen the cut on ordinary
stars (beta ~ 1). So the option stays off; it is a false-alarm lever if one is
needed, not a completeness one. The ~40% of strong transits missed on
pulsators are, at their real red-noise SNR, mostly below any threshold that
keeps the false-alarm rate.

## Shape tests: planet or eclipsing binary? (2026-11-06)

`python -m tesstransit.vet` recomputes three tests at our own signal's
ephemeris on the flattened light curve, for every TOI the sectors 1-13
planet runs (`s{N}-planets-pwB`) recovered whose TFOPWG disposition is a
planet (CP, KP) or an eclipsing binary (EB): 672 signals on 639 stars.
Uncertainties come from the flux binned to the transit duration, so red
noise is included.

- **odd/even**: mean depth of odd and of even transits; an EB of two similar
  stars, found at half its period, alternates.
- **secondary**: the dip at phase 0.5, same duration, with the primary
  masked first (left in, it pulled the baseline down and every hot Jupiter
  read as a negative secondary).
- **V-shape**: full-box depth over central-half depth, ~1 for a flat bottom,
  2/3 for a pure V.

Significance alone over-flags planets: at 3 sigma, 45 of 403 planets failed
something, because on a deep hot Jupiter a 2% odd/even difference or a real
thermal secondary is already significant. Each test therefore also needs a
SIZE. A grid over the size cuts, capped at 3% of planets flagged, picked
the same thresholds tuned on odd sectors (tested on even) and on even
(tested on odd): odd/even > 3 sigma AND > 30% of the depth; secondary > 3
sigma AND > 5% of the primary; shape ratio < 0.7.

| held-out sectors | planets flagged | EBs flagged |
|---|---|---|
| even (tuned on odd) | 4/185 | 36/123 |
| odd (tuned on even) | 6/218 | 40/142 |
| all sectors | 10/403 (2.5%) | 76/265 (29%) |

(Four stars first failed with no data at phase 0.5; with that handled, 405
planets and 267 EBs, the same 10 and 76 flagged.) The secondary eclipse
does most of the work (58 of the 76). Most EB TOIs
pass: their median depth is 3,200 ppm against 6,200 ppm for the planets,
the mark of a binary diluted by a brighter neighbour, whose dip has a
planet's shape. Telling those apart needs the target pixels (a centroid
shift), which this search does not read.

Applied to what nobody has labelled: 19 of 385 recovered PC TOIs (4.9%) and
18 of 105 signals on no-TCE pilot stars (17%) fail a test.

## Planets SPOC's single-sector search did not flag (2026-11-06)

The planet runs search every TOI on a star with a 2-minute light curve,
including planet-like TOIs with no SPOC TCE in that sector: 1,896 such
TOI-sectors over sectors 1-13. Most are out of reach in one sector (830 too
weak at their known ephemeris, 261 with too few transits, 631 outside the
period grid, 53 single transits). Of those within reach:

| found by | found | missed | |
|---|---|---|---|
| QLP only (MIT's FFI pipeline) | 8 | 1 | 89% |
| SPOC, other searches (other sectors, multi-sector) | 98 | 10 | 91% |

So on planets SPOC's same-sector search did not report, the search does as
well as on those it did. 200 of the 209 QLP-only TOI-sectors are out of
reach in one sector, which is what stitching sectors addresses.

## Stitched sectors 1-13: a pilot (2026-11-06)

`python -m tesstransit.multisector` flattens each sector with the
single-sector spline (pre-whitening included), stitches them, bins to 10
minutes and searches 1 d to half the baseline, about 355,000 periods per
star against 24,000 for a sector. Sample: 6,911 stars have 2-min data in at
least nine of the thirteen sectors. Of those, 150 were drawn from stars with
a TCE in SPOC's own sectors 1-13 search (265 TCEs) and 50 from stars with
none. Each search took ~250 s per star with 12 in parallel. The same 200
stars were run again inverted.

Of the 265 TCEs, 62 were found. Most of the rest were out of reach by
design:

| TCE period | found | why the rest were missed |
|---|---|---|
| under 1 d | 22 of 110 (at a multiple) | 88 below the grid |
| 1-13 d | 29 of 54 | 14 not detected, 11 search exhausted |
| 13-26 d | 6 of 6 | |
| 26-180 d | 5 of 56 | 38 not detected, 12 search exhausted |
| over 180 d | 0 of 39 | above the grid (half the baseline) |

All 9 TOIs in the sample were found: the TOI 700 system (9.98, 16.05 and
37.43 d), 713.01 (36.0 d) and .02, 187.01, 867.01 (15.4 d) and 705.01
(47.0 d). Most SPOC multi-sector TCEs at 26-180 d are near its own
threshold (SNR 7-10) and not TOIs.

⚠️ **False alarms at the single-sector thresholds (SNR 7.1, SDE 11).** On
the 50 stars with no TCE, the search put a signal on 21 of them, and on 22
of them when inverted. In both runs these are mostly two-transit signals at
40-170 d. With 15 times the trial periods, two coincident dips in a year of
data clear SDE 11 easily. Cuts measured on the same runs (signals from the
full run, kept if they pass):

| cut | stars without a TCE flagged, normal | inverted | TCE matches kept |
|---|---|---|---|
| none (SNR 7.1, SDE 11, 2 transits) | 21 / 50 | 22 / 50 | 62 / 62 |
| 3 transits | 13 / 50 | 8 / 50 | 61 / 62 |
| 3 transits, SNR 10 | 4 / 50 | 3 / 50 | 55 / 62 |
| 3 transits, SDE 15 | 5 / 50 | 3 / 50 | 60 / 62 |
| 3 transits, SDE 15, SNR 12 | 2 / 50 | 0 / 50 | 49 / 62 |

Three transits and SDE 15 gives 6% inverted (Wilson 2-16%), against 13.5%
for a single sector. That was chosen on this pilot, and the search itself
was run at SDE 11, so a raised threshold could change which later signals
are tried. It needs a fresh sample run at those settings before it is a
default; the code still searches at SDE 11. On the TCE stars the inverted
run flags 53-130 of 200 under any of these cuts. Those are mostly
short-period signals on variable stars and binaries, where an inverted
light curve still has periodic dips, so they say nothing about quiet stars.

### Hold-out at 3 transits, SDE 15 (2026-11-07): the cut does not hold

A fresh 200 stars (seed 2, `--holdout-of runs/ms-pilot`, no star shared
with the pilot; 150 with a TCE, 305 TCEs, and 50 without), this time
searched AT the cut (`--set sde_threshold=15 --set min_transits=3`), once
normally and once inverted. Runs `ms-holdout` and `ms-holdout-inv`, ~48 min
each with 12 workers (light curves cached in `lc_ms_ho`, 4.1 GB).

| | pilot (cut applied afterwards) | hold-out (searched at the cut) |
|---|---|---|
| stars without a TCE flagged, normal | 5 / 50 | 4 / 50 |
| stars without a TCE flagged, inverted | 3 / 50 (Wilson 2-16%) | **8 / 50 (Wilson 8-28%)** |
| planet-like TOIs found | 9 / 9 | 5 / 6 |
| TCEs found, 26-180 d | 5 / 56 (at SDE 11) | 1 / 71 |

The inverted rate is 16%, no better than a single sector's 14%. Six of the
eight inverted signals are still long-period, 27-119 d, so a third transit
does not stop coincident dips once there are 355,000 trial periods. The
other two are at 1.01-1.02 d. The 3 / 50 on the pilot was a cut chosen on
the data it was scored on.

The planets are fine: TOI 813.01 at 84 d was found, as were 210.01, 789.01
and .02. The miss is 789.03 (8.04 d), the third planet of that star, which
went to search exhaustion. But at SDE 15 only 1 of 71 TCEs at 26-180 d was
found, against 5 of 56 at SDE 11, because SPOC's own long-period TCEs sit
near its threshold.

**Not adopted.** The stitched search keeps the single-sector defaults, and
its long-period signals stay unvetted: about one quiet star in six gets a
false one. A threshold alone does not fix this. Two candidates are an
individual-transit test (each event should be significant on its own,
which a pair of coincident noise dips is not) and calibrating the SDE
against the trial count per period range instead of using one value for
the whole grid.

## Transit-timing variations: TOI 216 (2026-11-06)

`python -m tesstransit.ttv` times every transit on the stitched sectors
1-13 light curve (a trapezoid slid across the predicted time, the error
from chi-square + 1) and fits one fixed period through the times. TOI 216 is
a pair near 2:1 resonance that the single-sector search missed because its
transit times wander.

Two traps, both measured on it, are now handled in the code. The
catalogue ephemeris does not carry back: TOI 216.02's, 58 orbits from
sectors 1-13, puts every trial time where there is no transit (folded depth
~0 ppm). So the ephemeris is first refined by a narrow BLS search (±3% in
period) on this data. And refined alone, 216.02 locked onto 216.01 at half
its period, so on a multi-planet star the deepest is timed first and its
transits masked.

| | period (this data) | transits timed | O − C range | timing error | chi² / dof |
|---|---|---|---|---|---|
| TOI 216.01 | 34.554 d | 8 | −23 to +22 min | ~1 min | 362 |
| TOI 216.02 | 17.073 d | 15 | −90 to +56 min | 3-8 min | 100 |

Both curves are smooth over the year and opposite in phase, 216.02 early
while 216.01 is late: the exchange of energy between two resonant planets,
the lighter inner one swinging more. No fixed period fits either, which is
why each looked weak to a fixed-period search in single sectors.

### Null test: chi² / dof does not single TOI 216 out

The same timing was run on every signal of the stitched pilot (above) with
at least four transits: 201 signals, most of them not TTV systems. Median
chi² / dof is 33, the 90th percentile 87, and 16 of 201 exceed 100. TOI
216.02's 100 is ordinary among them; only 216.01's 362 sits in the tail, and
deep eclipsing binaries go higher still (11,500 and 2,400). Two causes,
split by the signal's SNR per transit (its SNR over √transits):

| SNR per transit | signals | median chi² / dof | median max \|O − C\| |
|---|---|---|---|
| under 2 | 140 | 33 | 197 min |
| 2-5 | 37 | 39 | 161 min |
| 5-10 | 8 | 62 | 51 min |
| 10-30 | 5 | 10 | 20 min |
| over 30 | 11 | 24 | 9 min |

- Below ~5 a single transit is not detected on its own. The "time" is the
  lowest noise point within ±1 duration (O − C near the window's limit),
  and chi² + 1 on a noisy chi² curve understates the error.
- Above ~10 the times are real, but chi² / dof still sits at 4-25. The
  confirmed single planets here (TOI 700.01 and .02, 705.01, 713.01) give
  3-7, so the errors are about 2× too small even when timing works. The
  likely causes are 10-minute binning, the fixed 15% ingress and red noise.

So chi² / dof is not a detection statistic as it stands. TOI 216 was
recognised by its O − C curves: smooth over a year and opposite in phase,
which noise does not produce. Before timing could screen a sample, it would
need errors calibrated on these planets (or bootstrapped), a per-transit SNR
floor of ~10, and a test for a smooth O − C rather than a large chi².

### The two-event veto (2026-11-07): adopted for the stitched search

The hold-out's eight inverted false alarms were nearly all two strong dips
plus a weak third event. The existing veto drops ONE event (the strongest)
and asks the rest to show the dip at SNR 3, which the second dip alone
satisfies. `min_snr_without_two_strongest` drops the TWO strongest. A real
transit is in every event, so the rest still show it, and a dip pair does
not. A vetoed peak has both events masked and the search goes on.

Scored afterwards on the stored signals (each event's SNR recomputed from the
cached light curves, the star's other signals masked), stars without a TCE
with an inverted signal, of 50:

| | without | with the two-event test at SNR 3 |
|---|---|---|
| pilot, SDE 11 | 22 | 7 |
| pilot, SDE 13 | 7 | 2 |
| hold-out, SDE 15 (searched at 3 transits) | 8 | 1 |

Planet TOIs kept: 9 of 9 and 4 of 4. TCE matches kept: 48 of 50 (one is a
two-transit TCE, which the test rejects by design) and 63 of 63. A ratio
form (the weaker events' mean SNR over all events') did not separate: many
of the pilot's inverted signals with 3+ events are as even as a planet.

Both samples had now been looked at, so the decision went to a third.
**Fixed before running:** SDE 13 with the two-event test at SNR 3, on 200
fresh stars (seed 3, `--holdout-of` both earlier runs); adopt for the
stitched search if at most 4 of 50 stars without a TCE give an inverted
signal and no planet TOI is lost except by design. Runs `ms-v3`,
`ms-v3-inv` (~60 min each; cache `lc_ms_v3`).

| | result |
|---|---|
| stars without a TCE, inverted signal | **3 / 50** (6%, Wilson 2-16%) |
| stars without a TCE, normal signal | 5 / 50 |
| planet-like TOIs in the grid | 9 / 9, incl. 1209.01 at 40.7 d |
| TCE matches (incl. aliases) | 66 / 289 (hold-out 68 / 305 at SDE 15) |

The missed planet TOI is 199.01 at 314.6 d, above the grid (half the
baseline). Of the three inverted false alarms, two are 1.04 and 1.15 d
signals that appear in both directions (variability, which the single-sector
search also reports), and one is a 37.9 d, 5,000 ppm event at SNR 30. The
long-period dip pairs are gone. **Adopted** as `multisector.STITCHED_DEFAULTS`
(the single-sector `SearchConfig` keeps it off). 50 stars cannot pin the rate
down; its 95% range still reaches the single-sector 14%.

A targeted check, not part of any sample: TOI 214 (TIC 167415965, 12
sectors), whose two planets were in the archive's November 2026 additions,
was missed in 11 of 12 single sectors. Stitched, both are found at either
setting: 18.5523 d at SNR 28.5 and 9.6958 d at SNR 11.1, with the rest at
SNR 19.0 and 7.6 after the two strongest transits are dropped.

## The false-alarm rate on 250 fresh stars (2026-11-07): 10%, not 6%

The adopted default (SDE 13, two-event test at SNR 3) run unchanged on 250
stars without a TCE, none in an earlier sample (seed 4, `--n-tce 0`,
`--holdout-of` all three earlier runs), searched inverted and as observed.
Runs `ms-fa250-inv`, `ms-fa250` (~55 min each; cache `lc_ms_fa`).

| | stars with a signal, of 250 | Wilson 95% |
|---|---|---|
| inverted | **26** (10.4%) | 7.2-14.8% |
| inverted, pooled with `ms-v3` (29 / 300) | 9.7% | 6.8-13.5% |
| as observed | 17 (6.8%) | 4.3-10.6% |

So the 3 / 50 of `ms-v3` was the low end of its range. The stitched search's
rate is lower than a single sector's 14% (10.8-16.7%) but the two ranges
overlap. The false alarms are two different populations:

| period | inverted, stars | as observed, stars |
|---|---|---|
| 1.0-2.5 d | 14 | 14 |
| 4.7 d | 1 | 0 |
| 33-150 d | 12 | 3 |

**Short periods: stellar variability.** Most of these are the same stars at the
same period in both directions (e.g. TIC 309657720 at 1.286 d, 150437899 at
1.319 d, 220411074 at 1.60 d, 142018697 at 1.85 d, 150391740 at 1.87 d), with
depths of 30-1,100 ppm and 3-4 h boxes. A signal found in both directions
is symmetric, and a transit is not. These stars are periodic, either just above
the 1.5 d pre-whitening limit or below it but not removed by its gates.

**Long periods: data edges.** The long-period signals pass the two-event
test only barely (11 of 14 inverted have SNR 3.1-4.8 with the two strongest
transits left out). Their events sit at the start or end of a data segment
(a sector start or the mid-sector downlink gap): **17 of 59 events lie within
0.5 d of an edge**, where only 9.7% of the data is, and 12 of the 17
long-period signals have at least one such event. Several share a time
across unrelated stars (four at BTJD 1491.6-1491.8, the start of sector 7).
The ramp at a segment edge, which the spline does not follow, is mostly a
brightening: inverted, it becomes a dip, which explains 12 stars inverted
against 3 as observed.

Not yet tested, each to be fixed in advance and scored on a fresh sample:
(1) leave out the first and last ~0.5 d of each segment, or veto an event
that lies within 0.5 d of an edge; (2) a both-directions test, a signal whose
period the inverted search also finds is variability, not a transit.
Scored afterwards on these stars, only as a guide: the edge rule would leave
3 of the 12 inverted long-period stars, and inverted 26 → about 17.

### Edge trim and both-directions test: checked afterwards, then fixed in advance

Two options in `SearchConfig`, both off by default: `edge_trim_days` (drop
data within that much of a segment edge) and `opposite_snr_ratio` (the
both-directions test; see the field's comment). Re-searched afterwards on
stars already seen (the 26 + 17 flagged stars without a TCE from the
250-star run, and every star where `ms-pilot`, `ms-holdout` or `ms-v3`
recovered a planet TOI or TCE):

| | inverted, of 26 | as observed, of 17 |
|---|---|---|
| edge trim 0.5 d | 14 | 13 |
| both-directions, ratio 0.5 | 16 | 9 |
| both | 9 | 7 |

What this check found:
- **The both-directions test needs many events.** TOI 813.01 (3 events at
  83.8 d) was vetoed: the brightening is the best of ~1,000 trial phases, so
  noise reached SNR 8 against the dip's 9.7. Now only signals with at least
  10 events (`opposite_min_events`) are tested; all the variability false
  alarms were under 5 d.
- **A ratio of 0.5 is too low.** TOI 787.01 (2.13 d) had a brightening at
  0.52 of its dip. Scored afterwards: inverted stars left 9/11/13 of 26 at
  ratios 0.6/0.7/0.8, and known signals kept 54/65/66 of 77. Most of the
  known signals lost are SPOC TCEs at 0.3-1.7 d with no TOI, the same
  variability. 0.7 was chosen for its margin above 787.01.
- **A bug in peak selection, exposed by the trim.** On TOI 802.01, one strong
  single dip made a peak at every period that put its other transits in
  gaps, and these 500 neighbouring grid points used up `max_peaks_tried`
  before the planet's peak was reached ("no_multi_transit_peak"). The budget
  now counts distinct failed epochs, so 802.01 is found again (SNR 10.1). This
  changes the default search as well.

**Fixed before running:** `--set edge_trim_days=0.5 --set
opposite_snr_ratio=0.7` (`opposite_min_events` 10, `opposite_min_repeat_snr` 3)
on the stitched defaults, on 150 TCE stars + 250 stars without a TCE, none in
an earlier sample (seed 5, `--holdout-of` all four earlier runs), inverted and
as observed. Runs `ms-v4-inv`, `ms-v4`; cache `lc_ms_v4`. Adopt as the
stitched default if (a) at most 15 of 250 stars without a TCE give an inverted
signal (6%, against 26 of 250 before), and (b) every planet TOI (CP/KP/PC) in
the grid with at least 3 transits is found.

**Result (2026-11-08): fails (a), not adopted.** Runs `ms-v4-inv`, `ms-v4`
(400 stars; one failed, TIC 55497082, with negative PDCSAP flux in sector 13).

| | result | condition |
|---|---|---|
| stars without a TCE, inverted signal | **21 / 250** (8.4%, Wilson 5.6-12.5%) | at most 15: **fails** |
| stars without a TCE, normal signal | 23 / 250 | |
| planet TOIs in the grid, 3+ transits | 8 / 8 (216.01, 220.01, 723.01, 798.01 at 95.2 d, 794.01, 283.01, 708.01; 801.01 at its 2x alias) | all: passes |

Of the 21 inverted false alarms, 13 are 1.0-1.9 d variability again, most
of them on stars that also give a signal as observed. The both-directions
test misses them because their brightening is weaker than their dip: the
ratio is 0.43-0.70 (median 0.63), just below the 0.7 cut, and TOI 787.01's
0.52 lies inside that range. A box brightening at the dip's duration does not
separate this variability from planets. The other 8 are 24-162 d. Whether
the edge trim helped cannot be told from 8 against the 12 of a different
250 stars. So both options stay off. The peak-budget fix stays in, since it
is a bug fix.

The variability left is periodic at 1-2.5 d, just above the 1.5 d where each
sector's pre-whitening stops. Untested next step: pre-whiten to a longer
period for the stitched search, judged on planets lost as well as false
alarms removed.

## Short-period variability: why pre-whitening misses it, and a variability veto (2026-11-08)

**Longer per-sector pre-whitening does not help.** Re-searched on stars already
seen, with `prewhiten_max_period_days` 2.5 or 3.5 instead of 1.5:

| stars without a TCE | default | 2.5 d | 3.5 d |
|---|---|---|---|
| 250-star run, inverted | 26 | 24 | 24 |
| `ms-v4`, inverted | 21 | 19 | 20 |
| `ms-v4`, as observed | 23 | 17 | 18 |

(2.5 d kept all 30 planet TOIs and 212 of 216 recovered TCEs.) Most of the
surviving short-period signals, 32 of 77, are under 1.5 d, inside the range
pre-whitening already covers. On TIC 167247077 (inverted signal at 1.269 d),
10 of 12 flattened sectors still hold a 0.634 d wave with Lomb-Scargle
false-alarm probability 1e-8 to 1e-18, and pre-whitening removed nothing in
them: the wave is ~60 ppm, so the hour-binned scatter stays under twice white
noise and the red-excess gate stops it. That gate is there to protect
shallow planets (TOI 396). Stitched, the wave's false-alarm probability is
1e-59, and BLS fits a box at twice its period.

**Pre-whitening the stitched curve loses planets.** The same tests without the
red-excess gate, on the stitched curve up to 3 d (not kept): inverted false
alarms 26 → 11 and 21 → 8, but TOI 787.01 and 801.01 (PC) were lost, with the
eclipsing binaries TOI 284.01 and 2246.01, and 117 of 216 SPOC TCEs with no
TOI, nearly all at 1-2 d. What it removed on the planets were harmonics of the
transit period (787.01: P/4, P/3; 801.01: P/4, P/6). Folded at P/k a shallow
transit is diluted k times to the noise, and the one-sided test cannot see it.
Median time per star 210 s (was 120 s).

**A variability veto, measured afterwards.** For each signal, mask its
transits (± one duration) and find the strongest Lomb-Scargle peak within
0.5% of j/P, j = 1-4, on the stitched curve. A transit train's own power at
j/P goes with the masked points; variability stays. Scored on every recorded
signal of the false-alarm stars and of the recovered TCE stars of all four
earlier runs (`coh.py`; 311 star runs):

| veto when | false-alarm signals | planet + EB signals | other TCE signals |
|---|---|---|---|
| FAP < 1e-4 | 97 / 137 | 17 / 46 | 349 / 374 |
| FAP < 1e-10, two-sided ≥ 0.3 | 82 / 137 | 6 / 46 | 253 / 374 |
| … and semi-amplitude ≥ 0.5 × box depth | ~77 / 137 | 1 / 46 | |

The amplitude condition is what separates them: in a false alarm the box IS
the wave (ratio median ~0.95), while an eclipse is much deeper than any wave
on its star. The one planet signal lost is TOI 708.01 (PC, 1.996 d), whose
host varies at P/4 with 279 ppm against a 330 ppm transit: a planet host can
vary at a harmonic of the orbit, as 787.01's does at P/2. Per star, counting
a star flagged if any signal is not vetoed (an approximation, since a vetoed
signal is masked and the search continues): inverted 26 → ~16 (250-star run)
and 21 → ~12 (`ms-v4`).

Implemented as `coherent_veto_fap` (off by default) with
`coherent_harmonics` 4, `coherent_rel_window` 0.005, `coherent_min_symmetry`
0.3, `coherent_min_amp_ratio` 0.5; vetoed signals have reason `"coherent"`
and are masked like found ones. The wave is measured on every valid point,
not only those left unmasked: earlier vetoes at the same period mask the
wave's troughs, and without them the fold looks one-sided (a synthetic
sinusoid was vetoed three times, then accepted).

Checked on three stars with the implementation: TIC 167247077 inverted gives
no signal (1.269 d vetoed twice, FAP 1e-29, 1e-34); TOI 787.01 is kept (SNR
11.3); TOI 708.01 is lost as predicted, and its star then reports a 73.5 d
signal. There the veto fired six times (1.996 d, then 1.49 d five times),
exhausting `max_vetoes`: on a strongly varying star, vetoes at the
variability's period can use up the budget before a planet is reached. The
fresh sample measures whether that costs planets.

**Fixed before running:** `--set coherent_veto_fap=1e-10` on the stitched
defaults (edge trim and both-directions test off), on 150 TCE stars + 250
stars without a TCE, none in an earlier sample (seed 6, `--holdout-of` all
five earlier runs), inverted and as observed. Runs `ms-v5-inv`, `ms-v5`; cache
`lc_ms_v5`. Adopt as the stitched default if (a) at most 15 of 250 stars
without a TCE give an inverted signal (6%), and (b) every planet TOI
(CP/KP/PC) in the grid with at least 3 transits is found. If it fails, the
stitched false-alarm rate stays at ~8-10% and false-alarm work stops here.

**Result (2026-11-09): fails (a) and (b), not adopted.** Runs `ms-v5-inv`,
`ms-v5` (400 stars, none failed; median 145-158 s per star).

| | result | condition |
|---|---|---|
| stars without a TCE, inverted signal | **17 / 250** (6.8%, Wilson 4.3-10.6%) | at most 15: **fails** |
| stars without a TCE, normal signal | 20 / 250 | |
| planet TOIs in the grid, 3+ transits | **11 / 13** | all: **fails** |

The veto fired 200 times on the inverted run. Of the 17 inverted false alarms,
9 are still at 1.1-2.8 d, and 8 are 7.9-95 d; 5 of the 17 stars also give a
signal as observed. Pooled with the two earlier fresh 250-star samples, the
stitched inverted rate is 7-10% whatever is switched on, so false-alarm work
on the stitched search stops here: a stitched signal on a star with no TCE
is unvetted.

The two planets missed are **not** the veto's doing (no veto fired on either
star): TOI 6902.01 (PC, 36.4 d, 9.3 h, 5 transits in the data) and TOI 810.02
(PC, 90.8 d, 11.1 h, 3 transits). Both transits are longer than the longest
box tried (8 h), and the first reading of this result blamed that. It is
wrong; the next section has the check.

## Long transits: the 8 h box is not why TOI 6902.01 and 810.02 are missed (2026-11-09)

The longest box is tied to the detrending: `validate()` requires the spline
knot spacing to be at least 1.5x the longest duration, so the 0.5 d knots
allow at most 8 h. Longer boxes need coarser knots, which flatten stellar
variability less. Both stars were searched again (stitched, sectors 1-13) with
knots of 1-3 d, first with boxes up to 8 h and then up to 14 h:

| star | knots 1-3 d, boxes to 8 h | knots 1-3 d, boxes to 14 h |
|---|---|---|
| TOI 6902.01 as observed | no signal | no signal |
| TOI 6902.01 inverted | 1.671 d, SNR 24 (false alarm) | no signal |
| TOI 810.02 as observed | 28.31 d only (TOI 810.01) | 28.31 d only (TOI 810.01) |
| TOI 810.02 inverted | no signal | no signal |

Longer boxes find neither planet. Folding the stitched curve at the TOI
ephemerides shows why: neither miss has anything to do with the box length.

- **TOI 810.02** is in the data at full depth: the three transits measure
  365, 373 and 444 ppm (TOI: 314 ppm), each about SNR 5 against the binned
  point scatter, about 9.6 combined. The knot spacing makes no difference.
  The original search's best peak on this star was already at 90.82 d
  (SNR 7.2, SDE 10.4), below the stitched SDE 13 cut. It is a threshold miss:
  three transits at SNR 5 each do not clear the look-elsewhere cost of a
  13-sector period grid.
- **TOI 6902.01** is not cleanly in the data: the star is very bright
  (Tmag 5.7) and its five transits measure 31, 118, 14, 94 and 181 ppm with
  0.5-3 d knots, but -110, 113, 278, 173 and 81 ppm with 1-3 d knots
  (TOI: 384 ppm; point scatter 96 and 136 ppm). The trend left by detrending
  is as large as the transit, so no box length recovers it. SPOC found it
  in a much longer data set (s01-s69).

So longer boxes are not tested on a fresh sample: no planet in hand needs
them, and coarser knots let more stellar variability through. Whether the
8 h limit costs planets with much longer transits is not measured.

## Lowering the stitched SDE cut: checked on the earlier samples, not adopted (2026-11-09)

TOI 810.02 misses only the SDE 13 cut, so the question is what a lower cut
buys. Each stitched result records the peak that stopped the search
(`final_snr`, `final_sde`, `final_period_days`). A star with no signal whose
stopping peak has SNR >= 7.1 and SDE between the lower cut and 13 is an upper
bound on what that cut adds: the peak still has to pass the two-event veto,
and a cut lower than 13 could also add a second or third signal on a star.
The planet side is a bound too, since only the stopping peak is recorded.
Across the four samples run with the adopted stitched settings (`ms-fa250`,
`ms-v3`, `ms-v4`, `ms-v5`; 799 quiet stars, plus the TCE stars for TOIs):

| cut | quiet stars added, inverted | quiet stars added, as observed | planet TOIs (CP/KP/PC) gained |
|---|---|---|---|
| SDE 11 | 59, 10/50, 56, 63 per 250 | 54, 12/50, 43, 54 | 0 |
| SDE 10 | 96, 19/50, 89, 108 per 250 | 90, 20/50, 84, 101 | 1 (TOI 810.02, SDE 10.4) |
| SDE 9 | 128, 25/50, 121, 143 per 250 | 123, 25/50, 112, 137 | 1 |

The noise sits just below the cut: inverted, about a quarter of quiet stars
stop at SDE 11-13 against 7-10% that clear 13, and the as-observed counts are
the same size, so these are noise peaks, not hidden planets. One planet in
four samples is not worth even a fraction of that. SDE 13 stays, and no
fresh sample is run: the bound already decides it.

## Sectors 14-26: the second year, untuned (2026-11-09)

The second year (northern ecliptic hemisphere) was searched with the
single-sector default unchanged: nothing was tuned on it. Per sector, the
same three runs as for sectors 1-13: every TOI on a 2-minute star
(`s{N}-planets-pwC`), the 60 TCE + 40 quiet sample (`s{N}-pilot-pwC`), and
that sample upside down (`s{N}-pilot-inv-pwC`). SPOC TCE tables
`s0014`-`s0026`, 726-1,591 TCEs each; TOI table as of 2026-11-04.

Sectors 1-13 were re-run on the same code first, since the
`_best_with_transits` fix came after their published runs (`pwB`): 4 of
5,215 star searches changed, all on TCE stars (two that used to raise now
finish, two eclipsing binaries gain a signal), and every pooled number
below is identical. So the published sector 1-13 figures stand and the two
years are compared on one code version.

| | sectors 1-13 | sectors 14-26 |
|---|---|---|
| planet TOIs (CP/KP/PC) with a TCE in the sector, found | 682/707 = 96.5% (94.8-97.6) | 670/696 = 96.3% (94.6-97.4) |
| planet TOIs with no TCE in the sector, found | 108 | 165 |
| ... of those detectable in the sector (found + not detected + exhausted) | 108/120 | 165/184 |
| sample TCEs found (incl. aliases) | 536/1,125 | 627/1,136 |
| quiet stars with a signal | 66/520 = 12.7% | 61/520 = 11.7% |
| quiet stars with a signal, upside down | 70/520 = 13.5% (10.8-16.7) | 59/520 = 11.3% (8.9-14.4) |

The second year reproduces the first within the intervals. The larger
no-TCE count is volume: 2,382 planet TOIs list a year-2 sector with no TCE
from it, against 1,896; most are too weak in one sector either way
(1,515 and 1,091 below the forced-SNR or transit-count bar). The
false-alarm conclusion is unchanged: signals on no-TCE stars occur at the
rate the upside-down search produces, so they are not candidates.

Per sector, planets with a TCE missed: 1-5 (sector 20: 5 of 55; sector 21:
4 of 60). Causes are the year-1 ones: weak after detrending (14), not
detected (10), one search that ran out of signal slots, and one TOI too weak
even at its own ephemeris (forced SNR below the bar).

Two stars failed. TIC 232564158 (sector 16) has a negative median PDCSAP
flux and is rightly refused, as TIC 300038935 is in sector 4. TIC 259006185
(sector 26, a 2.5% eclipsing binary with TCEs) failed only upside down: the
inverted eclipses drew 2 h boxes at 0.277 d, a seventh of the 1.94 d orbit,
and after two accepted signals only 4 cadences lay outside the next peak's
transits, so `event_stats` raised. The search now stops with
`too_few_out_of_transit` (fwh_tess c63b205); the sector 26 inverted run was
repeated, and its quiet-star count is unchanged (10/40).

## Sectors 27-39: the third year, untuned (2026-11-10)

The southern hemisphere again, two years after sectors 1-13, searched with
the single-sector default unchanged (`s{N}-{planets,pilot,pilot-inv}-pwC`).
SPOC TCE tables `s0027`-`s0039`, 909-2,287 TCEs each; TOI table as of
2026-11-04.

| | sectors 1-13 | sectors 14-26 | sectors 27-39 |
|---|---|---|---|
| planet TOIs (CP/KP/PC) with a TCE in the sector, found | 682/707 = 96.5% | 670/696 = 96.3% | 1,341/1,383 = 97.0% (95.9-97.7) |
| planet TOIs with no TCE in the sector, found | 108 | 165 | 203 |
| ... of those detectable in the sector | 108/120 | 165/184 | 203/236 |
| sample TCEs found (incl. aliases) | 536/1,125 | 627/1,136 | 606/1,091 |
| quiet stars with a signal | 66/520 = 12.7% | 61/520 = 11.7% | 81/520 = 15.6% |
| quiet stars with a signal, upside down | 70/520 = 13.5% (10.8-16.7) | 59/520 = 11.3% (8.9-14.4) | 93/520 = 17.9% (14.8-21.4) |

Planet recovery holds; the year has twice the planet TOIs per sector of the
first two (the TOI catalogue grew). The 42 misses: weak after detrending
(16), not detected (14), outside the search grid (12, about one a sector).
Two stars are refused for a negative median PDCSAP flux (TIC 264979636 in
sector 34, TIC 447061717 in sector 37).

⚠️ **The upside-down rate rose**, 17.9% against 11-13%, outside both
earlier intervals; per sector 4-12 of 40 (highest: sectors 32, 34, 38).
Observed and inverted still agree (15.6% vs 17.9%), so the conclusion that
no-TCE signals are false alarms as a group stands, but the cause is not yet
known. Unchecked candidates: year-3 2-minute targets chosen more often for
variability, or a processing change. Not investigated before travel.

## Sectors 1-13 + 27-39 stitched: a paired run (2026-11-10)

The same stars as the published stitched samples (`ms-v3`, `ms-fa250`),
re-searched with both southern years, so the comparison is paired, not two
draws. New option `multisector --sample-of RUN` (repeatable) searches an
earlier run's stars, re-grouped against the NEW TCE table (a star quiet in
sectors 1-13 can have a sectors 1-39 TCE) and counts the stars no longer
eligible instead of replacing them.

- Reference: SPOC's sectors 1-39 multi-sector TCEs
  (`tess2018206190142-s0001-s0039_dvr-tcestats.csv`, 9,699 TCEs). It also
  searched sectors 14-26, which these southern stars barely touch.
- Eligibility: 2-minute data in at least 18 of the 26 sectors: 3,311 stars.
  Of the 6,911 stars with 9+ sectors in year 1, 3,593 have **no** 2-minute
  data in year 3 (targets are re-chosen each sector). 216 of the 450 sampled
  stars remain: 81 with a TCE, 135 without.
- Cost: baseline ~1,064 d, ~81,500 binned points, ~3.7x the periods. One
  star took 28.7 min against 2.3 min for sectors 1-13 (12x); the run of 216
  took 12.2 h on 12 workers.
- Runs: `ms26-pair` (observed), then `ms26-pair-inv` (the 135 quiet-sample
  stars upside down; not yet run). The driver skips a run whose
  `summary.json` exists, so re-running it resumes at the inverted run.
  ⚠️ A run writes its results only at the end; an interrupted run starts
  over.

Results (`ms26-pair`, observed; same stars, earlier result from `ms-v3` /
`ms-fa250`):

| same stars | sectors 1-13 | sectors 1-13 + 27-39 |
|---|---|---|
| planet TOIs (CP/KP/PC) found | 8/9 | 9/9 |
| quiet stars (no s1-39 TCE) with a signal | 5/135 = 3.7% | **26/135 = 19.3%** |

- The added planet is TOI 199.01 (SPOC period 314.6 d), found at a third of
  its period (104.9 d, an alias). At 314.6 d it cannot be found in sectors
  1-13, whose search stops at half the ~350 d baseline.
- ⚠️ False alarms rose five-fold on the same stars. The search tries ~3.7x
  the periods of the 1-13 search, and SDE 13 was set on the 1-13 search, so
  the threshold does not carry over to a longer baseline. The inverted run
  (`ms26-pair-inv`, 135 quiet stars) has not been run; it is the test of
  whether these 26 are noise. Until then the 26-sector stitch is NOT
  adopted, and nothing from it goes on the site. Next: the inverted run,
  then an SDE cut set on it and checked on a fresh sample.

### The inverted paired run, and an SDE cut set on it (2026-11-12)

`ms26-pair-inv`: the quiet-sample stars upside down, 104 of the 135 (the
rest have too few sectors once `ms-fa250` is re-grouped; 10 TCE stars ride
along). 6.8 h on 12 workers, no failures.

Upside down, **25 of 104 quiet stars (24.0%)** carry a signal, against
26/135 (19.3%) as observed. The rise on the 26-sector stitch is therefore
noise the longer period grid finds, not hidden planets, and SDE 13 does
not carry over. A higher cut, applied to the strongest (rank-1) signal of
each star, which is where the search stops at that cut:

| cut | quiet stars with a signal, upside down | as observed |
|---|---|---|
| SDE 13 (current) | 25/104 = 24.0% | 26/135 = 19.3% |
| SDE 15 | 13/104 = 12.5% | 14/135 = 10.4% |
| SDE 16 | 10/104 = 9.6% | 11/135 = 8.1% |
| SDE 17 | 9/104 = 8.7% | 10/135 = 7.4% |
| **SDE 18** | **7/104 = 6.7%** | **7/135 = 5.2%** |
| SDE 20 | 6/104 = 5.8% | 6/135 = 4.4% |

All 9 planet TOIs on these stars are found at SDE 29 or more (the weakest
is TOI 802.01 at 29.2), so none is lost up to SDE 29. SDE 18 brings the
false-alarm rate below the adopted 13-sector stitch (10.4% on 250 fresh
stars) and is the proposed cut. It was chosen on this sample, so it is
tested on a fresh one before anything changes: `ms26-fresh` (40 TCE + 100
quiet stars sharing no star with any earlier stitched run, seed 26,
`--set sde_threshold=18`), then `ms26-fresh-inv`
(`scripts/run_ms26_fresh.sh`). ⚠️ Nine planets say little about what a
cut of 18 costs on weaker planets; the fresh run's 40 TCE stars are the
check.

### SDE 18 on a fresh sample: adopted for long stitches (2026-11-13)

`ms26-fresh` (40 TCE + 100 quiet stars, seed 26, sharing no star with any
earlier stitched run) at `sde_threshold=18`, then the same stars upside down
(`ms26-fresh-inv`). No failures.

| | quiet stars with a signal | TCEs recovered (incl. aliases) |
|---|---|---|
| observed | 5/100 = 5% | 15/76 |
| upside down | **7/100 = 7%** | 1/76 (an alias) |

The inverted rate stays under the 10% the cut had to meet (24% at SDE 13
on the paired sample). Observed and inverted quiet rates are now the same
within the counts, so the few quiet signals left are best read as noise.

What the cut costs, measured on the SDE 13 paired run, whose signals carry
their SDE: of its 42 recovered TCEs, 1 has SDE below 18 (TCE 38462407-03, a
period alias, not a TOI), and none of its 9 planets. The fresh sample holds
only one planet TOI (found), so it adds little on planets; the paired run's
nine are the evidence there.

Adopted: a stitch whose sectors span 14 or more sector numbers (more than a
year) now defaults to SDE 18 (`LONG_STITCH_SDE` in `multisector.py`); a
13-sector stitch keeps SDE 13; `--set sde_threshold=` still overrides.
Validated on years 1 + 3 (south) here and on years 2 + 4 (north) in the
next section. A contiguous two-year stitch
cannot occur: of the 232,557 stars with 2-min data in sectors 1-26, none
has sectors more than a year apart (year 1 looked south, year 2 north; at
most 13 sectors per star). A stitch longer than a year is always alternate
years, so the untested case is years 2 + 4 (north, sectors 14-26 + 40-55);
it was tested next, below.

### SDE 18 in the north: years 2 + 4 (2026-11-13)

`n4-fresh`: sectors 14-26 + 40-55, stars with 2-min data in at least 18 of
them (4,278 eligible), 40 TCE + 100 quiet stars, seed 24, at the new default
(no `--set`; the summary records `sde_threshold` 18.0). TCEs come from SPOC's
multi-sector table for sectors 14-55. Then the same stars upside down
(`n4-fresh-inv`). One star (TIC 233721916) failed in both passes: a sector
24 light curve with negative median PDCSAP flux, rejected as invalid input.

| | quiet stars with a signal | TCEs recovered (incl. aliases) | planet TOIs |
|---|---|---|---|
| observed | **0/100** | 26/71 (21 + 5 aliases) | 6/6 |
| upside down | **0/100** | 4/71 (all aliases) | 0/6 |

The six planet candidates (PC, on five stars; no CP/KP in the sample) are
all found right side up, at SDE 29 to 1,027, so none is near the cut. Upside
down none is found. TCE stars collect stray signals at the same rate as in the
south (15 vs 16 stars observed vs inverted here; 14 vs 13 in `ms26-fresh`), so
those are star-specific structure such as eclipsing binaries, not a northern effect.

The quiet rate is lower than the south's 5-7%. With 100 stars per pass the
difference is not significant, but the cut clearly holds: SDE 18 passes in
both hemispheres, so the long-stitch default stands with no hemisphere
condition. Of the 45 missed TCEs, 21 have periods outside the search grid
(10 under the 1-day minimum, 11 at 600-1,050 days, longer than the
longest period searched for those stars) and 6 ran out of peaks to try.

### SDE 18 on a second southern sample, run on the fleet (2026-11-15)

`south-y13-fleet`: sectors 1-13 + 27-39 (3,311 eligible stars), 150 TCE + 150
quiet stars, seed 31, held out from all eight earlier stitched samples, at the
SDE 18 default. Unlike the earlier samples it ran as the FFL workflow
`tess.workflows.StitchedSample` on the fleet: 100 chunks of 3 stars, each
searched as observed and upside down, spread over six hosts. Two stars failed
in both passes (TIC 167811672 and 300038935: negative median PDCSAP flux in
one sector). The second one hosts TOI 1228.01 (CP), which is therefore not
searched and is left out of the planet count, like the stars themselves.

| | quiet stars with a signal | TCEs recovered (incl. aliases) | planet TOIs in range |
|---|---|---|---|
| observed | **9/149** (6.0%) | 76/167 in grid (45 + 31 aliases) | **15/15** |
| upside down | **9/149** (6.0%, 95% 3.2-11.1%) | 0/167 | 0/15 |

All 15 planets and candidates in range are found right side up, at SDE 20 to
3,257, including TOI 791.01 at 139.3 days; two more PCs (673 and 739 days) are
longer than the longest period searched. Of the 9 quiet stars with a signal,
6 show the same signal (1.0-1.9 d, and 6.3 d) in both passes, so that is
stellar variability. Only 3 are seen just right side up, all long-period
(136-184 days, so two or three events) at SDE 20-23, just above the cut.

Pooled over the three two-year samples (South A, North A, South B): 22/22
planets in range found; upside down, 16 of 348 quiet stars gave a signal
(4.6%, 95% 2.8-7.3%), against 14 of 348 as observed. SDE 18 stands.

**Fleet run.** 21.8 h wall clock. The median star took 3,451 s observed
(2,566 s upside down) against about 1,000 s on one 16-core host with 12
workers: the fleet's hosts are slower per core and were run at about one
search process per core plus their other runners. Each forked worker started
OpenBLAS with one thread per core; capping BLAS to one thread per worker
(`multisector.one_thread`, rolled out mid-run) removed the oversubscription
but did not change chunk times (6,993 s after vs 6,390-10,267 s before on the
same host), so the cost is the search itself. The OSM runners also claim
chunks, since the runner image carries every domain's handlers.

## Why the third year has more false alarms (2026-11-12)

Sectors 27-39 gave 93/520 quiet stars with a signal upside down (17.9%)
against 70 and 59 (13.5%, 11.3%). Four checks:

1. **Noise level explains a little.** Year-3 quiet stars are noisier
   (median scatter 1,462 ppm vs 1,105 and 1,274). Applying the year 1+2
   false-alarm rate per scatter quartile to the year-3 mix predicts 66
   stars, not 93.
2. **The excess is short-period, same-period repeats.** Year 3 has 129
   signals below 1 d (73, 59 in years 1-2), most at 0.25-0.4 d, and 26 stars
   whose signals repeat one period within 1% (11, 12): masking the first
   "transit" leaves the same period behind, so the source is continuous
   variability, not dips. Without those stars the rates are 12.9%, 11.3%,
   9.0%.
3. **A repeat-period veto would cost planets.** Real planets repeat too
   (the residual of a deep transit): of the TCE-backed planet TOIs
   recovered, 18/661, 10/654 and 45/1,296 sit on a star whose signals repeat
   at the planet's period. Not adopted.
4. **The same stars in year 1 do no better: it is the targets, not the
   data.** 205 of the 520 year-3 quiet stars also had 2-minute data in year
   1. Searched in their year-1 sector (the matching sector, sector − 26,
   where they had it) with the identical recorded configuration:

   | same 205 stars | year 1 | year 3 |
   |---|---|---|
   | upside down, with a signal | 41 = 20.0% | 34 = 16.6% (discordant 17 vs 10, sign test p = 0.25) |
   | as observed, with a signal | 42 = 20.5% | 31 = 15.1% (24 vs 13, p = 0.10) |
   | median scatter | 808 ppm | 823 ppm |

   A processing or instrument change would make year 3 worse on the same
   stars; it is not. Stars kept on the 2-minute target list across years
   are a higher-false-alarm population in either year (20% vs 13.5% for the
   year-1 sample overall), and the stars new in year 3 are noisier (median
   1,874 ppm, 18.7% upside down). The rise is a change in which stars got
   2-minute cadence. Observed and inverted rates still agree in every year,
   so the conclusion that no-TCE signals are false alarms as a group is
   unchanged, and nothing on the site changes. (Scratch driver: reuses
   `pilot._search_one` with each star's recorded `SearchConfig`.)

## Sectors 40-55: the fourth year, untuned (2026-11-16)

The northern hemisphere again, two years after sectors 14-26, searched with
the single-sector default unchanged (`s{N}-{planets,pilot,pilot-inv}-pwC`,
code as of f6652ab). SPOC TCE tables `s0040`-`s0055`, 1,023-3,146 TCEs
each; TOI table as of 2026-11-04. Sixteen sectors, about 3.4 minutes each on
one machine.

| | sectors 1-13 | sectors 14-26 | sectors 27-39 | sectors 40-55 |
|---|---|---|---|---|
| planet TOIs (CP/KP/PC) with a TCE in the sector, found | 682/707 = 96.5% | 670/696 = 96.3% | 1,341/1,383 = 97.0% | 1,923/1,957 = 98.3% (97.6-98.8) |
| planet TOIs with no TCE in the sector, found | 108 | 165 | 203 | 360 |
| ... of those detectable in the sector | 108/120 | 165/184 | 203/236 | 360/401 |
| sample TCEs found (incl. aliases) | 536/1,125 | 627/1,136 | 606/1,091 | 735/1,392 |
| quiet stars with a signal | 66/520 = 12.7% | 61/520 = 11.7% | 81/520 = 15.6% | 89/640 = 13.9% |
| quiet stars with a signal, upside down | 70/520 = 13.5% (10.8-16.7) | 59/520 = 11.3% (8.9-14.4) | 93/520 = 17.9% (14.8-21.4) | 92/640 = 14.4% (11.9-17.3) |

Planet recovery is the highest of the four years. The 34 misses: weak after
detrending (19), not detected (13), outside the search grid (1) and one TOI
too weak even at its own ephemeris. Two stars in sector 50 are refused for a
negative median PDCSAP flux (TIC 162689341 among the TOIs, TIC 417582774 in
the quiet sample).

⚠️ **The upside-down rate is not uniform across the year.** Sectors 40-51
give 48/480 = 10.0% (7.6-13.0), in line with years 1 and 2; sectors 52-55
give **44/160 = 27.5% (21.2-34.9)**, per sector 10-13 of 40. The observed
search agrees there (37/160 = 23.1%), so signals on no-TCE stars are still
false alarms as a group, but the rise is a change in which stars
were sampled, not in the data: see "Why sectors 52-55 have more false
alarms" below.

## Why sectors 52-55 have more false alarms (2026-11-16)

Tested as for year 3: search the same stars in another sector with their
identical recorded `SearchConfig`, upside down and as observed (scratch
driver `y4pair.py`: each sectors 52-55 quiet sample star re-searched in the
nearest year-2 sector, 14-26, and the nearest earlier year-4 sector, 40-51,
where it has 2-minute data; 188 star-sector pairs, 2 refused for a negative
PDCSAP flux).

1. **Not noise.** Median scatter of the quiet sample is 1,788 ppm in
   sectors 52-55 against 1,731 ppm in 40-51. What differs is the signals:
   26 of the 44 upside-down signals are under 1 d (median period 0.84 d),
   against 23 of 48 (1.9 d) in sectors 40-51, the short-period-variability
   signature seen in year 3.
2. **The sectors are not worse on the same stars.** Paired, the
   difference is small and not significant:

   | same stars, searched in | n | upside down, s52-55 | upside down, other sector | discordant | sign test |
   |---|---|---|---|---|---|
   | an earlier year-4 sector (40-51) | 115 | 27.8% | 22.6% | 13 vs 7 | p = 0.26 |
   | a year-2 sector (14-26) | 72 | 19.4% | 12.5% | 9 vs 4 | p = 0.27 |

   As observed: 20.9% vs 24.3% (p = 0.54) and 16.7% vs 12.5% (p = 0.51).
3. **The sample is drawn from a higher-false-alarm population.** 115 of
   the 159 distinct quiet stars (72%) were also on the 2-minute list in
   sectors 40-51, and there those same stars give 22.6% upside down,
   against 10.0% for the sectors 40-51 sample as a whole. The 44 stars new
   in sectors 52-55 give 27.3%.

So, as in year 3, the rise is in which stars got 2-minute cadence, not in
the data or the processing. Observed and upside-down rates agree in every
sector group, so signals on no-TCE stars remain false alarms as a group, and
nothing on the site changes. The paired differences are not significant in
either direction; a modest sector effect is not excluded, only shown to be
much smaller than the population effect.

## The stitched search on the fleet (2026-11-17 to 11-20)

The same 140 stars as South A (`ms26-fresh`: sectors 1-13 + 27-39, 40 TCE
and 100 quiet stars, SDE 18) were searched again three times as
`tess.workflows.StitchedSample` on the fleet (`sample_of` the CLI run, 47
chunks of 3 stars, 3 workers per chunk), to check that the fleet gives the
same answer and to measure what each scheduling change did. The reference is
the CLI run on the fastest host alone (16 cores, 12 workers): 5.3 h as
observed plus 6.0 h upside down, 11.3 h in all, median 948 s per star.

| run | what changed | wall clock | median s/star | slowest host's chunks | results against the CLI run |
|---|---|---|---|---|---|
| `ms26-fresh-fleet` | CPUs booked when claiming (a host runs only as many 3-CPU chunks as it has CPUs) | **12.3 h** | 2,184 | several, first wave, 9-12 h each | observed 140/140 the same signals; upside down 139/140 |
| `ms26-fresh-fleet2` | `Placement(prefer = "fast")` on the chunks | **14.9 h** | — | 4, first wave, 10-15 h each | the same except SDE in the second decimal; the 140th inverted star now matches |
| `ms26-fresh-fleet3` | the placement fix below | **14.1 h**, of which ~3 h was redone work | 1,973 | **0** | 139/140 and 137/140 identical signal lists; the rest differ in SDE by at most 0.24 |

What each run showed:

- **Booking CPUs removed the oversubscription.** Before it, South B (2026-11-15)
  had hosts running up to 30 search processes on 12 CPUs, and a chunk on the
  most loaded host took 55,112 s against 6,740 s on the fastest. With booking,
  the chunks in flight on each host were its CPUs divided by 3.
- **The tail was the slowest hosts' first chunks.** Each host claimed chunks
  in the first wave, and a chunk took 3,808 s on the fastest host and
  10,629-26,884 s on the other four (median per host, from the handler
  timings). The run then waited on the slowest host's last chunk.
- **Placement had a defect, then worked.** `Placement(prefer = "fast")` lets a
  slower host take a chunk only if it would finish before the faster hosts
  could get to it. In run 2 the slowest host still took 4 first-wave chunks:
  the placement check had cached "nothing waiting" from before the chunks
  existed and kept that answer for 30 s. Not caching an empty queue fixed it
  (facetwork d7e49e22). In run 3 the slowest host took no chunks.
- **Run 3 lost 18 chunks to an operations mistake, not to the search.** About
  3 h in, a change to the fleet's compose file was pulled onto the hosts while
  the run was going, and every runner was recreated. The 18 running chunks
  were reclaimed and searched again from the start. The fleet agent now keeps
  its applied version when it reloads itself (facetwork 0ceed89c), so such a
  change waits for the next rollout.
- **The answer does not depend on the host.** Across the three runs every
  observed signal list matches the CLI run, apart from SDE values differing in
  the first or second decimal (floating point on different CPUs). One
  upside-down star (TIC 278731274) had a 201.9 d SDE 69.4 signal in the CLI
  run, none in run 1 and the same signal again in run 2: its search ends at the
  veto limit, and which side of it a host lands on can change.
- **For 140 stars the fleet is not faster than the fastest host alone.**
  11.3 h on one host against 12.3-14.9 h on the fleet. The fastest host finishes a
  chunk 3 to 7 times sooner than the others, so the fleet's gain is only the
  extra chunks in flight, and a sample of 47 chunks does not use them for long. The fleet pays off for larger samples (South B, 300 stars, 100 chunks).
- **The fastest host is also a desktop.** With placement keeping all its slots
  busy its load average sat near 21 on 16 cores and the desktop stalled. It now
  keeps 4 CPUs for itself (`fw fleet set --cpu-reserve HOST=4`, facetwork
  bc857395), so it runs 4 chunks instead of 5. No run has been timed with the
  reserve yet.

## Every tool runs as FFL (2026-11-20)

The tools that had no workflow got one: the upside-down control of a sector
sample (`SectorRun(invert = true)`, every sector `FalseAlarms`), injection-
recovery (`Completeness`), shape tests (`VetPlanets`), transit timing
(`TimeTOIs`), and the results page over finished runs with both stitched
sections (`BuildPage`, published by `tess.publish.PublishPage`). Each was run
the same day as its CLI over the same inputs, and the files agree:
[workflows.md](workflows.md) has the table. The published page rebuilt by
`BuildPage` from its 140 run directories is byte for byte the 2026-11-16 build
except the snapshot date.

## Sectors 56-108: years 5 to 8, untuned (2026-11-23)

The same code and settings as sectors 40-55 (`pwC`: spline detrending,
pre-whitening below 1.5 d, SDE 11 / SNR 7.1), nothing changed or tuned, every
sector MAST had released: 53 sectors, each as a planet sample, a 60 + 40
TCE/no-TCE sample, and that sample upside down. Run on one host, 12 workers,
13:38-21:12 UTC; TOI table fetched 2026-11-23, TCE tables per sector from MAST.

| sectors | TCE-backed planets found | no-TCE planets found | no-TCE stars with a signal | upside down |
|---|---|---|---|---|
| 56-69 | 1,979 / 2,019 = 98.0% [97.3, 98.5] | 234 | 87 / 560 = 15.5% | 94 / 560 = 16.8% |
| 70-83 | 570 / 586 = 97.3% [95.6, 98.3] | 98 | 83 / 560 = 14.8% | 103 / 560 = 18.4% |
| 84-96 | 159 / 166 = 95.8% [91.6, 97.9] | 21 | 91 / 520 = 17.5% | 100 / 520 = 19.2% |
| 97-108 | 26 / 26 | 4 | 115 / 480 = 24.0% | 117 / 480 = 24.4% |
| **56-108** | **2,734 / 2,797 = 97.7% [97.1, 98.2]** | 357 | 376 / 2,120 = 17.7% | 414 / 2,120 = 19.5% |

- **Planets**: the same as the first four years (96.3-98.3%), with nothing tuned.
- **False alarms**: observed and upside down still agree in every group, so
  signals on no-TCE stars remain false alarms as a group. The rate rises to
  24% in sectors 97-108, as it did in 52-55; there the cause was which stars
  were targeted. Not checked here.
- ⚠️ **The TOI catalogue lags the data.** No TOI lists a sector after 97, and
  few list one after 70, so the planet samples shrink from ~2,000 TOIs per 14
  sectors to 26 in 97-108. Those sectors are measured almost only by the
  TCE/no-TCE sample until the catalogue catches up.
- Sector 108 was also run through the new `fw svc tess-update` timer on the
  fleet (`SearchSectors` + `FalseAlarms`). Sample: the same 100 stars and the
  same signal lists as the CLI, `matches.csv` differing only from the 12th
  significant digit (96 lines). Upside down: one star's period on the
  neighbouring grid point (6.8386 vs 6.8346 d, same SDE), as in the fleet
  stitched re-runs. Its planet sample, empty because no TOI lists sector 108,
  failed on the fleet and exposed two bugs (`workflows.md`, "Keeping up with
  new sectors"); both are fixed.

## Signals no catalogue claims (2026-11-23)

[`unclaimed.md`](unclaimed.md), regenerated by `python -m tesstransit.unclaimed`,
lists every signal in the published runs (all 108 sectors, the 13-sector and
two-year stitches) that no catalogue claims: no SPOC TCE (all 113 single- and
multi-sector tables), TOI (false positives included), community TOI or
confirmed planet on that star at that period or a harmonic of it. 25,693
signals, 5,394 unclaimed, 4,259 candidates (one star, one period).

Measured on the sample runs' no-TCE stars, 709 of 4,970 star-searches gave a
signal the right way up and 773 upside down: as a group these are noise and
variability. So each candidate is sorted by the two tests that can set one
apart: its own star searched upside down (run for this report wherever a run
had no control, 1,725 star-sectors, with the settings each result recorded),
and whether the period came back in independent sectors.

| tier | rule | candidates |
|---|---|---|
| A | nothing upside down; found in 2+ independent sectors | 7 |
| B | nothing upside down; found once | 1,271 |
| S | as A or B, at a period many unrelated stars share | 55 |
| C | upside down finds another period (a variable star) | 1,845 |
| D | upside down finds the same period (variability) | 810 |
| X | depth of 100% or more (a broken light curve) | 271 |

Five things earlier versions got wrong, each found by reading the output:

- **Claimed too narrowly.** The matcher's aliases stop at x3 and its
  tolerance is 0.5%, so a SPOC TCE at 0.27864 d left our 1.11456 d (x4)
  "unclaimed", and two 8 h transits 10.6 d apart (which fix a period to ~3%)
  missed SPOC's 10.69 d. Claiming now takes integer ratios to 6 plus 3/2, 2/3,
  5/2, 2/5, at the tolerance the transits allow: 471 fewer unclaimed signals
  over sectors 1-55. This errs toward calling things known, which is the
  cheaper mistake.
- **Repeats were mostly variable stars.** The planet runs have no upside-down
  control, and the first tier A was nearly all 0.3-1 d signals on stars whose
  inverted search found something at another period. A and B now require the
  inverted search to find nothing on the star.
- **Shared periods.** 33 clean candidates at 0.99-1.01 d, every one with the
  same 3 h box, against ~2 per 1% bin around them. Bins like that are set
  aside as tier S (six bins over 108 sectors; one is the 26 d grid edge). The
  cause of the 1.00 d pile-up is not yet investigated, nor is a looser group
  of deep 0.89-0.92 d signals spread over three bins, or why tier X (270 of
  271 in sample runs) concentrates in sectors 91-105.
- **The CSV disagreed with the report.** The CSV was written before pile-ups
  were marked, so TIC 177308364 (25.80 d, two dips, at the 26 d grid edge)
  read tier A in `data/unclaimed.csv` and tier S in the report. Fixed; a test
  checks the CSV's tier counts against the report's.
- **Planets with timing variations have no single period.** TOI-1408 c is
  2.2222 d in the TOI catalogue and 2.1664 d in the confirmed table, 2.6%
  apart. Ours, 2.1777 d in sectors 25 and 76, missed the confirmed period by
  0.522% against a tolerance of 0.522%, and so read as an unclaimed tier A.
  At the TOI ephemeris the transit fit finds nothing in those sectors
  (-48 ppm and +29 ppm), and stitching sectors 73-79 puts the next signal
  after planet b at 2.1946 d (SDE 11.3, below the cut), between the two
  catalogue periods: it is planet c, displaced by its timing variations. On a
  star with a confirmed planet the archive flags (`ttv_flag`, 498 planets),
  claims now match within 3%. 18 signals became claimed (5,412 -> 5,394).

### Following up tier A

The seven tier A candidates are six stars (TIC 232641326 has two rows, one per
year), each already with a TOI. None of them is a new planet on a star nobody
looked at.

| TIC | our period (d) | depth (ppm) | sectors | known on the star | reading |
|---|---|---|---|---|---|
| 219857012 | 10.307 | 279 | 78, 79 | TOI-1742 b, 21.269 d, 350 ppm, 6 h | One of the two dips in sector 78 and one of three in 79 ARE planet b (predicted 3448.14 and 3469.41 BTJD). The others (3437.83, 3459.09, 3479.75) fall roughly halfway between b's transits, same 6 h duration and similar depth. Stitching 13 sectors (73-86, 377 d) finds b at 21.2689 d with 13 transits and nothing else (next peak 119 d, SDE 9.6; upside down nothing): the extra dips do not recur over the year. Not a second planet; something in sectors 78-79, not identified. |
| 232641326 (2 rows) | 0.927 / 0.914 | 750-900 | 25-26; 48-52 | TOI 1874.01, 17.87 d, 11,200 ppm; a CTOI | Found independently in years 2 and 4, but at periods 1.4% apart, more than a planet's period changes: most likely stellar. |
| 219776325 | 0.4825 | 241 | 21, 81 | TOI 1610.01, 2.53 d | Shallow and short, repeated five years apart, nothing upside down. Not followed up. |
| 459970307 | 14.097 | 4,639 | 40, 41 | TOI-1154 b, 21.75 d, 659 ppm | Two 1 h dips 7x deeper than the planet's: likely systematics. Not followed up. |
| 155114483 | 0.8007 | 370 | 17, 57 | TOI 1370.01, flagged an eclipsing binary | On a known binary. |
| 309257814 | 0.7013 | 2,157 | 37, 62 | TOI 171.01 + 171.02 (eclipsing binary) | On a known binary. |

So the follow-up removed two of the eight (TOI-1408 c is known; TIC 177308364
is a grid-edge artefact) and explained a third (TOI-1742's extra dips do not
repeat). What remains unexplained is small: a 0.48 d, 241 ppm signal on
TOI-1610's star, found five years apart.


## Nearby M dwarfs, sectors 1-96 stitched (2026-11-24 to 11-27)

**Sample.** The 300 nearest M dwarfs (Gaia DR3, parallax > 25 mas, BP-RP > 1.8,
all within 22.6 pc) with 2-min data in at least 3 of sectors 1-96 and no TOI,
CTOI or confirmed planet (`tools/nearby/`, `docs/data/nearby-mdwarfs-300.json`).
Median 4 sectors over a median 4 years. 48 have a SPOC multi-sector (s1-96)
TCE; 252 have none. Fleet run `nearby-m300` / `nearby-m300-inv`, the stitched
defaults (SDE 18), 65 h.

| stars without a TCE (252) | as observed | upside down |
|---|---|---|
| stars with a signal | 82 | 83 |
| signals | 194 | 167 |
| SDE >= 40 | 52 | 45 |
| SDE >= 60 | 29 | 24 |

A third of the quiet stars give a signal upside down, against 7-10% in every
earlier stitched sample. No SDE cut separates the two passes. They differ by
PERIOD: of the signals with nothing at the same period in the other pass, the
observed ones are at 1-2 d (107 of 140), most with a 4 h box, and several stars
share a period (1.03, 1.15, 1.38 d); the inverted ones at 10-30 d (79 of 120)
with 3-6 events. A 4 h transit at 1-2 d needs a star of density 0.1 ρ☉ (the
default floor); an M dwarf is 2.5-20 ρ☉, where the longest transit at 1.5 d is
0.9-1.8 h. The inverted few-event signals are flares, which a dip search only
sees upside down. 12 of the 125 SPOC TCEs on the 48 TCE stars were found; 41
are below the 1 d grid.

**The two strongest candidates, followed up on the stitched curve** (54 tier B
-> 27 at a period no other star shows within 0.2% -> 14 with a box no longer
than 1.5x an M dwarf allows):
- **TIC 350328524** (1.505 d, 1015 ppm, 47 events, sectors 45, 46, 72): the
  depth is not stable, 515 ± 184, 1203 ± 201 and 336 ± 194 ppm in the three
  sectors (χ² 10.7 for 2 degrees of freedom), and in the fold the "transit" is
  one bin among several of the same size: red noise. Searched again with the
  changes below it gives nothing.
- **TIC 258054702** (1.166 d, 480 ppm): the fold has a second dip of 338 ± 51
  ppm at phase 0.5, so the period is 0.583 d, below the grid. Searched from
  0.3 d: 0.58334 d, SNR 9.5, SDE 31.6, 103 events, nothing upside down, the
  same unbinned and at 7- or 10-min bins. But folded at 0.58334 d it has three
  dips per cycle (phases 0, 0.35, 0.67; 400, 230 and 315 ppm) in both seasons:
  periodic variability, not a transit.

So neither is a planet.

**Two changes.** `min_stellar_density_solar=2.5` (an M0 dwarf; the duration
cap at 1 d becomes 1.8 h) and a new option, `flare_clip_sigma` (see the
field's comment), at 3.5 with 20 min after each flare. Searched again locally
with both, the observed 1-2 d signals on TIC 416740234 (three, SDE 21-49),
25896647 and 350328524 are gone, as are the inverted few-event signals on TIC
1250913 (three) and 25896647. Not free: TIC 350328524 now gives three inverted
signals at 7.8-14.5 d, which neither change gives alone.

**Fixed before running** (`nearby-m300-v2`, `nearby-m300-v2-inv`): both
changes, everything else as `nearby-m300`, on the same 300 stars plus a
control of the 48 M dwarfs within 40 pc with 3+ sectors in 1-96 and a TOI or
confirmed planet. Adopt for the remaining ~1,950 nearby M dwarfs only if
(a) at most 25 of the 252 quiet stars give an inverted signal (10%, against 83),
and (b) every planet TOI (CP/KP/PC) on the control stars with a period in the
grid and at least 3 transits in the data is found (a period alias counts).
If (a) passes, the observed count is compared with the inverted one; only an
excess would say there is anything to find.

**Result (2026-11-29; 348 stars, 0 failed, 43.2 h).** Neither criterion is met,
so the ~1,950 remaining stars are not searched with this configuration.

(a) **Fails.** On the original 252 quiet stars, 101 give a signal upside down,
against 83 before and at most 25 allowed:

| 252 quiet stars | before, observed | before, upside down | after, observed | after, upside down |
|---|---|---|---|---|
| stars with a signal | 82 | 83 | 81 | 101 |
| signals | 194 | 167 | 150 | 216 |
| SDE >= 30 | 91 | 75 | 48 | 53 |
| SDE >= 40 | 52 | 45 | 24 | 18 |
| at 1-2 d | 118 | 47 | 51 | 54 |
| at 10-30 d | 10 | 79 | 34 | 89 |
| 6 events or fewer | | 90 | 35 | 103 |

The density cap did what it was for: the observed 1-2 d excess is gone (118 to
51). Flare clipping did not: the upside-down few-event signals went UP (90 to
103), and their median box went from 2 h to 1 h, the cap's limit. So what a dip
search finds upside down on these stars is mostly not flares above 3.5σ. Of the
101 stars, 45 are new and 27 of the old 83 dropped out. Right way up and upside
down are as close as before, so there is no excess to follow.

(b) **Misses one.** 44 planet TOIs (CP/KP/PC) are on the 48 control stars. 35
have a period in the grid and at least 3 transits (estimated as sectors × 25 d /
P). 34 are found at their period and none upside down. The miss is TOI-700.04
(TOI-700 e: 27.8 d, 407 ppm, the smallest of the four TOI-700 planets, all three
others found). Not scored: 5 below 1 d (4 found at 2× the period), 1 with no
period, and 3 with fewer than 3 transits. On the control stars the passes do
separate: 72 signals on 43 stars right way up, 19 on 10 upside down.

So the search finds planets on nearby M dwarfs (34 of 35, against 12 of 125 TCEs
on the original stars before), but on quiet M dwarfs its false-alarm rate is as
high as its signal rate, and what is left is not explained by flares. Before
another run: work out what the 1 h, few-event upside-down signals are (sector
edges, momentum dumps, or the 6 h running median biting into the decay of
smaller flares), on the stars where they are new.

**Diagnosis of the upside-down signals (2026-11-29).** On the 45 quiet stars
that give an upside-down signal only after the changes (90 signals), each event
was measured on the stitched curve. Each was checked against the sector and gap
edges, the SPOC momentum dumps (QUALITY bit 32) and the points the flare clip
removed, with 300 random times per star as the baseline and the same stars'
right-way-up signals (40) as the control:

| strongest event within | random time | upside down | right way up |
|---|---|---|---|
| 2 h of a clipped flare | 13% | 40% | 12% |
| 2 h of a momentum dump | 3% | 13% | 5% |
| 0.5 d of an edge | 9% | 20% | 23% |

The upside-down signals split by period:
- **10 d and longer (50 of 90): flare tails.** Without the events within 2 h of
  a clipped flare, the median signal keeps 73% of its SNR (17 of 50 fall below
  60%), against 90% when a random eighth of events is dropped and 97% for the
  right-way-up control. Of their events within 3 h of a clipped point, 71 of 99
  lie between 10 min before and 60 min after its end. Their brightest 2-min point
  is a median 2.8σ above the running median (1.6σ right way up). So the clip
  takes the peak and 20 min, and the search finds the decay that follows. With
  edges and dumps also dropped, 25 of the 50 fall below 60%.
- **Under 10 d (40 of 90): not flares.** They lose no more than the control when
  flare-adjacent events go, and look like the right-way-up signals at the same
  periods. They are the noise floor of the search on these stars, the same in
  both passes.

Next: a longer after-window (60-90 min, or one scaled to the flare's height)
would address the first group. The second group needs a stricter detection
threshold on M dwarfs, which applies to both passes.

## Flare rates of nearby M dwarfs: pilot (2026-11-29)

Can TESS flare rates show an M dwarf's activity changing over the years? Wainer
et al. 2026 (arXiv 2607.12883) scored flare-rate changes by eye in the
continuous viewing zone, and Crowley et al. 2024 (MNRAS 530, 457) found rate
changes in 658 K7-M5 stars from flare catalogues without looking for cycles.
What neither does is test each star against a constant rate with its own
sector sampling and its own per-sector completeness. This pilot checks whether
the detector is good enough to try (`python -m tesstransit.flares`; the method
is in its docstring).

**Sample.** 50 stars from the 348 nearby M dwarfs of the stitched search:
the 30 with the most flares in Seli et al. 2025 (Zenodo 14179313, sectors
1-69), 10 others Seli lists, and 10 Seli lists with no flare as a check on false
detections. 478 star-sectors from sectors 1-108; 0.94 GB fetched in 23 s;
the search took 143 s on 8 processes (about 2.4 CPU-s per sector, injections
included).

**Fast rotators fake flares.** With a plain 3 h running median, the light
curves upside down gave 1,399 "flares", 999 of them on one blended pair
(TIC 220433363/220433364) and most of the rest on stars spinning in
0.3-0.5 d with 5-10% peak-to-peak. They are long and symmetric (median 108 min,
peak halfway through): rotation maxima the median cannot follow. Removing a
3-harmonic fit of the rotation period first (Lomb-Scargle power > 0.2,
P < 2 d) and requiring the peak in the first 35% of the event leaves:

| | right way up | upside down |
|---|---|---|
| Seli-rich (30 stars) | 8,442 | 113 |
| Seli-modest (10) | 251 | 0 |
| Seli no-flare (10) | 5 | 0 |

One star with a "significant" rate change before the fix (TIC 273305007,
p = 3e-4) is constant after it (p = 0.96).

**Against Seli et al. 2025** (sectors 1-69): we recover 91% of their flares
with ED above 30 s, 89% at 10-30 s, 79% at 3-10 s and about 55% below 3 s
(corrected 2026-11-30: their ED is in minutes, and the first version of this
comparison read it as seconds). We find about 1.5x as
many as they list (6,240 against 4,302 on the rich stars); 32-67% of ours
are in their catalogue depending on ED. On the 74 sectors of stars Seli lists
with no flare we find 4.

**Completeness.** Davenport-template flares injected into the real flux, 40 per
sector (200 since, below): recovery is 9% at 3-5 sigma peak amplitude, 56% at 5-10, 89% at 10-30.
The ED where half are recovered varies by a median 3.2x (up to 16x) between the
sectors of one star, so raw counts across years cannot be compared.

**Constant-rate test.** For the 17 stars with at least 5 sectors and 10 flares
above 3x their worst sector's half-completeness ED, a chi-squared of the
per-sector counts against a constant rate: TIC 150359500 p = 0.006 (42
sectors; 0.18/d in 2018 to 0.26/d in 2025), TIC 294750180 p = 0.03,
TIC 220433364 p = 0.05; the rest 0.1-0.96. With 17 tests, p = 0.006 is not
significant on its own (Bonferroni 0.1). The blended pair is sensitive to the
cut: when injected flares did not have to pass the shape test, its cut was
38-75 s and its p 0.004-0.011, with its rate going from about 0.35 to 0.6 per
day after 2023; with the shape test applied to injections too, as the module
does, the cut is 119-150 s and the change is not significant.

So the detector works on these stars once rotation is removed, and agrees with
Seli where both look. The blunt cut (3x the worst sector's ED50) throws away
most flares; the next step is a test that uses each sector's completeness
curve instead, then the full nearby sample.

### Per-sector completeness in the test (2026-11-30)

`compare` now also runs `weighted_rate_test`: the expected count in sector *i*
is R x T_i x w_i, where w_i is the fraction of a power-law FFD's flares above
the cut that the sector keeps. w_i comes from the sector's own injections: a
logistic in log ED, one midpoint per sector, slope and ceiling shared by the
star, counting an injection as found only if it passes the shape test with
measured ED above the cut. The FFD slope is fitted to the star's flares above
the old cut, where every sector is complete. The statistic is the Poisson
deviance; its p comes from simulation that also refits w_i to resampled
injections, so the noise of the completeness estimate is in the null. The cut
comes down from 3x the worst sector's ED50 to the star's median ED50 (2x it
and slope +-0.3 as checks), which keeps 3-10x more flares.

Two things changed the answer more than the test did:

- **40 injections a sector were too few.** With 200 (`--trials 25`, now the
  default; 96 s of CPU per sector) the within-star ED50 spread falls from a
  median 3.2x to 2.0x (max 16x to 5x): most of it was noise. The blunt test
  moves with it: TIC 150359500 goes from p = 0.006 to 0.3, TIC 294750180 from
  0.03 to 0.005.
- **The catalogue's crowding changes between sectors.** PDCSAP removes
  (1 - CROWDSAP) of the aperture flux as other stars' light, so a flare's ED
  scales as 1/CROWDSAP. For TIC 294750180 it goes from 0.48 to 0.71 at sector
  39 (a TIC update; TESS magnitude 9.02 to 9.28), which cuts every later ED by
  1.5x and looked like the flare rate halving (p = 1e-4). 14 of the 50 stars
  have CROWDSAP varying by more than 5%. The rate tests now use ED x CROWDSAP,
  relative to all the light in the aperture.

18 stars tested (200 injections a sector, crowding-corrected, p from 10,000
simulations for the three lowest):

| TIC | sectors | flares above cut | p (median ED50) | p (2x) | slope +-0.3 |
|---|---|---|---|---|---|
| 220433364 | 28 | 778 | 0.0008 | 0.007 | 0.004, 0.004 |
| 150359500 | 42 | 1,289 | 0.0011 | 0.08 | 0.004, 0.004 |
| 294750180 | 28 | 332 | 0.04 | 0.11 | 0.004, 0.05 |
| 138362758 | 5 | 84 | 0.06 | 0.008 | 0.07, 0.06 |
| the other 14 | | | 0.08-1 | 0.14-0.96 | |

With 18 tests the Bonferroni line is 0.0028. Two stars cross it at the primary
cut and neither at 2x:

- **TIC 220433364** shares light with TIC 220433363 (CROWDSAP 0.34), so its
  light curve holds both stars' flares; its partner gives p = 0.08. Which star
  varies, if either, cannot be told from TESS alone.
- **TIC 150359500** (CROWDSAP 0.99) has corrected rates of 2.6, 1.9, 1.9, 1.9,
  2.4 and 2.2 per day in TESS years 1, 3, 5, 6, 7 and 8 (sectors 1-13 = year 1),
  but most of the excess is from single sectors (1, 2, 13 and 39 run 1.5-2x the
  mean), not a smooth trend.

So the test rejects a constant rate for one clean star, and what it detects is
sector-to-sector scatter more than a cycle. A cycle test needs the long-term
part separated from that scatter, for example year-binned rates judged against
the star's own sector-level overdispersion, before the full nearby sample is
worth running.

### Seasons against sector scatter (2026-11-30)

`season_test` asks whether a star's observing seasons differ by more than its
sectors scatter. A season is a run of sectors with no jump of more than 4. The
corrected rate per sector is n / (T w), with w from the weighted test above.
The statistic is the exposure-weighted between-season variance over the
within-season variance (one-way ANOVA F), and its null comes from permuting
sectors between seasons. Whatever makes sectors scatter (bursts, active
regions, completeness error) is therefore in the null, and only change over a
season or longer is not. A weighted linear trend is tested the same way.

12 stars have at least two seasons of two sectors. None differ:

| TIC | seasons (sectors) | corrected rate per day | p season | p trend |
|---|---|---|---|---|
| 150359500 | 1-13, 28-39, 61-69, 87-98 | 2.58, 1.96, 1.92, 2.24 | 0.08 | 0.33 |
| 220433363 | 2-13, 29-39, 63-69, 87-98 | 1.64, 1.41, 1.92, 2.00 | 0.06 | 0.09 |
| 220433364 | 2-13, 29-39, 63-69, 87-97 | 1.48, 1.02, 1.51, 1.62 | 0.11 | 0.22 |
| 294750180 | 1-13, 27-39, 87-97 | 0.85, 0.89, 0.62 | 0.12 | 0.07 |
| 272232401 | 3-13, 27-39, 61-67, 87-97 | 2.32, 1.86, 2.30, 2.29 | 0.2 | 0.67 |
| 233738219 | 14-26, 40-41, 47-60, 74-86 | 0.43, 0.25, 0.35, 0.44 | 0.38 | 0.98 |
| the other 6 (2-3 seasons of 2-3 sectors) | | | 0.18-1 | 0.05-0.98 |

So the rejections of a constant rate in the weighted test are sector-to-sector
scatter: nothing here changes on the scale of a season once that scatter is
allowed for.

**Power.** Scaling each season's counts by 1 +- d (alternating, with
Poisson noise added, 20 repeats) and asking how often p < 0.05: TIC 150359500
(42 sectors) finds +-20% 95% of the time and +-10% 45%; the blended pair and
TIC 272232401 find +-20% 55-85%; TIC 294750180 and 233738219 need +-30%. This
is optimistic, because it starts from counts that already carry their own season
pattern. The unit test shows the other side: with 30% sector scatter and three
seasons of ten sectors, one draw missed a 1.6x step (p = 0.054).

What this says about the project: the method now separates what it should.
Only a star observed over many seasons, with 10 or more sectors in each, can show a
change smaller than about 20%. Solar-like cycles in flare rate are expected at
tens of percent, so the full sample is worth running for the continuous-viewing-
zone stars with 4+ seasons. For everything else the best possible result is an
upper limit.

### Long-baseline sample (2026-11-30)

`python -m tesstransit.flares select` keeps the stars the season test can
judge. From the 7,151 stars within 40 pc of the stitched search, it took M dwarfs
(Gaia BP-RP >= 1.8) with at least 4 seasons of 3 or more sectors: **60 stars,
1,937 star-sectors** from sectors 1-108, all in or near the continuous viewing
zones. 3.85 GB fetched in 112 s; the search with 200 injections per sector took
28 min on 14 processes (12 CPU-s per sector, less than the pilot's stars needed).

**9,403 flares right way up, 120 upside down.** 24 stars have enough flares
above the cut for the tests (Bonferroni line 0.05 / 24 = 0.0021):

| TIC | seasons | corrected rate per day by season | p season | p trend |
|---|---|---|---|---|
| 177036977 | 1-12, 27-39, 61-69, 87-98 | 0.32, 0.29, 0.18, 0.05 | 0.0012 | 0.0006 |
| 220473309 | 2-13, 27-39, 62-69, 87-98 | 0.91, 1.06, 0.87, 0.63 | 0.0026 | 0.013 |
| 150359500 | 1-13, 28-39, 61-69, 87-98 | (as in the pilot) | 0.07 | 0.33 |
| the other 21 | | | 0.06-0.95 | 0.05-0.99 |

**TIC 177036977** (Gaia DR3 5281894331870095744, 30.9 pc, BP-RP 3.54, TESS
magnitude 13.7) passes the correction on both tests. Its flares above
ED 40 s fall from 38 in the 10 sectors of 2018-19 to 7 in the 10 of 2024-25,
while everything that could fake that is flat across the seasons:

- the noise (0.9-1.2% per 2-min cadence in every season);
- the injection recovery (ED50 32-100 s, the same spread in every season);
- the crowding (CROWDSAP 0.82-0.93, the same range each season);
- no upside-down flare in any of its 40 sectors.

The flares look like flares: median peak 17% (about 16 sigma), 19 cadences,
peak in the first 6% of the event. 11 of 105 fall within 10 min of a flare on
another star in the same sector, against 12.1 expected by chance, so they are
not a spacecraft event.

Two reasons for caution:

- **Seli et al. 2025 list only 2 flares on this star in sectors 1-69, where we
  find 94** (the next section explains why).
- **The weighted test at twice the cut gives p = 0.26.** Above ED 80 s there
  are too few flares in the late seasons to say much either way.

**TIC 220473309** (TESS magnitude 8.3, BP-RP 1.92) drops in its last season
only. It misses the line (p = 0.0026), and its weighted test is 0.14.

The method now finds what it was built to find: one quiet, well-sampled star whose
flare rate falls steadily over seven years, with the obvious instrumental
explanations checked. Next: look for other records of its activity
(ground-based monitoring, X-ray, H-alpha).

### Why Seli et al. miss this star's flares

Not because the flares are marginal. The largest ones Seli lacks reach 130% and 170% above the
star's light (sectors 7 and 10), and Seli's two flares (sector 8) are among ours.
The cause is a noise cut Seli et al. apply before searching (A&A 694, A161, 2025,
section 2.1). A sector's light curve is searched only if a 31-point (1 h) running
median keeps more than 40% of its scatter, STD(smoothed) / STD(raw) > 0.4.
That keeps variable stars and drops about 60% of all light curves. A quiet faint star whose
scatter is white noise fails it, because 31 points of white noise smooth to
about 0.18 of their scatter whatever flares the star has.

Recomputed here with PDCSAP and a 31-point running median (their exact recipe
may differ a little), TIC 177036977 scores 0.19-0.37 in all 30 of its sectors
1-69: none passes. The same holds wherever Seli's recall of our large flares (at
least 10 sigma and 8 cadences) is poor:

| TIC | Tmag | sectors passing 0.4 | our large flares in failing sectors | Seli flares in failing sectors |
|---|---|---|---|---|
| 177036977 | 13.7 | 0 of 30 | 73 | 2 |
| 33880418 | 13.5 | 9 of 33 | 16 | 0 |
| 25153167 | 13.6 | 13 of 34 | 21 | 2 |
| 167525513 | 13.5 | 21 of 32 | 13 | 0 |
| 176955267 | 11.3 | 11 of 31 | 132 | 0 |
| 231815113 | 12.9 | 1 of 20 | 15 | 0 |
| 150359500, 220473309, 272232401 | 8.3-9.7 | all | 0 | 0 |

So Seli's catalogue is not a census of the flares on quiet stars. The paper says
as much ("virtually no false positives, at the expense of relatively low
completeness ... might not be the optimal choice for ... calculating flare
rates"). Their cut throws out exactly the quiet, slowly rotating M dwarfs whose
activity cycles this project is after.

### Checking TIC 177036977 against the instrument (2026-12-01)

Could anything that changes from sector to sector make its decline? Each check
uses the same flares and cut as the season test (ED 39.8 s in aperture units).

- **Camera and CCD.** All 40 sectors are on camera 4; the star moves through
  CCDs 1-4 within every season. Grouping sectors by CCD explains almost nothing
  (2 ΔlnL 4.3 for three more rates, against 32.6 for the seasons), and the
  decline is there on each CCD: CCD 1 0.36, 0.41, 0.29, 0.03 flares a day by
  season, CCD 2 0.44, 0.34, 0.13, 0.00, CCD 3 0.20, 0.28, 0.19, 0.09.
- **Cadence and processing.** Every sector is 120 s. The light curves span SPOC
  5.0.9 to 5.0.126 (data releases 38-134); a rate per release fits worse than a
  rate per season (AIC gain 9 against 27).
- **PDC and the quality mask.** The same detector on SAP flux finds 41, 42, 18,
  10 flares above the cut by season (PDCSAP 38, 39, 17, 7). With no quality
  mask at all PDCSAP gives exactly the same counts, so neither PDC nor the
  flags take flares out of the late sectors.
- **Recovery by flare size.** Injections found above the cut, by true ED in
  units of the cut, season by season: 1-2: 0.39, 0.35, 0.32, 0.36; 2-4: 0.62,
  0.67, 0.67, 0.69; 4-8: 0.79, 0.79, 0.86, 0.86; above 8: 0.90-0.96. Flat.
- **The other stars.** The 34 other long-sample stars with at least 10 flares,
  mostly on the same camera in the same sectors, keep their rate: from sectors
  1-39 to 61-98 the pooled ratio is 1.02 (median per star 0.95). TIC 177036977
  falls to 0.35, the lowest of the 35. Under the pooled ratio, 24 or fewer late
  flares out of 101 has p = 6e-7 (binomial; this ignores sector-to-sector
  scatter, which the season test includes, and the split at sector 39 was
  chosen after seeing the data). Next is TIC 220473309 at 0.72, p = 8e-5.

**The flare sizes do not fall evenly.** Flares by ED in units of the cut:

| season | 1-2 | 2-4 | 4-8 | above 8 | median peak |
|---|---|---|---|---|---|
| s1-12 | 14 | 18 | 2 | 4 | 17% |
| s27-39 | 21 | 11 | 6 | 1 | 15% |
| s61-69 | 7 | 7 | 3 | 0 | 17% |
| s87-98 | 1 | 3 | 0 | 3 | 44% |

The small flares fall by a factor of 15-20, the large ones (4x the cut and
up: 6, 7, 3, 3) by about 2. The ED distributions of the first two seasons and
the last two differ at p = 0.08 (KS), so the shape change is not significant
with 24 late flares. A detection loss would remove the small flares first,
but the injections show none, in PDCSAP or SAP.

So nothing on the instrument side found here makes the decline. Not yet
checked: whether the flares come from this star at all. A flaring neighbour
inside the aperture whose share of the light changed (proper motion, a new
aperture) would look the same; the flux-weighted centroid during flares,
against where the target sits, would say.

### Are the flares TIC 177036977's? (2026-12-01)

Yes, as far as TESS can tell. A source adding a fraction f of the aperture's
light moves the flux-weighted centroid (MOM_CENTR) by f/(1+f) times its
distance from the quiet-star centroid. A least-squares fit over each flare's
cadences gives where the flare's light comes from; the target's position comes
from the WCS in the light curve's APERTURE extension, and offsets are turned to
arcsec east and north so all 40 sectors compare.

- **101 flares above the cut: 92 come from within 5" of the target, all 101
  within 10"** (a pixel is 21"). The median offset is 1.1" west, 0.2" south,
  with a spread of 1.9" and 1.3" from flare to flare; the quiet-star centroid
  itself sits 2.3" from the WCS position, with a 2.6" spread from sector to sector.
- **The same place in every season:** median offsets (east, north) of -1.1,
  -0.3 / -1.6, -0.3 / -0.8, +0.5 / +0.9, -0.1 arcsec for seasons 1-4. The
  largest flares (peak 1-2x the star's light, offsets measured to 0.1-0.3")
  lie 1-4" away, early and late alike.
- **No neighbour that close.** The nearest TIC/Gaia source is 25" away
  (TIC 177036976, Tmag 16.0, parallax 2.2 mas, so a background star); the
  next is 27" (Tmag 18-19). A flare from either would pull the centroid
  20-25" toward it.

So the flares are from the M dwarf itself (or a companion Gaia does not
resolve), and the falling rate is not a neighbour leaving the aperture.
Instrumental checks (previous section) and source checks both pass. Next:
other records of its activity, e.g. the eROSITA-DE all-sky survey (the star,
at Galactic longitude ~277°, is in the German half), and whether
H-alpha spectra or ground-based flare monitoring exist from early and late
in the TESS baseline.

### Other records of TIC 177036977's activity (2026-12-01)

Neither can test the decline. The one X-ray record is a single 11-day
visit, and the only archive checked (ESO's) has no spectra of the star.

- **eROSITA (eRASS1, public DR1):** detected as 1eRASS J065109.0-664205,
  2.1" from the Gaia position (error radius 1.9"). The scans fall between
  MJD 58829 and 58840, i.e. 2019-12-15 to 12-26. That is between TESS
  seasons 1 and 2, when the flare rate was still high. It gives 48 counts
  in 1,216 s of exposure, a 0.2-2.3 keV flux of (3.7 ± 0.6)e-14 erg/s/cm²
  and an Lx of about 4e27 erg/s at 30.9 pc. Lbol is about 0.004 Lsun,
  estimated from M_T ≈ 11.3, so Lx/Lbol is about 2e-4 (log ≈ -3.6): active
  but below saturation. The later scans (eRASS2-5, 2020-2022) are not
  public, so the X-ray record has one epoch and no trend.
- **Not in ROSAT (2RXS, faint/bright source catalogues), XMM (5XMM-DR15,
  slew survey) or Swift (2SXPS).** All were checked within 108" at HEASARC.
  The ROSAT limit (a few 1e-13) is above the eROSITA flux, so missing from
  ROSAT says nothing.
- **ESO archive:** no reduced products (ObsCore) and no raw frames within
  36", so there are no archival spectra for H-alpha, early or late.

An independent test needs new data: the eROSITA-DE scans from 2020-2022
once they are released, or new H-alpha / flare monitoring set against TESS's
2018-2019 rate.

### Watching Rubin's alerts (2026-12-04)

Rubin Observatory's 10-year survey (LSST) covers this star: RA 102.8°, Dec
−66.7°, V 17.1, B 18.5. That should leave the blue bands (u, g), where a flare
is brightest, below Rubin's single-exposure saturation of about 16–17 mag; the
redder bands may saturate.

- **The alerts are public.** A flare during an exposure becomes an alert. The
  Fink broker serves alerts without an account
  (`https://api.lsst.fink-portal.org`). `tools/rubin_watch.py` asks Fink every
  Monday (launchd, 09:40) for every detection within 10" of the star's current
  position, moved along its proper motion. New detections go to stdout,
  `~/.facetwork/rubin-watch.log` and a macOS notification.
  - Positive control: on a known alert object it returned all 28 detections.
  - At this star: none so far (checked 2026-12-04).
- **Expect about one flare in ten years.** At the recent rate (~0.05 a day,
  each lasting minutes), a 30-second exposure lands on a flare about 0.07% of
  the time. Over ~800 visits in all bands that is about one detection. The
  watch costs nothing, but cannot test the decline by itself.
- **The test that could work needs data rights.** Ten years of g-band
  brightness would show whether the star's quiescent level drifts with an
  activity cycle, a second, independent measure of the decline. Rubin's
  catalogue releases are reserved for about two years to researchers at US and
  Chilean institutions and partner programmes; the first full release is not
  out yet. Revisit when it is announced, or when a release becomes public.

## Single transits against Planet Hunters TESS: pilot (2026-12-21)

Planet Hunters TESS (PHT, on Zooniverse) has volunteers inspect every 2-minute
light curve by eye. Its team files the candidates that survive vetting as
community TOIs (CTOIs). Two thirds of PHT's CTOIs have no period, so the
periodic search cannot find them by construction. `singles.py` is a search
for ONE event: a sliding box (1-24 h) against a local baseline, on two spline
flattenings (knots ≥ 1.5× the box). It is scored against PHT and nothing else.

- **Reference:** 191 PHT CTOIs with an epoch (`ctois-2026-12-21.csv`;
  rule: user `eisner` or notes naming PHT), 132 of them single or duo.
  The raw volunteer classifications are not public, so this measures
  agreement with the team's vetted output.
- **Visibility is decided from the light curve.** A reference event counts
  only if the 2-minute light curve has data on both sides of it.
  - Sectors 1-13: 27 single and 7 periodic CTOIs.
  - Sectors 14-26: 52 single and 12 periodic CTOIs.
- **Controls:** the no-TCE stars of the periodic search's own samples
  (`s{N}-pilot-pwC`, 520 and 519 light curves). False alarms are measured
  upside down, as before. Completeness: 20 injected single transits per
  control light curve (10,400 per year; 300-10,000 ppm, 2-16 h).
- **Cost:** about 1 s per light curve, plus about 1 s per 5 injections. A year
  of the pilot took 2-3 min on one machine.

**Development, sectors 1-13** (runs `pht-s1-13`). The flags were chosen
here:

| | PHT single | PHT periodic | upside down (control) |
|---|---|---|---|
| no veto, SNR ≥ 7 | 25/27 | 7/7 | 45/520 (8.7%) |
| all vetoes, SNR ≥ 8 | 19/27 | 4/7 | 10/520 (1.9%) |

Two flags were changed after looking:

- The momentum-dump flag first used "any hard-flagged cadence within one
  duration". In sectors 1-13 a dump comes every 2.5-3.1 d, so that was true
  of 18 of the 27 events. The flag now means a dump inside the box.
- The background statistic was first in the background's own noise, which is
  large for any background feature at all. It is now the background's change
  divided by the dip depth.

A third class, inverted flares, appears only upside down: 1-2 h, 10,000-400,000
ppm. The asymmetry flag catches those.

**Hold-out, sectors 14-26** (runs `pht-s14-26`), pre-registered before the
search (`singles.py` sha256 `15d8b1b2…`):

- Config A, no veto at SNR 7, needed PHT single recall ≥ 85%.
- Config B, all vetoes at SNR 8, needed recall ≥ 65% and upside-down ≤ 3%.

**Both failed:**

| | PHT single | PHT periodic | upside down |
|---|---|---|---|
| A: no veto, SNR ≥ 7 | **34/52 (65%)** | 8/12 | 56/519 (10.8%) |
| B: all vetoes, SNR ≥ 8 | **20/52 (38%)** | 4/12 | 14/519 (2.7%) |

What the misses are, checked one by one:

- **The background veto is wrong.** In year 2 it rejects real events: TOI
  2320.01 at SNR 31.7, 2318.01 at 28.8, 2319.02 at 24.3, 2264.01 and 2298.01.
  For a faint star, any background wiggle is larger than the transit depth.
  The ratio says nothing about whether the background CAUSED the dip, and a
  test of that would have to show the flux following the background.
  - Without it, at SNR 8: 28/52 single.
  - The edge, dump and asymmetry flags each cost 0-1 events in both years.
- **Most other misses are found, but faint.** Of the 24 events below SNR 8
  (no veto), 19 have an event at PHT's time, at SNR 5.2-7.6. Missed events
  have a median PHT depth of 1,085 ppm, against 2,750 for those found. The
  other 5 have no event there:
  - the best box at PHT's time reaches SNR 2.0-4.9 in three of them;
  - in one, no box fits the data around it;
  - in one, the box at SNR 5.15 lies just outside the matching window.
- **The upside-down rate at SNR 7 is about 10% per light curve**, the same as
  in the observed controls (53/519). So most of what PHT's volunteers find
  below SNR 7 cannot be separated from noise by this statistic. Volunteers see
  more than a box statistic: the shape, the rest of the light curve, the
  neighbours.
- **Completeness (injections, year 2, SNR ≥ 7):** 15% at 300-1,000 ppm, 59% at
  1,000-3,000, 85% at 3,000-10,000.

**Result.** A box search finds PHT's deep single events. PHT's shallow ones
(around 1,000 ppm, SNR 5-7) are found at their own time but do not stand out
from a sector's false alarms, so PHT's eyes add real reach there. No veto
setting is adopted. Untested next steps:

- a background test by regression (does the flux follow the background?);
- a shape test against a transit model instead of a box;
- requiring the dip in the SAP flux as well as the PDCSAP flux.

### Background regression, and a second hold-out (sectors 27-39)

`background_regression` fits the flux around an event (±max(1 d, 3
durations)) as baseline + box + c × background. An event counts as
background-driven when the flux follows the background (|c / SE| > 3) and
less than half of the box depth survives the background term. This replaces
the depth ratio inside the combined veto (`all-reg`).

On sectors 1-26 (both years now development) it rejects no PHT single event at
any threshold, where the ratio veto rejected up to 11. It removes few
upside-down false alarms (1-2 per year) but more observed-direction ones (39 →
35 and 53 → 47 at SNR 7). That is the expected sign: over-subtracted
scattered light fakes a DIP, not a bump.

Pre-registered before the search (`runs/pht-prereg-s27-39.md`): `all-reg` at
SNR ≥ 8, to pass with PHT single recall ≥ 50% and upside-down rate ≤ 4.5%.
The development pool gave 47/79 and 33/1039 (3.2%).

| sectors 27-39, SNR ≥ 8 | PHT single | PHT periodic | upside down | observed controls |
|---|---|---|---|---|
| no veto | 10/13 | 10/17 | 30/520 | 32/520 |
| `bkgreg` only | 10/13 | 10/17 | 29/520 | 25/520 |
| **`all-reg` (pre-registered)** | **9/13 (69%, 42-87)** | 10/17 | **17/520 (3.3%, 2.1-5.2)** | 19/520 |

**It passed, on a small sample.** Only 13 PHT single events fall in sectors
27-39 2-minute data with data at the event, so the recall interval is
42-87%. Pooled over the three years, `all-reg` at SNR 8 finds 56/92 PHT single
events (61%), with 50/1559 (3.2%) upside-down false alarms per light curve.
Completeness at SNR 8 (sectors 27-39 injections): 10% at 300-1,000 ppm, 46% at
1,000-3,000 and 79% at 3,000-10,000. The shallow PHT events remain out of reach.

### Model comparison, and a third hold-out (sectors 40-55)

`model_compare` asks whether a dip is better explained by a transit than by a
systematic, in the manner of Foreman-Mackey et al. (2016), who searched Kepler
for single transits this way. It fits the UNFLATTENED flux within ±max(1 d,
3 durations). Every model shares a quadratic baseline and adds one shape:

- a **transit** (trapezoid; centre, duration 0.5-2× and ingress 5-50% on a
  grid, depth > 0);
- a **step** that stays;
- a **ramp**: a jump relaxing exponentially, τ 0.01-3 d. It covers both
  thermal settling and a flare seen upside down;
- a **wiggle**: one sinusoid of 2-12 durations.

Each shape is linear in its amplitude, so every grid point is one projection.
The noise is the point-to-point scatter times the red-noise factor at that
duration, so correlated noise cannot buy significance.
`dbic` = BIC(best alternative) − BIC(transit). It is computed for events at
SNR ≥ 6, which adds about 2 s per light curve with 20 injections.

Development (sectors 1-39, pooled, SNR ≥ 6):

| veto | PHT single | upside down | injections 0.3-1 / 1-3 / 3-10 kppm |
|---|---|---|---|
| none | 78/92 (85%) | 211/1559 (13.5%) | 21 / 63 / 86% |
| previous best: `all-reg` at SNR 8 | 56/92 (61%) | 50/1559 (3.2%) | 9 / 44 / 72% |
| `lean0` (edge + background regression + transit wins) | 71/92 (77%) | 54/1559 (3.5%) | 17 / 58 / 83% |
| `all-reg+mc0` (also dump and asymmetry) | 66/92 (72%) | 32/1559 (2.1%) | 14 / 50 / 73% |

**Why `lean0` drops the dump and asymmetry flags.** The injections show what
the PHT sample cannot. A dump inside the box costs 7 points of deep-transit
completeness, because with a dump every ~3 d, one long transit in five
overlaps one. The asymmetry flag costs 5 points. The PHT recall hides this,
plausibly because the PHT team itself rarely files an event on a dump. The
ramp and step models already cover what a dump or a flare does to the flux.

Of the upside-down false alarms at SNR ≥ 7 with no veto, the best
alternative was:

- a step for 68;
- a ramp for 50;
- a wiggle for 42;
- the transit, by 0-10 in BIC, for 16;
- the transit, by more than 10, for 37. These survive every veto.

Pre-registered before the search (`runs/pht-prereg-s40-55.md`), both at
SNR ≥ 6:

- D = `lean0`, needing recall ≥ 65% and an upside-down rate ≤ 5.0%;
- E = `all-reg+mc0`, needing recall ≥ 60% and ≤ 3.5%.

| sectors 40-55, SNR ≥ 6 | PHT single | PHT periodic | upside down | injections |
|---|---|---|---|---|
| none | 20/22 | 24/31 | 109/640 (17.0%) | 17 / 52 / 74% |
| **D: `lean0`** | **18/22 (82%, 61-93)** | 22/31 | **28/640 (4.4%, 3-6)** | 13 / 47 / 71% |
| **E: `all-reg+mc0`** | **16/22 (73%, 52-87)** | 21/31 | **21/640 (3.3%, 2-5)** | 12 / 43 / 64% |

**Both passed.** Pooled over sectors 1-55:

- D: 89/114 PHT single events (78%, 70-85), 82/2199 (3.7%) upside down;
- E: 82/114 (72%), 53/2199 (2.4%).

These sectors are noisier: without a veto the upside-down rate is 17% against
13.5%, and the model comparison removed three quarters of those. **Default
adopted: D (`lean0`, SNR ≥ 6)**, because it keeps deep-transit completeness
(83% in development, 71% here). E is the stricter list when false alarms
cost more than misses.


## A classifier for single events, and a fourth hold-out (sectors 40-55, 2026-12-21)

`classify.py` trains a small 1-D CNN on candidates that need no real planet.
Positives are transits injected into the no-TCE control stars, as the detector
recovered them; negatives are the candidates the detector finds in the same
stars. Each candidate gets two views (±3 durations in 64 bins, ±max(2.5 d,
5 durations) in 128 bins). Each view has five channels: flux, background, the two
flux-weighted centroids (`MOM_CENTR1/2`, already in the light-curve file), and
fill. The detector's scalar features go in as well. Five models are trained,
each with a fifth of the STARS held out, so every training candidate also has
an out-of-fold score. No Planet Hunters star is a control, so the PHT list
never enters training.

**Upside-down negatives alone were not enough.** Trained on those alone, the
classifier at 0.8 passed 9 of 1,559 control stars upside down, but 35 of the
same stars in the observed flux. Without the classifier the two rates agree
(211 vs 210), which is why the upside-down search measures false alarms
fairly. A model trained against upside-down artefacts learns what an
inverted artefact looks like, and real-flux artefacts get past it. The
observed candidates of control stars were then added as negatives too.
PHT's rate predicts about 0.2 real single events among them. The
false-alarm rate reported for the classifier is the LARGER of the two control
rates. The observed rate also counts any real signal, so it is an upper bound.

Development, sectors 1-39, SNR >= 6, out of fold (injection recovery for
300-1,000 / 1,000-3,000 / 3,000-10,000 ppm). Thresholds were chosen on the
control columns before the PHT column was looked at:

| Veto | PHT single | Upside down | Observed controls | Injections |
|---|---|---|---|---|
| none | 78/92 | 13.5% | 210 (13.5%) | 21/63/86% |
| lean0 | 71/92 | 3.5% | 39 (2.5%) | 17/58/83% |
| cnn50 | 75/92 | 1.5% | 36 (2.3%) | 18/60/84% |
| cnn80 | 72/92 | 0.4% | 22 (1.4%) | 17/58/82% |
| cnn90 | 70/92 | 0.4% | 17 (1.1%) | 15/56/81% |

Pre-registered (`runs/cnn/prereg-s40-55.md`, model trained on 1-39 only). F
(cnn80, SNR 6) needed >= 65% recall and <= 2.5% false alarms. G (cnn50) needed
>= 70% and <= 3.5%. The sectors 40-55 PHT events had already served as the lean0
hold-out, so the model had never seen them, but I had.

| Veto | PHT single | Periodic | Upside down | Observed controls | Injections |
|---|---|---|---|---|---|
| none | 20/22 | 24/31 | 17.0% | 101 (15.8%) | 17/52/74% |
| lean0 | 18/22 | 22/31 | 4.4% | 18 (2.8%) | 13/47/71% |
| **cnn80 (F)** | **19/22** | 20/31 | 0.9% | 9 (1.4%) | 13/47/70% |
| **cnn50 (G)** | **19/22** | 20/31 | 2.2% | 16 (2.5%) | 14/49/72% |

Both passed: F at 1.4%, G at 2.5%. Pooled over sectors 1-55, cnn80 finds
91/114 single events (80%), with 0.6% upside-down and 1.4% observed false
alarms. lean0 found 89/114 with 3.7% and 2.6%. In 40-55 the classifier
lost two periodic PHT events that lean0 kept (20 vs 22 of 31); in 1-39 it did
not (27 vs 27). Shallow events are still the limit: below 1,000 ppm, about 15%
of injections are recovered at any setting, because the box detector misses
them, not the veto.

Reproduce (training takes about 100 s on 8 CPU threads, and building the
views about a minute per year)::

    python -m tesstransit.classify build --run RUN --lc-dir LC --out RUN/views.npz
    python -m tesstransit.classify train --views Y1/views.npz Y2/views.npz Y3/views.npz --out dev.pt
    python -m tesstransit.classify score --model dev.pt --views RUN/views.npz --run RUN [--oof RUN/oof.npy]
    python -m tesstransit.singles match --plan RUN/plan.json \
        --observed RUN/observed-cnn.jsonl --inverted RUN/inverted-cnn.jsonl --out RUN/match-cnn.json

Needs the `ml` extra (torch). The default veto stays lean0, since cnn80
needs a trained model beside the run.


## A fresh hold-out: sectors 56-108 (2026-12-21)

Pre-registered in `runs/pht-prereg-s56-108.md` before any of these sectors
was fetched. Nothing had been tuned on them. There were 2,816 light curves:
699 Planet Hunters and 2,117 no-TCE controls, with 20 injections per control.
The search took 43 minutes. Thirteen PHT single events are visible.
False-alarm rate = the larger of the upside-down and observed control rates,
for every configuration.

| Config | PHT single | Periodic | Upside down | Observed controls | False alarms | Injections |
|---|---|---|---|---|---|---|
| none | 12/13 | 31/51 | 21.4% | 419 (19.8%) | 21.4% | 13/39/59% |
| **D: lean0** (>= 65%, <= 5%) | **12/13** | 29/51 | 4.7% | 72 (3.4%) | **4.7%** | 10/34/55% |
| cnn50, all.pt | 12/13 | 28/51 | 0.9% | 31 (1.5%) | 1.5% | 11/34/55% |
| **H: cnn80, all.pt** (>= 65%, <= 2.5%) | **10/13** | 28/51 | 0.2% | 14 (0.7%) | **0.7%** | 9/30/52% |
| cnn80, dev2.pt (trained on 1-39) | 12/13 | 28/51 | 0.4% | 16 (0.8%) | 0.8% | 9/31/53% |

Both passed. D only just passed: 4.7% against a 5% limit. The classifier at
0.8 cuts false alarms about seven-fold for the same recall as the trained-on-1-39
model, but the model trained on all of 1-55 lost two real events that the
smaller one kept. Those are TOI candidates on TIC 393546540 (0.63 vs 0.93) and
TIC 326053539 (0.60 vs 0.81). The best alternative for both was a step. The
third miss is at SNR 5.6, below the threshold. A threshold chosen for one model
is therefore not safe to carry over to a retrained one. Each retrain needs its
own out-of-fold threshold, and 0.5 is the safer setting for the larger model
(12/13 at 1.5%).

These sectors are harder than 1-55 in a way not yet explained. With no veto, 21.4%
of controls give a false alarm upside down (13.5-17% before), and injection
recovery is lower in every depth bin (59% of deep injections, against 74-86%).
That is the next thing to look at, ahead of any further veto work: whether the
control sample is fainter, or the light curves shorter or noisier, in the
second extended mission.


## Why sectors 56-108 are harder (2026-12-22)

Two separate effects, measured on the control light curves (FA = an
upside-down candidate at SNR >= 6 past the edge veto, with no other veto).

**The drop in recovery is mostly the sample.** Median TESS magnitude of the
controls: 10.05 (s1-13), 10.24, 10.57, 10.90, 11.25 (s56-108). In
sectors 97-107 it is 14-15, with 6,000-15,000 ppm of noise per hour. A third
of the s56-108 controls (679 of 2,117) have more than 3,000 ppm of noise per
hour, against about 6% in s1-13. Within one noise bin, recovery is close to
earlier years:

| 1-h noise | s1-13 deep / mid | s56-108 deep / mid |
|---|---|---|
| < 300 ppm | 99 / 91% | 96 / 84% |
| 300-500 | 97 / 56% | 93 / 51% |
| 500-1,000 | 88 / 30% | 82 / 22% |
| > 3,000 | 4 / 2% | 2 / 1% |

So a recovery figure pooled over a sample says as much about the sample as
about the detector. Future tables should be split by noise.

**False alarms on QUIET stars really did rise.** Below 300 ppm per hour,
FA is 9-12% in s1-39, 18% in s40-55 and 22% in s56-108. The noise bins above
that show no trend. Part of it is common-mode: false alarms
coincide in time with candidates on other control stars of the same sector
(at least two other stars within 0.3 d: 38-48% of FA in s1-39, 51% in s56-108,
against 16-32% at random times). Real events do not (10% of PHT events,
25% of injections). Counted from candidate lists alone, though, the signal
is too weak to veto on. Requiring >= 4 other stars removes 16% of false
alarms and costs 5% of injections and 1% of PHT events.

Next step suggested by this: a common-mode regression, like the background
regression. Fit the candidate's flux against the median flux of the other
stars on the same camera in that sector, and veto a dip that the ensemble
explains.


## Common-mode regression: a null result, and a gap veto (2026-12-22)

`commonmode.py` asks whether the other stars explain a candidate. Stars are
aligned on CADENCENO, per sector and camera (a median of about 12 other
stars, leave one out). It makes three tests:

* **median ensemble** (`cm_*`, `cms_*` for the whole sector): flux fitted
  with a quadratic baseline + box + c × ensemble. The ensemble correlates
  with the flux near false alarms (|cm_t| > 5 for 12% of them, 1% of
  injections, 0% of PHT events), but the box depth survives it: median
  `cm_kept` is 1.00 for every class. As a veto it removes 11 of 211 upside-down
  false alarms in s1-39, and none of those left after lean0.
* **leading components** (`pca_kept`): the top three components of the other
  stars' flux over the window, with free coefficients. This was the better
  idea, since PDC removes systematics with a fit per star and leaves residuals
  of different sign on each, which a median cancels. Also null: nothing
  removed beyond lean0 or cnn80, in any sector range.
* **scatter**: the other stars' cadence-to-cadence scatter at a false alarm's
  time is normal (median ratio 1.00 for false alarms, injections and PHT
  alike), so shared noise bursts are ruled out as well.

So the time coincidence between false alarms on different stars is not a
signal shared in the flux. It is shared DATA GAPS. Gaps shorter than a segment
break (0.5 d) stay inside a segment, at the same cadences on every star.
`max_gap_min` (the longest gap within ±max(1.5 durations, 6 h); now an event
field of `detect`, and added afterwards by the commonmode pass) shows the
following over s1-108:

| Class | Gap over 60 min nearby |
|---|---|
| upside-down false alarms past lean0 | 15% |
| injections | 3% |
| PHT events | 0% |

The effect is entirely in the later sectors. None of the lean0 survivors in
s1-13 has such a gap, and in s1-55 the gap60 veto changes nothing.
In s56-108:

| Veto | PHT single | Periodic | Upside down | Observed controls | Injections |
|---|---|---|---|---|---|
| lean0 | 12/13 | 29/51 | 4.7% | 72 | 10/34/55% |
| lean0+gap60 | 12/13 | 27/51 | 3.5% | 43 | 10/31/51% |
| cnn80 (dev2) | 12/13 | 28/51 | 0.4% | 16 | 9/31/53% |
| cnn80+gap60 | 12/13 | 26/51 | 0.3% | 15 | 9/30/50% |

The classifier already removes almost all of these false alarms, presumably
through its fill channel. The gap veto helps the rule-based lean0: a quarter
fewer upside-down false alarms and 40% fewer observed ones, for 4 points of
deep-injection recovery and 2 periodic PHT events. ⚠️ The rule was found by
looking at s56-108, so these figures are not a hold-out, and lean0 stays
the default until a fresh one exists. Data from sector 109 on is the
next chance, though the CTOI list lags the data by months.


## A lower threshold, and single events that repeat (2026-12-22)

**SNR 5 with the classifier.** The search floor is already SNR 5, so these
candidates were stored and scored all along (classifier dev2; sectors 1-39 out of fold).

| | PHT single s1-39 | FA s1-39 | PHT single s40-108 | FA s40-108 |
|---|---|---|---|---|
| cnn80, SNR 6 | 72/92 | 1.4% | 31/35 | 0.9% |
| cnn80, SNR 5 | 75/92 | 1.8% | 32/35 | 1.0% |
| cnn50, SNR 5 | 81/92 | 3.7% | 32/35 | 2.8% |
| no veto, SNR 5 | 87/92 | 25.5% | 33/35 | 32.1% |

(FA = the larger of the upside-down and observed control rates.) A small
gain, at little cost. Below SNR 5 the detector itself is the limit: with no
veto, SNR 5 already finds 95% of PHT single events, and injections below
1,000 ppm are found 29% of the time.

**Pairs across sectors (`duos.py`).** Two events on one star in different
sectors pair when depth agrees within a factor 2 and duration within 1.5,
at SNR >= 5, past the edge veto, with a classifier score >= 0.5 on both.
Upside-down events on PHT stars were not scored before, so `classify build`
now scores them too (kind `pinv`). These rows are appended after the training
rows, so the out-of-fold scores still align.

* Chance, measured upside down on the 159 PHT stars observed in two or more
  sectors (median 5 sectors): a pair on 0 stars at cnn >= 0.5, 2 at 0.3,
  4 at 0.2 and 11 at 0.1.
* Truth where it exists: 64 of the PHT single CTOIs we detect have a matching
  event in another sector. On stars that now carry a periodic TOI, 85 of 134
  such second events fall on that same TOI's ephemeris at BOTH events.
  Chance is about 1% per event. (Allowing a different TOI on the star for
  each event gives 109.) Many PHT "single" CTOIs have since become periodic
  TOIs, and the pairing finds their other transits without being told.
* What is left: 18 PHT singles with a second event and no periodic TOI. The
  strongest is CTOI 293649602.01, with events in s7, s34, s61 and s88 (1,190-1,730
  ppm, SNR 11-15) spaced 727.7, 1,455.4 and 2,183.1 d. Every gap is a multiple
  of 727.7 d. ⚠️ The allowed-period lists in `runs/duos-s1-108.json` are only
  gap / n. They do not yet remove periods that would have put a transit into
  data where none was seen. A short alias such as 23.9 d for CTOI 128703021.01
  would be visible in every sector, so the list overstates what is allowed.
  That coverage check is the next step before quoting any period.


## Which periods the data allow, and a page per candidate (2026-12-22)

`coverage.py` takes each Planet Hunters single that has a second event
(`duos.py`) and tests every period that divides the gaps between its events,
down to 1 d. At each predicted transit that falls in 2-minute data (half the box
and a baseline on both sides covered), it measures the depth with the
detector's local-baseline box. A period is ruled out when the weighted mean
depth over those transits is below half the depth seen, at 3 sigma, or when
any one of them is more than twice as deep, at 3 sigma. Sectors seen only in
full-frame images count as unobserved, so the list is an upper bound.

The second rule was added after the first candidate: at 8.663 d the "transits"
the period predicted landed on three dips about five times deeper, and their
mean let the period through.

**Validation.** On the 27 candidates whose events all lie on one known TOI's
ephemeris, the TOI's period is in the allowed list every time (27 of 27). The
candidates with nothing allowed are mostly on stars with two TOIs (TOI-790,
791, 1873, 2404), where the paired events come from different planets.

**The 18 with no periodic TOI** (catalogue of 2026-03-14):

| CTOI | Events | Allowed periods | Note |
|---|---|---|---|
| 229608594.01 | 3 | 146.578 d only | SPOC multi-sector TCE at 146.58 d |
| 278990954.01 | 4 | 175.39 d only | SPOC TCE at 175.40 d; the star also has an 18,000 ppm TCE at 542 d |
| 355881602.01 | 3 | 68.745 d only | SPOC TCE at 68.75 d; 6,700 ppm deep |
| 128703021.01 | 4 | 23.884 d only | no predicted transit falls in data, so this rests on gaps |
| 207501148.01 | 2 | 5, 110.7-664 d | SPOC TCE at 110.69 d |
| 224307602.01 | 2 | 8, 30.4-670 d | SPOC TCE at 60.87 d, also allowed |
| 293649602.01 | 4 | 12, 52.0-727.7 d | an eclipsing binary, below |
| 103633672.01, 267608606.01 | 2, 3 | none | no single period fits |
| 9 others | 2 | 6-46 each | |

Where SPOC has a multi-sector TCE on the star, its period is in our list. Five
of the 18 have one, so for those this adds nothing SPOC did not find; the TOI
list simply has not caught up.

**CTOI 293649602.01 is most likely the secondary eclipse of an eccentric
eclipsing binary.** The star has four shallow dips (1,200-1,700 ppm: sectors
7, 34, 61, 88; the CTOI) and three deep ones (7,200-7,900 ppm: sectors 32, 34,
88). At P = 51.979 d, all four shallow dips sit at one phase and all three deep
ones 8.67 d later (phase 0.167). The deep dip's partner in sector 32 and the
shallow dip's partner in sector 61 both fall in data gaps. SPOC's multi-sector
fit puts the deep dips at 75.37 d, which does not fit the one at BTJD 2247.58.
`candidate.py` reports this as "other events on the same period"; it is the
only one of the 18 with three events at one phase.

**Pages.** `python -m tesstransit.candidate` writes `page.md`,
`sectors.png` (every sector, 30-minute bins, events marked) and `events.png`
(per event, ±1.5 d: flux, background, centroid column and row) per CTOI. The
layout follows a volunteer's Planet Hunters Talk post: an event table with
mid-times in BTJD and depth errors, the catalogue's TCEs, the allowed periods,
and the upside-down chance rate. It has no difference images; those need target
pixel files.


## The binary fitted, the TOI list refreshed, and pixels (2026-12-22)

**TIC 293649602 fitted as an eclipsing binary** (`binary.py`: a trapezoid on a
quadratic baseline per eclipse, then one period with separate primary and
secondary zero points). P = 51.97851 ± 0.00006 d. The three primaries
(9,100-9,400 ppm, 4.2 h) fit the ephemeris to within 1 minute. The four
secondaries are the CTOI's events: 1,630-1,990 ppm, 5.0 h, at phase
0.8332 ± 0.0001. That phase gives e cos w = 0.551, so e >= 0.55. The duration
ratio, the weaker input, gives e sin w ≈ 0.08 and e ≈ 0.56. The secondaries
scatter by up to 14 minutes about the ephemeris (chi2/dof 5.6) with no
monotonic trend, so apsidal motion is not shown. The difference images put
both kinds of eclipse on the target, within 1-5 arcsec; the nearest TIC star
within 5 magnitudes is 70 arcsec away. A 1,800 ppm secondary eclipse needs a
self-luminous companion, so CTOI 293649602.01 is the secondary eclipse of a
stellar binary, not a planet.

**TOI list refreshed** (ExoFOP, 2026-12-22: 8,183 TOIs, against 7,913 in the
March copy; alerts to 2026-12-04, sectors to 107). None of the 270 new TOIs is
on any of the 64 stars, so the 18 singles with no periodic TOI are unchanged.
One existing TOI changed in a way that matters here. TOI-5724.01, on the star
of CTOI 162631539.01, went from 697.40 d to 69.740 d, and 69.742 d was the
ONLY period the coverage check had left for that CTOI. With the new list, 84
of 134 second events lie on a TOI's ephemeris (85 before): TOI-5724.01 gains
one, and an update to TOI-1861.01 takes two of CTOI 323295479.01's off.

**Difference images** (`pixels.py`, SPOC target pixel files from MAST's public
bucket, 50 files, 2.3 GB; neighbours from a TIC cone search). Per event:
mean of the frames 0.75-2.25 durations from mid-event minus the middle 80% of
the event, per pixel, with its significance. The centroid is taken around the
most SIGNIFICANT pixel. The first version took the largest flux difference,
and the brightest star in the stamp won: on CTOI 5966772.01 a T = 8.0
neighbour five pixels away, while the significance map peaked on the target.

For the events like each CTOI's, at a peak pixel SNR of 5 or more:

| Where the missing light is | CTOIs |
|---|---|
| on the target in every such event | 293649602.01, 207501148.01, 267608606.01, 5364106.01/.02, 5966772.01, 456909420.01 |
| about 1 pixel off, toward stars 11-13" from the target (cannot be separated) | 278990954.01, 427344083.01 |
| 2.4 pixels off in both events, at TIC 224307603 (T = 13.3) | 224307602.01 |
| mixed: strongest event 3 pixels off (TIC 355881671), the others on target | 355881602.01 |
| mixed or one event only | 229608594.01, 103633672.01, 219466784.01, 128703021.01 |
| no event bright enough to locate | 369779127.01, 388134787.01, 466930780.01 |

These centroids have no error estimate: they are a screen that points at
which stars to look at, not a measurement. The pages now carry the image grid
(`pixels.png`), the table, and the closest TIC neighbour.


## The off-target candidates, and a joint fit (2026-12-22)

Neither neighbour flagged above has a 2-minute light curve, a SPOC TCE, a TOI
or a CTOI, so the check is done in the target's own pixel files.

**The first fit tested one star at a time, and that misled.** For CTOI
355881602.01, sector 89, a source at TIC 355881671 (T = 14.0, 3 pixels away)
fitted best by chi2 3,508. Its pixel light curve shows why: it is a separate
eclipsing binary with a period of about 0.5 d and eclipses of about 15% in its
own pixel, and one fell during the target's event. It was the largest feature
in the difference image, so it won, and the target's own dip went unexplained.

`pixels.joint_fit` now fits a point source at the target AND at every TIC
star within 5 magnitudes and 4 pixels at once (Gaussian width from the
target's out-of-event image; stars closer than one pixel merged, because a
fit cannot split them). Each amplitude is reported as the eclipse it implies
for that star; the verdict per event is target, neighbour, both or unclear
(3 sigma). Merging at half a pixel was tried first: on CTOI 278990954.01 a
neighbour 11 arcsec away then took a positive amplitude and the target a
negative one, which is the fit trading two unresolved stars against each
other, not a measurement.

| CTOI | Joint fit | Conclusion |
|---|---|---|
| 224307602.01 | TIC 224307603 (T = 13.3, 48") dims 5.2% (22 sigma) in S24 and 4.8% (31 sigma) in S49; the target 0 | **on the neighbour**: not the target's planet |
| 355881602.01 | target dims 0.4-0.55% in all three sectors (5-12 sigma); in S89 TIC 355881671 also dims 6.4% | **on the target** (or the T = 12.6 star 9" away, unresolved); S89 overlaps a neighbour's eclipse |
| 293649602.01 | target in all four secondaries (5-12 sigma) | on the target: the eclipsing binary |
| 207501148.01, 5364106.01/.02 | target in every event | on the target |
| 427344083.01 | target (6-8 sigma) plus a 3-4 sigma neighbour | on the target |
| 278990954.01 | no source fits in 3 of 4 sectors | unclear: the dip is about a pixel off the target, between unresolved stars |

SPOC's 0.50-d TCE on TIC 355881602 is very likely light from TIC 355881671.


## Pixel checks on every detected Planet Hunters candidate (2026-12-22)

`tesstransit.pixcheck` runs the joint fit on all 170 PHT CTOIs the
single-event search detects: the detected events at PHT's times (SNR >= 5,
away from sector edges; the strongest per sector, at most four sectors), 241
events in 233 target pixel files.

| Status | target | target, "both" in a sector | both | unclear | neighbour |
|---|---|---|---|---|---|
| confirmed or known (28) | 24 | 1 | 1 | 2 | **0** |
| TOI candidate (80) | 49 | 3 | 7 | 20 | 1 |
| CTOI only (56) | 38 | 1 | 2 | 14 | 1 |
| false positive (6) | 4 | 1 | 0 | 1 | 0 |

- **No confirmed planet is called "neighbour".** Two show a neighbour at
  3-4.6 sigma (TOI-1899.01, TOI-4562.01), so a neighbour that weak is the
  fit's own systematic error, not evidence.
- The false positives are on the target or unclear: they are mostly
  eclipsing binaries on the star, which pixels cannot separate from a planet.
- Most "unclear" events are shallow singles that do not show in the pixels.

**The window must use PHT's duration.** The search box comes from a 2-24 h
grid. A first pass with it gave three "neighbour" CTOIs. With PHT's duration
(220 of 241 events; the box otherwise), 19 verdicts changed and two of the
three went: 264766922.01 is on the target at 13 sigma with PHT's 2.7 h, where
a 16 h window had put it on a neighbour. TOI-6666.01 (256429408.01) changes
from target at 6 h to neighbour at 24 h, so it is evidence of neither.
`pixcheck` takes PHT's duration whenever there is one.

**What stands:**

1. 224307602.01: on TIC 224307603 at 16-22 sigma with either window.
2. TOI-5584.01 (29169215.01): the single fit gave a faint Gaia-only neighbour
   at 4.6-4.8 sigma. On the TOI ephemeris (18.63 d, 3.4 h), the S47 transit is
   on the target (5.7 sigma) and the stacked S47 image too. **On the target.**
3. TOI-790.03 (308994098.03): TIC 308994092 (T = 13.6, 45") appears at
   5.7-7.6 sigma beside a 10-16 sigma target. The same neighbour appears on
   the transits of TOI-790.01, the 199.6-d planet on the same star (3.3-3.5
   sigma in 2 of 4). A 2.9% eclipse of a star 4.6 magnitudes fainter cannot
   make a 0.24% dip in the target's aperture. **On the target**, and the
   neighbour is the bright star's (T = 9.0) wings.

`pixels.difference` takes an optional period, which stacks every transit in
the file; used for TOI-790.02 (229 ppm, too shallow per sector) and
TOI-5584.01.

### A second transit of TOI-790.03

TOI-790.03 is a single transit (S69, BTJD 3203.62, 17.4 h, 1,630 ppm; PHT's
note: "Period predicted to be around 600 days"). The search finds an event of
the same shape in **S96 at BTJD 3930.57** (SNR 29, 2,530 ppm in a 16-h box).
It is on no TOI-790.01 or .02 ephemeris (.01 transits fall at 3747.4 and
3946.9), and its difference image is on the target (6 sigma, no neighbour).
The coverage check with the two events leaves **two periods: 726.9 d and
363.4 d** (363.4 d places one transit in a gap). The TOI list (last updated
for .03 on 2024-03-14) predates S96. (Already proposed on ExoFOP:
726.94 d or half, 2026-11-14; see "What ExoFOP already had" below.)

The duos had grouped it with two TOI-790.01 transits (S9, S38). An event
counted as explained only when the reference event was on the same ephemeris,
so another planet's transit read as a second event, and the coverage check
then ruled out every period. Each second event now carries `other_toi` (on
another TOI's ephemeris while the reference is not), and the coverage check
leaves those out: 31 of the 134 second events on TOI stars are such transits
(23 of them TOI-2404.01/.02 on CTOI 142087638.01). After that, 15 singles on
TOI stars have a second event that no TOI explains. Of those, TOI-790.03 is
the only one checked in the pixels so far.


### The other 14 unexplained second events (2026-12-22)

Each is a PHT single on a star with a periodic TOI, with a second event no
TOI ephemeris explains. In every case but one, the CTOI became that TOI, and
the TOI's period is the longest alias of two or three transits years apart
(ExoFOP's comment says so: "period likely shorter"). Our extra event then
pins the period. Checked per case: the box depth at every TOI-predicted
transit in the 2-minute data (scanned ±0.75 d over three durations, because
a fixed box at the predicted time missed a transit 0.08 d early), the
coverage check with all events, and the joint difference image.

**Two cases are published, and the method gets both right.** TOI-2010.01
(CP): the S82 event and the TOI's two transits share 141.83 d = 1134.67/8,
the archive's period for TOI-2010 b. TOI-2295.01 (TOI period 60.07 d): our
S53 and S75 events are at exactly half phase, and every half-phase epoch in
the data dips (679 ± 43 ppm over 7 epochs at 30.03 d, against 713 ± 57 at
60.07 d). The archive has TOI-2295 b at 30.0333 d.

**The period pinned (if the extra event is the same planet):**

| TOI | TOI period | Events | Period the data leave | Pixels of the extra event |
|---|---|---|---|---|
| 6480.01 | 750.24 | S35, S62 (TOI) + S88 (4,830 ppm) | **46.89 d**, the only one | target 12 sigma (+ faint neighbour) |
| 4629.01 | 714.70 | S13, S39, S66 (TOI) + S101, S103 (51.0 d apart, 460 ppm) | **51.05 d**, the only one | unclear (shallow) |
| 4563.01 | 743.48 | S12, S39 (TOI) + S65, S66 (39.1 d apart, 5,300 ppm) | **none: no constant period fits** (see below) | target 8 sigma |
| 1892.01 | 1837.89 | S2, S69 (TOI) + S107 (1,050 ppm, SNR 7.9) | 83.54 d, the only one (tentative, see below) | target 3.4 sigma |
| 1895.01 | 748.07 | S12, S39 + S100 (4,210 ppm, classifier 0.57) | **74.81 d**, the only one | target 7 sigma |
| 3500.02 | single (S64) | S64 + S90 + S101 (7,100-7,600 ppm) | 350.32 d or a divisor (11 allowed) | target 22 sigma |
| 1861.01 | 742.51 | S11, S39, S93 (on 742.51) | ~~67.50 d~~ **withdrawn**: see below | all three target |

- TOI-4563.01: no constant period fits the four transits. Fitted
  mid-times (trapezoid on a quadratic baseline, about 2.6 min errors) on the
  nearest linear ephemeris, P = 39.128 d, leave residuals of -19, +49, -23 and
  0 min (chi2 = 503 for 2 dof). S65 and S66 are 39.144 d apart, and S12 to
  S39 is 19 x 39.131 d. `common_periods` found no shared period for the same
  reason: S66 is 0.08 d from a linear ephemeris, more than its tolerance. The
  data do not contradict 39.13 d at any covered epoch, so it may be a
  planet near 39.13 d with large transit-timing variations, or more than one
  object. Not a period to report.
- TOI-1892.01: the 83.54-d fit is poor (residuals -20, +11, -9 min; chi2 =
  8.3 for 1 dof), and the S2 transit is half the depth of the S69 and S107
  ones (630 against 1,370-1,450 ppm). Tentative.
- TOI-1895.01: there is no transit at the TOI's epoch (2362.93: 497 ± 212 ppm
  against 4,600). The S39 transit is at 2378.47, 15.5 d later, exactly one
  TOI period after S12. The catalogue epoch looks wrong.
- TOI-1861.01: our three transits are on 742.51 d. The TOI-table epoch
  (updated 2026-08-13) is 67.5 d = 742.51/11 off them, and no 2-minute
  sector covers it. We first read it as a transit, which left 67.50 d.
  **Withdrawn:** an observer's transit on ExoFOP at BJD 2459736.695 falls
  16.5 cycles from ours at 67.50 d, so that period is excluded. It falls
  exactly 6 cycles from ours at 185.628 d, the period already proposed on
  ExoFOP. The TOI-table epoch is on no period consistent with both.

**Contradiction.** TOI-2294.01 (340.39 d, from 2022): the ephemeris, and
every alias of it, predicts a transit in S76 at 3393.63. There is none (218 ±
94 ppm at best within ±0.75 d, against 680). With the S59 event, no period
fits all three events.

**Weak or unexplained, not followed:** TOI-6076.01 S52 (half the depth, 432 ±
82 ppm), TOI-6831.01 S43 (771 ± 219 ppm), TOI-4632.01 S79 (1,020 ppm, 17 d
before a TOI transit, pixels unclear), TOI-2008.01 (already FP; S106 at half
depth).

Results: `runs/unexplained-14.json`.

### What ExoFOP already had (checked 2026-12-22)

ExoFOP's target pages (`target.php?id=TIC&json`) list periods uploaded by
community members next to the TOI table. The TOI table and the archive's
composite table do not show them. Checked there, most of the periods above
had **already been proposed**, with the same values:

| Target | On ExoFOP | Ours |
|---|---|---|
| TOI-6480.01 | 46.8905 d (2023-06) | 46.89049 ± 0.00012 d |
| TOI-4563.01 | 39.12815 d (2023-07) | ~39.13 d; with S66, residuals −25/+47/−23/0 min |
| TOI-4629.01 | 51.0497543 d (2026-06) | 51.04966 ± 0.00014 d |
| TOI-1895.01 | 74.8075578 d (2026-05) | 74.80754 ± 0.00003 d |
| TOI-3500.02 | ≤ 350.3 d, "likely much shorter" (2026-06) | 350.315/n, with n = 1-7, 10, 15, 19, 20 allowed |
| TOI-790.03 | 726.94 d or half (2026-11) | 726.9406 d or 363.47 d |
| TOI-1861.01 | 185.628 d, from an observed transit (2026-07) | our 67.50 d withdrawn; 185.628 d consistent |
| TIC 293649602.01 | eccentric EB; CTOI = secondary; 51.978321 d (2026-09) | 51.97851 ± 0.00006 d |

So these are independent confirmations, not discoveries. What is not on
ExoFOP:
- 224307602.01 dims on its neighbour TIC 224307603;
- TOI-2294.01's predicted S76 transit is absent;
- the TOI-1892.01 event at 83.54 d (tentative);
- the TOI-table epochs of TOI-1895.01 and TOI-1861.01 are not transits;
- the per-transit durations and difference-image locations.

Per-transit durations all agree (chi2 near dof for every TOI). Depths
disagree only for TOI-1892.01 (chi2 = 40 for 2 dof). Draft notes: `runs/exofop-draft-2026-12-22.md`
(and `.pdf`); the per-target proof copy is [exofop-notes-2026-12-22.md](exofop-notes-2026-12-22.md). Fits in `runs/exofop-ephemerides.json` and
`runs/exofop-durations.json`; none submitted.

**TOI-4563.01's timing scatter is not new either** (checked later the same
day). ExoFOP holds nine TFOP SG1 light curves of it (2023-06 to 2026-05), and
the observers' notes already report the deviations: Brierfield (2025-01-27)
41 min late, LCO-SAAO (2025-04-15) 16 min early, against the ephemerides of
the time. ASTEP observed the S66 transit itself: its mid-time, 2460116.2205,
is 2 min from ours. Fitting our four TESS times with the three ground times
whose notes give one: P = 39.12828 d, residuals −21, +47, −27, −3 (TESS) and
0, +12, −3 min (ground), chi2 = 413 for 5 dof. So the scatter is real and
TFOP already sees it. The note moved to section B of the draft (v3).

⚠️ Check ExoFOP's user-uploaded entries, AND the TFOP time series with their
notes, before calling a period or a timing result new.


## Full-frame-image pilot, sector 56 (2026-12-23)

**Why.** Every star searched so far had a 2-minute light curve: about 13,000
to 20,000 per sector. SPOC also makes light curves from the full-frame
images (FFIs) for up to 160,000 stars per sector (TESS-SPOC; every 2-minute
target, plus H <= 10, d < 100 pc, T <= 13.5). Automated searches of these
FFI light curves are a normal route to community TOIs on ExoFOP (RAVEN,
ExoMiner++), so results here have a channel that welcomes algorithmic work.

**Data.** `tesstransit.ffi` lists `s3://stpubdata/mast/hlsp/tess-spoc/`
(sectors 1-81 in the bucket at the time of writing). The light curves have
the 2-minute columns, so loader, search and matcher are unchanged. Sector 56
(the first at 200-s cadence): **159,995** FFI light curves, of which
**146,999** are on stars with NO 2-minute light curve. The listing takes 71 s.

**Reference.** SPOC searches FFI light curves from sector 36 on, but
publishes no TCE table. The TCEs are only in each star's DV results XML, so
`ffi` converts those into the `*_dvr-tcestats.csv` columns. Checked on 58
TCEs from 40 sector-56 **2-minute** stars, against SPOC's published table:
identical for the 49 converged fits. For the 9 unconverged fits SPOC uses the
search epoch, trial pulse and SNR -1, and so does `ffi` (epochs differ only by
the table's rounding to 0.01 d). Sector 56 FFI: 6,311 TCEs on 4,608 stars,
**4,842** of them on FFI-only stars. The DV XMLs take 94 s in total.

**Pilot** (`pilot` unchanged, run on the FFI-only manifest, seed 56, the
2-minute configuration with nothing tuned): 200 TCE stars at evenly spaced
SNR plus 200 stars with no TCE, as observed and upside down. Then every TOI
observed in S56 on an FFI-only star (61 TOIs on 60 stars: 32 PC/CP/APC, 29
FP), written as a TCE table and scored the same way. Median 2.6 s per star.
400 stars take 82 s on 14 local workers.

| | Found |
|---|---|
| SPOC FFI TCEs (unvetted) | 146 / 270 (54%). SNR > 50: 52/56. 25-50: 24/37. 15-25: 26/52. 10-15: 21/62. < 10: 9/43 |
| TOIs, planets (PC/CP/APC) | 23 / 32. The 4 TOIs at P > 26 d are outside a one-sector grid, so **23 / 28 (82%) in range** |
| TOIs, false positives | 22 / 29 |
| Upside down, stars with no TCE | **41 / 200 (20.5%)**, against ~5% for 2-minute data |

So the 2-minute configuration does not carry over. The false alarms come
first. A threshold sweep on THIS sample (not a hold-out):

| SDE >= | Upside-down false alarms | Planets in range | FFI TCEs |
|---|---|---|---|
| 11 (2-min default) | 20.5% | 23/28 | 146 |
| 15 | 12.0% | 22/28 | 143 |
| 18 | 7.0% | 21/28 | 142 |
| 20 | 5.5% | 20/28 | 142 |

The false alarms do not track faintness: 26% of T < 11 stars at SDE 11,
against 9% at T 11-12.5. 105 of the 200 stars have no log g in the header,
and they carry 25 of the 41. Most upside-down signals are at P < 1 d. This
fits bright, variable stars that the H <= 10 rule brings in (many likely
giants), not photon noise. It is suggestive only until log g comes from the
TIC.

⚠️ The TOI SNRs are those of the TOI (often several sectors), not of S56
alone, so some of the 5 in-range misses (SNR 9-19) may be under threshold in
one sector. ⚠️ Only 4 of the 200 TCE stars carry a TOI: most FFI TCEs are not
planets, so the 54% is not a planet recovery rate.

**Scale.** A whole sector of FFI-only stars is 147,000 x 2.6 s = about 106
CPU-hours. Sectors 56-81 at 200 s are about 2,800 CPU-hours, against about
1 CPU-hour for this pilot. That is fleet work, which the workflows do.

**Next.** (1) A variability veto or threshold for the FFI population, set on
this sample and then tested on a fresh sector. (2) Stellar parameters from the
TIC for the false-alarm stars. (3) `tess.source` facets for the FFI manifest
and TCE table, so `SectorRun` runs a whole sector on the fleet. Runs:
`runs/ffi-pilot-s56`, `-inv`, `-tois`; inputs in `ffi/s0056/`.

## FFI false alarms: who they are, and pre-whitening every star (2026-12-23)

**Who the false-alarm stars are.** TIC v8 classes for the 200 no-TCE stars of
the sector-56 pilot (MAST `Mast.Catalogs.Filtered.Tic`). The header has no
log g for giants, which is why 105 stars had none there.

| TIC class | Upside-down signal | Periods |
|---|---|---|
| giant | 22 / 96 (23%, Wilson 16-32%) | mostly 0.3-1 d, a few 1.6-16 d |
| dwarf, Teff >= 6500 K | **13 / 26 (50%, 32-68%)** | 0.25-1.4 d |
| dwarf, Teff < 6500 K | 5 / 72 (7%, 3-15%) | 1.1, 1.1, 7.3, 12.4, 14.4 d |
| unknown | 1 / 6 | |

So the giant guess was half right. Cool dwarfs give about the 2-minute rate.
The highest rate is on hot dwarfs, A and F stars whose pulsations (delta
Scuti, gamma Dor) the FFI sample carries in larger numbers than the 2-minute
one. The planet hosts in the TOI group are 17 cool dwarfs, 3 hot dwarfs and 2
giants. The upside-down signals have snr / snr_red ~1.5 (median), against
~1.2 for the planets: red noise from variability, not white noise.

**Options tried, on the same sample (tuning, not a hold-out).** Each run is
the 400-star sample upside down, plus the 60 TOI stars as observed.

| Setting | Upside-down, no TCE | Planets in range | TOI false positives |
|---|---|---|---|
| none (2-minute default) | 41 / 200 (20.5%) | 23 / 28 | 22 / 29 |
| `opposite_snr_ratio=0.7` (both directions) | 27 (13.5%) | 23 | 22 |
| `coherent_veto_fap=1e-10` (variability veto) | 32 (16.0%) | 23 | 21 |
| `red_noise_power=true` | 12 (6.0%) | 21 | 22 |
| `min_snr_red=7.1` (new: red-noise SNR floor) | 15 (7.5%) | 21 | 22 |
| `min_snr_red=8` | 10 (5.0%) | 19 | 21 |
| `opposite_snr_ratio=0.7` + `min_snr_red=7.1` | 12 (6.0%) | 21 | 22 |
| **`prewhiten_min_red_excess=0`** (pre-whiten every star) | **10 (5.0%)** | **23** | 21 |

The red-noise settings cost the same two planets (TOI 7030.01, 2.56 d, and
7180.01, 3.26 d), whose own events scatter more than white noise. Removing the
pre-whitening gate costs none. The gate (pre-whiten only if the 1-hour
binned residual scatters >= 2x white noise) was set on 2-minute data, where
pre-whitening quiet stars lost shallow planets (TOI 396). Probably because the
white noise at 200 s and T ~10-12 is higher, variable stars stay under the
gate (not checked star by star): 105 of the
400 stars were pre-whitened with it, 218 without (476 -> 1,390 terms).
`min_snr_red` (off by default) stays in `SearchConfig` as an option.

**Fixed before running the hold-out:** `--set prewhiten_min_red_excess=0`
on the 2-minute defaults, otherwise unchanged.
- False alarms: sector 60, seed 60, 200 TCE stars + 200 no-TCE stars, none
  searched in sector 56 (`--holdout-of` the sector-56 runs), upside down and
  as observed, with the setting and without it (same stars).
- Planets: every TOI observed in sectors 57-63 on an FFI-only star, except
  stars in the sector-56 TOI group, with the setting and without it. A TOI
  observed in two of these sectors counts once per sector.
- Adopt as the FFI default if (a) at most 16 of 200 no-TCE stars (8%) give a
  signal upside down with the setting, and (b) with the setting, at most one
  fewer planet TOI (PC/CP/APC, P <= 26 d) is found than without it.

**Result (2026-12-23): passes (a) and (b), adopted as the FFI default**
(`tess.workflows.FFISector`'s `set`; the 2-minute default is unchanged).

| Sector 60 hold-out (same stars both ways) | 2-minute default | `prewhiten_min_red_excess=0` |
|---|---|---|
| no-TCE stars, upside-down signal | 19 / 200 (9.5%) | **12 / 200 (6.0%)**: (a) passes |
| no-TCE stars, signal as observed | 15 / 200 | 8 / 200 |
| SPOC FFI TCEs found (unvetted) | 139 / 259 | 119 / 259 |
| Planet TOIs, sectors 57-63, P <= 26 d | 63 / 123 | **63 / 123**: (b) passes |
| TOI false positives found | 98 / 130 | 87 / 130 |

Things to note:
- **Sector 60 has half sector 56's upside-down rate** with the default (9.5%
  against 20.5%), so the size of the gain depends on the sector. A tuning
  sample of one sector overstated it (41 -> 10 there, 19 -> 12 here).
- **The 20 TCEs fewer are variability.** Of the 22 lost (2 gained), 21 are at
  0.21-0.88 d and one at 1.67 d. One has a TOI, 1702.01 (0.40 d), which TFOPWG
  has ruled a false positive. The planet TOIs swap one each way: 7336.01
  (0.54 d) lost, 6652.01 (3.84 d) gained.
- **Most missed TOIs are too faint for one sector.** The TOI table's SNR comes
  from all sectors combined. Recomputed for one sector (TOI depth, our scatter,
  points in transit), the hold-out planets are found 0/32 under SNR 7.1, 8/28
  at 7.1-10, 31/38 at 10-20 and 24/25 above 20 (pre-whitening every star;
  2-minute default 0/32, 9/28, 30/38, 24/25). Sector 56 had fewer faint TOIs,
  hence its 23/28: 22/24 above SNR 10. Above SNR 10 the hold-out gives
  **55 / 63 (87%)**. The most significant miss, TOI 7337.01 (4.26 d, 5.1 h,
  expected SNR 38 in sector 57), is missed both ways: its star was
  pre-whitened with 10 terms and a 0.5 d spline, which is the next thing to
  look at.
- A TOI observed in two of sectors 57-63 counts in each, so the 123 are 96
  distinct TOIs.

Runs: `runs/ffi-tune-*` (sector 56 tuning), `runs/ffi-ho60-{base,pw0}[-inv]`,
`runs/ffi-ho-tois-s{57..63}-{base,pw0}`; FFI manifests and TCE tables in
`ffi/s00{56..63}/`.

**Workflow.** `tess.source.FFITargets` lists the FFI light curves of a sector,
leaving out the 2-minute stars, and writes the FFI TCE table.
`tess.workflows.FFISector` runs the planet TOIs, a TCE / no-TCE sample and an
upside-down control on them through `SectorRun`, so the fleet runs it like any
other sector. A whole sector is `n_tce` and `n_quiet` larger than the
sector. Checked on sector 60 through the real handlers with 10 + 10 stars and
a 10-star control (36 s locally). Not yet run on the fleet.


## A stricter cut for the whole-sector FFI run (sector 60, 2026-12-25)

The whole-sector run (`tess.workflows.FFISector`, all 146,999 FFI-only stars,
pre-whitening every star) finds a signal on 5,540 of 144,850 stars with no SPOC
detection (3.8%). The same kind of star searched upside down gives a signal on
39 of 1,000 (3.9%). As a group, then, these signals are noise and stellar
variability, and candidates need a cut the upside-down stars do not pass.

**Noise level.** The control is the 1,000 upside-down stars of this run, plus the
200 of the sector-60 hold-out and the 200 of the sector-56 tuning run (same
setting): 61 of 1,400 stars give a signal, and the highest SDE is 34.5. A
control of this size does not settle a tail rate on its own: 0 of 1,400 above a
cut still allows ~300 noise stars in 145,000 at 95%. An exponential fit of the
control's SDE excess over 11 (scale 3.5) gives the expected noise stars:

| cut | observed stars | control stars over the cut | noise stars expected (fit) |
|---|---|---|---|
| SDE ≥ 20 | 557 | 6 / 1,400 | ~470 |
| SDE ≥ 30 | 241 | 1 / 1,400 | ~27 |
| SDE ≥ 40 | 162 | 0 / 1,400 | ~1.5 |

**The cut, applied to the 206 stars with an unclaimed signal of SDE ≥ 30.**
Here "unclaimed" means no TCE (2-minute, and FFI for sectors 56-63), TOI, CTOI
or confirmed planet at the period or a multiple of it. Pile-ups at a period
shared by many stars are also removed (`unclaimed.py`). Each star's FFI light
curve was then searched upside down, given the shape tests of `vet.py`, and
searched again in every other sector from 36 to 81 in which it has an FFI light
curve:

| step | SDE ≥ 30 | SDE ≥ 40 |
|---|---|---|
| unclaimed, not a pile-up | 206 | 133 |
| upside down finds nothing on the star | 30 | 16 |
| shape tests pass (odd/even, secondary, V shape) | 21 | 9 |
| no brightening at phase 0.5 (more than 30% of the depth) | 18 | 7 |
| radius ≤ 2 R_J (TIC radius, depth corrected for neighbour light) | 11 | 4 |
| found again at the same period in another sector | **4** | **2** |

- **The upside-down search does most of the work.** It removes 117 of the 133
  stars above SDE 40.
- **Requiring a repeat helps more than raising the SDE bar.** Every survivor
  was observed in at least one other sector. Seven came back in none of them,
  including stars observed in 17, 22 and 24 other sectors. Noise does not
  repeat at one period in independent data. All four repeats are at the same
  period, not just at a multiple.

**What the four are.** None has anything on ExoFOP. Gaia DR3 explains three:

| TIC | P (d) | depth (ppm) | radius if a planet | sectors found again | Gaia DR3 |
|---|---|---|---|---|---|
| 241172889 | 12.72 | 6,450 | 0.97 R_J | 47 | SB1 orbit, P = 12.7122 ± 0.0016 d, K = 42.7 km/s: an eclipsing companion star |
| 264028071 (HIP 100746) | 0.977 | 1,970 | 1.37 R_J | 40, 58, 59, 74 (not 53, 73, 78, 79) | eclipsing binary at 1/1.0237 d = 0.977 d, plus an SB2 orbit at 2.49 d |
| 316276917 | 0.66 | 2,630 | 0.60 R_J | 47 | classed RS CVn (an active binary); RV spread 209 km/s |
| 16422993 | 2.70 | 2,690 | 1.71 R_J | 73 | nothing; 9,000 K star, 31% of the light from neighbours, odd/even 2.94σ |

So the cut removes the noise but not stellar binaries. A known-binary step
(Gaia DR3 `vari_eclipsing_binary`, `nss_two_body_orbit` and the RV amplitude)
belongs after the shape tests. It should match at the period, since a binary
elsewhere in the system does not rule out a planet. TIC 16422993 is the only
star left. It needs a pixel check (a difference image from TESScut, since FFI
stars have no target pixel files) before it is worth more. On this sector the
cut yields no planet candidates. That is consistent with the planet run: of the
12 planet-like TOIs on FFI-only stars, only one has a SPOC detection in
sector 60.

⚠️ `unclaimed.py` used to label a star the upside-down run never searched as
"nothing" (clean), and so tier B. That cost nothing while every control covered
its whole sample, but this one covers 1,000 of 145,000 stars. Such stars are now
"not run". Its `--inverted-cache` reads only 2-minute light curves, so the
FFI stars here were searched upside down by a scratch script, not by it.

### Follow-up: a Gaia known-binary step and a pixel check (2026-12-25)

**Gaia step** (`gaiabin.py`). For each star it reads Gaia DR3's eclipse periods,
orbit periods, radial-velocity variability and RUWE, and the same for every
Gaia source within one TESS pixel and 3 mag. It drops a signal when an eclipse
or orbit period matches it (or 1/2 or 2x it, within 1%), or when the star's
velocity varies by Katz et al. (2023)'s test by more than 20 km/s, which no
planet produces. Anything else it flags and keeps. Run on all 206 stars:

| | upside down finds nothing (30) | upside down finds a signal (176) |
|---|---|---|
| binary at this period (dropped) | 2 | 28 |
| velocity varies (dropped) | 7 | 30 |
| near a binary (kept, flagged) | 1 | 6 |
| other companion sign (kept) | 2 | 26 |
| nothing known | 18 | 86 |

- It is close to independent of the light-curve tests. Of the 21 clean stars
  that pass the shape tests, Gaia drops 6. Of the 9 that fail them, it drops 3.
- Added after the radius cut, it takes the 11 stars there to 6. The three with
  a large velocity spread include 237200049 and 198358281, two of the stars
  that never repeated in 17 and 24 other sectors.
- Gaia not knowing a star is not evidence that it is single. Its eclipse and
  orbit tables cover a small part of the sky's binaries.

Of the four repeaters, Gaia drops three (241172889 and 264028071 at the period,
316276917 on velocity). The fourth, **TIC 16422993**, comes out "near a binary".

**Pixel check of TIC 16422993** (TESScut, 15 x 15 pixels, sectors 60 and 73;
`pixels.fetch_tesscut`, `load_tesscut`, `detrend_cube`). The raw FFI cube
must be detrended pixel by pixel first. Without that, scattered light put the
dip at 3σ in the difference image; after it, at 45σ.

- **No neighbour further than 6.6" carries the dip.** In both sectors the joint
  fit puts it on the target's position. No other star within 4 pixels has a
  significant amplitude that recurs in both sectors.
- **But there is a neighbour at 6.6"**: TIC 16422992, a third of a pixel away,
  1.2 mag fainter (T = 11.4, 7,600 K). TESS pixels cannot separate the two: fitted
  as two sources, the amplitudes are degenerate. Gaia gives that neighbour RUWE
  2.2 and a 72 km/s spread over 10 velocity visits, with p = 0.0005 for a
  constant velocity. Its goodness of fit is 3.0, just under Katz et al.'s cut
  of 4. The target itself has RUWE 1.09. If the dip were on the neighbour, the
  neighbour's own eclipse would be about 1.1%.
- **Odd and even transits are not settled.** Single transits in the raw FFI
  aperture scatter from 1,460 to 5,760 ppm within one sector, far more than
  their formal errors. This photometry cannot test the 2.94σ odd/even
  difference, nor whether the true period is 5.40 d.

So TIC 16422993 stays unexplained, and the likeliest explanation is an eclipse
on the 6.6" neighbour. Settling it needs photometry that separates the two
stars (a ground-based telescope resolves 6.6" easily) or spectra of the
neighbour. It is not reported as a candidate. After the Gaia step, sector 60
leaves no star that passes the cut and repeats.

⚠️ The Gaia archive's synchronous TAP service answered 503 to every query for
over an hour on 2026-12-25, while its asynchronous service took jobs.
`gaiabin.tap` falls back to an asynchronous job and stays on it. One cone query
per star also drew 503s, so neighbours are fetched 25 stars per query.

**The cut as a tool** (`cut.py`). The steps above, with Gaia placed after the
shape tests, now run as `python -m tesstransit.cut check` (light curves; about
a minute per star) and `funnel` (TIC, Gaia, the cut). Gaia is asked only about
stars that reach its step. Re-run on the same checks:

| step | SDE ≥ 30 | SDE ≥ 40 |
|---|---|---|
| unclaimed, not a pile-up | 206 | 133 |
| upside down finds nothing | 30 | 16 |
| shape tests pass | 21 | 9 |
| no brightening at phase 0.5 | 18 | 7 |
| Gaia DR3: not a known binary | 12 | 4 |
| radius ≤ 2 R_J | 6 | 2 |
| found again in another sector | **1** (TIC 16422993, "near a binary") | **0** |

## A pixel step in the cut (2026-12-30)

Every star that survived the cut in sectors 60-63 was checked by eye with a
TESScut difference image, and most turned out to be a neighbour's eclipse.
`cut.py` now runs that check as its last step (`pixels.check_signal`): one
TESScut cube of the signal's sector, the cube's aperture flux used to refit
the epoch, every pixel detrended, every transit stacked into one out-minus-in
image, and the image fitted with each TIC star within 4 pixels at once
(`joint_fit`). It is asked only about the stars that reach it.

**Which fits drop a star.** Measured on the 64 TOIs the FFI search found again
in sectors 60-63 (the `ffi-ho-tois-s6N-pw0` runs, at the signal the search
found) and the 9 survivors checked by eye:

| | signals | drop "neighbour" only | also drop "unclear" with missing light at SNR ≥ 5 more than 2 px away |
|---|---|---|---|
| planet candidates (PC) | 22 | **0** | 6 |
| confirmed planets (CP) | 3 | 0 | 0 |
| false positives (FP) | 39 | 7 | 15 |
| ruled out by eye (neighbour or off target) | 7 | 6 | 7 |

The brightest missing pixel is not evidence on its own: in FFI cubes even fits
that put the dip on the target show it 100-170" away (scattered light and the
noise of bright neighbours). So only a fit that puts a physical eclipse on a
neighbour and none on the target drops a star; an unclear fit passes, and a
star whose pixels could not be tested fails. Of the 39 false positives most
are not blends at all (eclipsing binaries on the target, which the earlier
steps are for), which is why only 7 are caught here.

Re-run on sector 63's checks, the step drops the 4 neighbours found by eye
(each row names the neighbour, its z and the eclipse it would need) and keeps
TIC 382030459 (pixels unclear; ruled out instead by its 0.5-h duration at
a/R* ≈ 1) and TIC 457743074 (unclear, missing light 158" away). The step
leaves 2 of 6 for a look by eye instead of 6.

