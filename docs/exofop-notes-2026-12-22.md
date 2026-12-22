# ExoFOP-TESS notes: proof copy (2026-12-22, NOT POSTED)

These are the notes as they would be posted to ExoFOP-TESS, one per target,
for proofreading. **Nothing here has been submitted.** Each block under
"Note text" is plain text, ready to paste into the target's observing-note
form. Attachments are listed with each note. The analysis behind them is in
[experiments.md](experiments.md) ("The other 14 unexplained second events"
and "What ExoFOP already had").

Checked against ExoFOP on 2026-12-22: the TOI table, user-uploaded planet
parameters, and the TFOP SG1 time series with their observing notes. Notes
whose result ExoFOP already held are not included (see the end of this file).

Before posting:
- [ ] Fill in submitter name and affiliation.
- [ ] Re-check each target page on the day of posting (new uploads since 2026-12-22).
- [ ] Decide whether to post the optional note (6) and the tentative note (3).
- [ ] Attach the figures listed with each note.

Times are BJD_TDB. Uncertainties are 1 sigma.

---

## Shared method paragraph

Appended to every note (ExoFOP notes are read one target at a time).

```
Method: TESS 2-min SPOC PDCSAP light curves (sectors 1-108), independently
detrended, searched for single transit-like events with a box search. Each
event is fitted with a trapezoid on a quadratic baseline (mid-time, depth,
duration). A period is called consistent when every gap between events is a
whole number of periods, the events share one depth and duration, and the
2-min data show at least half the depth at every other predicted transit.
Event locations come from difference images of the SPOC target pixel files
(out-of-event minus in-event), fitted jointly at the target and all TIC
stars within 4 px and 5 mag. These are period and location constraints on
candidates, not confirmations.
```

---

## 1. TIC 224307602.01 (CTOI, Planet Hunters TESS): signal on a neighbour

**Type:** observing note on TIC 224307602.01.
**Attachment:** `figs/TIC-224307602.01/pixels.png`

```
The two events of TIC 224307602.01 appear to come from the neighbour
TIC 224307603 (T = 13.3, about 48" away), not from the target.

Events: BJD 2458979.381 (S24) and 2459648.964 (S49). In a joint
difference-image fit of the target and the TIC stars within 4 px and
5 mag, TIC 224307603 dims by 5.2% (22 sigma) in S24 and 4.8% (31 sigma) in
S49, while the target's fitted change is consistent with zero
(-0.01 +/- 0.03%). The centroid of the missing light lies on
TIC 224307603 in both sectors, which have different field orientations.
The result does not change when the in-event window is set to the CTOI
duration instead of the search box.

TIC 224307603 has no 2-min light curve, TCE, TOI or CTOI. We suggest the
CTOI be reviewed as a likely nearby eclipsing source.
```

![Difference images, S24 and S49](exofop-notes/figs/TIC-224307602.01/pixels.png)

---

## 2. TOI-2294.01 (TIC 284361752): no transit at the predicted S76 time

**Type:** observing note on TOI-2294.01.
**Attachment:** `figs/TOI-2294.01/transits.png`

```
The listed ephemeris of TOI-2294.01 (P = 340.388 d, T0 = 2458691.694)
predicts a transit at BJD 2460393.63, in Sector 76. So does every shorter
alias P/n, since they all share that time. The 2-min S76 data show no
transit there: scanning +/-0.75 d around the prediction over three
durations, the deepest box is 218 +/- 94 ppm, against about 680 ppm
expected.

Our fits of the two listed transits: BJD 2458691.699 +/- 0.011 (S14,
480 +/- 90 ppm) and 2459032.086 +/- 0.008 (S26, 740 +/- 80 ppm). A similar
event at BJD 2459934.281 +/- 0.007 (S59, 620 +/- 70 ppm, 11.5 +/- 0.9 h)
does not share a common period with both.

We suggest the ephemeris be re-examined before ground follow-up is
scheduled on it.
```

![The listed transits, the S59 event, and the predicted S76 time](exofop-notes/figs/TOI-2294.01/transits.png)

---

## 3. TOI-1892.01 (TIC 63698669): a possible third event (tentative)

**Type:** observing note on TOI-1892.01. **Optional, tentative.**
**Attachment:** `figs/TOI-1892.01/transits.png`

```
Tentative. An event at BJD 2461288.519 +/- 0.004 (S107, 1,450 +/- 150 ppm,
5.9 +/- 0.5 h) is consistent in timing with the two listed transits (S2 at
2458364.623, S69 at 2460202.517) at P = 83.540 d, and the 2-min data exclude
every shorter common period. However, the S2 event is about half as deep
(630 +/- 100 ppm against 1,370 and 1,450 ppm), and the three times fit a
constant period poorly (chi2 = 8.3 for 1 dof; residuals -20, +11, -9 min).
We report it as a possibility only; if the S107 event is a transit of the
same object, the period is 83.540 d.
```

![The three events](exofop-notes/figs/TOI-1892.01/transits.png)

---

## 4. TOI-1895.01 (TIC 384159646): TOI-table epoch is not a transit

**Type:** observing note on TOI-1895.01.
**Attachment:** `figs/TOI-1895.01/transits.png`

```
The TOI-table epoch, BJD 2459362.934, does not correspond to a transit: the
S39 2-min data show 497 +/- 212 ppm there, against about 4,600 ppm
expected. The S39 transit is at BJD 2459378.470 +/- 0.001.

Our three transits (S12 2458630.395, S39 2459378.470, S100 2461099.044)
fit P = 74.80754 +/- 0.00003 d with residuals under 0.2 min, consistent
with the user-supplied ephemeris (74.8075578 d, T0 = 2458630.394). Durations
5.24, 5.11, 5.15 h. The S100 event is on the target in the difference
image (7 sigma).
```

---

## 5. TOI-1861.01 (TIC 323295479): TOI-table epoch inconsistent with the transits

**Type:** observing note on TOI-1861.01.
**Attachment:** `figs/TOI-1861.01/transits.png`

```
The TOI-table epoch, BJD 2460782.962 (updated 2026-08-13), is not on any
period consistent with the three 2-min transits (S11 2458622.926, S39
2459365.439, S93 2460850.463, each +/- 0.001) together with the
user-reported transit at 2459736.695. At the user-proposed 185.628 d all
four agree: the user-reported transit is 6.000 cycles after S11, and our
742.512 d spacing is 4 cycles. The TOI-table epoch is 11.64 cycles after
S11, so it is not on that period, and it is 67.5 d (= 742.51/11) off our
742.51 d grid. No 2-min sector covers it, so it cannot be checked in the
TESS data directly. Our three transits are on the target in difference
images.
```

---

## 6. TOI-3500.02 (TIC 443666343): allowed periods (optional)

**Type:** observing note on TOI-3500.02. **Optional**: ExoFOP already
has "<= 350.3 d, likely much shorter" (2026-06); this adds which divisors
the 2-min data still allow.
**Attachment:** `figs/TOI-3500.02/transits.png`

```
Three transits in the 2-min data: BJD 2460056.693 (S64), 2460757.321
(S90), 2461107.639 (S101), each +/- 0.001, depths 7,950-8,330 ppm,
durations 8.06, 8.12, 8.01 h. In difference images the missing light is
on the target in all three (22, 23 and 5.6 sigma); in S90 the neighbour
TIC 443666337 also shows a 3 sigma change, at the level we see on
confirmed planets. The times fit P = 350.3152 +/- 0.0012 d or P/n. Testing
every P/n down to 1 d against the 2-min data at the other predicted
transits leaves only n = 1-7, 10, 15, 19 and 20 (350.3, 175.2, 116.8,
87.6, 70.1, 58.4, 50.0, 35.0, 23.4, 18.4 and 17.5 d).
```

---

## Not posted: already on ExoFOP

Found independently, but the same result was already there. Not worth a
note unless TFOP asks for it.

| Target | Already on ExoFOP | Ours |
|---|---|---|
| TOI-6480.01 | 46.8905 d (2023-06) | 46.89049 +/- 0.00012 d |
| TOI-4629.01 | 51.0497543 d (2026-06) | 51.04966 +/- 0.00014 d |
| TOI-4563.01 | 39.12815 d (2023-07); nine TFOP light curves whose notes report the timing deviations | four TESS mid-times; with three ground times, residuals -21 to +47 min |
| TOI-790.03 | 726.94 d or half (2026-11) | 726.9406 +/- 0.0025 d or 363.47 d |
| TIC 293649602.01 | eccentric EB, CTOI = secondary, 51.978321 d (2026-09) | 51.97851 +/- 0.00006 d |
