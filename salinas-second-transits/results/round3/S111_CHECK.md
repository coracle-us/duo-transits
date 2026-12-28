# S111–S114 check of the round 3 predictions

Script: `round3/s16_new_sectors.py`. Outputs: `s16_sectors.csv`, `s16_events.csv`. Predictions:
`predictions_2026-11-22.csv`; ephemerides: `oddeven_summary.csv`. Times are BTJD.

## Run of 2026-12-28

**No new score.** Sector 111 has grown by 6.6 d for TIC 275647095, but no predicted event falls in
the new stretch. Nothing new for the other three stars.

### Sectors found (MAST, sector ≥ 111)

| TIC | TESScut | SPOC / TESS-SPOC / QLP | Change since 2026-12-24 |
|---|---|---|---|
| 275647095 | **S111, partial: 4370.887–4390.344** | none | 6.6 d more (was to 4383.748) |
| 241550976 | none | none | none |
| 107113048 | none | none | none |
| 230133616 | none | none | none |

- The cutout now holds 19.5 d (2,285 points after 10-min binning), with two 5.4 h gaps:
  4377.692–4377.915 and 4383.748–4383.971.
- The new stretch (766 points) stays within −0.6% and +0.9% of the median: no transit-like event,
  and none was predicted there.
- The data end 4.8 d before the next dip (4395.14) and 7.0 d before E122 (4397.32).

### Scores (unchanged from 2026-12-24)

| TIC | Event | Result |
|---|---|---|
| 275647095 | transit E121, 4380.2587 | O − C = +9.2 min (+0.93σ); TESScut depth 8591 ± 531 ppm |
| 275647095 | dip, E120 + 0.8719, 4378.073 | 627 ± 411 ppm (1.5σ), inconclusive |

- The dip error moved from 422 to 411 ppm because the sector noise is now measured over 19.5 d
  (396 ppm per 5.9 h box, down from 455 ppm). The depth and the verdict are the same: **neither
  confirmed nor ruled out**, with the post-gap caveats of the 2026-12-24 run.
- The 107113048 alias tests (4450.11, 4460.05, 4474.96) are still not covered.
- 241550976 (S112 expected) and 230133616 (S117+ expected): still no data.

### Changes needed in the drafts

None beyond those listed on 2026-12-24.

## Run of 2026-12-24

**First scores.** Sector 111 orbit 1 is now public for TIC 275647095 on TESScut. One transit landed
on time. One dip epoch is covered and is inconclusive. Nothing new for the other three stars.

### Sectors found (MAST, sector ≥ 111)

| TIC | TESScut | SPOC / TESS-SPOC / QLP | Change since 2026-12-14 |
|---|---|---|---|
| 275647095 | **S111, partial: 4370.887–4383.748** | none | 6.1 d more (was to 4377.692) |
| 241550976 | none | none | none |
| 107113048 | none | none | none |
| 230133616 | none | none | none |

- The S111 cutout now holds 12.9 d (1,517 points after 10-min binning). There is one gap,
  4377.692–4377.915 (5.4 h), where the first delivery ended.
- No SPOC, TESS-SPOC or QLP light curve exists yet, so every depth below is a TESScut aperture depth
  (diluted by 10–40%).
- The cutout cache had kept the 2026-12-14 partial file. The script now renames cached cutouts of
  sectors ≥ 111 to `.old` at the start of each run, so a sector that has grown is downloaded again.

### Transit O − C

| TIC | Epoch | Predicted | Fitted | O − C (min) | O − C (σ) | > 3σ | TESScut depth (ppm) |
|---|---|---|---|---|---|---|---|
| 275647095 | E121 | 4380.2587 ± 6.2 min | 4380.2652 ± 7.7 min | +9.2 | +0.93 | no | 8591 ± 531 |

- The σ combines the fit and prediction errors in quadrature.
- The depth agrees with the 9127 ppm reference within the expected TESScut dilution.
- E122 (4397.32) is in S111 orbit 2 or S112, not yet public.

### 275647095 phase-0.872 dip

| Orbit | Box centre | Depth (TESScut) | Status |
|---|---|---|---|
| E120 + 0.8719 | 4378.073 | **627 ± 422 ppm** (1.5σ) | covered, inconclusive |

- **Verdict: neither confirmed nor ruled out.** The depth is close to the archival 694 ± 147 ppm,
  but one orbit cannot separate 690 ppm from zero.
- Two reasons to trust it even less than 1.5σ:
  - Fifteen control boxes elsewhere in the sector scatter by 525 ppm rms (one reaches +1349 ppm), so
    the real per-box noise is above the 422 ppm formal error.
  - The box starts 0.8 h after the 5.4 h data gap, so its left flank straddles the gap. Shifting the
    box earlier raises the depth (1267 ± 468 ppm at −2 h) and later lowers it (287 ± 418 ppm at
    +3 h), which looks like a post-gap ramp, not a dip.
- Combined depth: the same single value. Five more dips fall in S111 orbit 2 to S114
  (4395.14, 4412.20, 4429.27, 4446.33, 4463.40).
- The per-box noise is now 455 ppm (it was 375 ppm in the first week alone), so six orbits reach
  about 190–215 ppm: still a 3σ or better test of 690 ppm.

### 107113048 alias tests

| Test | BTJD | Status |
|---|---|---|
| Flat data rules out P = 74.55 d | 4474.96 | not covered (S114) |
| Flat data rules out P = 29.82 d | 4460.05 | not covered (S114) |
| Transit at E43 confirms P = 49.70152 d | 4450.11 | not covered (S113/S114 boundary) |

### Other stars

| TIC | Events | Status |
|---|---|---|
| 241550976 | E96–E98: 4374.35, 4395.55, 4416.74 | no data (S112 expected) |
| 230133616 | E83–E85: 4367.62, 4391.38, 4415.13 | no data (S117+ expected) |

### Changes needed in the drafts

- `rnaas/rnaas.tex`: none required. Optional: E121 arrived 0.9σ from the prediction, an eighth timed
  transit. The dip sentence ("Sectors 111--114 cover six of these dips") stays correct.
- `outreach/2026-11-22-salinas-team-email-draft.md`:
  - Last paragraph: "Sector 111 tests the dip, around January" is out of date. The first dip epoch is
    public and inconclusive (627 ± 422 ppm, TESScut); the test needs the remaining five orbits.
  - The header note asks for the dip to be checked before sending if S111 is public. That check is
    this section; it does not change the email's claims.

## Run of 2026-12-14

**Nothing can be scored yet.** The first week of Sector 111 is public for TIC 275647095, but it ends
9 hours before the first predicted event.

### Sectors found (MAST, sector ≥ 111)

| TIC | TESScut | SPOC / TESS-SPOC / QLP | Latest sector before this |
|---|---|---|---|
| 275647095 | **S111, partial: 4370.887–4377.692** | none | S101 |
| 241550976 | none | none | S102 |
| 107113048 | none | none | S101 |
| 230133616 | none | none | S86 |

- The S111 cutout holds 2,453 FFIs at 200 s, all with quality 0 (file dated 2026-12-11). It is 6.8 d
  of a ~27 d sector, so the rest of S111 is still to come.
- **Later runs must compare the time span, not the sector number.** "S111 present" will stay true
  while new events arrive inside it.
- These FFIs lack 3 of every 18 cadences (10 min of each hour), so an unbroken box is only 82% filled.
  The script judges coverage against that duty cycle.

### Predicted events against the data

| TIC | Event | Predicted | Status |
|---|---|---|---|
| 275647095 | dip, E120 + 0.8719 | 4378.073 ± 2 h (5.9 h box) | not covered: data end 0.38 d before the centre |
| 275647095 | transit E121 | 4380.2587 ± 6.2 min | not covered: 2.57 d after the data end |
| 275647095 | dip, E121 + 0.8719 | 4395.14 | not covered |
| 275647095 | transit E122 | 4397.3228 ± 6.3 min | not covered |
| 241550976 | transits E96–E98 | 4374.35, 4395.55, 4416.74 | no data (S112 expected) |
| 107113048 | E43 and the two alias epochs | 4450.11, 4460.05, 4474.96 | no data (S114 expected) |
| 230133616 | transits E83–E85 | 4367.62, 4391.38, 4415.13 | no data (S117+ expected) |

No O − C values, no dip depth and no alias test this run.

### What the first week does show

- TESScut light curve of TIC 275647095: 818 points after 10-min binning, no gap longer than 0.1 d,
  flux within −0.7% and +0.7% of the median, so no transit-like event. None was predicted there
  (E120 was at 4363.19, before the sector).
- Noise in a 5.9 h box: **375 ppm**. This matches the ~400 ppm per orbit the dip test assumed, so six
  orbits should still reach about 170 ppm, enough to see a 690 ppm dip at about 4σ. TESScut depths
  are diluted by 10–40%, so the final depth needs QLP or SPOC flux when it exists.

### 275647095 phase-0.872 dip

Not tested. Archival value stands: 694 ± 147 ppm.

### 107113048 alias tests

| Test | BTJD | Status |
|---|---|---|
| Flat data rules out P = 74.55 d | 4474.96 | not covered (S114) |
| Flat data rules out P = 29.82 d | 4460.05 | not covered (S114) |
| Transit at E43 confirms P = 49.70152 d | 4450.11 | not covered (S113/S114 boundary) |

### Changes needed in the drafts

None. `rnaas/rnaas.tex` and `outreach/2026-11-22-salinas-team-email-draft.md` remain correct as written.
One thing to fix when the email is next edited: its last paragraph says Sector 111 tests the dip
"around January". The S111 FFIs are already arriving in December, so the first dip (4378.07) and E121
(4380.26) should be public within days to weeks.
