# S111–S114 check of the round 3 predictions

Script: `round3/s16_new_sectors.py`. Outputs: `s16_sectors.csv`, `s16_events.csv`. Predictions:
`predictions_2026-11-22.csv`; ephemerides: `oddeven_summary.csv`. Times are BTJD.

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
