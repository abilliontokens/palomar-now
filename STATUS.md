# Status

| Phase | State | Gate |
|---|---|---|
| 0 Setup | done 2026-12-22 | environments import on PC and server; disk guard tested; Space-Track login verified |
| 1 Prior-work dossier | done 2026-12-22 (`docs/prior_work.md`, `docs/code_review.md`, `docs/data_access.md`) | no existing publication already answers Q1–Q3 (passed) |
| 2 Pre-registration | v1.0 committed 2026-12-22; cuts to be frozen by amendment after tuning | committed before any candidate-level analysis (passed) |
| 3 Data download | running on server | every night accounted for; exposure count matches IRSA; disk under cap |
| 4 Candidates / cut-flow | code done (`cuts.py`); thresholds proposed in `docs/tuning_notes.md` | |
| 5 Satellite + asteroid matching | matcher calibrated on tuning nights (`docs/satmatch_calibration.md`); final d_a check running | |
| 6 Shadow test | code done (`coverage.py`, `shadow_stat.py`); three shadow implementations agree (≤ 0.011°) | |
| 7 Detection rate / power | power tests done at tuning scale (`docs/power_tests.md`); injection tests not started | |
| 8 Follow-up | not started | |
| 9 POSS-I link | shadow test done (`docs/q4_poss1.md`: within-plate R = 1.02 [0.91, 1.36] at GEO, no deficit); glint simulation and shape comparison pending | |
| 10 Robustness | not started | |
| 11 Paper | not started | |
| 12 Video | not started | |

## Running jobs (server `ubuntu-shared`, `~/et-study/palomar-now`, check with `src/jobs.sh status`)
- `pn-alerts`: UW alert stream, 6 workers, tuning nights first. Several days.
- `pn-irsa`: IRSA science-image metadata, half-month chunks 2018-03 onward. A few hours.
- `pn-tle` finished (gp_history 2021–2026-12, full SATCAT). `pn-tlefix`: refetching the 41 windows that hit Space-Track's 500,000-row cap. Next: `src/jobs.sh start tlesnap` (TLE day snapshots).

## Candidates
None yet (main sample closed).
