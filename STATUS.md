# Status

| Phase | State | Gate |
|---|---|---|
| 0 Setup | done 2026-12-22 | environments import on PC and server; disk guard tested; Space-Track login verified |
| 1 Prior-work dossier | done 2026-12-22 (`docs/prior_work.md`, `docs/code_review.md`, `docs/data_access.md`) | no existing publication already answers Q1–Q3 (passed) |
| 2 Pre-registration | frozen 2026-12-23 (Amendment 2, commit 831ecba, tag `prereg-freeze-v2`) | committed before any main-sample candidate data was read (passed) |
| 3 Data download | alerts ~40% (1,214 / 3,110 nights); IRSA metadata, TLEs, snapshots, SATCAT done | every night accounted for; exposure count matches IRSA; disk under cap |
| 4 Candidates / cut-flow | code done (`cuts.py`); thresholds proposed in `docs/tuning_notes.md` | |
| 5 Satellite + asteroid matching | calibrated; labelling all finished nights (`pn-labels`) | |
| 6 Shadow test | code done (`coverage.py`, `shadow_stat.py`); three shadow implementations agree (≤ 0.011°) | |
| 7 Detection rate / power | done (`docs/detection_rate.md`, `docs/power_tests.md`, `docs/control_check_tuning.md`): no shadow dependence of recall; 3σ needs a ≳30% deficit | |
| 8 Follow-up | not started | |
| 9 POSS-I link | shadow test done (`docs/q4_poss1.md`: within-plate R = 1.02 [0.91, 1.36] at GEO, no deficit); glint simulation and shape comparison pending | |
| 10 Robustness | not started | |
| 11 Paper | not started | |
| 12 Video | not started | |

## Running jobs (server `ubuntu-shared`, check with `src/jobs.sh status`)
- `pn-alerts`: UW alert stream, 6 workers, 8 GB cap.
- `pn-labels`: asteroid (kete) and satellite labels for every finished night, 12 GB cap. Rerun after the download ends.

## Next
1. When the download ends: rerun `labels`; re-fetch IRSA chunks from 2026-10-b; run `src/run_shadow_test.py --open-main` (main-sample run, once).
2. Q3 dossiers for unexplained flashes in the DFS; Q4 glint simulation; robustness; paper.

## Candidates
None yet (main sample not opened).
