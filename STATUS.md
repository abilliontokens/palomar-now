# Status

| Phase | State | Gate |
|---|---|---|
| 0 Setup | done 2026-12-22 | environments import; disk guard tested |
| 1 Prior-work dossier | done 2026-12-22 (`docs/prior_work.md`) | no publication already answers Q1 to Q3 (passed) |
| 2 Pre-registration | frozen 2026-12-23 (Amendment 2, tag `prereg-freeze-v2`) | committed before main-sample candidates were read (passed) |
| 3 Data download | done 2026-12-24 | nights accounted for; IRSA metadata ends 2026-10-25 |
| 4 Candidates and cut-flow | done | cut-flow complete; blind check of 200 survivors done: 177 look like camera events (`docs/shape_check.md`) |
| 5 Satellite and asteroid matching | done (`docs/satmatch_calibration.md`, `docs/asteroid_relabel.md`) | match and false-match rates measured (passed) |
| 6 Shadow test | done 2026-12-25 | controls pass, GEO satellites narrowly (0.454 against a limit of 0.5) |
| 7 Detection rate and power | done (`docs/detection_rate.md`, `docs/power_tests.md`) | smallest detectable change of the ratio about 28%, a true deficit of about 34% |
| 8 Follow-up | done (`docs/dossier_method.md`, `docs/q3_lines.md`) | 10,170 dossiers; 2,891 are star-like; cutouts not inspected one by one |
| 9 POSS-I link | done, corrected in version 2: the plates are too few to settle whether there is a 30% deficit (`docs/q4_poss1.md`, `docs/q4_glint_sim.md`) | same geometry and statistic on both (passed) |
| 10 Robustness | done (`results/robustness_main.csv`, `docs/independent_check.md`) | result survives; six variants not run |
| 11 Paper | draft complete (`paper/main.pdf`) | numbers checked by a second AI agent; formulas and table arithmetic proved in Lean (`lean/`) |
| 12 Video | done, 10 minutes (`video/`) | numbers checked by `video/scenes/check_values.py` |

## Result
No shadow deficit among unexplained ZTF flashes: R = 1.012 [0.962, 1.063], systematic uncertainty 0.088.

## Exploratory follow-up
Most unexplained flashes are sharper than a star image and probably made in the camera, by an unknown cause (`src/focal_plane.py`). The star-like ones are 21 to 34% rarer in the shadow on the main nights and 29 to 35% on the tuning nights (best estimates, wide errors; `docs/shape_check.md`). Not preregistered.

## Candidates
Three evenly spaced flash lines, Tier 2, most likely untracked objects in high orbits. Nothing in Tier 3.
10,170 dossiers: 7,360 Tier 0 (7,279 probable camera events, 81 star-like with a known cause), 2,162 Tier 1, 648 Tier 2 (about what chance alignments give).

## Open
Owner decisions are listed in `docs/release.md`.
