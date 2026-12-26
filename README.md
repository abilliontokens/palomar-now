# Palomar Now

Re-running the Palomar (POSS-I) flash tests on modern Zwicky Transient Facility data from the **same 48-inch Oschin Schmidt telescope**.

Questions:
1. How often do one-off star-like flashes occur in ZTF today, and what fraction are glints from catalogued satellites and debris?
2. Does the Earth's-shadow test used on the 1950s plates find a deficit in ZTF data, where glints are known to exist?
3. After every known cause is removed, is anything left (especially flashes inside Earth's shadow)?
4. Does the same code give the same answer on the POSS-I flash catalogue?

## Result in short
- **No shadow deficit in ZTF.** On 2,011 nights, 14,280 unexplained flashes lie in Earth's shadow at geosynchronous distance against 14,113 expected: ratio 1.012, 95% interval 0.962 to 1.063, systematic uncertainty 0.088. A 3-sigma detection would need a ratio 28% away from 1, which is a true deficit of about 34%.
- **Most of those flashes are probably not light.** In a blind look, 177 of 200 were sharper than a star image, and the flashes pile up in certain readout channels of the camera, which light from the sky does not do. The cause is not known. The flashes that do look like star images are 21 to 34% rarer inside the shadow on the main nights and 29 to 35% on the separate tuning nights (observed over expected 0.85 to 0.75 and 0.77 to 0.71; the method shrinks a deficit, which these percentages undo; they are best estimates with wide errors, for example 1 to 39% at 95% for the weakest width limit). This was found after the main result, so it is exploratory. The star-like group still contains camera events: at the strictest width limit the ratio is 0.63 in the quieter half of the camera and 0.81 in the noisier half on the main nights, a difference of only 1.8 sigma that the tuning nights do not show. Unlisted satellites are the likely cause (`docs/shape_check.md`).
- **The controls work.** Glint trains and geosynchronous satellites avoid the shadow; stars do not.
- **The expectation decides.** Assuming an even sky, the same flashes show an apparent deficit of about half.
- **POSS-I: not settled.** With a within-plate expectation the 1950s catalogue gives 1.02 (0.91 to 1.36). That is only weak evidence against the reported 30% deficit: ten plates touch the shadow and several lie mostly inside it, which hides much of a deficit from this test. With that undone the density ratio is 1.05 (0.75 to 1.86) in the umbra and 0.73 (0.00 to 1.06) in the fully dark shadow. The first leans against 30%, the second allows it.
- **Left over:** of 10,170 unexplained flashes in the darkest part of the shadow, 7,279 are probably camera events and 81 more have a known cause (mostly outer moons of the giant planets and supernovae). 2,810 stay unidentified, among them three evenly spaced flash lines in the dark shadow, most likely untracked objects in high orbits (`docs/q3_lines.md`).
- **Mathematics checked:** the formulas and the main table arithmetic are proved in Lean 4 (`lean/`, `lake build`).

Paper: `paper/main.pdf`. Not peer reviewed.
Data archive: https://doi.org/10.5281/zenodo.25643978 (always the newest version)

**Correction, 2026-12-26 (version 2).** Version 1 of the paper concluded that the plates show no deficit. That was too strong; see the POSS-I point above.

**Correction, 2026-12-26 (version 3).** Versions 1 and 2 called the sharp flashes probable cosmic-ray hits. They pile up in certain camera channels, so that cannot be the main cause.
The video was remade with both corrections.
Author: Jimmy Munson, Independent Researcher, james@909s.click

The full plan is in `docs/plan.md`. The analysis rules are fixed in `preregistration.md` before the main sample is opened.
Progress: `STATUS.md`. Dated log of every step: `docs/lab_notebook.md`.

## Layout
- `src/`: code (the same git checkout on the PC and on the server)
- `data/`: downloads and derived tables (not in git)
- `results/`: tables, figures, candidate dossiers
- `docs/`: plan, prior work, lab notebook
- `paper/`, `video/`: final outputs
- `lean/`: formal proofs of the paper's formulas and table arithmetic

## Machines
- Heavy work runs on the Ubuntu server, with a 200 GB cap on the project folder.
- The PC does light work, with a 100 GB cap.
- `python src/diskguard.py` checks the cap.
- Credentials live in `.env` (gitignored, chmod 600).

## Licence
The data archive on Zenodo is under CC BY 4.0. The code is under the Apache License 2.0 (`LICENSE`): you may use, change and share it, also commercially, if you keep the
notices. `NOTICE` lists the parts that come from other projects. Data from ZTF, Space-Track and the other archives stay under
their own terms.
