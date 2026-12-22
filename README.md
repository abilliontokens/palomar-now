# Palomar Now

Re-running the Palomar (POSS-I) flash tests on modern Zwicky Transient Facility data from the **same 48-inch Oschin Schmidt telescope**.

Questions:
1. How often do one-off star-like flashes occur in ZTF today, and what fraction are glints from catalogued satellites and debris?
2. Does the Earth's-shadow test used on the 1950s plates find a deficit in ZTF data, where glints are known to exist?
3. After every known cause is removed, is anything left (especially flashes inside Earth's shadow)?
4. Does the same code give the same answer on the POSS-I flash catalogue?

The full plan is in `docs/plan.md`. The analysis rules are fixed in `preregistration.md` before the main sample is opened.
Progress: `STATUS.md`. Dated log of every step: `docs/lab_notebook.md`.

## Layout
- `src/`: code (the same git checkout on the PC and on the server)
- `data/`: downloads and derived tables (not in git)
- `results/`: tables, figures, candidate dossiers
- `docs/`: plan, prior work, lab notebook
- `paper/`, `video/`: final outputs

## Machines
- Heavy work runs on the Ubuntu server, with a 200 GB cap on the project folder.
- The PC does light work, with a 100 GB cap.
- `python src/diskguard.py` checks the cap.
- Credentials live in `.env` (gitignored, chmod 600).
