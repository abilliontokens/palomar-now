# Lab notebook

Dated entries. Every install, download, decision, deviation and result goes here.

## 2026-12-22
- Plan written (`docs/plan.md`, a copy of `D:/ET Plans/Plan-06-Modern-Palomar.md`).
- **PC tools:** uv 0.14.0, ffmpeg 9.1 and Typst 0.15.1 installed with winget. Python 3.12 venv at `.venv`.
  - healpy fails to build on Windows; astropy-healpix is used instead.
- **Server (`ubuntu-shared`):**
  - Python 3.12 venv with the same packages plus healpy and manim 0.22.1.
  - apt installs: ffmpeg 6.1, sqlite3, parallel, pdflatex, python3-dev, cairo/pango dev libraries. Typst 0.15.1 in `~/.local/bin`.
  - The apt `needrestart` hook hung; installs now use `NEEDRESTART_SUSPEND=1`.
- **Space-Track account:** credentials stored in `.env` (gitignored, chmod 600) on both machines. Test query for the ISS (NORAD 25544) returned an orbit.
- **Disk caps:** 200 GB on the server, 100 GB on the PC (`src/diskguard.py`).
- GitHub repository: public, under account `abilliontokens`.
