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
- **Disk guard:** refusal threshold set to 95% of the cap (plan rule 7: 95 GB on the PC, 190 GB on the server). Tested: `ensure_room(1 TB)` refuses; `PALOMAR_DISK_CAP_GB=0.00001` makes the CLI exit 1.
- **Phase 1 started:** parallel subagents for the literature dossier, a code review (Fink glint module, `earthshadow`, Doherty repo, `neorion`), archive-access probes (IRSA TAP, ZTF alert routes, Space-Track bulk), and the independent from-scratch shadow implementation (`src/shadow_indep.py`, written without reading `earthshadow`).
- **Installs:** `earthshadow` 1.0.5 (PC and server venvs), `pytest` (PC venv). Server `main` now tracks `origin/main`; `~/.local/bin` added to PATH in `~/.bashrc` (for `uv`).
- **Prior-work dossier** (`docs/prior_work.md`): no publication answers Q1–Q3 as planned. Phase 1 gate passes. New items to cite and compare: Karpov & Peloton 2023 (arXiv:2310.17322, isolated single-frame glints, ≥20% satellite), Carvajal et al. 2025 (arXiv:2411.03258), Megias Homar et al. 2026 "Fast Transient Foreground Fog of LSST" (arXiv:2610.09394: two isolated deep-shadow events in Rubin commissioning data, both consistent with stellar variability). The seti-tools ledger already finds **no** POSS-I deficit with plate-weighted expectations (O/E 0.96–1.10); Q4 is therefore a method transfer onto a contested null, and the pre-registration must use exposure/plate-weighted expectations with shuffled and placebo nulls.
- **Code review** (`docs/code_review.md`): Fink's glint-train code is `fink_broker/ztf/tracklet_identification.py` (Apache-2.0), not fink-science. `neorion` is not public. Doherty's printed repo URL is 404; the catalogue is in `dca-doherty/VASCO-ML` (MIT). `ndethist` counts only the same field/readout channel at alert time.
- **Shadow implementations:** A = `src/shadow_es.py` (earthshadow wrapper; cylinder model). B = `src/shadow_indep.py` (written from scratch by a separate subagent; cone umbra/penumbra, vectorised over per-row times). Finding: earthshadow uses its input RA/Dec on GCRS (= ICRS) axes even though it labels them CIRS, so ICRS positions go in unchanged; converting to CIRS first would rotate sightlines by the precession since J2000. Below-horizon sightlines differ between the two (earthshadow takes the intersection behind the observer); irrelevant for real pointings.
- **Rule 3 check** (`src/test_shadow_agreement.py`): geocentric angle from the anti-solar point agrees to ≤ 0.0054° (max over 4,396 above-horizon sightlines on 13 dates 1952–2026; orbit radii 8,371–42,164 km all pass < 0.01°). Cylinder classification: 0 disagreements. B's cone umbra at GEO: 8.42° geocentric half-angle vs 8.69° cylinder.
- **Owner away; told not to wait for answers.** Decisions taken without review are logged here and can be revisited as amendments.
- **Data route decision:** Fink Data Transfer needs a registration form (owner action), so the bulk alert route is the UW nightly tarballs, streamed and filtered on the server with no raw data on disk (`src/stream_uw_alerts.py`). Measured: 72 MB/s from UW to the server (single stream); parsing ~0.73 ms/alert after caching the Avro schema header (two header variants per night); ~1,000 alerts/s per worker. UW index total ≈ 20.7 TiB, so the full pass is expected to take several days at 6 workers. This route also yields the set of image IDs (`pid`) that produced public alerts, which defines the public-image denominator (IRSA metadata has no program column).
  - Pilot (20240115, first 30,000 alerts): 22% of alerts are positive with `ndethist <= 2`. Cutouts would be ~28 KB per one-off (~4 TB total), so they are **not** kept; survivors get cutouts later from Fink or IRSA.
  - `candid % 100` is not a random 1% (6.7% selected in the pilot); the control sample uses `crc32(str(candid)) % 100 == 0` instead.
  - Empty nights are published as 44-byte empty tarballs and are recorded as zero-alert nights.
  - Tuning nights (preregistration section 3; 339 of 3,109 nights) are streamed first.
- **IRSA metadata** (`src/fetch_irsa_meta.py`): half-month TAP chunks; ~0.5 M quadrant rows per chunk in 2018, ~1.5 min each. 2018-03-a has 0 rows (survey start mid-March).
- **Space-Track:** the yearly bundles on Space-Track's Sync share stop at 2020. Downloaded `tle2018/2019/2020.txt.zip` (1.5 GB) with a headless browser, copied to the server (`data/tle/zips/`). 2021 onward comes from `gp_history` in 7-day windows (`src/fetch_spacetrack.py`, one request per 20 s, each window downloaded once; ~40 MB and ~280k element sets per week). Full SATCAT afterwards.
- **POSS-I catalogue:** the 107,875-row file is public in `dca-doherty/VASCO-ML` (MIT), so no request email is needed. Note from the code review: VASCO-ML's shadow code uses a geocentric anti-solar point at a fixed 08:00 UTC and no topocentric parallax; at GEO the parallax from Palomar shifts the shadow by up to ~5°, which Q4 must quantify.
- **Pre-registration v1.0** committed (`preregistration.md`, commit 0c7ed99, 2026-12-22T02:41:50-08:00) after the download started and before any candidate-level look.
- **Server jobs** run in tmux sessions `pn-alerts`, `pn-irsa`, `pn-tle`, managed by `src/jobs.sh start|stop|status`. (Earlier `pkill -f` patterns matched the ssh command itself and killed it; `jobs.sh stop` kills the tmux pane's process group instead.)
- **Glint-train finder** (`src/tracklets.py`, port of Fink's `extract_tracklet_number`, Apache-2.0): identical partitions to Fink's original function on four synthetic sets. On tuning night 2019-11-19 the port reproduces the Fink service's tracklets exactly (14 tracklets, 128 alerts, identical IDs) once the pool includes `rb >= 0.55`; without it, recall is 0.992 and precision 0.477. Fink's production pool therefore applies `rb >= 0.55`, which is not in its public `apply_tracklet_cuts`. **Pending amendment:** the train rule of preregistration section 4 uses the Fink production pool (C1-passing alerts with `rb >= 0.55`), so our train labels equal Fink's published tracklets.
- **Phase 1 close-out:** Technosearch lists checked by browser (no ZTF shadow search listed); citing papers pulled from OpenAlex (Semantic Scholar rate-limited). New papers to cite:
  - Villarroel et al. 2026, arXiv:2609.05105: a POSS-I reflection model that puts the altitude at 20,000–35,000 km. Our 20,000 km altitude (radius 26,371 km) is already a secondary region.
  - Eldadi & Loeb 2026, RNAAS 10, 367: proposes a sunlit-versus-shadow split for LEO debris glints on Rubin data, but does not run it.
  - Daniels et al. 2026, arXiv:2609.22429: millisecond ZTF readout mode, no shadow test.
  - "Paper UAP-B" could not be located.
  None answers Q1–Q3; the Phase 1 gate stands.
- **Cut pipeline** (`src/cuts.py`, 19 tests pass; details in `docs/tuning_notes.md`). Tuning-night findings (29 tuning nights, 1,082,039 loose one-offs, all 2018–early 2019):
  - Defaults leave 207,439 one-off flashes; 202,937 of them are known asteroids (192,913 within 1″ of a known object), 937 stars, 3,565 unexplained. C2 isolation is only within tuning nights so far, so it is incomplete.
  - Glint-train members found with the unrestricted pool (C1 only) have median `rb` 0.26: the real/bogus classifier rejects most glints. With Fink's production pool (`rb >= 0.55`) the trains are by construction inside the primary sample.
  - The C5 window is widened from 0.7–1.5 to 0.6–1.6 × seeing: train retention 39% → 68%, asteroid retention 87% → 92%. `seeratio` is not FWHM/seeing; don't use it.
  - 16.3% of all 11.55 M IRSA images so far have `infobits != 0`; C7 is kept, and a no-C7 run is reported as a sensitivity check.
  - `drb` is absent before 2019-06-05, so the `drb` branch of C3 must be checked on later tuning nights before the freeze.
  - CDS XMatch with Gaia DR3 is too slow for bulk use (one 2-row query took over 10 minutes). Bulk star labelling uses the alert's own `neargaia` and PS1 fields; a Gaia DR3 check is done only for dossier candidates.
  - `tracklets.label_exposures` with the unrestricted pool is O(N³) and too slow for dense 2018 exposures (6,073 rows); the Fink `rb >= 0.55` pool removes that problem.
- **Expected count and power** (`src/coverage.py`, `src/shadow_stat.py`, `src/power_tests.py`; report `docs/power_tests.md`; 7 tests pass):
  - Image coverage uses a fast numpy shadow kernel, because astropy per sightline cannot do ~65 M images × 49 grid points. Checked against `shadow_indep` on 20,000 random sightlines: 99.9–100% agreement on the umbra state at all four radii; geocentric angle differences have a median of 0.007° and a maximum of 0.011°. With `shadow_es` this makes three implementations that agree.
  - Throughput is about 2,600 images/s/core on the loaded server, so the full set takes about 1 h on 8 cores.
  - The 7 × 7 grid uses cell centres. An endpoint grid biased R by +2.3% in simulations; the cell-centre grid gives R = 1.002 against uniform positions.
  - Power at tuning scale (18 nights, 137,727 images): a 30% deficit is detected 92% of the time. The night bootstrap under-covers there (90%) because there are too few nights. At full scale: σ_R ≈ 0.0007 at the loose one-off rate. The smallest deficit detectable with 80% power is about 14% with 10⁵ flashes and about 4.4% with 10⁶. The power tests will be rerun once all tuning nights are in.
- **Truncated UW tarballs.** Several Feb 2020 nights failed 4 times with `ReadError('unexpected end of data')`. For 20200211 the gzip file downloads completely (4,924,934,917 bytes = Content-Length; curl and gzip exit 0), but GNU `tar -t` lists 103,241 members and then stops with "Unexpected EOF in archive". The cut is in the source file, not in our stream. Our streamer recovers exactly the same 103,241 alerts.
  - Such nights are now written with `"truncated": true` in `done.json`.
  - **Pending amendment:** truncated nights are excluded from the primary analysis (numerator and denominator) and included as a sensitivity check.
- **Space-Track row cap.** 41 weekly `gp_history` windows from 2025-10 onward returned exactly 500,000 element sets: Space-Track silently caps a response at 500,000 rows. `fetch_spacetrack.py` now splits a capped window by days and re-queries, and refetches files written from a capped response. For example, 2025-10-24 had 503,163 sets. Repair runs in tmux `pn-tlefix`. The full SATCAT is downloaded (`data/tle/satcat_2026-12-22.json.gz`).
