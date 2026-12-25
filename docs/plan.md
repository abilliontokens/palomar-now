# Study #6 plan: "Palomar Now"
### Re-running the Palomar flash tests on modern ZTF data from the same telescope

Written 2026-12-22. Runtime: open-ended (a week or more). The computer stays on, and the work runs unattended in resumable stages.
Workspaces:
- **Ubuntu server `ubuntu-shared` (main work machine):** `~/et-study/palomar-now/`. 24 cores, 46 GB RAM, 344 GB free disk. **All heavy CPU work, bulk downloads and long runs go here** so your PC stays free for your own use. Details in section 3a.
- **Local PC (light work only):** `C:\ET_Study\palomar-now\` holds plans, the paper, the video edit, small checks, and copies of results. The cap there is 100 GB; C: has 173 GB free and D: only 29 GB.
- **Spare GPU:** the RX 9060 XT (16 GB) in your PC, for GPU work only when it's actually needed. See section 3b.
This plan is the companion to `ET-Study-Plans.md` (idea #6).

---

## 1. The question

In the 1950s, the 48-inch Schmidt telescope at Palomar (now called the Oschin telescope) took the POSS-I photographic plates. Villarroel et al. (2025) reported short star-like flashes on those plates. They argued the flashes are sunlight glinting off flat objects in orbit, before the first satellite was launched, partly because there are about 30% fewer flashes inside Earth's shadow. Critics (Watters et al. 2026) say the flashes are emulsion defects and that the shadow statistics are flawed.

**Today ZTF runs on that same telescope with digital cameras.** In ZTF images:
- emulsion defects cannot happen
- satellite glints are known to exist (Karpov & Peloton 2022 found about 73,000 of them)
- the satellite catalogue tells us where every tracked object was at every moment

That makes ZTF a test bench with known answers. This study asks four questions:

| # | Question | Why it matters |
|---|---|---|
| Q1 | How often do one-off star-like flashes occur in ZTF, and what fraction are glints from tracked satellites and debris, asteroids, flaring stars or instrument artifacts? | A modern baseline from the same telescope. Nobody has published an exposure-weighted breakdown. |
| Q2 | If we run the shadow test used on the 1950s plates on ZTF data, where glints are known to be present, does it find a shadow deficit? How big, and is it statistically significant? | Shows whether the shadow test can actually tell glints apart from other causes. This is the core of the Palomar dispute. |
| Q3 | After every known cause is removed, is anything left? In particular: flashes inside the shadow (sunlight can't reach there, so these would have to be self-luminous) and glints that match no catalogued object (uncatalogued "lurkers")? | **This is the actual search for something unexplained.** |
| Q4 | Run on the POSS-I flash catalogue, does the same code give the same answer? Would a modern-style glint population produce plate flashes like the ones reported? | Connects the modern baseline back to the 1950s claim. |

---

## 2. Prior work (checked 2026-12-22): where this study adds something new

| Work | What it did | What it left open |
|---|---|---|
| [Karpov & Peloton 2022](https://arxiv.org/abs/2202.05719), Karpov 2023 | Found ~73,000 glint events in ZTF (Nov 2019 to Dec 2021) from about 300 satellites, using repeated flashes along a satellite's path. Built a detection routine into the Fink alert broker. | Covers flash *trains* (several flashes along one path), not isolated single flashes. No shadow test. |
| [Villarroel, Watters et al. 2025, MNRAS 546](https://doi.org/10.1093/mnras/staf1158) | Proof-of-concept ZTF in-shadow search. Of 11,029 one-off candidates, 262 (2.4%) fell inside the shadow; manual review found one interesting object, probably an uncatalogued asteroid. They searched about 224,000 in-shadow images by an automated method, explicitly "rather than produce an exhaustive catalogue." | **No exposure-weighted expected in-shadow fraction, no deficit measurement, no matching against satellite catalogues, no measured detection rate.** |
| [Megias Homar et al. 2026](https://arxiv.org/abs/2612.04041) | Two-station search (ZTF plus a second observatory) for bursts under a minute; 13 nights; none found. | Small sample; looks for astrophysical bursts, not glint statistics. |
| [Nir et al. 2021](https://arxiv.org/abs/2011.03497), [Corbett et al. 2020](https://arxiv.org/abs/2011.02495), [Tomo-e 2025](https://arxiv.org/abs/2509.25947) | Measured glint rates with other cameras. | Different telescopes and exposure times. |
| [Doherty 2026 replication](https://arxiv.org/abs/2604.00056) | Independent re-run of the POSS-I shadow deficit and nuclear-test correlation, with a public catalogue of about 107,875 flashes. | We reuse its catalogue and method for Q4. |
| [Watters et al. 2026 critique](https://www.cambridge.org/core/journals/publications-of-the-astronomical-society-of-australia/article/critical-evaluation-of-studies-alleging-evidence-for-technosignatures-in-the-poss1e-photographic-plates/A19B440ADE54BB11973C46D2BA13FB01) and [Villarroel response](https://arxiv.org/abs/2602.15171) | Argues the "spatially uniform background" assumption is false, so the shadow test needs a null built from the actual data. | **Our main statistic is built exactly that way: the expected count comes from where ZTF actually pointed, not from a uniform sky.** |
| [seti-tools ledger](https://github.com/CharlesCNorton/seti-tools) | POSS-I shadow, alignment and nuclear-test checks are done. Its "Umbra flashes and GEO lurkers" entry is blocked, waiting for satellite lists. | Nobody has run a ZTF shadow test with satellite matching. |

**What's new here:** a measurement on all of ZTF of the in-shadow excess or shortfall of one-off flashes, weighted by where ZTF actually observed; checked against the satellite catalogue as known ground truth and against control groups; run with the same code as the POSS-I catalogue; with every candidate published openly.

Phase 1 repeats this prior-work check more deeply. If someone has already published this exact measurement, we change the plan before collecting any data.

---

## 3. Tools I'll use

| Need | Tool |
|---|---|
| Literature, new papers, archive documentation | web search, web page reader, arXiv/ADS listings |
| Code and data from other groups (Fink glint routine, `earthshadow`, Doherty repo, ZTF alert schema) | GitHub tools (`gh` CLI, GitHub API), git |
| Analysis | Python 3.12 in a project virtual environment (built with `uv`), on both the PC and the server; the live Python kernel for quick checks |
| Long runs (downloads, matching, statistics) | background jobs on the **Ubuntu server** under `tmux`/`nohup` that can resume and keep running unattended. The PC only checks on them. |
| Heavy compute (satellite matching across many years, image injection, bootstrap resampling, rendering video animations) | the Ubuntu server over SSH, always |
| GPU work, only if needed | the spare RX 9060 XT on the PC (section 3b) |
| New tools mid-project | installed when needed (section 3c) |
| Parallel work | subagents: literature scout, a second independent shadow-geometry implementation, satellite matching, reviewer passes |
| Checking archive portals, Fink and IRSA web forms | browser automation |
| Decisions only you can make | a short form question (accounts, publishing choices) |
| Surviving long sessions | `STATUS.md` and the lab notebook in the repo, plus my session notes, so every stage restarts from its last finished step |
| Paper | Typst (installed); AASTeX/LaTeX only if a journal requires it |
| Video | ffmpeg (installed), matplotlib/manim animations, narration (your voice or a local text-to-speech engine) |

### 3a. Ubuntu server
Checked 2026-12-22.

| Item | Value |
|---|---|
| Host | `ubuntu-shared` (`abilliontokens@ubuntu-shared.netbird.selfhosted`, NetBird IP 100.76.22.150) |
| Login | Key-based SSH, already saved in this PC's SSH config. `ssh ubuntu-shared` connects with no password prompt. |
| OS | Ubuntu 24.04.5 LTS, Python 3.12.3 |
| CPU / RAM | Intel Xeon Gold 6230R, 24 cores; 46 GB RAM |
| Disk | 344 GB free on `/` |
| Project folder | `~/et-study/palomar-now/`, with a ready `.venv` (astropy, astroquery, healpy, sgp4, skyfield, fink-client, photutils, pyarrow and the rest) |
| Other server | `ubuntu-zfs` is configured too, but has been unreachable on NetBird since 2026-12-14. It's a backup if it comes back. |

**How the server is used. It's the default for anything heavy:**
- **Downloads.** All bulk ZTF alert and satellite-data downloads run on the server, under a **200 GB disk cap** there (the PC's cap stays at 100 GB). Only the filtered tables come back to the PC.
- **Heavy jobs.** Satellite matching (SGP4 orbit propagation of tens of thousands of objects for every candidate), the fake-flash injection runs, the bootstrap resampling, the shadow statistics, POSS-I reprocessing, compiling the paper and rendering the video animations all run there. The PC gets the outputs.
- **Data transfer.** `rsync` over SSH, with checksums, both directions.
- **Running unattended.** Long jobs run under `nohup` or `tmux`, write progress logs, and resume from their last checkpoint after a disconnect.
- **Sharing the box.** It also runs the silo CI and e2e jobs and GitHub runners. At the time of checking, the load average was about 20 and 35 GB of RAM was in use. Our jobs check the current load before starting and then:
  - run at low priority (`nice -n 15 ionice -c3`)
  - use 8 cores by default, more when the box is quiet (load below 8), always leaving room for the CI jobs
  - stay under 16 GB of RAM by default, up to 30 GB when the box is idle
  - never touch other users' files or services
- **Credentials.** Account logins (Space-Track) go in a `.env` file with `chmod 600` on both machines and are never committed to git.

### 3b. Spare GPU: RX 9060 XT (16 GB) in your PC
- **Default: not used.** Nothing in the core analysis needs a GPU: orbit propagation, shadow geometry and statistics are CPU work and run on the server.
- **Used only when a step clearly benefits:**
  - a neural-network classifier for real versus artifact flashes on cutouts
  - very large batches of fake-flash injection with image convolution
  - faster video rendering
- **How it's used:**
  - PyTorch through ROCm-on-Windows or DirectML, or ONNX Runtime / Vulkan compute. Whichever works on RDNA4 gets confirmed with a short test the first time.
  - Jobs run at low priority and stop if you're using the PC heavily.
- **Shared with dictation.** The local dictation model (CrispASR) stays loaded on this GPU, so our jobs keep enough VRAM free for it and never unload it.
- The RTX 5060 Ti is yours and is left alone.

### 3c. Installing new tools
- Any tool or package a phase needs is downloaded and installed when it's needed, without asking first:
  - Python packages into the project `.venv` with `uv`
  - system packages on the server with `apt` (sudo works there)
  - standalone binaries into `~/.local/bin` (server) or with winget (PC)
- Each install is recorded in `docs/lab_notebook.md` and in the environment files (`requirements.lock` / `uv.lock`), so the analysis can be reproduced.
- Nothing is installed that changes other users' services on the shared server: no upgrading or restarting system services, no touching Docker or the CI runners.

### Things you need to do (I can't)
1. **Create a free Space-Track.org account.** It holds the historical satellite orbit data (TLEs). I'll ask for the login when Phase 3 starts and keep it in a local `.env` file that never goes into git.
2. **Maybe create a Fink account,** if their bulk Data Transfer service needs one. I'll check in Phase 1.
3. **Decide whether the GitHub repo is public or private.** The default is private until we publish. The pre-registration still gets a verifiable timestamp.

---

## 4. Rules (fixed before any analysis)

1. **Pre-registration.** `preregistration.md` defines the sample, the candidate cuts, the shadow geometry, the main statistic and the significance threshold. It goes into git with a timestamp (and a Zenodo DOI if public) **before** the main sample is opened.
2. **Blind split.** I tune methods on a random 10% of nights (fixed random seed). The settings are then frozen and run once on the other 90%. Any change after that is reported as a deviation from the plan.
3. **Two independent shadow implementations.** Guy Nir's `earthshadow` library plus a separate implementation written from scratch by a separate subagent. They must agree on test points before any result counts.
4. **Controls with known answers:**
   - **Catalogued satellite glints** are the positive control: they must avoid the shadow.
   - **Known asteroids** are a negative control: they're beyond the shadow cone, so no deficit is expected.
   - **Flares from known stars** are a negative control: no deficit expected.
   - If the controls don't behave as expected, the method is broken and we fix it before going further.
5. **Measured detection rate.** Fake flashes are injected into real ZTF images to measure recall at each brightness. The statistical test is also checked on simulated catalogues with a planted deficit.
6. **Every cut is counted.** A cut-flow table records how many candidates each filter removed and why. Nothing is dropped silently.
7. **Disk guard.** A script refuses new downloads once the project folder passes 95 GB. Raw data is processed in batches and deleted; only derived tables and candidate cutouts are kept.
8. **Archive etiquette.** Stay within Space-Track's limits (30 requests/min, 300/hour), IRSA, Fink and the UW archive fair use, and identify the project in the user agent.

---

## 5. Data

| Data | Source | What it's for | Size on disk |
|---|---|---|---|
| ZTF science-exposure metadata: time, pointing, quadrant corners, filter, depth, seeing, observing program | IRSA ZTF image metadata over TAP | **The denominator:** where and when ZTF looked, inside and outside the shadow | ~2–5 GB |
| ZTF public alerts, June 2018 to the latest night | Fink Data Transfer (selected fields, no image cutouts) or the UW nightly tarballs, streamed and filtered | One-off detections and their properties | ~10–30 GB kept after filtering |
| Image cutouts for surviving candidates | Fink API / IRSA image service | Visual checks, measuring the star-like image shape | ~5 GB |
| A sample of full ZTF science and difference images | IRSA | Injecting fake flashes to measure the detection rate; an independent detection check | ~20 GB rolling, deleted after each batch |
| Historical satellite orbit data (TLEs) and the satellite catalogue (SATCAT) | Space-Track `gp_history` | Matching flashes to satellites and debris | ~5–15 GB |
| Known asteroids | `ssdistnr` field in the alerts, plus SkyBoT and JPL services | Removing asteroids | small |
| Gaia DR3 / Pan-STARRS stars, known flare stars, Galactic dust map | VizieR / MAST / astroquery | Removing stars and flares | small |
| POSS-I flash catalogue | Doherty 2026 public repository, VizieR J/AJ/159/8 | Q4: the 1950s link | small |

> **Important:** the alerts only include ZTF's *public* survey data. The denominator must be limited to the same exposures, or the expected in-shadow fraction comes out wrong.

---

## 6. Phases

Each phase ends with a **gate**: a concrete check that must pass before the next phase starts. Status is tracked in `STATUS.md`.

### Phase 0: Setup (done 2026-12-22)
- [x] Installed `uv` 0.14.0, ffmpeg 9.1 and Typst 0.15.1 on the PC with winget. The binaries are in `%LOCALAPPDATA%\Microsoft\WinGet\Links`, which is on PATH in new terminals.
- [x] PC: `C:\ET_Study\palomar-now\.venv` (Python 3.12) with astropy, astroquery, astropy-healpix, numpy, scipy, pandas, pyarrow, fastavro, fink-client, skyfield, sgp4, photutils, matplotlib, tqdm, requests and python-dotenv. All of them import. `healpy` has no Windows build, so the PC uses `astropy-healpix` and HEALPix-heavy work runs on the server.
- [x] Server (verified 2026-12-22): `~/et-study/palomar-now/.venv` with the same packages plus `healpy` and `manim` 0.22.1 (video animations). System tools: ffmpeg 6.1, sqlite3, GNU parallel, Typst 0.15.1 (`~/.local/bin`, added to PATH), pdflatex, python3-dev, and the cairo/pango libraries manim needs. Already present: git, tmux, rsync, gh, jq, curl. Note: Ubuntu's `needrestart` hook can hang `apt` on this busy server, so installs run with `NEEDRESTART_SUSPEND=1`.
- [x] Make it a git repository with folders `data/` (gitignored), `src/`, `notebooks/`, `results/`, `docs/`, `paper/` and `video/`. Mirror `src/` to the server with git.
- [x] Write the disk-guard script (100 GB cap on the PC, 200 GB on the server; refuses at 95%), logging, and `docs/lab_notebook.md` (dated entries for each step).
- **Gate:** the environments import on both machines (done), and the disk guard is tested.

### Phase 1: Prior-work dossier
- Do a deeper search: arXiv/ADS for "ZTF glint shadow", "one-off transients ZTF", "orphan flashes"; citations of Karpov & Peloton and of Villarroel 2025 MNRAS; Technosearch; the seti-tools ledger; GitHub.
- Read the code for Fink's satellite-glint routine, `earthshadow`, Doherty's replication repo, and `neorion`, the in-house code from Villarroel et al. 2025 MNRAS, if it's public.
- Write `docs/prior_work.md`, ending with a short statement of what's new here.
- **Gate:** no existing publication already answers Q1–Q3 the same way. If one does, adjust the scope and record the change.

### Phase 2: Pre-registration
Write `preregistration.md`:
- **Sample:** public ZTF alerts from 2018-06 onward.
- **Candidate definition:**
  - a single detection: no other detection at that position ever
  - real/bogus score above the frozen threshold
  - shaped like a star: width and elongation consistent with the stars on the same image
  - no Gaia or Pan-STARRS source within 1.5″
  - no known asteroid within 10″
  - isolation: no detection at that position within ±N days
- **Shadow geometry:** main altitude is geostationary (42,164 km orbit radius, the value used for POSS-I). Also check 2,000, 10,000 and 20,000 km. Distinguish the fully dark shadow from the refraction fringe at its edge, where some light still bends through the atmosphere.
- **Main statistic:** the observed in-shadow fraction divided by the expected fraction. The expected fraction comes from the shadow overlap of each exposure, weighted by area, exposure count and depth. Uncertainty comes from resampling whole nights (night bootstrap).
- **Secondary tests:** the deficit separately for satellite-matched and unmatched flashes; how the rate changes with satellite population from 2018 to 2025; the same statistic for the controls.
- **What counts as a detection** (Q3): an in-shadow cluster or flash train that survives every filter, at the frozen significance threshold, with candidate quality ranked by evidence tier (section 7).
- **Gate:** committed and timestamped before any analysis of the 90% sample.

### Phase 3: Data download (runs in the background for days)
- Exposure metadata first.
- Then alerts, one night at a time: download, filter to one-off candidates, write a Parquet file, delete the raw data. Every night is logged, so the job resumes after an interruption.
- Satellite orbit data from Space-Track in date ranges, within the rate limits.
- **Gate:** every night is accounted for, the exposure count matches the IRSA totals, and disk use stays under the cap.

### Phase 4: Candidate selection and cut-flow
- Apply the frozen cuts in order and record a count after each one.
- Specifically remove:
  - known ZTF artifacts (ghosts, crosstalk, bright-star halos, quadrant edges)
  - cosmic rays (narrower than the image's star shape)
  - aircraft and meteor streaks
- **Gate:** the cut-flow table is complete, and a random sample of 200 survivors gets a blind visual check to estimate how many are artifacts.

### Phase 5: Satellite and asteroid matching
- For each candidate, compute where every catalogued object was during the 30-second exposure (SGP4 orbit propagation, run as a batch), including each orbit's position uncertainty.
- A match means the candidate lies on the object's path during the exposure, within an error allowance.
- Calibrate that allowance on known glints from Karpov & Peloton's work.
- Then remove remaining asteroids (SkyBoT) and comets.
- **Gate:** on the calibration glints the match rate is high, and on randomly shifted candidate positions the false-match rate is measured and low.

### Phase 6: The shadow test
Run the main statistic on:
1. all one-off candidates
2. satellite-matched glints (positive control)
3. asteroids (negative control)
4. known flaring stars (negative control)
5. **unmatched candidates**

Repeat at each altitude and for each season and year.

- **Gate:** the controls behave as expected and the two shadow implementations agree.

### Phase 7: Detection-rate and power tests
- Inject fake point-like flashes into sampled ZTF images; detect them with our own image search and compare with the alert stream. This gives recall as a function of brightness.
- Plant shadow deficits of known size in simulated catalogues and measure how often the test catches them.
- **Gate:** written statement of the smallest deficit we can detect, and the brightness limit of the search.

### Phase 8: Following up anything left (Q3)
Each surviving candidate, especially one inside the shadow, gets a **candidate dossier** in `results/candidates/<id>/` containing:
- cutouts from every ZTF band and epoch at that position
- deep Pan-STARRS / Legacy Survey images (looking for a faint host star or galaxy)
- checks against the Transient Name Server, Gaia alerts, the Minor Planet Center (including its list of unconfirmed objects) and other surveys' alert streams
- quadrant and artifact checks
- where it sat in the shadow and how deep
- a "ways to explain this away" checklist, every item marked as checked

In-shadow flash trains (several flashes in a line) get top priority. They would imply a self-luminous object moving above the atmosphere.

- **Gate:** every candidate ends up either **explained**, with the reason recorded, or **unexplained**, with its dossier complete.

### Phase 9: Link to POSS-I (Q4)
- Run the same shadow code and statistic on the Doherty POSS-I catalogue, using a plate-coverage denominator (where the plates actually pointed) as in Phase 6.
- Simulate how a glint population at modern rates would look on 50-minute photographic exposures (point sources versus trails, brightness).
- Compare star-image shapes: ZTF glints versus POSS-I flashes.
- **Gate:** both datasets are processed by identical code, and the comparison table is complete.

### Phase 10: Robustness checks
- Change the thresholds, split the data by half and by year, drop fields near the Galactic plane, and run the reverse test (fake shadow positions).
- An independent reviewer subagent reruns the main result from the frozen code and data.
- **Gate:** the main result survives, or the conditions where it fails are documented.

### Phase 11: Paper
- Target: a refereed short paper (*Research Notes of the AAS*) or a full paper (*PASP* / *AJ*), plus a preprint.
- arXiv needs an endorser for first-time authors, and arXiv declined the POSS-I preprints. Alternatives are Zenodo or OSF preprints, plus asking an established researcher to review it.
- Draft in Typst or AASTeX with these sections: Introduction (the Palomar debate), Data, Method (pre-registration, cut-flow, geometry, controls), Results (Q1–Q4), Candidates, Limitations, Conclusions, Data & Code Availability.
- Figures:
  - sky maps of the shadow track
  - the cut-flow funnel
  - in-shadow fraction per group with error bars
  - detection rate versus brightness
  - glint rate versus satellite population over time
  - ZTF versus POSS-I comparison
  - candidate cutouts
- Release: code on GitHub, derived catalogues and candidate dossiers on Zenodo with a DOI.
- **Gate:** a reviewer subagent checks every number in the text against the results files.

### Phase 12: Explainer video (5–10 min)
1. Script.
2. Storyboard.
3. Animations: the Earth's shadow cone at geostationary altitude, ZTF pointings sweeping through it, real glint cutouts, the deficit chart, POSS-I versus ZTF.
4. Narration (your voice, or local text-to-speech).
5. Assemble with ffmpeg; output a 1080p MP4 plus subtitles.

- **Gate:** every number in the video matches the paper.

---

## 7. If we find something

Evidence tiers, recorded per candidate:

| Tier | Meaning | Required action |
|---|---|---|
| 0 | Explained (artifact, satellite, asteroid, star, aircraft) | Record the reason in the cut-flow |
| 1 | Single unexplained event | Full dossier |
| 2 | Repeats or forms a pattern: a flash train, a cluster, recurring at the same position or same orbit | Dossier, plus a search for linked detections in other ZTF exposures and other surveys (ATLAS, Pan-STARRS, Catalina where available) |
| 3 | Confirmed independently: another telescope or archive saw it, or an orbit predicts later appearances that we then find | Contact experts before any public claim |

Discovery protocol:
1. **Freeze.** Save a snapshot of the code version, data and logs at the moment of discovery.
2. **Try to explain it away first.** A reviewer subagent tries to break it, using the checklist in Phase 8.
3. **Check it with data we didn't use to find it.** The dwarf-planet search's check against a Subaru image is the model.
4. **Make no public claim** until Tier 3, or until outside experts have looked. Candidate researchers: Karpov/Peloton (ZTF glints), Watters and Villarroel (both sides of the POSS-I debate), Nir (shadow geometry). Contacting anyone is your decision.
5. **Document everything** in the dossier and the lab notebook, regardless of how it turns out.

---

## 8. Honest expectations

- **Most likely outcome:**
  - a first exposure-weighted measurement of one-off flash rates in ZTF and how much of that is satellite glints
  - proof of whether the shadow test works on data where we know the answer
  - a calibrated reading of the POSS-I shadow deficit
  - published limits on anything self-luminous inside the shadow

  This is publishable, and it actually moves the Palomar debate forward.
- **Possible bonus:** uncatalogued glinting objects (unknown debris or satellites), new asteroids, odd stellar flares.
- **Long shot:** in-shadow flash trains or patterns that survive every check. If that happens, section 7 applies.

## 9. Known risks

- In-shadow coverage is small: about 2.4% of candidates in the earlier ZTF study, so the statistics will be thin. That's why the analysis uses every public night and resamples by night.
- ZTF exposures are 30 seconds; POSS-I plates were about 50 minutes. Phase 9's simulation handles this mismatch.
- The shared server may be busy with other jobs. Our jobs adjust to its load, so some steps may take longer, but your PC stays free. If the server is down, small steps can run on the PC temporarily.
- Classified satellites and much small debris are not in the catalogue, so "unmatched" doesn't mean "unknown to anyone."
- Orbit-data errors at geostationary altitude, and the refraction fringe at the shadow's edge (handled by testing the fully dark shadow separately).
- Glints from moonlight inside the shadow (handled by recording moon phase and separation).
- Alerts may miss some detections. Phase 7 measures that with the injection tests and our own image search.
- Archive outages and rate limits: every stage can resume, and download jobs back off and retry.

## 10. Deliverables

- [x] `preregistration.md` (timestamped)
- [x] `docs/prior_work.md`, `docs/lab_notebook.md`, `STATUS.md`
- [x] Cut-flow table, shadow-test results for every group, detection-rate and power curves
- [x] Candidate dossiers (`results/candidates/`)
- [x] ZTF versus POSS-I comparison
- [ ] GitHub repo (code): done. Zenodo DOI (derived data): needs the owner's account, files ready (`docs/release.md`)
- [ ] Paper PDF: done. Preprint: needs author names and the owner's decision
- [x] Explainer video (MP4 with subtitles)

## 11. First actions when you say go

1. Finish Phase 0: the git repo, disk guard and lab notebook on the PC, and the same layout on the server (tools and environments are already installed on both).
2. Phase 1 prior-work dossier, run as parallel scout subagents.
3. Ask you for the Space-Track account and the public/private choice for the repo.
4. Draft the pre-registration for your review, then start the downloads in the background.
