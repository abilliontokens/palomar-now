# Candidate dossiers (Q3): method

Code: `src/dossier.py` (build) + `src/test_dossier.py` (19 offline tests).
Selection: preregistration.md Amendment 2 **G**; evidence tiers: plan
section 7. Runs on **tuning nights only** until the freeze run (the blind
rule is enforced in code: `dossier.allowed_nights` and `select_q3` refuse
main-sample nights unless `--open-main`).

## Input

`run_shadow_test.py --write-flashes` writes `results/<tag>_flashes.parquet`:
one row per **unexplained** C1–C7 survivor with `candid, night` (UW tarball night, the blind
key), `night_stat` (image UTC night), `pid, fid, band, ra, dec, jd, jd_mid,
magpsf, group`, the label columns (`sat_class`, `asteroid_now`,
`asteroid_alert`, `is_train`, `ssdistnr`, `distpsnr1`, `sgscore1`,
`neargaia`, `ecl_band`, `maglimit`), geometry (`ang_geocentric_deg`,
`umbra_edge_deg`, `dfs_margin_deg` = geocentric angle inside the umbra edge
at 42,164 km, `reachable`), every `in_<region>` flag (umbra/DFS at all radii
plus the twelve placebos). Mover labels are not in this table; the selection
computes them.

## Selection (Amendment 2 G)

`select_q3(results_dir, flashes_path=None, open_main=False)` picks every
**unexplained flash (all bands) inside the DFS at 42,164 km** and ranks
them:

1. Tier-2 same-exposure trains first (≥3 unexplained flashes in one exposure
   on one great circle within 5″, `tracklets.find_tracklets` re-run on the
   unexplained flashes of that exposure);
2. then the rest, deepest in the DFS (`dfs_margin_deg` descending) first;
3. mover-tracklet flashes last (a ≥3-epoch mover tracklet is likely an
   uncatalogued asteroid; Amendment 2 G puts them at low priority).

The ranking is written to `results/candidates/q3_ranking.csv`. Note the
second Tier-2 rule of preregistration section 9 (≥2 unexplained flashes
within 1.5″ on different nights) cannot fire among C1–C7 survivors: C2
isolation already removes any survivor with a kept neighbour within 1.5″.
The dossier therefore reports other kept alerts within 1.5″ as a
*repeat-detection* checklist item (a history anomaly, if present).

## Per-candidate dossier

For a `(candid, night)` pair, `results/candidates/<candid>/` gets:

| file | contents |
|---|---|
| `dossier.md` | everything, rendered |
| `dossier.json` | the same, structured (`jsonable`) + `runtime_s` |
| `cutout_science.png`, `cutout_template.png`, `cutout_difference.png`, `cutout_montage.png` | Fink API cutouts, IRSA fallback |
| `legacy_cutout.jpg` | Legacy Survey DR10 JPEG cutout |
| `neighbours_5arcsec.csv` | every kept alert within 5″, any epoch |
| `neighbours_1p5arcsec.csv` | the 1.5″ (C2-radius) subset |
| `coverage_neighbours.csv` | IRSA images covering the position, ±3 nights |

Checks assembled:

- **Cutouts.** Fink `POST /api/v1/cutouts` (`objectId`, `kind`, integer
  `candid`; 63×63 px PNG) first. Where Fink returns nothing the IRSA image
  service is used (40″ IBE subsets of `_sciimg.fits`,
  `_scimrefdiffimg.fits.fz` and the field's `_refimg.fits`, zscale-stretched
  PNG). The source of each panel is recorded; all five samples came from IRSA.
- **Neighbouring alerts.** One streamed pass over the kept per-night tables
  (`oneoff.parquet` + `sample.parquet`, 18 columns, declination pre-filter)
  for all candidates of a batch, exact great-circle match, de-duplicated by
  `(target, candid)`, self excluded. Scope = the allowed nights (tuning;
  `--open-main` widens it).
- **Forced-photometry/coverage.** The packet's `ncovhist`, history span
  (`jdstarthist`/`jdendhist`), `n_prv_det`, `n_prv_ul`, `n_fp_hists`, plus
  the IRSA images covering the position within ±3 nights (point-in-quadrant
  test), and how many other images at least as deep as the flash are in the
  public `pids` lists (ZTF looked and no kept alert is there; kept tables hold
  `ndethist <= 2` alerts plus a 1% sample). Per-visit forced magnitudes need
  an IRSA account and are not fetched; instead `nph_light_curves` gives the
  DR detection history within
  5″ (distinct objects, epochs, magnitudes) as `lightcurve` in the JSON.
- **Gaia DR3.** ESA TAP (`gea.esac.esa.int/tap-server/tap/sync`, POST), 90″
  cones, one query per 10 candidates (OR of cones), split into per-candidate
  entries in `data/dossier_cache/gaia/`. Positions are propagated with Gaia
  proper motions to mid-exposure; a source counts when the propagated (or
  catalogue) position is within 5″, and *explains* a star flash within 1.5″.
  A G<10 source within 90″ flags a possible ghost/halo. A failed query leaves
  the Gaia items `not_checked`.
- **PS1 / Legacy Survey.** Deep-image links (PS1 cutouts page + filenames
  service; Legacy Survey viewer + JPEG cutout service, the JPEG downloaded
  to `legacy_cutout.jpg`). PS1 covers δ > −30°.
- **TNS.** Public search (`wis-tns.org/search`, CSV) when no credentials
  are set; the API route (`/api/get/search` with the `tns_marker` header)
  is used only when `TNS_API_KEY`, `TNS_BOT_ID` and `TNS_BOT_NAME` are set
  in the environment. A 5″ cone.
- **Solar system.** SkyBoT cone at mid-exposure from Palomar (site 675,
  `ssp.imcce.fr` — the old `vo.imcce.fr` host answers 403 from this
  network), MPC MPChecker (`mpcheck.cgi`, 2′ radius, Palomar observatory
  code), and the MPC NEOCP list (`neocp.txt`, only for flashes within 30
  days of today; older flashes are covered by MPChecker at their date).
  SkyBoT/MPChecker matches within 10″ explain; NEOCP positions are at the
  list epoch, so an entry within 1° is only inconclusive. SkyBoT answers
  "no object" with an empty HTTP 204 and reports failures as HTTP 200 with a
  status object; the latter is retried once, then `not_checked`.
- **Satellites.** `satmatch` propagated over the exposure: cross-track `d_x`
  and along-track overshoot `d_a` for every catalogued object (TLE snapshot
  as of mid-exposure). Best overall and best per altitude class
  (LEO/MEO/GEO) plus the nearest GEO object, each against the
  Amendment-1 thresholds (`run_satlabel.DX_MAX_ARCSEC/DA_MAX_ARCSEC`, TLE
  age ≤ 14 d); NORAD names from `data/tle/satcat_*.json.gz` when present.
- **Shadow depth.** `shadow_indep.shadow_state` at 42,164 / 26,371 /
  16,371 / 8,371 km: state, geocentric angle, and umbra depth in km
  (`rho_u − rho` at the sphere intercept). At 42,164 km it also reports the
  geocentric umbra half-angle (`coverage._umbra_edge_half_angle_deg`), so
  `dfs_margin_deg` = edge − angle (DFS: ≥ 2°) is comparable with the flash
  table.
- **Moon.** Separation, illumination (from the Sun–Moon elongation) and
  altitude at mid-exposure from astropy's built-in ephemeris.
- **Movers.** Computed by `night_movers` for the selected flashes of a night,
  against the detections of the night's loose one-off pool that are close
  enough to be linked with one of them. Pair labels are reported but never explain (region-dependent false
  rate, docs/movers.md); a tracklet is inconclusive and proposes Tier 2 at
  low priority (about half of tracklet-labelled unexplained flashes are
  false even so).
- **Streaks.** Packet `elong` and the C5 FWHM/seeing ratio.

## Checklist and tier

`build_checklist` emits the "ways to explain it away" items (asteroid
alert/catalogue, SkyBoT/MPChecker, NEOCP, uncatalogued mover, catalogued
satellite, same-exposure glint train, Gaia star, bright-star ghost, image
quality, cosmic-ray/artifact scores, quadrant edge, Moon scattered light,
TNS, variable star, repeat at the position, other-epoch coverage, persistent
DR source, aircraft/meteor streak, human visual inspection, deep-survey
counterpart), each `explains` / `likely` / `inconclusive` / `excluded` /
`not_checked` with its evidence and the reason a `not_checked` item is open.

`propose_tier` (plan section 7) proposes: **0** when any item is `explains`
(or `likely`), **2** when a pattern item fires (Tier-2 train rule, repeat
detection) or a mover tracklet is present, else **1**. **Tier 3 is never
proposed automatically** — it needs independent confirmation; pass it through
`build_dossiers(tier_overrides={candid: {"tier": 3, "reason": ...}})` after a
human check, and the reason is recorded in the dossier.

## Rate limits, cache, runtime

External HTTP goes through one rate limiter (≥1 s per host; 10 s for TNS,
which answers 429 when faster) and a disk cache under `data/dossier_cache/`
(`--cache-dir` overrides; failed requests and service error replies are not
kept). `runtime_s` in `dossier.json` is per candidate and excludes the batch
neighbour scan and Gaia prefetch.

Measured on `ubuntu-shared` (2026-12-23, 5 tuning-night candidates, other
jobs running): 15–37 s per dossier on a first build, **15–22 s with a warm
cache** (the time left is local: TLE snapshot and satellite propagation, IRSA
metadata reads, shadow geometry); neighbour scan over 343 tuning nights
10–43 s per batch. After the freeze run the scan covers about ten times more
nights.

## Sample (tuning nights)

`results/candidates_tuning/` holds the top 5 of the 29 unexplained DFS flashes
of five tuning nights (`q3_ranking.csv` lists all 29). The flash table came
from `run_shadow_test.py --write-flashes` on 20190527, 20191119, 20200501,
20210509, 20220520 and 20240501; one of the six had no `pids` file and was
skipped. All five dossiers come out Tier 1 (nothing explains them); visual
inspection of the cutouts has not been done.

## Usage

```
# flash-level output (tuning nights; refuses main-sample nights)
nice -n 15 ionice -c3 .venv/bin/python src/run_shadow_test.py \
    --root . --tag tuning_shadow --write-flashes --n-boot 10000

# rank the Q3 set
.venv/bin/python src/dossier.py select --results-dir results

# dossiers for the top 5
.venv/bin/python src/dossier.py build --root . --results-dir results --top 5

# one candidate
.venv/bin/python src/dossier.py build --root . --candid <candid> --night <YYYYMMDD>
```

Server runs go through `src/jobs.sh run <name> 6G -- ...` (≤6 GB, one heavy
job at a time); outputs land in the scratch tree per the session rules.

## Main sample: all 10,170 candidates

`src/dossier.py build` asks every service for each candidate in turn, which would take weeks here.
The main sample is built in two steps:

```
src/jobs.sh run prefetch 3G -- .venv/bin/python src/prefetch_dossiers.py --services gaia,tns,objects,science,template,difference,legacy
.venv/bin/python src/build_all_dossiers.py --workers 12          # offline, about 0.5 s per dossier
```

The second script writes `results/candidates/<candid>/` and `results/candidates/q3_summary.csv` (one
row per candidate: tier and the status of every check). Hand-written tier reasons are read from
`results/candidates/tier_notes.json`.

- **Not queried is not excluded.** SkyBoT and MPChecker cover part of the list; elsewhere the item reads
  `not_checked` and the comparison with today's MPC catalogue is the item above it.
- **The three-in-a-line pattern is mostly chance**: 1,467 candidates, 1,420 +- 31 in scrambled
  catalogues (`src/train_chance.py`, `results/candidates/train_chance.csv`). Tier 2 from this rule
  alone means "in a crowded exposure" far more often than "part of a train".
- **Three evenly spaced lines** are described in `docs/q3_lines.md`.

