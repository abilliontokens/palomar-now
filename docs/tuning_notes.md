# Tuning notes: candidate cuts C1–C7 (preregistration section 4)

Evidence gathered on **tuning nights only** (`blind.is_tuning`), 2026-12-22.
Downloads were still running, so snapshots differ by analysis; each table
states its snapshot. Nothing here edits `preregistration.md`; proposed freeze
values are for the parent's section-11 amendment.

Code: `src/cuts.py` (`apply_cuts`, cut-flow per night × filter; C2 by
`neighbour_counts_for_files`/`neighbour_counts_from_chunks`; labels by
`label_groups`), tests `src/test_cuts.py` (19 synthetic tests, all passing).
Run the cut-flow with `python -m cuts` from `src/` (refuses main-sample
nights without `--open-main`). **C2 caveat:** the tuning runs below use
tuning-night neighbours only, so tuning isolation counts are *incomplete*
(a tuning candidate may repeat on an unopened main-sample night).

## Cut-flow (29 tuning nights with data, 2018-06-01 … 2019-05-24; 1,082,039 oneoff rows)

Default thresholds. 15 further tuning nights were already `done` with zero
alerts (no parquet) and are skipped. IRSA join matched 100% of rows.

| cut | fid 1 removed | fid 2 removed | all removed | all remaining |
|---|---:|---:|---:|---:|
| start | — | — | — | 1,082,039 |
| C1 positive, ndethist==1 | 92,080 | 111,250 | 203,330 | 878,709 |
| C2 isolation ≤1.5″ (tuning-only, incomplete) | 7,632 | 14,256 | 21,888 | 856,821 |
| C3 rb/drb | 227,515 | 331,961 | 559,476 | 297,345 |
| C4 nbad/mindtoedge | 502 | 806 | 1,308 | 296,037 |
| C5 fwhm/seeing, elong | 33,988 | 30,291 | 64,279 | 231,758 |
| C6 distnr/magnr locus | 7,892 | 7,344 | 15,236 | 216,522 |
| C7 infobits==0 | 4,645 | 4,438 | 9,083 | 207,439 |

Survivors: 207,439 (fid 2: 151,851; fid 1: 55,588). Group counts on survivors
with PS1-star and ssdistnr rules only (no train/Gaia pass in that run):
asteroid 202,937, star (PS1) 937, unexplained 3,565. The survivors are
dominated by genuine SSO detections: 192,913 have `ssdistnr < 1″` and
97.9% have `ssnamenr` set (`ssdistnr = −999` is the no-match sentinel).

## C3 (rb/drb) — keep defaults for the primary sample; glint loss flagged

`drb` does not exist in any tuning night downloaded so far (through
2019-06-05); every threshold below is therefore on the `rb` fallback.
The `drb >= 0.5` branch is **untested on tuning data** and must be re-checked
once drb-era nights arrive, before the freeze.

Retention of subsets among C1 rows (32-night snapshot for asteroid/star/other;
3-night subset for train, below):

| rb threshold | asteroid-flagged | PS1-star-flagged | other |
|---|---:|---:|---:|
| ≥0.35 | 0.889 | 0.588 | 0.318 (100,805 rows) |
| ≥0.45 | 0.799 | 0.441 | 0.093 (29,430) |
| ≥0.50 | 0.732 | 0.374 | 0.046 (14,658) |
| **≥0.55 (default)** | **0.638** | **0.292** | **0.023 (7,428)** |
| ≥0.60 | 0.522 | 0.205 | 0.013 (4,077) |

**Problem found:** Fink glint-train members (real glints, `tracklets.py`
with `cuts="c1"`, 5,006 members on 2018-06-01/03/08) have median
`rb = 0.26`; only **3.8% pass rb ≥ 0.55** (5.6% at ≥0.50), and the combined
C3+C5(default)+elong retention of train members is **1.9%**. C3 as
preregistered therefore removes ~96% of the glint population before labelling,
which (a) badly deflates the Q1 glint fraction and (b) leaves the train
positive control with whatever small residue passes. Lowering rb does not
fix this (even ≥0.35 keeps only ~25% of train members, from the train rb
quantiles, while admitting 31.8% of "other" rows). **Recommendation for the
amendment:** keep `rb >= 0.55` / `drb >= 0.5` for the primary one-off-flash
sample, but construct the train control from tracklet-labelled C1 rows
*before* C3 (i.e. report the train control on the C1+tracklet sample, not
only on C1–C7 survivors), or explicitly accept that the survivor-labelled
train group is the ~2% residue. Parent decision; numbers above are the
evidence either way.

## C5 (fwhm/seeing, elong) — propose widening to [0.6, 1.6], keep elong ≤ 1.5

`seeing_px = seeing(arcsec)/1.01`; `fwhm_ratio = fwhm/seeing_px`.
Units check: known-real subsets centre near 1 (asteroid-flagged median 1.18,
train median 1.06), confirming arcsec÷1.01 treatment up to the ~15% offset
between IRSA `seeing` and the candidate `fwhm` scale. (The alert `seeratio`
column is *not* fwhm/seeing — correlation −0.86 with `fwhm_ratio` — do not use it.)

Retention within the window (asteroid/star/other on the 32-night snapshot;
train on the 3-night subset):

| window ×seeing_px | asteroid | train | other |
|---|---:|---:|---:|
| [0.7, 1.5] (default) | 0.872 | 0.393 | 0.518 |
| **[0.6, 1.6] (proposed)** | **0.917** | **0.676** | 0.709 |
| [0.75, 1.65] | 0.921 | 0.378 | 0.495 |
| [0.8, 1.7] | 0.927 | 0.362 | 0.456 |
| [0.5, 1.8] | 0.953 | 0.784 | 0.808 |

The asteroid-only optimum ([0.8,1.7]) is poor for trains; [0.6,1.6] is the
only tested window that improves *both* known-real subsets over the default
(train +28 pp, asteroid +4–5 pp). Cost: more "other" rows pass C5, but those
have already passed C3 (only 2.3% of other C1 rows do). Train members are
also elong-heavier: `elong ≤ 1.5` keeps 91.0% of trains and 99.9% of
asteroids, so **elong ≤ 1.5 is kept**.

## Other cuts: problems and measurements

- **C7 / infobits:** on all downloaded IRSA images (11,551,002 rows,
  2018-03-b … 2019-05-a, image-level so allowed on all nights) **16.3% have
  `infobits != 0`**. Dominant value 67108864 (=2²⁶, 8.7% of images), then
  100663296 (2⁶·…), 8, 33554432. At the C7 stage it removes 9,083/216,522 =
  4.2% of otherwise-surviving tuning candidates. `infobits==0` is a real
  ~4% sensitivity cost, but which bits are benign needs the IRSA bit table;
  keep C7==0 for the primary sample and report the no-C7 sensitivity (+4.4%).
- **C4:** `mindtoedge` is present on 100% of tuning rows (no NaNs; 1st
  percentile 27.7 px), `nbad != 0` on only 0.15%. C4 removes 0.44% at its stage.
- **C2:** 4.0% of tuning rows have another tuning-night alert within 1.5″
  (tuning-only count, incomplete by construction). Full-survey pass must be
  rerun on all nights after the freeze.
- **Schema eras (tuning nights):** `neargaia` appears from 2018-07-29,
  `exptime` from 2018-09-23, `drb` not yet (through 2019-06-05). Early nights
  need IRSA/pids `exptime`; the cuts themselves do not use `exptime` or
  `neargaia`. (If `neargaia` is Gaia DR3 distance in arcsec, it could replace
  the XMatch below — parent to confirm the definition.)
- **Gaia XMatch could not be verified live:** `astroquery.xmatch.XMatch.query`
  (vizier:I/355/gaiadr3) failed after 3 attempts in 95 s from the PC, and a
  2-row direct query on the server did not return within ~10 min (killed).
  `cuts.gaia_xmatch_candids` is therefore mock-tested only. `label_groups`
  now only crossmatches rows whose label can change (not already
  train/satellite/asteroid/PS1-star), which cuts a 207k-survivor XMatch to
  the unexplained residue (3,565 rows here). Open problem: confirm the CDS
  endpoint/API or switch to a TAP/`neargaia` route before the freeze.
- **Tracklet runtime:** `tracklets.label_exposures` is fast on small
  exposures (2018-06-01: 2 s) but a single night with a 6,073-row exposure
  (2018-07-09, C1 rows) did not finish in >20 min. Full-survey train
  labelling will need per-exposure chunking/work limits; measured per-night
  times: 2018-06-03 18 s (max exposure 647), 2018-06-08 55 s (max 1,105).

## Proposed frozen thresholds (for the parent's amendment)

| cut | proposed | change from preregistration default |
|---|---|---|
| C1 | positive, ndethist==1 | none (fixed) |
| C2 | no neighbour ≤1.5″ (full survey) | none (fixed); tuning counts incomplete |
| C3 | drb ≥0.5 else rb ≥0.55 | none, **but** train control built pre-C3 (see above); drb branch untested yet |
| C4 | nbad==0, mindtoedge ≥20 | none (fixed) |
| C5 | **0.6 ≤ fwhm/seeing_px ≤ 1.6, elong ≤1.5** | window widened from [0.7,1.5] |
| C6 | Fink locus as preregistered | none (fixed) |
| C7 | infobits==0 | none (fixed); report no-C7 sensitivity |

Open problems for the parent: (1) train-control construction given the 96%
C3 glint loss; (2) drb era/threshold once drb nights exist; (3) Gaia
crossmatch route (CDS XMatch unverifiable today); (4) tracklet runtime on
large exposures; (5) whether `[0.6,1.6]` should be revisited once train
labels exist for more tuning nights (current train evidence is 3 nights).

---

## Follow-up 2026-12-22 (parent decisions; supersedes proposals above where they differ)

Implemented in `src/cuts.py`: C5 window **[0.6, 1.6]** (elong ≤1.5 unchanged);
train labels via `tracklets.label_exposures(..., cuts="fink_rb")` (Fink
production pool, rb ≥0.55); star = (distpsnr1 ∈ [0,1.5] ∧ sgscore1 ≥0.5) ∨
canonical `neargaia ∈ [0,1.5]`; Gaia XMatch kept only as the optional
`gaia_xmatch_candids` dossier function; cut-flow carries a per-night
`truncated` flag (from done.json; missing key = False; truncated nights
excluded from primary aggregates).

**neargaia confirmed:** ZTF avro schema says “distance to closest source from
[the] Gaia catalog irrespective of magnitude; if exists within 90 arcsec
[arcsec]” (schema text names Gaia DR1; treat catalogue version as pipeline-
dependent). Empirically on 7,197,603 tuning C1 rows: sentinel **−999** on
1.6% (all negative values are −999), otherwise 0–90″ (median 16.1″); 11.25%
lie in [0,1.5]. Units are arcsec; the [0,1.5] lower bound excludes the sentinel.

### C3 in the drb era (153 tuning nights ≥2019-06-07 with drb; 5,717,451 C1 rows)

`drb` first appears on tuning night **2019-06-23** and is non-null on 100%
of rows thereafter. Retention (train = Fink fink_rb pool, so rb ≥0.55 is
100% by construction — the drb number is the informative one):

| subset | n | drb ≥0.5 | rb ≥0.55 | drb-only | rb-only |
|---|---:|---:|---:|---:|---:|
| train (fink_rb) | 18,400 | **0.611** | 1.000 | 0.000 | 0.389 |
| asteroid (0≤ssdistnr<1″) | 2,389,908 | **0.991** | 0.895 | 0.101 | 0.005 |
| other | 3,309,143 | 0.268 | 0.178 | 0.106 | 0.015 |

drb quantiles: train {25%: 0.042, median: 0.929, 75%: 1.0} (bimodal);
asteroid {5%: 0.979, median: 1.0}; other {median: 0.006, 75%: 0.662}.
**Proposed final C3: keep the preregistered rule (drb ≥0.5 where drb exists,
else rb ≥0.55).** Evidence: drb retains 99.1% of known asteroids vs 89.5%
for rb, at the cost of passing more "other" rows (26.8% vs 17.8%) and
dropping 38.9% of the Fink train pool. If the parent wants the train pool
protected, the union rule (drb ≥0.5 ∨ rb ≥0.55) retains 100% train / 99.6%
asteroid / 28.4% other — numbers supplied for that decision; the code
currently implements the preregistered drb-preferred rule.

### Full cut-flow rerun (249 tuning nights done; 188 with oneoff data)

Primary aggregates exclude 6 truncated nights (2020-02-03/11/13/14/16/19)
and 25 nights from 2023-10-19 onward whose IRSA half-month file is not yet
downloaded (163 IRSA-present nights; 157 in primary). C2 isolation is
**tuning-only/incomplete** as before (3.5% of tuning rows have a tuning
neighbour ≤1.5″). Updated cuts (C5 [0.6,1.6]):

| cut | fid 1 removed | fid 2 removed | all removed | all remaining |
|---|---:|---:|---:|---:|
| start | — | — | — | 7,255,800 |
| C1 | 365,916 | 491,033 | 856,949 | 6,398,851 |
| C2 | 45,482 | 74,629 | 120,111 | 6,278,740 |
| C3 | 1,147,807 | 1,930,480 | 3,078,287 | 3,200,453 |
| C4 | 5,355 | 10,340 | 15,695 | 3,184,758 |
| C5 | 175,352 | 241,678 | 417,030 | 2,767,728 |
| C6 | 48,437 | 66,286 | 114,723 | 2,653,005 |
| C7 | 82,394 | 106,913 | 189,307 | **2,463,698** |

Truncated nights (excluded above): 208,989 rows in, 77,967 survivors.

**Groups on primary survivors** (train from fink_rb labelling of C1 rows;
19,646 train members survey-wide on tuning nights): asteroid 2,223,368
(90.2%), unexplained 218,068 (8.9%), star 13,465 (0.5%), train 8,797 (0.36%).
By fid — fid 1: asteroid 741,911 / unexplained 54,436 / star 6,159 / train
3,413; fid 2: 1,481,457 / 163,632 / 7,306 / 5,384. (Satellite labelling not
yet implemented.) Note the train-survivor count is now consistent with the
fink_rb pool by construction: most pool members also pass C5/C6.

**Survivors per image (primary):** denominator 2,410,408 images
(`pids.parquet` rows, non-truncated, IRSA-present nights) → **1.022
survivors/image** overall; fid 1: 805,919/1,106,751 = **0.728**; fid 2:
1,657,779/1,303,657 = **1.272**. (Unexplained-only rate: 218,068/2,410,408
= 0.0905/image overall.)

Remaining open items: union-vs-drb-preferred C3 decision (above); CDS XMatch
still unverifiable live (now optional/dossier-only, so no longer blocking);
fink_rb tracklet labelling ran over all 188 nights in ~15 s total
(6 workers) — the earlier runtime blow-up was specific to the C1 pool on
large exposures and does not affect the production pool.
