# Satellite matching: TLE store, matcher, and calibration

Implements preregistration.md section 6. Code: `src/tle_store.py`,
`src/satmatch.py`, tests `src/test_satmatch.py`, calibration driver
`src/calibrate_satmatch.py`. All numbers measured on the server
(`ubuntu-shared`) 2026-12-22, tuning nights only (`blind.is_tuning`);
no main-sample candidate data was touched.

> This revision supersedes the first calibration pass (global
> $d_{x,90}=60.8″$). Two bugs found in follow-up investigation are fixed
> and regression-tested: (1) SGP4-failed (NaN) track points scored
> $d_x=0$ instead of NaN; (2) tracklet best objects were chosen by
> per-flash argmin + mode voting, replaced by joint selection
> (argmin of median $d_x+d_a$ over the tracklet's flashes). Reported
> numbers below are per-flash, per altitude class, from the fixed code.

## Headline numbers

Positive set: Fink glint tracklets (`/api/v1/tracklet`) for the 72 tuning
nights 2019-11-01…2021-07-25; 46 nights had tracklets; **506 tracklets,
6,274 flashes**. Tracklets with a catalogued object within 0.5° (joint
best object, median $d_x+d_a<0.5°$): **328** (GEO 235, MEO 60, LEO 33).
Of those, **299 are "secure"** (median $d_x+d_a<0.05°$; GEO 233, MEO 56,
LEO 10) — see the LEO investigation below for why the secure subset is
the right calibration base.

Per-flash quantiles over the literal 0.5° set, and over the secure subset
(arcsec; $d_a$ p50/p90 are 0 in every class — ≥90% of flashes lie inside
the exposure segment):

| set | class | $d_x$ p50 | $d_x$ p90 | $d_x$ p99 | $d_a$ p99 |
|---|---|---|---|---|---|
| literal | GEO | 3.2″ | 7.7″ | 12.7″ | 55″ |
| literal | MEO | 14.0″ | 50.0″ | 798″ | 1,063″ |
| literal | LEO | 394″ | 1,807″ | 4,500″ | 75″ |
| secure | GEO | 3.2″ | 7.6″ | 10.7″ | 49″ |
| secure | MEO | 13.4″ | 31.8″ | 65.4″ | 82″ |
| secure | LEO | 30.4″ | 88.1″ | 93.4″ | 580″ |

**Recommended per-class thresholds** (secure-set per-flash p90):
GEO $d_x=7.6″$, MEO $d_x=31.8″$, LEO $d_x=88.1″$; $d_a=0$ in all classes
(p90). $d_a$ tolerance sensitivity (same $d_x$ cuts, secure set):

| $d_a$ cut | completeness per-flash GEO/MEO/LEO | completeness tracklet GEO/MEO/LEO | false tracklet-level (pooled) | false per-flash (pooled) |
|---|---|---|---|---|
| 0 | 82.1% / 84.0% / 88.9% | 213/233, 51/56, 9/10 | 2/2,024 = 0.10% (LEO 2/829; MEO/GEO 0) | 121/12,763 = 0.95% (LEO 116/5,510 = 2.11%; MEO 4/3,045; GEO 1/4,208) |
| p99: GEO 49″, MEO 82″, LEO 580″ | 89.0% / 89.5% / 89.8% | 213/233, 51/56, 9/10 (unchanged) | 2/2,024 = 0.10% (identical) | 122/12,763 = 0.96% (LEO 117/5,510) |

So relaxing $d_a$ from 0 to the per-class p99 buys ~5–7 points of
per-flash completeness for GEO/MEO (tracklet completeness unchanged,
since tracklet medians of $d_a$ are already ≤ p99 whenever $d_x$
passes) at no measurable false-match cost (+1 LEO flash in 12,763).
Recommend adopting $d_x$ = secure p90 with $d_a$ = secure p99
(GEO 49″, MEO 82″, LEO 580″) rather than the fragile $d_a=0$.
Matched TLE ages (secure): median 0.75 d, p90 1.26 d, p99 3.28 d.

False-match rates at the literal thresholds (LEO $d_x$ p90 = 1,807″):
10.8% (LEO 23–31% per shift), per-flash 20.7% (LEO 42–55%) — the literal
LEO threshold is unusable and should not be adopted.

## LEO investigation (why secure ≠ literal)

The 33 literal LEO tracklets split cleanly in two: 10 with best-object
median $d_x$ of 5–93″, then a gap, then 23 with 207–1,796″. The median
(405″) sits in the second group. Checks on the 10 worst (all segment-based,
30 s exposure from the alert jd):

- **Decomposition**: synthetic tests recover a planted 0.1° perpendicular
  offset as $d_x$ with $d_a\approx0$, and a 2° beyond-end flash as
  $d_a=2°$, $d_x\approx0$. Correct.
- **Track span / exposure times**: every flash in a tracklet shares one
  jd (exposure start); matched tracklets have $d_a=0$ for ≥90% of flashes
  in [jd, jd+30 s], and fine timing scans (±120 s) minimise at 0 s, not
  ±15/±69 s. jd/exptime interpretation is correct.
- **Light-time**: applied as $r - v\cdot\mathrm{range}/c$ (≈5″ effect at
  LEO ranges; sign/size verified against skyfield geometry below).
  Not a 400″ effect.
- **UTC vs TT/UT1 in SGP4 input**: skyfield topocentric comparison passes
  at both far geometry (9,693 km, <10″) and overhead LEO geometry
  (499 km closest approach, **2.8″**). A 69 s TT−UTC error would be
  degrees at LEO range and is excluded; timing scans above agree.
- **Wrong-object / pre-selection**: joint-best selection (median over
  flashes) gives the same objects as the old mode vote for the worst
  cases. A global segment-based scan over all objects at time shifts
  −120…+120 s (90-day-age snapshot, ~20k objects) finds no object within
  ~800″ median for the worst tracklets (one spurious 245″ coincidence at
  −30 s). SGP4-error objects (9–17 per snapshot) were also checked with
  raw unmasked positions: no match. Fine (1 s) vs coarse (3-point) tracks
  agree to ≤33″ chord sagitta — not the polyline.
- **Conclusion**: the worst LEO "matches" are not catalogued objects at
  all (uncatalogued debris/objects without usable TLEs in the window);
  their nearest catalogued track is 0.1–0.5° away by chance in a dense
  LEO population. They contaminate the literal 0.5° have-set. The secure
  cut (median <0.05° = 180″) lands in the bimodal gap (93″→207″).
  Preregistration section 6's "any object within 0.5°" set should be
  amended accordingly (parent decision); the secure thresholds above are
  the proposed replacement.

Bugs fixed during this investigation (regression tests added):
SGP4-failure NaNs scored $d_x=0$ (plane-normal fallback) — now NaN
propagates and failed objects are masked wholesale; tracklet object
selection by per-flash mode voting — replaced by joint median selection
(per-flash winners are meaningless for fast LEO: many spurious long
tracks pass exactly through any single flash).
Calibration also originally cached one TLE set per calendar day; it now
keys the matcher by exact mid-exposure time (preregistration section 6:
last epoch *before mid-exposure*). Re-running with that fix changed
quantiles by ≤0.3 points and false counts by ≤1 flash; thresholds here
are from the as-of-correct rerun (hence e.g. MEO secure $d_a$ p99 = 82″,
not the 118″ of the day-cached pass).

## TLE store (`src/tle_store.py`)

One Parquet snapshot per UTC day (`norad_id` Alpha-5-decoded, `epoch_jd`,
`line1`, `line2`) = latest TLE per object with epoch < next 00:00 UTC.
`asof(t)` merges day−1/day snapshots (day rows only if epoch ≤ t) and
filters age ≤14 d. The build is order-robust (yearly bundles are not
epoch-sorted; gp_history is object-sorted): stream once into 30-day
on-disk buckets, sweep each in epoch order; resumable (existing
snapshots skipped); stray trailing backslash stripped.

Calibration-range build already on the server
(`data/tle_snapshots/`, 2019-11-01…2021-07-25): 633 days, 1.3 GB,
21.59M pairs in range, 6m54s nice'd. `asof` verified exact vs brute
force (21,822 objects, 0 mismatches) on a 2021-06 subset.

Full build (parent, tmux; resumable):

```
nice -n 15 ionice -c3 .venv/bin/python -m tle_store build \
    --tle-dir data/tle --out data/tle_snapshots \
    --start 2018-06-01 --end <last gp_history week end>
```

## Matcher (`src/satmatch.py`)

`SatrecArray` at start/mid/end; TEME→GCRS rotation matrices from astropy
(GCRS Cartesian axes are ICRS-aligned); light-time retardation;
great-circle $d_x$/$d_a$ vs the track polyline (`polyline_distances`
for finely sampled tracks). Per-flash best match minimises $d_x+d_a$
among objects within 1° (note: for single LEO flashes many objects
score $d_x\approx0$; the $d_x$ threshold does the work, and the
per-flash false rate above quantifies it). Runtime on server
(21.8k objects): SatrecArray build 0.68 s/day (cached), match 0.09 s
(1 flash) / 0.33 s (20 flashes). Tests: 9 tests in
`src/test_satmatch.py`, all pass (PC + server), incl. skyfield <10″,
synthetic $d_x<1″$, fine-track offset decomposition, NaN regression.

## Reproducing

```
nice -n 15 ionice -c3 .venv/bin/python src/calibrate_satmatch.py \
    --store data/tle_snapshots --out results/satmatch_calibration \
    --fink-cache data/fink_tracklets --start 2019-11-01 --end 2021-07-25
```

Writes `tracklets.csv`, `perflash.csv` (per-flash $d_x/d_a$ to the joint
best object), `false_shifts.csv` (tracklet- and per-flash-level false
rates at both literal and secure threshold sets), `summary.json`.
Full run ≈35 min single-core nice'd (main ~5 min, shifts ~7 min each).
Present on server under `results/satmatch_calibration/`.

Environment: `pytest 9.2.0` was installed into the server `.venv`
only. Open items for the parent: adopt secure per-class thresholds via
section-11 amendment (incl. the $d_a$ p90=0 vs p99 choice); the literal
0.5° definition in section 6 needs the secure-set clarification.
