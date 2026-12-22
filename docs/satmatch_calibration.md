# Satellite matching: TLE store, matcher, and calibration

Implements preregistration.md section 6. Code: `src/tle_store.py`,
`src/satmatch.py`, tests `src/test_satmatch.py`, calibration driver
`src/calibrate_satmatch.py`. All numbers below were measured on the server
(`ubuntu-shared`) on 2026-12-22, tuning nights only (`blind.is_tuning`);
no main-sample candidate data was touched.

## Headline calibration numbers

Positive set: Fink glint tracklets (`/api/v1/tracklet`, `date=` per night,
columns `ra,dec,jd,tracklet`) for the 72 tuning nights
2019-11-01…2021-07-25 (the range covered by the 2019/2020 yearly TLE
bundles plus gp_history downloads then available). 46 of those nights had
tracklets; **506 tracklets, 6,274 flashes** in total.

- Tracklets with a catalogued object within 0.5° (best-object median
  $d_x+d_a<0.5°$): **328 / 506 (65%)**.
- **$d_{x,90} = 0.01688° = 60.8″, $d_{a,90}=0$** (marginal 90th percentiles
  over that set; see per-class breakdown — the single global number is
  dominated by the LEO tail).
- Joint match rate at those thresholds: **295/328 = 89.9%** (by construction
  ≈90%).
- False-match rate at those thresholds under ±1 h / ±2 h time shifts:
  **3 / 1,144 tracklet-shifts = 0.26%** (per shift 0.33%, 0.36%, 0%,
  0.36%; per-class rates ≤1.2%, denominators 60–133 per cell).

| class (altitude) | n within 0.5° | $d_x$ median | $d_x$ p90 | recall at global (60.8″, 0) | matched count |
|---|---|---|---|---|---|
| GEO (≥35,000 km) | 235 | 3.0″ | 7.5″ | 99.1% | 233 |
| MEO (2,000–35,000 km) | 60 | 13.7″ | 47.6″ | 91.7% | 55 |
| LEO (<2,000 km) | 33 | 405″ | 1,526″ | 21.2% | 7 |

$d_a$ is 0 for >90% of tracklets in every class (median over flashes;
flashes lie inside the exposure segment). Matched-object altitudes:
quantiles 10/50/90% = 21,309 / 35,974 / 36,177 km. Matched TLE ages:
median 0.75 d, p90 1.28 d, p99 3.31 d.

**The global threshold is a poor fit for LEO.** GEO matches are tight
(p90 7.5″) and MEO reasonable (47.6″), but LEO tracklets show a roughly
constant cross-track offset of hundreds of arcsec (median 405″; worst
within-0.5° cases: NORAD 35918, 34859, 18728, 13499, 12150 at
$d_x$ = 0.41–0.50°, ages 0.5–1.1 d). This is TLE/track geometry, not a
matcher bug (synthetic and skyfield tests below pass; GEO/MEO are tight):
a km-level along-track/cross-track TLE error at LEO ranges (500–1,500 km)
subtends arcminutes, and the predicted 30 s topocentric segment is
displaced/rotated relative to the true apparent path. Using the global
60.8″ cut would label only ~21% of catalogued LEO glints as "satellite"
and leave the rest in the unexplained pool.

### Proposed preregistration amendment (parent decision, not applied)

Per-altitude-class thresholds from the same quantiles: GEO $d_x$=7.5″,
MEO $d_x$=47.6″, LEO $d_x$=1,526″ (0.42°), $d_a$=0 for all. The LEO value
is so loose that its false-match rate must be re-measured at that
threshold before adoption (the shift test above used the global cut);
expect it to rise from ~0.3% substantially. Alternative: keep the global
cut for the confirmatory statistic and report a per-class-threshold
sensitivity analysis. Either way this needs a section-11 amendment
before the main sample is opened.

Two further caveats on $d_a=0$:

1. Calibration is at tracklet level (median $d_a$ over flashes). For the
   science pipeline the cut applies per flash; a true match whose TLE
   along-track error pushes the segment off the flash gets $d_a>0$ even
   when the tracklet median is 0. Per-flash quantiles were not saved;
   recomputing them is a ~10 min server rerun if the parent wants them.
2. $d_a=0$ exactly is a measure-zero cut; downstream code should use
   $d_a \le$ small epsilon in floating point (match code compares
   `dx <= dx90 and da <= da90`).

### Failure cases

- 109/506 tracklets: no catalogued object within the 1° pre-selection for
  a majority of flashes (mode = none). Uncatalogued/debris glints or
  objects with TLE age >14 d are the expected population here.
- 69/506: a mode object exists but its median $d_x+d_a\ge0.5°$ (dominated
  by LEO geometry above; one 114-flash and one 99-flash tracklet are in
  this group — possible mixed/multi-object trains).
- Within the 0.5° set, the top-10% $d_x$ tail is almost entirely LEO.

## TLE store (`src/tle_store.py`)

Design: one Parquet snapshot per UTC day
(`snapshot_YYYYMMDD.parquet`: `norad_id` int32 Alpha-5-decoded, `epoch_jd`,
`line1`, `line2`) holding the latest TLE per object with epoch < next
00:00 UTC. Query `asof(t)` merges day−1 and day snapshots (day rows only
if epoch ≤ t) and filters age ≤14 d, giving exactly "last epoch ≤ t,
age ≤14 d" for every object, including decayed objects dropping out.

Key measured facts about the sources: the yearly bundles are **not**
epoch-sorted (≈50% of consecutive pairs decrease; max drop 1,569 d) and
gp_history windows are object-sorted, so the build is order-robust:
phase 1 streams all sources once into 30-day on-disk buckets
(epoch ∈ [start−14 d, end+1 d)), phase 2 sweeps each bucket in epoch
order into the carry-forward dict, emitting snapshots at day boundaries.
Stray trailing backslash on line 1 is stripped; Alpha-5 ids decode via
sgp4's own `alpha5.from_alpha5`. Existing snapshots are skipped on
re-runs (resumable).

Validation: on a 2021-05-30…06-02 smoke build, `asof` reproduced a
brute-force scan of the gp_history files exactly (21,822 objects,
0 missing/wrong/extra).

Calibration-range build (2019-11-01…2021-07-25, into
`server:~/et-study/palomar-now/data/tle_snapshots/`): 633 day snapshots,
1.3 GB, 21.59M TLE pairs in range of 28.01M seen, 6m54s nice'd
single-core. Snapshot ≈2.1 MB/day at ~22k objects.

Full build (parent to run in tmux; covers all sources present at run
time, resumable):

```
nice -n 15 ionice -c3 .venv/bin/python -m tle_store build \
    --tle-dir data/tle --out data/tle_snapshots \
    --start 2018-06-01 --end <last gp_history week end>
```

`--start` should precede the first science night by ≥1 day (asof needs
the previous day's snapshot). Expect ~2 GB/yr of snapshots; a full
2018–2026 build is roughly an hour of streaming at the measured rate
(~28M pairs / 7 min for the calibration range, dominated by zip
decompression + Python parsing).

## Matcher (`src/satmatch.py`)

For one exposure [jd, jd+exptime] at Palomar (33.3563 N, −116.8650 E,
1712 m): propagate all objects with `SatrecArray` at start/mid/end;
TEME→GCRS via a per-time rotation matrix extracted from astropy's
transform (pure rotation, verified orthonormal to machine precision;
GCRS Cartesian axes are ICRS-aligned, astropy/skyfield convention, so
directions are in the catalog frame of the ZTF alert RA/Dec); one
light-time retardation step $r - v\cdot\mathrm{range}/c$; pre-select
objects passing within 1° of a flash (great-circle segment distance to
the start–mid–end polyline); per flash report best object by
$d_x+d_a$ with `norad_id, d_x_deg, d_a_deg, range_km, tle_age_days,
altitude_km`. Times are UTC JD throughout (TLE epoch and query in the
same scale; TT−UTC cancels in the propagation interval, verified
against skyfield).

Measured runtime on the server (21.8k-object snapshot, 2021-06):
SatrecArray build 0.68 s per snapshot day (cached per day by
`ExposureMatcher`); matching **0.09 s for a 1-flash exposure, 0.33 s for
20 flashes** (≈0.1–0.15 s per typical few-flash exposure at 30k objects,
inside the 0.2 s target; dominated by the 3×N SGP4 propagation).

Tests (`pytest src/test_satmatch.py`, 7 tests, ~1–2.5 s):
ISS TLE vs skyfield topocentric RA/Dec **<10″** (and range <1 km);
synthetic flash on the propagated track matches with $d_x<1″$;
2 h time-shifted flash does not match; segment geometry; epoch/Alpha-5
parsing; backslash handling; unsorted-input snapshot build + resumability.

## Reproducing the calibration

```
# server, after tle_store build for the range:
nice -n 15 ionice -c3 .venv/bin/python src/calibrate_satmatch.py \
    --store data/tle_snapshots --out results/satmatch_calibration \
    --fink-cache data/fink_tracklets --start 2019-11-01 --end 2021-07-25
```

Writes `tracklets.csv`, `false_shifts.csv`, `summary.json` in `--out`
(present on the server). `--skip-main` reuses an existing
`tracklets.csv` and reruns only the time-shift false-match measurement.
Runtime measured: ~15 min main pass + ~4 min per shift, single core,
nice'd. Fink responses are cached per night under `--fink-cache`
(empty nights cached as empty tables).

Environment note: `pytest` was installed into the server `.venv`
(`uv pip install --python .venv/bin/python pytest`, pytest 9.2.0) to run
the test suite there; nothing else was installed. No packages were
installed on the PC venv.
