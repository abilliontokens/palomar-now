# Control check on tuning nights (shadow test, before the freeze)

Evidence for three decisions the parent must freeze in Amendment 2:
whether ecliptic-latitude bands join the strata, whether the primary
sample excludes the asteroid/star groups, and what each control should
be *expected* to do. All numbers are on **tuning nights only**
(`blind.is_tuning`), primary nights = non-truncated, IRSA metadata
present, `pids.parquet` present. Snapshot: **195 primary tuning nights
(2018-06-01 … 2025-05-11)**, 8,585,463 oneoff rows in, **2,985,978
C1–C7 survivors** over **3,004,114 images** (0.994 survivors/image).
Night bootstrap 10,000 reps. Full machine-readable tables:
`results/tuning_shadow_shadow.csv` (93 rows: 7 groups × 9 regions base
strata + ecliptic-band variant), `results/tuning_shadow_summary.json`,
`results/tuning_shadow_cutflow.csv`. Runner: `src/run_shadow_test.py`
(see "Re-running" at the end).

Groups (survivors used): all 2,985,978; asteroid 2,716,151 (91.0%);
unexplained 243,632 (8.2%); star 15,312 (0.51%); train 10,883 (0.36%);
excl_ast_star (survivors minus asteroid/star) 254,515. Control:
`sample_all` = all 349,715 used rows of the 1% `sample.parquet` (no
cuts; 59 rows had no coverage image). The satellite group is **not**
labelled yet (no `satellite_match` column exists), so satellite glints
currently sit in unexplained/asteroid — see caveats.

Strata variants: `base` = preregistered fid × 0.5-mag maglimit bin ×
|b| band × year (579 strata); `eclband` adds ecliptic-latitude band of
the image centre, |β| <10°, 10–30°, >30° (`coverage.ecliptic_lat_deg`).

## R = O/E in the primary region and DFS (base strata)

| group | region | N | O | E | R | 95% CI | p |
|---|---|---:|---:|---:|---:|---|---:|
| all | umbra 42,164 | 2,985,978 | 148,858 | 30,691.5 | **4.850** | [4.114, 5.189] | <0.0001 |
| all | DFS | 2,985,978 | 89,657 | 17,747.7 | **5.052** | [4.234, 5.447] | <0.0001 |
| asteroid | umbra | 2,716,151 | 146,116 | 29,145.5 | **5.013** | [4.228, 5.360] | <0.0001 |
| asteroid | DFS | 2,716,151 | 88,035 | 16,853.8 | **5.223** | [4.348, 5.653] | <0.0001 |
| star | umbra | 15,312 | 93 | 75.2 | 1.236 | [0.932, 1.668] | 0.144 |
| star | DFS | 15,312 | 53 | 42.3 | 1.253 | [0.936, 1.677] | 0.115 |
| train | umbra | 10,883 | 0 | 108.9 | **0.000** | [0, 0] | <0.0001 |
| train | DFS | 10,883 | 0 | 63.6 | **0.000** | [0, 0] | <0.0001 |
| unexplained | umbra | 243,632 | 2,649 | 1,361.9 | **1.945** | [1.499, 2.489] | <0.0001 |
| unexplained | DFS | 243,632 | 1,569 | 788.1 | **1.991** | [1.480, 2.639] | <0.0001 |
| excl_ast_star | umbra | 254,515 | 2,649 | 1,470.7 | 1.801 | [1.373, 2.298] | <0.0001 |
| excl_ast_star | DFS | 254,515 | 1,569 | 851.7 | 1.842 | [1.361, 2.420] | <0.0001 |
| sample_all | umbra | 349,715 | 4,985 | 3,251.7 | 1.533 | [1.332, 1.784] | <0.0001 |
| sample_all | DFS | 349,715 | 2,836 | 1,897.5 | 1.495 | [1.304, 1.738] | <0.0001 |

Radius dependence (base strata, umbra at 8,371 / 16,371 / 26,371 km):
asteroid R = 1.767 [1.614, 1.833] / 3.254 [2.846, 3.373] / 4.227
[3.610, 4.458]; unexplained 1.069 [0.984, 1.151] / 1.420 [1.192, 1.705]
/ 1.687 [1.354, 2.094]; star 1.018 / 0.970 / 1.136 (all CIs contain 1);
train 0.551 / 0.282 / 0.184; sample_all 1.076 / 1.214 / 1.371. The
excess grows toward the GEO radius / anti-solar point, as expected for
an ecliptic/opposition population, not for a shadow effect (which
would be a deficit, strongest in the DFS).

## Placebos (±30° ecliptic longitude), base strata

| group | p30 umbra | m30 umbra | p30 DFS | m30 DFS |
|---|---:|---:|---:|---:|
| all | 3.977 [3.409, 4.190] | 3.574 [3.122, 3.697] | 4.136 [3.522, 4.389] | 3.625 [3.130, 3.781] |
| asteroid | 4.166 [3.539, 4.411] | 3.688 [3.204, 3.836] | 4.334 [3.648, 4.619] | 3.740 [3.222, 3.912] |
| star | 0.815 [0.659, 1.002] | 1.027 [0.721, 1.530] | 0.808 [0.583, 1.133] | 1.053 [0.736, 1.595] |
| train | 1.172 [0.431, 2.192] | 0.553 [0.197, 1.013] | 0.983 [0.308, 1.764] | 0.058 [0, 0.196] |
| unexplained | 1.136 [0.905, 1.382] | 1.389 [0.954, 1.928] | 1.171 [0.911, 1.461] | 1.407 [0.908, 2.025] |
| excl_ast_star | 1.138 [0.913, 1.381] | 1.326 [0.930, 1.828] | 1.162 [0.907, 1.436] | 1.306 [0.845, 1.881] |
| sample_all | 1.572 [1.370, 1.766] | 1.354 [1.212, 1.503] | 1.590 [1.383, 1.784] | 1.367 [1.204, 1.538] |

Under base strata the asteroid and sample placebos fail "contains 1"
by a wide margin — they sit on the ecliptic too, so the preregistered
strata (Galactic latitude) cannot absorb an ecliptic-concentrated
population wherever the circle is placed along the ecliptic.

## Adding ecliptic-latitude bands to the strata

| group | region | R base | R eclband | R eclband placebos (p30, m30) |
|---|---|---:|---:|---|
| asteroid | umbra | 5.013 [4.228, 5.360] | **1.681** [1.526, 1.742] | 1.317 [1.238, 1.365], 1.300 [1.223, 1.337] |
| asteroid | DFS | 5.223 [4.348, 5.653] | **1.686** [1.522, 1.752] | 1.320 [1.233, 1.374], 1.280 [1.192, 1.326] |
| unexplained | umbra | 1.945 [1.499, 2.489] | **1.637** [1.239, 1.947] | 0.972 [0.696, 1.203], 1.060 [0.710, 1.571] |
| unexplained | DFS | 1.991 [1.480, 2.639] | **1.678** [1.234, 2.025] | 0.991 [0.682, 1.254], 1.051 [0.655, 1.651] |
| excl_ast_star | umbra | 1.801 | 1.496 [1.137, 1.788] | 0.966, 1.005 |
| excl_ast_star | DFS | 1.842 | 1.530 [1.129, 1.856] | 0.974, 0.970 |
| sample_all | umbra | 1.533 | 1.208 [1.099, 1.311] | 1.172, 1.021 |
| sample_all | DFS | 1.495 | 1.166 [1.049, 1.264] | 1.167, 1.015 |
| all | umbra | 4.850 | 1.677 [1.525, 1.737] | 1.308, 1.293 |

Why it moves: image-area shares by ecliptic band are 18.4% / 33.3% /
48.3% (|β| <10 / 10–30 / >30°), but asteroid flashes fall 69.5% /
28.5% / 1.9% in those bands. Base strata price every flash at the
Galactic-band rate; eclband strata price ecliptic flashes at the
ecliptic rate, removing ~85% of the asteroid umbra excess
(R 5.01 → 1.68) and ~55% of the unexplained excess in E terms
(E 1,362 → 1,618, R 1.95 → 1.64).

What eclband does **not** remove is the opposition-longitude boost:
inside the |β|<10° band, asteroid density still peaks at the
anti-solar longitude (they brighten at opposition and the survey
points there). Hence asteroid eclband placebos (±30° away, still near
the ecliptic) sit at R ≈ 1.28–1.32 while the umbra sits at 1.68 — an
opposition factor of ≈1.68/1.30 ≈ **1.29**. For unexplained the
placebos land on 1.00 (0.97–1.06, all CIs contain 1) while the umbra
stays at 1.64–1.68. The unexplained umbra/DFS excess is therefore
*opposition-specific* and numerically equal to the known-asteroid
excess under the same strata (1.637 vs 1.681, ratio 0.97): the
unexplained group behaves exactly like an uncatalogued asteroid
population in the shadow, not like a uniform population. (SkyBoT
checking of survivors is not yet in the labelling, and `ssdistnr`
misses uncatalogued objects by construction, so some of this is
expected contamination; the eclband+placebo pattern is the evidence
that it is SSO-like, not shadow-like.)

## Recommendations for the freeze amendment

**(a) Add ecliptic-latitude bands to the strata: yes.**
Without them the asteroid control reads R = 5.01 [4.23, 5.36] and even
its placebos read 3.7–4.3 — the control fails everywhere and the
preregistered "contains 1" expectation is meaningless. With them,
asteroid placebos drop to 1.28–1.32 and unexplained/sample placebos
to ≈1.0. Cost: strata count triples (≈579 → ≈1,700 populated), still
tiny against 2.99M flashes. Recommended frozen strata:
filter × magbin × gal_band × ecl_band × year.

**(b) Exclude asteroid and star groups from the primary sample: yes
(exclude asteroid; star is immaterial but exclude for cleanliness).**
Asteroids are 91.0% of survivors with R = 5.01 (base) / 1.68
(eclband) in the umbra; kept in, they dominate "all" (R = 4.85 base)
and push the primary test toward excess, masking any deficit.
Stars (0.51%, R = 1.24 [0.93, 1.67], all radii/placebos contain 1)
would do no harm numerically, but they are a known-cause group and
the original candidate definition already excluded them. Train
should also stay out (it is a labelled known-cause group with
R = 0 in the umbra, E = 108.9 expected, O = 0): the recommended
primary Q2 sample is therefore **unexplained only**, with
excl_ast_star (train+unexplained, R_eclband = 1.496 vs unexplained
1.637 — the train residue moves R by only −0.14) reported as a
sensitivity. Note the satellite group must join the excluded set
once satellite labelling lands; today its flashes inflate
unexplained (caveat below).

**(c) Expected control behaviour to write into the frozen
preregistration** (replacing the section-8 "contains 1" rows for
asteroid/sample; measured on tuning nights):

| control | expected behaviour (eclband strata) | measured |
|---|---|---|
| asteroid | R > 1 in umbra/DFS (opposition excess ≈1.3× over its own ±30° placebos, which sit at ≈1.3); never interpret R≈1.7 as a method failure | umbra 1.681, placebos 1.28–1.32 |
| unexplained (primary sample) | R ≈ 1.6–1.7 in umbra/DFS from uncatalogued-SSO opposition boost, placebos ≈1.0; a *deficit* claim requires R significantly **below the asteroid-calibrated opposition level**, or the excess must be modelled as SSO contamination before Q2/Q3 | umbra 1.637, DFS 1.678, placebos 0.97–1.06 |
| star | 95% CI contains 1 in umbra, DFS, radii, placebos | all contain 1 (base strata) |
| train | R ≈ 0 in GEO umbra/DFS (O = 0 vs E = 109/64); R < 1 at lower radii (0.55 @ 8,371 km); placebos ≈1 (one exception below) | as stated |
| 1% sample_all | R > 1 under base strata (≈1.5, asteroid content); under eclband ≈1.2 umbra, ≈1.0–1.17 placebos — "contains 1" only holds for placebos, not the umbra | as stated |
| placebos | unexplained/excl_ast_star ≈1.0 under eclband; asteroid ≈1.3 (shared ecliptic-band residual) | as stated |
## Power with the measured survivor rate

`src/power_tests.py` was re-run (aggregated mode, 20 sims/deficit,
1,000 bootstrap reps, region umbra_42164) with the measured
**unexplained survivor rate 0.0811 flashes/image** (243,632 /
3,004,114, via the new `--flash-rate-per-image` option, which rescales
the loose-oneoff stratum rates to the survivor rate) and
`--full-images 47,760,000` (3,100 nights × the measured 15,406
images/night ≈ 47.6M projected; replicate factor 14 over the
3,400,636-image tuning set power_tests loads itself). Outputs:
`results/power_survivor.csv`, `results/power_survivor.summary.json`.

| planted deficit d | 0 | 0.02 | 0.05 | 0.10 | 0.20 | 0.50 |
|---|---:|---:|---:|---:|---:|---:|
| power (p<0.0027), 20 sims | 0.00 | 0.90 | 1.00 | 1.00 | 1.00 | 1.00 |
| mean R | 0.999 | 0.982 | 0.956 | 0.913 | 0.824 | 0.540 |

Null σ_R (full sample) = 0.0029, giving the analytic
smallest detectable deficit at 80% power and the 3σ threshold,
d80 = (3.0 + 0.842)·σ_R ≈ **0.011 (1.1%)**, and ≈1.0 analytic power
already at d = 0.02. Expected full-sample yield at this rate:
3.86M flashes, ≈55,100 in the umbra.

**Caveat the parent should quote alongside:** the power_tests Poisson
model has no night-to-night rate heterogeneity, but the real tuning
bootstrap is far wider than Poisson (unexplained eclband umbra:
σ_R ≈ 0.18 from the CI [1.239, 1.947], vs 1/√E ≈ 0.025 Poisson),
because which nights point near opposition dominates R. Scaling the
empirical σ_R by √(195/3100) gives σ_R ≈ 0.045 at full size and
d80 ≈ **0.17** (≈0.24 under base strata). The honest planning number
is therefore "1% under ideal Poisson conditions, ≈15–25% given the
observed night heterogeneity" — and any real deficit must in addition
be judged against the ≈1.64 opposition baseline of the unexplained
group (section above), not against R = 1.

One placebo anomaly to note, not chase: train placebo_m30_dfs reads
R = 0.058 [0, 0.196] (O = 4, E = 68.6). Trains are exposure-grouped
(glints on one great circle in one exposure), so night-bootstrap CIs
for this group are driven by a handful of exposures; the other three
train placebos contain 1. Flagged here so it is not rediscovered as a
surprise at freeze time.


## Caveats

- **C2 isolation is tuning-nights-only** (neighbours on main-sample
  nights are not counted), so survivor counts/rates are slightly
  optimistic versus the frozen full-survey run. This affects all
  groups similarly and does not change the ecliptic/opposition
  conclusions, which are internal comparisons.
- **Satellite labelling does not exist yet.** Unexplained therefore
  still contains catalogued-satellite glints. GEO glints cannot occur
  in the umbra (train control: O = 0), but LEO/MEO glints at lower
  radii can, and they are ecliptic-concentrated too — part of the
  unexplained radius trend (R = 1.07 @ 8,371 km rising to 1.64 @
  42,164 km under eclband for the umbra) may be satellite, not SSO.
  Re-run this table once `satellite_match` labelling lands.
- **Asteroid label = `ssdistnr` ≤ 10″ only**; the preregistered
  SkyBoT-on-survivors pass is not implemented. Some "unexplained"
  opposition excess is expected to shrink once SkyBoT is applied.
- Snapshot is a moving target while downloads run: 195 nights here
  vs 157 primary nights in `docs/tuning_notes.md` (IRSA files keep
  arriving). Re-running the runner after downloads finish supersedes
  these numbers; the qualitative pattern (eclband moves, opposition
  residual, train O = 0) was stable across the 168-night and
  195-night snapshots.
- Night for strata/bootstrap is the IRSA `obsjd` night inherited via
  `pid` (flashes inherit their image's stratum), per
  `shadow_stat.attach_flash_strata`.

## Re-running

Tuning nights (current, refuses main-sample nights):

```
nice -n 15 ionice -c3 .venv/bin/python src/run_shadow_test.py \
    --root . --tag tuning_shadow --n-boot 10000 \
    --coverage-cache results/coverage_tuning_shadow.parquet
```

Main sample (only after the section-11 freeze amendment; identical
code, `--open-main` lifts the blind refusal):

```
nice -n 15 ionice -c3 .venv/bin/python src/run_shadow_test.py \
    --root . --tag main_shadow --open-main --n-boot 10000 \
    --coverage-cache results/coverage_main_shadow.parquet
```

Outputs: `results/<tag>_shadow.csv`, `results/<tag>_cutflow.csv`,
`results/<tag>_summary.json`. The coverage cache must be rebuilt
(`--rebuild-coverage`) whenever the night set changes.
