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

## Round 2 update: satellite labels and the asteroid‑template statistic

Satellite labelling (`src/run_satlabel.py`, Amendment‑1 thresholds per
altitude class, TLE ≤14 d as‑of mid‑exposure via the 12‑h‑block matcher
cache; a conservative object preselection in the matcher was verified
bit‑identical to `satmatch.match` on a 19k‑survivor night and is ~20×
faster) ran over **240 nights**: 33,752 matches among 4,204,895 labelled
survivors = **0.80% of survivors** (LEO 24,066 / 71.3%, MEO 3,913 /
11.6%, GEO 5,773 / 17.1%). In the round‑2 runner snapshot (254 nights,
240 with labels) the satellite group is 27,840 flashes = 0.61% of the
4,527,501 survivors (difference: train priority, fuller C2 pass).
Of the label‑file matches, 22,879 (67.8%) carry `ssdistnr` ≤10″
(asteroid‑like, mostly chance alignments on the ecliptic), 485 (1.4%)
are star‑like, and **10,388 (30.8%) were previously unexplained** —
i.e. satellite removal took ~3.4% of the unexplained pool (train‑priority
flashes excluded from this split).

Satellite R (base strata unless stated; the positive control is the
**GEO class at GEO radius**, since only GEO objects can be inside the
GEO shadow):

| group | umbra 42,164 | DFS | 8,371 | 16,371 | 26,371 | placebos (4) |
|---|---:|---:|---:|---:|---:|---|
| sat_GEO (N=2,009) | **0.438** [0.181, 0.801] | **0.124** [0, 0.333] | 0.779 | 0.543 | 0.648 | 0.65–0.95 |
| sat_MEO (N=2,341) | 2.171 | 2.095 | 1.231 | 1.689 | 2.143 | 1.87–2.23 |
| sat_LEO (N=23,490) | 3.034 | 3.070 | 1.451 | 2.201 | 2.629 | 2.40–2.98 |
| satellite all, eclband | 1.333 [1.180, 1.463] | 1.294 [1.119, 1.452] | — | — | — | 1.05–1.29 |

GEO behaves as preregistered (well below 1 in the umbra, ≈0 in the DFS
at its own altitude; O=2 vs E=16.2 in the DFS). LEO/MEO R>1 is also
expected: a LEO/MEO object along a GEO‑shadow sightline is at its own
low altitude, not in the GEO shadow, and these populations are
ecliptic‑concentrated. The preregistered "satellite group R well
below 1" expectation should therefore be applied to **sat_GEO only**.

With satellite labels, **unexplained now sits at R ≈ 1.0 everywhere**
(eclband: umbra 1.006 [0.732, 1.331], DFS 1.011 [0.723, 1.368], radii
base 1.019/1.120/1.159, placebos 1.004–1.026, all CIs contain 1), and
excl_ast_star likewise (1.023 umbra eclband). Honest attribution: only
~10.4k flashes left the unexplained pool via satellite labels, so the
disappearance of the round‑1 excess (1.64) is **not** satellite removal
alone — the round‑2 snapshot also adds 59 nights (now through
2026‑11‑30) and a fuller C2 pass. Do not quote "satellite labelling
fixed the excess" without that caveat.

Template statistic: D = R_target / R_asteroid‑template, where the
template is the known‑asteroid group reweighted per (fid × 0.5‑mag bin)
to the target's magnitude distribution — variant `magpsf` (bins of
`magpsf`) and variant `relmaglimit` (bins of `maglimit − magpsf`, the
depth below the image limit). All R under eclband strata; D's CI is a
joint night bootstrap (same resampled nights for numerator and
template, 2,000 reps; template weights fixed from the full tuning
sample). Full table: `results/tuning_shadow2_template.csv`.

R_asteroid by `magpsf` bin (umbra, eclband) **does depend on magnitude**:
fid 1 rises from ≈1.1–1.3 at mag 13–14.5 to a peak ≈2.0–2.1 at mag
16.5–17.5, then falls to 1.53 at mag 20; fid 2 peaks ≈2.15 at mag 16,
falls to 1.26 at mag 20. Bright asteroids show less opposition excess
than mid‑magnitude ones, so an unweighted asteroid template would be
biased for a target with a different magnitude mix.

| target | variant | umbra D | DFS D | radii D (8,371/16,371/26,371) | placebos D |
|---|---|---:|---:|---|---:|
| unexplained | magpsf | **0.658** [0.484, 0.892] | 0.668 [0.472, 0.912] | 0.822 / 0.721 / 0.682 | 0.83–0.85 |
| unexplained | relmaglimit | 0.625 [0.464, 0.844] | 0.633 [0.457, 0.876] | 0.805 / 0.699 / 0.654 | 0.827–0.839 |
| sample_all | magpsf | 0.689 [0.652, 0.763] | 0.674 | 0.804 / 0.690 / 0.686 | 0.85–0.91 |
| star | magpsf | 0.616 [0.506, 0.780] | 0.612 | 0.802 / 0.608 / 0.611 | 0.61–0.73 |

Read‑out: post‑satellite‑labelling, unexplained no longer tracks the
asteroid template — D ≈ 0.66 in the umbra/DFS (CI excludes 1), and
D ≈ 0.83 in the placebos (CIs contain 1). The two magnitude variants
agree to ~0.03, so the result is not an artefact of the binning choice.
Star (R≈1 by construction of its label) gives D≈0.62, sample_all
D≈0.69: any non‑asteroid population sits at D≈0.6–0.7 against this
template, because the template itself carries the ≈1.5 opposition
factor. **D's null baseline is therefore ≈0.66, not 1** — D is useful
as a *relative* deficit detector against that baseline, and the
round‑1 "unexplained excess = asteroid template" story no longer
holds in the round‑2 snapshot (partly the satellite labels, partly
snapshot/C2 changes, as above).

Power of D (`results/tuning_shadow2_template_power.csv`, 10 Monte‑Carlo
reps per point, 1,000‑rep joint bootstrap each): planting an in‑region
deficit (thinning a fraction f of in‑umbra unexplained flashes) or
injecting a zero‑in‑umbra glint population at fraction g both move D
linearly, meanD ≈ D₀·(1−f) resp. D₀·(1−g) with D₀≈0.66:

| f (deficit) | 0.05 | 0.10 | 0.20 | 0.30 | 0.40 | 0.50 |
|---|---:|---:|---:|---:|---:|---:|
| mean D (umbra) | 0.628 | 0.594 | 0.534 | 0.470 | 0.403 | 0.341 |
| g (glint injection) | 0.05 | 0.10 | 0.15 | 0.20 | 0.25 | 0.30 |
| mean D (umbra) | 0.627 | 0.596 | 0.565 | 0.532 | 0.500 | 0.469 |

Monte‑Carlo scatter across reps is tiny (sd_D 0.002–0.008); the
limiting uncertainty is the joint‑bootstrap width of D itself,
σ_D ≈ 0.104 (umbra, from the CI above). Two consequences the parent
should note:

1. The sims' naive "CI below 1" criterion fires at every f,g — because
   it already fires at f=g=0 (D₀=0.66 excludes 1). That criterion must
   **not** be used; detection is a shift **relative to D₀≈0.66**.
2. Smallest detectable *additional* deficit/glint fraction: ΔD ≳
   1.96·σ_D ⇒ f,g ≳ 1.96·0.104/0.66 ≈ **31%** on tuning nights (95%),
   ≈47% at the preregistered 3σ. Scaled to the full ~3,100‑night
   sample (σ ∝ 1/√nights, factor √(254/3100)≈0.29): σ_D≈0.030,
   smallest detectable glint fraction ≈ **9% (95%) / 14% (3σ)**.
   I.e. a glint population making up ≳10% of unexplained flashes
   (with zero in‑umbra rate) is detectable via D at full size; below
   ~5% it is not, on either statistic.

Updated expected‑control table (round‑2 snapshot, eclband strata
unless stated). Supersedes the round‑1 table where they differ —
notably unexplained and satellite rows:

| control | expected behaviour | measured (round 2) |
|---|---|---|
| sat_GEO (positive control) | R << 1 in umbra, ≈0 in DFS at GEO altitude | 0.438 [0.181, 0.801] / 0.124 [0, 0.333] |
| sat_LEO / sat_MEO | R > 1 (ecliptic concentration; not in GEO shadow) — no "contains 1" expectation | 3.03 / 2.17 (base, umbra) |
| asteroid | R ≈ 1.64 umbra eclband (opposition excess ≈1.3× placebos at ≈1.2–1.25) | 1.644 [1.522, 1.691] |
| unexplained (primary) | **R ≈ 1.0** in umbra/DFS/placebos under eclband (round‑1 excess not reproduced post‑labelling; see attribution caveat) | 1.006 / 1.011, placebos 1.00–1.03 |
| star | CI contains 1 | all contain 1 |
| train | R ≈ 0 in DFS, <1 at radii; placebos ≈1 (m30‑DFS anomaly persists: 0.201) | DFS 0.000, umbra 0.110 |
| sample_all | R > 1 umbra eclband (≈1.23), placebos ≈1.0–1.14 | as stated |
| D (template) | baseline D₀≈0.66 (non‑SSO populations); a glint deficit shifts D below D₀, detectable ≳10% glint fraction at full size | unexplained 0.658, star 0.616, sample 0.689 |

Recommendation changes vs round 1: (a) eclband strata — unchanged, yes.
(b) Primary sample excludes asteroid/star **and satellite (all classes)
and train** = unexplained only — unchanged in form, now implementable
as labelled. (c) The "unexplained R≈1.64 expected" line from round 1
should **not** be frozen: round‑2 unexplained is consistent with
R=1 under eclband, and D (not R alone) is the statistic that would
separate a residual SSO‑like opposition signal from a glint deficit.
Freeze D₀≈0.66 as the template baseline expectation, with the
attribution caveat that D₀ was measured after satellite labelling on
the 254‑night snapshot.
> **Superseded by the Attribution section below:** the pooled
> D₀≈0.66 baseline mixes eras whose unexplained behaviour differs
> (2026 deficit); do not freeze it. See Attribution conclusion.


## Attribution: why unexplained R fell from 1.64 (195 nights) to 1.01 (254 nights)

One factor at a time, ecliptic‑band strata, umbra 42,164 km unless
stated (DFS tracks the umbra throughout). Round‑1 set = the 195 nights
in `results/tuning_shadow_cutflow.csv`; "added" = the 60 primary
tuning nights downloaded since (2025‑05‑29 … 2026‑12‑07).
Attribution runs are `results/attr{A,B,C,D}_*.csv` via
`--only-groups unexplained --only-regions umbra_42164,dfs_42164`.

| run | nights | satellite labels | C2 neighbour set | R (eclband, umbra) | 95% CI |
|---|---|---|---|---:|---|
| round 1 (195) | 195 | none | 195 | 1.637 | [1.239, 1.947] |
| (a) round‑2 code, 195, no sat | 195 | no | 195 | **1.637** | [1.244, 1.958] |
| (b) (a) + satellite exclusion | 195 | yes | 195 | 1.691 | [1.281, 2.023] |
| (d) (b) + C2 over all 255 | 195 | yes | 255 | 1.692 | [1.281, 2.023] |
| (c) added nights alone, no sat | 60 | no | 60 | **0.538** | [0.341, 0.789] |
| final (255/256, pooled eclband) | 255 | yes | 255 | 1.007 | [0.736, 1.334] |

DFS: (a) 1.678, (b) 1.737, (d) 1.738, (c) 0.525, final 1.013. N/O/E
for (a): N=243,632, O=2,649, E=1,618.1 — identical to round 1.

- **(e) Code:** (a) reproduces round 1 exactly. `git diff 955169e..b2b3e1e`
  touches only `run_shadow_test.py` (additive: satlabel merge, magpsf
  passthrough, template section) and `shadow_stat.py` (additive
  `flash_weight=None` path + quotient bootstrap); `cuts.py`,
  `coverage.py`, `tracklets.py` unchanged. No unexplained‑definition,
  strata or coverage‑join change between rounds.
- **(b) Satellite exclusion:** ΔR = +0.054 (wrong direction): removing
  3,500 flashes from the 195‑night unexplained pool removes
  proportionally more E than O. Satellite labelling does **not**
  explain the fall.
- **(d) C2 completeness:** ΔR = +0.001 (18 flashes differ). Negligible.
- **(c) Night set:** everything. The 60 added nights alone sit at
  R=0.54 [0.34, 0.79]; pooled with the round‑1 nights they drag the
  combined estimate to ~1.0, because the added nights carry a large E
  (2,282 of the combined ~3,900) — their images spend much more time
  near the anti‑solar point (see per‑year anatomy below).

### Per‑year unexplained R (eclband strata)

Pooled estimator (runner `per_year_rows`, in
`tuning_shadow3_template.csv` kinds `unexplained_R_by_year` /
`unexplained_R_loyo`); within‑night estimator (night added to strata,
same flashes) shown alongside — it agrees on the year pattern.

| year | pooled R | 95% CI | within‑night R | 95% CI |
|---|---:|---|---:|---|
| 2018 | 2.594 | [0.00, 3.17] | 1.63 | [0.00, 1.86] |
| 2019 | 2.140 | [0.93, 3.20] | 1.46 | [1.32, 2.01] |
| 2020 | 2.207 | [1.48, 2.53] | 1.37 | [1.11, 1.66] |
| 2021 | 2.177 | [1.47, 2.72] | 1.55 | [1.15, 2.06] |
| 2022 | 1.330 | [0.82, 2.11] | 1.12 | [0.91, 1.31] |
| 2023 | 0.599 | [0.25, 1.49] | 1.22 | [0.59, 1.58] |
| 2024 | 2.225 | [0.95, 3.23] | 1.91 | [1.27, 2.19] |
| 2025 | 0.801 | [0.49, 1.27] | 1.04 | [0.71, 1.27] |
| 2026 | **0.502** | [0.31, 0.76] | **0.538** | [0.37, 0.70] |

Leave‑one‑year‑out (pooled / within‑night): excluding 2026 restores
R=1.604 [1.226, 1.901] / 1.357 [1.243, 1.478]; excluding any other
year leaves pooled R=0.89–1.04. The excess through 2024 is real under
both estimators (within‑night 2019–2024 all ≥1.1); 2026 breaks it.

### Anatomy of the 2026 deficit

Unexplained observed/expected (within‑night strata = night × fid ×
magbin × gal_band × ecl_band) vs angular distance θ from the
anti‑solar point, image‑level:

| θ bin | 2018‑23 | 2024 | 2025 | 2026 |
|---|---:|---:|---:|---:|
| 0–10° | 1.356 | 1.466 | 1.063 | **0.597** |
| 10–20° | 1.135 | 1.199 | 1.141 | 0.886 |
| 20–30° | 0.998 | 1.158 | 0.973 | 1.023 |
| 30–60° | 0.887 | 0.904 | 0.934 | 1.128 |
| 60–90° | 1.049 | 1.050 | 1.066 | 0.932 |
| 90–181° | 1.021 | 0.964 | 0.962 | 0.861 |

Local‑reference estimator (within‑night strata restricted to images
with θ<30°): 2026 R=0.644 [0.526, 0.785] vs 2018‑23 R=1.265 — the
deficit survives removing far‑from‑anti‑solar images entirely, so it
is not a pointing‑mix artefact of the pooled estimator (although the
2026 pointing mix does differ: median |β| of non‑shadow images 14°
vs 24–32° in other years, and shadow‑region image share is higher).
Controls on the added nights (within‑night, umbra): asteroid‑labelled
R=1.301 (2026 alone 1.344), 1% sample R=1.143 (2026: 1.155) — no
general 2026 deficit; the effect is specific to the residual
unexplained pool near the anti‑solar point. Split tests (2026):
deficit present in both filters (0.56/0.65), both drb bins
(drb≥0.99: 0.480; <0.99: 0.579), bright magnitudes <18.5 (0.435) and
faint (0.556); 18 of 20 nights with E≥10 are individually below
expectation; not driven by crowded images (dropping images with ≥5
unexplained flashes: 2026 R=0.578 vs 2018‑23 1.413), a single
quadrant (top rcid share 3.7%) or field (top‑20 fields = 21%).
Median rb in‑shadow excess seen in 2019–2023 (e.g. 2020: 0.59 in vs
0.47 out) is absent from 2024 on (2026: 0.50 vs 0.51) — the candidate
population itself changed character, not just its rate.

**Conclusion.** The round‑1→2 jump is a night‑set composition effect,
dominated by a genuine, unexplained-by-tested-factors deficit of
residual one‑off flashes near the anti‑solar point in the 2026
tuning nights (R≈0.5 under every estimator tried, controls normal).
Possible causes not distinguished here: growth of the known‑SSO
catalogue tagging more near‑opposition objects into the asteroid
label, a change in the residual glint/artifact mix, or a real
shadow‑like signal confined to the newest data. The parent should
**not** freeze a pooled R expectation (1.0 or 1.64) from either
snapshot: the primary statistic should use the within‑night
(`eclnight`) variant — now in the runner for every group/region —
with the year breakdown reported alongside, and the D‑baseline
recommendation from round 2 is withdrawn (pooled D₀=0.66 mixes eras
with different behaviour; D was not recomputed within‑night).
Final within‑night controls (umbra): asteroid 1.307, star 1.098,
sample_all 1.107, sat_GEO 0.481 (DFS 0.216), train 0.163 (DFS 0),
unexplained 0.962 [0.782, 1.166], excl_ast_star 1.009.

### Final numbers (255 labelled nights; runner snapshot 256 primary)

Satellite labelling is complete for all downloaded tuning nights at
run start (255/255; one further night downloaded during the final
run is unlabelled, ≤0.3% of survivors). Label files: 36,736 matches;
runner satellite group 30,552 = 0.67% of survivors (sat_LEO 25,974,
sat_MEO 2,471, sat_GEO 2,107). Final tables:
`results/tuning_shadow3_{shadow,template,cutflow}.csv`,
`results/tuning_shadow3_summary.json` (variants base/eclband/eclnight;
per‑year rows in the template CSV).

## Final checks: does the labelling itself create the unexplained_now deficit?

Tuning nights only; runner snapshot of `docs/asteroid_relabel.md`
(256 primary nights, 4.53M survivors). Estimator: within‑night
(`eclnight`) R at 42,164 km unless stated. Scripts:
`src/final_chance.py`, `src/final_diag.py`, `src/final_iband.py`
(run in that order from the repo root); tables `results/final_*`.

### 1. Chance coincidence of each label, in vs out of the shadow

Positions kept, exposure times shifted: asteroids ±1 d (all nights,
`run_astlabel.py --time-shift-days`), satellites +1 h, +2 h, −1 h,
−2 h (every 3rd primary night, `run_satlabel.py --shift-hours`).
Star and `ssdistnr` are packet fields, so their chance rate is
estimated from the density in an annulus outside the match radius.

| label (chance rate, % of survivors) | umbra in | umbra out | DFS in | DFS out |
|---|---:|---:|---:|---:|
| asteroid_now +1 d / −1 d | 0.237 / 0.225 | 0.240 / 0.243 | 0.241 / 0.229 | 0.240 / 0.242 |
| satellite, mean of 4 shifts (range 0.61–0.83) | 0.709 | 0.706 | 0.734 | 0.705 |
| star (annulus 1.5–15″) | 0.467 | 0.504 | 0.459 | 0.503 |
| asteroid_alert (annulus 10–60″; subset of asteroid_now) | 0.003 | 0.016 | 0.002 | 0.015 |
| **combined** (asteroid_now, satellite, star) | **1.40** | **1.44** | **1.42** | **1.44** |

- Expected R under no signal, (1−p_in)/(1−p_out): **1.0004** (umbra),
  **1.0002** (DFS).
- Inside the estimator: removing from `unexplained_now` whatever a
  shifted labelling would remove moves R by a factor **1.003** (umbra)
  and **1.004** (DFS), asteroid and satellite combined; no single
  shift moves it by more than 0.7%. (Satellite shifts act on the
  80‑night subset, where R is 0.905.)
- **The labelling does not create the deficit.** Chance removal is the
  same inside and outside the shadow to within 0.05 percentage points,
  against a 23% deficit.
- **The satellite label is mostly chance on the whole survivor set**:
  real‑time match rate 0.81% of survivors vs 0.61–0.83% at shifted
  times (not the identical night set). Read the all‑satellite and
  LEO/MEO groups as mostly random coincidences; only the GEO class
  shows a shadow signature.
- A first run of these satellite shifts was invalid (the new
  `--shift-hours` option shifted by seconds; 35,376 of 36,596 matches
  repeated the real ones). Fixed before the numbers above; on one test
  night the corrected shift shares 0 matches with the real labelling.
  Earlier committed results never used this option.

### 2. All classes and placebos in the final setup

| group (N) | umbra | DFS | 8,371 | 16,371 | 26,371 |
|---|---|---|---|---|---|
| unexplained_now (279,201) | **0.768** [0.64, 0.93] | **0.763** [0.62, 0.94] | 0.975 [0.95, 1.01] | 0.974 [0.85, 1.08] | 0.858 [0.71, 0.99] |
| star (17,919) | 1.049 [0.85, 1.25] | 1.087 [0.85, 1.36] | 0.988 | 0.986 | 1.056 |
| asteroid_now (4,184,133) | 1.307 [1.27, 1.34] | 1.294 [1.25, 1.34] | 1.098 | 1.213 | 1.274 |
| satellite (30,552) | 1.250 [1.16, 1.34] | 1.231 [1.12, 1.35] | 1.080 | 1.178 | 1.242 |
| sat_GEO (2,107) | 0.481 [0.23, 0.82] | 0.216 [0.05, 0.50] | 0.864 | 0.653 | 0.740 |
| sat_MEO (2,471) | 1.146 [0.92, 1.40] | 1.075 [0.79, 1.39] | 1.103 | 1.206 | 1.293 |
| sat_LEO (25,974) | 1.279 [1.18, 1.38] | 1.268 [1.14, 1.40] | 1.090 | 1.194 | 1.255 |
| train (15,043) | 0.163 [0.00, 0.41] | 0.000 | 0.746 | 0.461 | 0.414 |

| placebo | unexplained_now | star | asteroid_now | sat_GEO | sat_MEO | sat_LEO | train |
|---|---|---|---|---|---|---|---|
| +30° umbra | 0.950 [0.79, 1.10] | 0.904 | 1.136 | 0.628 [0.26, 1.10] | 1.114 | 1.121 | 1.114 |
| −30° umbra | **1.316 [1.11, 1.54]** | 0.992 | 1.094 | 0.598 [0.34, 0.93] | 1.119 | 1.170 | 0.557 |
| +30° DFS | 0.927 [0.74, 1.12] | 0.879 | 1.124 | 0.700 | 1.060 | 1.142 | 1.082 |
| −30° DFS | **1.346 [1.10, 1.64]** | 1.076 | 1.071 | 0.425 [0.19, 0.72] | 1.127 | 1.165 | 0.217 |

**The −30° placebo fails for `unexplained_now`** (excess, CI excludes
1), in g+r (1.29 [1.02, 1.64]) and in i (1.35 [1.03, 1.56]). Under
preregistration section 8 a failed placebo means the method is not yet
fit for a Q2 statement. A ±30% excursion in a same‑size control region
is as large as the deficit itself.

Per year, `unexplained_now`:

| year | umbra R [95% CI] | DFS R | leave‑year‑out, umbra |
|---|---|---:|---|
| 2018 (E=3) | 1.52 [0.00, 2.53] | 1.94 | 0.767 [0.65, 0.93] |
| 2019 | 1.18 [0.60, 1.33] | 1.24 | 0.751 [0.63, 0.91] |
| 2020 | 0.88 [0.70, 1.43] | 0.90 | 0.757 [0.63, 0.93] |
| 2021 | 1.03 [0.85, 1.29] | 1.04 | 0.748 [0.62, 0.92] |
| 2022 | 0.96 [0.64, 1.15] | 1.02 | 0.746 [0.62, 0.92] |
| 2023 | 0.65 [0.31, 1.15] | 0.81 | 0.770 [0.65, 0.93] |
| 2024 | 1.94 [1.19, 2.28] | 1.86 | 0.737 [0.62, 0.88] |
| 2025 | 1.00 [0.64, 1.25] | 1.06 | 0.748 [0.63, 0.92] |
| 2026 | **0.57 [0.42, 0.71]** | **0.54** | **1.029 [0.89, 1.19]** |

### 3. Does the deficit look like residual satellite glints?

**Altitude:** the deficit grows with altitude (0.975 at 8,371 km,
0.974, 0.858, 0.768 at 42,164 km). It does not have the LEO–MEO form
(larger at low radius).

**Filter — the main finding:**

| band | unexplained_now umbra | DFS | 26,371 | 16,371 | +30° / −30° umbra | asteroid_now umbra | star umbra |
|---|---|---|---|---|---|---|---|
| g+r (248,208) | **0.949** [0.82, 1.09] | 0.986 [0.82, 1.15] | 0.976 | 1.010 | 1.03 / 1.29 | 1.298 | 1.084 |
| i (30,993) | **0.559** [0.36, 0.75] | 0.517 [0.31, 0.70] | 0.709 | 0.912 | 0.78 / 1.35 | 1.389 | 0.59 (E=7) |

(g alone 1.02, r alone 0.92.) i‑band images in this sample exist only
in 2025–26 (34 nights), yet carry 1,208 of the 2,600 expected in‑umbra
flashes: the i‑band unexplained rate per image is 3–5 times the g+r
rate. Within i, four nights (20260318, 20260315, 20260224, 20260313)
supply most of the shortfall; 16 of the 19 i‑band nights with E≥5 are
below expectation. g+r is also low in 2026 alone (0.617 [0.44, 0.85],
O=171, E=277) and high in 2024 (1.94 [1.19, 2.28]), so year‑to‑year
scatter in g+r is about as large as the 2026 dip.

**Other splits** (all nights):

| split | R [95% CI] |
|---|---|
| magpsf 16–18 / 18–19 / 19–20 / ≥20 | 0.76 [0.55, 1.04] / 0.66 [0.53, 0.84] / 0.80 [0.67, 0.96] / 0.87 [0.69, 1.07] |
| airmass tercile low / mid / high | 0.87 [0.60, 1.09] / 0.72 [0.63, 0.93] / 0.89 [0.80, 0.99] |
| UT 4–6 / 6–8 / 8–10 h | 0.73 [0.51, 1.01] / 0.66 [0.49, 0.92] / 0.90 [0.80, 1.12] |

Distance from the anti‑solar point θ: the umbra lies entirely within
θ<30° (R=0.80 [0.71, 0.94] with images restricted to θ<30°), so R
cannot be split further. The observed/expected density within a night
is 0.86 at θ<10°, 0.96–1.00 at 10–30° and 0.94–1.05 beyond.

**Rates per image by year:**

| year | 2018 | 2019 | 2020 | 2021 | 2022 | 2023 | 2024 | 2025 | 2026 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| unexplained_now | 0.007 | 0.044 | 0.136 | 0.081 | 0.071 | 0.079 | 0.038 | 0.054 | 0.099 |
| satellite‑matched | 0.0032 | 0.0037 | 0.0049 | 0.0070 | 0.0078 | 0.0073 | 0.0062 | 0.0087 | 0.0202 |

The satellite‑match rate more than doubles in 2026. Given item 1 that
is largely more chance matches from a larger catalogue;
`unexplained_now` does not track it over the other years.

**Reading.** Not a labelling artefact and not the LEO–MEO glint form.
The pooled 0.768 is driven by 2026, mostly by i‑band data on a few
nights; without 2026, or in g+r alone, the statistic is consistent
with 1. Before freezing `unexplained_now` as primary, the parent
should settle (i) whether i‑band is in the primary sample (a g+r
restriction chosen now is a tuning‑data choice and must be logged as
such, with i reported beside it), and (ii) the failing −30° placebo.

## Placebo calibration

Tuning nights only; 255 nights with both satellite and asteroid labels
(one newly downloaded night without labels is left out), within-night
estimator, 42,164 km, 10,000 bootstrap reps. Primary sample (Amendment 2):
`unexplained_now` in g and r. Code: `coverage.PLACEBO_SHIFTS_DEG` (12
offsets), `shadow_stat.calibrated_significance`,
`run_shadow_test.calibration_rows`. Outputs
`results/tuning_cal_{significance,calibration,shadow,summary}.*`.

`sigma_sys² = max(0, var(R_placebo) − mean(boot_var_placebo))` over the
12 placebos; `z = (R − 1) / sqrt(boot_var(R) + sigma_sys²)`, two-sided
Gaussian p. `p_calibrated` is the primary significance; the plain
night-bootstrap p is secondary.

### Primary and secondary sample

| sample | region | O | E | R [95% boot CI] | sigma_sys | z | **p calibrated** | p bootstrap |
|---|---|---:|---:|---|---:|---:|---:|---:|
| **g+r (primary)** | umbra | 1,321 | 1,391 | 0.949 [0.82, 1.09] | 0.096 | −0.43 | **0.67** | 0.45 |
| g+r | DFS | 797 | 808 | 0.986 [0.82, 1.15] | 0.119 | −0.10 | **0.92** | 0.85 |
| g+r+i | umbra | 1,997 | 2,600 | 0.768 [0.65, 0.93] | 0.096 | −1.93 | **0.053** | 0.007 |
| g+r+i | DFS | 1,177 | 1,543 | 0.763 [0.62, 0.94] | 0.091 | −1.94 | **0.053** | 0.014 |

R at each placebo offset (deg), expected count in brackets:

| offset | g+r umbra | g+r DFS | g+r+i umbra | g+r+i DFS |
|---:|---|---|---|---|
| -120 | 1.276 [0.95, 2.04] (29) | 0.786 [0.39, 1.77] (9) | 1.182 [0.87, 1.86] (36) | 0.862 [0.53, 1.50] (13) |
| -90 | 0.763 [0.60, 0.97] (617) | 0.792 [0.59, 1.03] (355) | 0.901 [0.65, 1.18] (848) | 0.949 [0.66, 1.28] (487) |
| -60 | 1.154 [1.05, 1.28] (1701) | 1.248 [1.14, 1.37] (966) | 1.037 [0.94, 1.15] (2526) | 1.046 [0.91, 1.20] (1471) |
| -45 | 1.296 [1.03, 1.58] (1420) | 1.379 [1.06, 1.68] (748) | 1.331 [1.04, 1.64] (2354) | 1.337 [1.03, 1.66] (1269) |
| -30 | 1.301 [1.03, 1.66] (1615) | 1.348 [1.00, 1.79] (920) | 1.324 [1.12, 1.55] (2873) | 1.350 [1.10, 1.64] (1663) |
| -20 | 1.102 [1.00, 1.22] (1664) | 1.110 [0.98, 1.26] (942) | 1.169 [0.90, 1.47] (3008) | 1.204 [0.86, 1.59] (1754) |
| 0 (shadow) | 0.949 [0.82, 1.09] (1391) | 0.986 [0.82, 1.15] (808) | 0.768 [0.65, 0.93] (2600) | 0.763 [0.62, 0.94] (1543) |
| +20 | 1.087 [0.99, 1.20] (1636) | 1.117 [1.00, 1.27] (904) | 0.932 [0.80, 1.08] (2554) | 0.933 [0.80, 1.10] (1457) |
| +30 | 1.030 [0.93, 1.13] (1772) | 1.012 [0.88, 1.14] (1029) | 0.950 [0.78, 1.10] (2581) | 0.927 [0.74, 1.12] (1521) |
| +45 | 1.073 [0.95, 1.20] (1559) | 1.103 [0.93, 1.30] (861) | 0.917 [0.74, 1.08] (2385) | 0.916 [0.71, 1.14] (1377) |
| +60 | 0.977 [0.90, 1.05] (1842) | 0.964 [0.87, 1.05] (1115) | 0.979 [0.91, 1.05] (2399) | 0.964 [0.88, 1.04] (1442) |
| +90 | 1.066 [0.95, 1.16] (1009) | 1.101 [0.94, 1.26] (574) | 1.019 [0.90, 1.12] (1129) | 1.055 [0.89, 1.21] (637) |
| +120 | 1.062 [0.94, 1.17] (986) | 1.081 [0.91, 1.26] (573) | 1.062 [0.94, 1.17] (986) | 1.081 [0.91, 1.26] (573) |

### Controls (g+r)

| group | region | R | sigma_sys | z | p calibrated | p bootstrap |
|---|---|---:|---:|---:|---:|---:|
| star | umbra / DFS | 1.084 / 1.137 | 0.000 / 0.466 | 0.79 / 0.28 | 0.43 / 0.78 | 0.42 / 0.30 |
| sat_GEO | umbra / DFS | 0.435 / 0.182 | 0.574 / 0.456 | −0.95 / −1.73 | 0.34 / 0.083 | 0.008 / <0.0001 |
| train | umbra / DFS | 0.089 / 0.000 | 0.281 / 0.630 | −3.09 / −1.59 | 0.0020 / 0.11 | <0.0001 / <0.0001 |
| asteroid | umbra / DFS | 1.298 / 1.287 | 0.063 / 0.043 | 4.48 / 5.81 | 7×10⁻⁶ / 6×10⁻⁹ | <0.0001 |

`asteroid_now` is the same as `asteroid` to three digits. With i
included the controls read: star 1.049 / 1.087 (p 0.83 / 0.50), sat_GEO
0.481 / 0.216 (0.34 / 0.062), train 0.163 / 0.000 (0.0004 / 0.085),
asteroid 1.307 / 1.294 (6×10⁻⁶ / 4×10⁻⁷).

### What the numbers say

- **Primary result on tuning nights: no deficit.** R = 0.949, calibrated
  p = 0.67. The g+r+i value (0.768, bootstrap p = 0.007) drops to
  p = 0.053 once placebo scatter is included.
- **Placebo scatter is real**: in g+r it is about 1.4 times the
  bootstrap sd of the shadow region (0.096 vs 0.068), so the bootstrap
  p alone overstates significance.
- **The placebos average above 1** for the primary (1.10 g+r umbra,
  1.07 g+r+i), mostly at −30, −45 and −60°. The formula measures
  `R − 1`, so this offset is not used. Centred on the placebo mean the
  z values would be −1.27 (g+r) and −2.49 (g+r+i). This is reported for
  information and is not part of the frozen statistic.
- **The calibration is not informative for the small controls.**
  Placebos at ±120° have almost no expected flashes (for star and
  sat_GEO as few as 0–4, where R swings from 0 to 6 and the bootstrap
  variance of a near-empty region is meaningless), which inflates
  `sigma_sys`. The positive controls then lose significance although
  their R is as expected: sat_GEO DFS has 3 observed for 16.5 expected
  (p = 0.083), train DFS 0 for 66 (p = 0.11). Dropping placebos with
  E < 50 would give train umbra p = 0.02 and sat_GEO umbra p = 0.0006
  (only 2 placebos left, so not a usable rule). **Preregister the
  positive-control expectations on R and the bootstrap interval, not on
  the calibrated p.** For the primary sample the E < 50 cut changes
  little (sigma_sys 0.119, p = 0.71).
- **Sensitivity on tuning nights**: with a total sd of about
  sqrt(0.068² + 0.096²) = 0.12, a 3σ result needs a deficit of about
  35%. On the main sample the bootstrap term shrinks with the number of
  nights; `sigma_sys` need not, and if it stays near 0.096 the 3σ floor
  is about 29% however much data is added.

## Caveats

- **C2 isolation is tuning-nights-only** (neighbours on main-sample
  nights are not counted), so survivor counts/rates are slightly
  optimistic versus the frozen full-survey run. This affects all
  groups similarly and does not change the ecliptic/opposition
  conclusions, which are internal comparisons.
- **Satellite labelling (round 2):** implemented in
  `src/run_satlabel.py` (per‑night files in `results/satlabels/`,
  resumable). Caveats: matcher cache is per 12‑h JD block as‑of block
  start (epochs always ≤ mid‑exposure, ≤12 h extra TLE age vs exact
  as‑of); the preselection shortcut was verified identical to
  `satmatch.match` on a full night. 240 of the 254 round‑2 nights have
  label files (downloads outran labelling); unlabelled nights'
  satellites remain in unexplained/asteroid in the round‑2 tables.
  Re‑run labelling before the freeze so every primary night is covered.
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

Satellite labelling step (run before the shadow runner; resumable,
per‑night files, ≤8 workers):

```
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
nice -n 15 ionice -c3 .venv/bin/python src/run_satlabel.py \
    --root . --workers 8
```

Template/power additions to the runner command (tuning):

```
nice -n 15 ionice -c3 .venv/bin/python src/run_shadow_test.py \
    --root . --tag tuning_shadow2 --n-boot 10000 \
    --template-boot 2000 --template-power \
    --coverage-cache results/coverage_tuning_shadow2.parquet
```

Runners auto‑detect `results/satlabels/` when present
(`--satlabel-dir` to override). Extra outputs:
`results/<tag>_template.csv`, `results/<tag>_template_power.csv`.
