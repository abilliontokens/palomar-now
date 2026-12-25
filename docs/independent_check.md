# Independent check of the Palomar Now headline shadow number

Independent re-derivation (not a re-run of the study pipeline) of the claim:
unexplained one-off ZTF flashes in g+r on 2,011 main-sample nights show no
deficit in Earth's geometric umbra at 42,164 km:
O = 14,280, E = 14,113.0, R = 1.0118 [0.962, 1.063], sigma_sys = 0.0882,
z = 0.129, z_c = -0.748, placebo mean = 1.084.

Definitions were taken from `preregistration.md` sections 3, 4, 7 and
Amendments 1 and 2 only. `src/independent_check.py` does not import
`run_shadow_test`, `shadow_stat`, `cuts`, `coverage`, `run_robustness`,
`shadow_indep` or `shadow_es` (those names appear only in its docstring).
The only study code imported is `src/tracklets.py` (train labels, step 2);
`src/blind.py` is imported optionally only to compare with my own
implementation of the section 3 hash rule (agreement: true).

## Exact commands

```sh
cd ~/et-study/palomar-now
nice -n 10 .venv/bin/python -m py_compile src/independent_check.py
nice -n 10 .venv/bin/python src/independent_check.py --out /tmp/independent_check.json
```

Seed (all random samples and the bootstrap): 20261225. Runtime of the final
run: 420 s on ubuntu-shared, under `nice -n 10`. Nothing was written inside
`data/`; the only repository files created are `src/independent_check.py`
and this file. The full machine-readable results of the run are in
`/tmp/independent_check.json` on the server.

## Claim vs independent value

### Step 1 — main-sample nights (section 3 hash rule)

Own rule: tuning iff `int(sha256("palomar-now-2026-12-22:"+YYYYMMDD),16)%10==0`;
drop nights with `truncated` in `data/alerts/<night>/done.json`, without
`pids.parquet`, or with no pid of that night present in its
`data/irsa_meta/<YYYY-MM>-<a|b>.parquet` (a = days 1-15).

| Quantity | Claim | Independent |
|---|---|---|
| main nights | 2,011 | **2,011** |
| first–last main night | 20180602–20261025 | 20180602–20261025 |
| tuning nights (of 3,111 dirs) | — | 343 |
| non-tuning truncated dropped | 30 (summary skipped list) | 30 |
| non-tuning, not truncated, no `pids.parquet` | — | 691 |
| non-tuning, not truncated, has pids, no IRSA pid in primary half-month | — | 36 |
| …of those 36, pid present elsewhere in same month | — | 0 |
| main nights lacking ast/sat label files | — | 0 |

No difference to explain: the count is exact. The 36 IRSA-fail nights are the
late-2026 tail (IRSA had published nothing after mid-Oct 2026); every main
night does have astlabel/satlabel files.

### Step 2 — unexplained flash rebuild (C1–C7 + labels, 60 random main nights)

C1 `isdiffpos=t, ndethist=1`; C2 `data/c2/<night>.parquet` neighbour count
== 0; C3 `drb>=0.5` where drb exists else `rb>=0.55` (early-night oneoff
files have no `drb`/`neargaia` column at all — handled by falling back to
`rb`, and no Gaia star term); C4 `nbad=0, mindtoedge>=20`; C5
`0.6*seeing_px <= fwhm <= 1.6*seeing_px, elong<=1.5` with seeing from IRSA
and 1.01 arcsec/px; C6 Fink distnr/magnr locus; C7 IRSA `infobits==0`.
Labels in priority order train (`tracklets.label_exposures`,
`cuts="fink_rb"`) > satellite (`results/satlabels`) > asteroid
(`asteroid_now` from `results/astlabels` or `0<=ssdistnr<=10`) > star
(`distpsnr1 in [0,1.5] & sgscore1>=0.5`, or `neargaia in [0,1.5]`).

| Quantity | Independent |
|---|---|
| random main nights rebuilt (seed 20261225; frame = 2,011, all have oneoff+c2+labels) | 60 |
| nights with candid set exactly equal to `group==unexplained` in `results/main_shadow_flashes.parquet` | **60 / 60** |
| total unexplained candid (mine) | 61,289 |
| total unexplained candid (reference) | 61,289 |
| intersection | 61,289 |
| mine-only / ref-only | **0 / 0** |

### Step 3 — geometry (own cone-umbra code, astropy builtin ephemeris)

Own geometry: Palomar topocentric observer (GCRS), sightline point at
|P| = 42,164 km, in umbra iff axial distance along anti-sun axis a > 0 and
perpendicular distance <= 6,371 − a·(696,000−6,371)/D_sun km. Image areas:
7×7 midpoint grid, bilinear in the four IRSA corners, mid-exposure
`obsjd + exptime/2` (converted from seconds to days).

Flashes: 20,000 random + all `in_umbra_42164` on 50 random nights
(417 rows; 20,414 unique candid):

| Quantity | Independent |
|---|---|
| agreement with stored `in_umbra_42164` | 20,413 / 20,414 = 99.995% |
| disagreements | 1 candid (20250823), flag=True, mine=False, rho−r_cone = **0.0028 km (2.8 m)** outside the cone — a pure cone-edge rounding case |

Images: 2,000 random coverage rows on main nights, IRSA corners found 2,000/2,000:

| Quantity | Independent |
|---|---|
| exact match to stored `frac_umbra_42164` | 1,996 / 2,000 |
| within half a grid cell (1/98) | 1,999 / 2,000 |
| worst | 1 image off by 2 cells (0.0408); all others ≤ 2.4e-8 (float32 storage rounding) |
| mean / rms diff | +2.0e-5 / 9.1e-4 |
| my `obsjd+exptime/2` vs stored `obsjd_mid` | max diff 0.0 s on the sample |

### Step 4 — within-night estimator, bootstrap, sigma_sys, z, z_c

Own implementation: strata = filter × 0.5-mag maglimit bin × galactic band ×
year × ecliptic band × night; E = Σ_s N_s·A_s^shadow/A_s from
`results/coverage_main_shadow.parquet` filtered to the 31,849,655 pids of
the main nights (31,842,652 coverage rows; filtering instead by the coverage
`night` column gives the identical row count and identical E). 0 flashes in
strata with no image area. Own 10,000-replicate night bootstrap.

| Quantity | Claim (printed) | Independent | Difference |
|---|---|---|---|
| O (umbra, unexplained g+r) | 14,280 | 14,280 | 0 |
| E | 14112.97827514412 | 14112.97827514412 | **0 (all digits)** |
| R | 1.0118346192844383 | 1.0118346192844383 | **0 (all digits)** |
| 95% CI | [0.9624568, 1.0632211] | [0.9617951, 1.0633466] | −0.0007 / +0.0001 (bootstrap seed 20261225 vs 20261222) |
| boot_sd | 0.0259956 | 0.0259848 | −1.1e-5 |
| sigma_sys | 0.0881968 | 0.0882406 | +4.4e-5 |
| z | 0.128710 | 0.128655 | −5e-5 |
| placebo mean (12) | 1.0835954660775995 | 1.0835954660775995 | 0 (all digits, deterministic) |
| z_c | −0.747595 | −0.747304 | +0.0003 |
| p_bootstrap (two-sided) | 0.6724 | 0.6668 | seed-level |

All twelve placebos (own values; O/E/R):

| region | O | E | R |
|---|---|---|---|
| umbra_42164 | 14,280 | 14,113.0 | 1.0118 |
| placebo_m20 | 18,060 | 15,552.8 | 1.1612 |
| placebo_m30 | 19,518 | 16,146.8 | 1.2088 |
| placebo_m45 | 20,766 | 16,989.5 | 1.2223 |
| placebo_m60 | 19,742 | 16,223.4 | 1.2169 |
| placebo_m90 | 6,575 | 6,989.1 | 0.9407 |
| placebo_m120 | 219 | 204.5 | 1.0711 |
| placebo_p20 | 14,751 | 14,005.0 | 1.0533 |
| placebo_p30 | 15,601 | 15,158.6 | 1.0292 |
| placebo_p45 | 16,618 | 16,148.4 | 1.0291 |
| placebo_p60 | 17,323 | 16,683.1 | 1.0384 |
| placebo_p90 | 11,578 | 10,977.3 | 1.0547 |
| placebo_p120 | 7,320 | 7,488.5 | 0.9775 |

## Discrepancies (complete list, with size and cause)

1. **CI / boot_sd / sigma_sys / z / z_c / p_bootstrap disagree in the 3rd–4th
   decimal** (table above). Cause: different bootstrap seed (20261225 vs the
   study's 20261222) — Monte Carlo noise at 10,000 replicates. O, E, R and
   the placebo mean agree to every printed digit because they are
   deterministic given the tables.
2. **1 of 20,414 flash geometry flags differs**, by 2.8 m of cone-edge
   distance (ephemeris/frame rounding). No effect on O at the printed
   precision (the flag is stored True; my geometry says outside by 2.8 m).
3. **1 of 2,000 image fractions differs by 2 of 49 grid cells** (0.0408);
   the other 3 non-exact cases are ≤2.4e-8 float32 rounding. Effect on E is
   orders of magnitude below the bootstrap width.
4. **Early-night oneoff files lack `drb` and `neargaia` columns.** Handled
   by the preregistered fallback; the step-2 rebuild is still exact on
   every sampled night including 2018 nights.
5. **Pid-filter vs night-filter coverage:** identical (31,842,652 rows both
   ways), so the "filter to pids of main nights" instruction and the
   `night` column select the same images. 0 unmatched flash strata.
   (My check also found `night == night_stat` for all 2,416,600 rows of the
   flash table, so tarball night and statistic night do not differ in the
   released table.)
6. **The placebo asymmetry below** — not a numerical discrepancy with the
   claim (their R values reproduce), but a discrepancy with the *interpretation*
   of the placebos as exchangeable null regions. This is the one substantive
   finding of the break-it step.

## Step 5 — trying to break it

### The placebo asymmetry is real, structured, and not exchangeable scatter

Mean R at −20…−60° is **1.202** vs +20…+60° **1.037**; all-negative mean
1.137 vs all-positive 1.030. It is sign-coherent, present in every period
(2018–2020: −45° 1.353, −60° 1.287 vs positives ≈1.00; 2021–2023: negatives
1.14–1.26 vs positives 0.97–1.07; 2024–2026: negatives 1.15–1.22 vs positives
1.03–1.11), and concentrated where the strata are coarsest:

- by galactic band: band 2 (|b|>30°) umbra 1.042, negatives 1.26–1.32,
  positives 1.07–1.10; band 0 (|b|<15°) umbra 0.964, negatives 0.99–1.06,
  positives 0.93–1.00 — near-symmetric there.
- by ecliptic band: band 0 umbra 0.995, negatives 1.13–1.19, positives
  1.03–1.04; band 1 (10–30°) umbra 1.166, negatives 1.42–1.56,
  positives 0.96–1.21.

Shadow-area-weighted image properties (own step-5 diagnostics) point at the
mechanism, at least in part:

- mean |galactic latitude| of shadow area: umbra 41.2°, negatives (−20…−60)
  37.7–38.3°, positives 38.8–40.8°. Unexplained-flash density falls steeply
  with |b| (12.5 per 100 deg² at |b|≤10° to 4.3 at |b|>60°, ≈ −1.8%/deg
  within band 2), so a 2–3° lower mean |b| inflates the negative placebos by
  roughly 5% relative to positives/umbra — the right sign, about a third of
  the observed 16-point gap. The 15°-wide galactic bands cannot absorb a
  within-band gradient this steep.
- mean |ecliptic latitude| is nearly identical across regions (4.7–5.0°), and
  the ecliptic-band-0 area fraction is 0.89–0.91 for all ±20…60° placebos, so
  ecliptic latitude (image side) does **not** explain the asymmetry; but the
  flash side still shows it strongly in ecliptic band 1, where residual
  asteroid contamination (below) lives.
- shadow-weighted mean maglimit: negatives 20.05–20.13, positives 20.21–
  20.29, umbra 20.19. Depth is stratified (0.5-mag bins), but a within-bin
  gradient correlated with region would act in the same direction here.
- The ±120° placebos are barely observed (shadow area 12.9k and 150k deg²
  vs ~260k for ±20…60°; p120 is 93% r-band images), so the 12-placebo set is
  not 12 comparable draws either.

Whatever the remaining mechanism (within-band galactic gradient plus
east/west-of-opposition differences in what the public survey actually
photographs that night — airmass/seeing/cadence are not strata — plus
residual moving-object leakage, next bullet), the consequence is the same:
**sigma_sys treats the placebos as exchangeable noise draws around the
umbra's null; they are instead a structured function of signed longitude.**
A linear fit of placebo R vs signed offset gives slope −0.00047/deg and
intercept at 0° of 1.0836 (necessarily the placebo mean, given symmetric
offsets). The umbra (1.0118) sits **0.072 below that interpolated null** —
the z_c = −0.75 already reported — i.e. read against the placebo *trend*
there is a mild apparent deficit, and read against 1 there is none. Either
reading is <1 sigma_sys. But it also means a true deficit of order 10–20%
could be hidden inside this structure: the calibration itself is uncertain
at that level, which is exactly what Amendment 2's "roughly 30% for 3σ"
warning says, now with a visible mechanism attached to part of the scatter.

### Residual asteroid / satellite leakage can hide a deficit in the umbra

On the step-2 sample (20,000 random passing flashes, own geometry):
asteroid-labelled flashes are in-umbra 6.94% of the time vs unexplained
0.89%; satellite-labelled 6.9% (9/130); in the marginal estimator the
umbra excess is concentrated in ecliptic band 1 (R = 1.166, vs 0.995 in
band 0) — precisely where missed/uncatalogued asteroids pile up near
opposition. Catalogue labelling is ~90% complete per object class
(Amendment 1), so of order a tenth of the opposition-concentrated
asteroid/satellite flash population remains in "unexplained", inflating O
in and near the umbra and masking a genuine GEO-glint deficit there.
The same leakage plausibly contributes to the negative-placebo excess
(phase-angle/elotrode geometry of glints and movers is not east-west
symmetric once belt longitudes and survey cadence enter). I cannot separate
these two effects with the released tables; both act to make R=1.0118 an
upper bound on any true deficit rather than a clean measurement of it.

### Estimator dependence

My own coarser-strata sensitivities (umbra, unexplained g+r):
section-7 base strata (no ecliptic band, no night) R = **0.797**;
with ecliptic band but no night R = **0.896**; full within-night
R = 1.012. The headline "no deficit" is entirely a property of the
within-night + ecliptic stratification. That stratification is well
motivated (known asteroids give R≈5 without the ecliptic band), but the
swing shows the result is estimator-driven at the ±0.1–0.2 level, matching
the placebo systematics above.

### Smaller items checked and found harmless

- Truncated nights (30 non-tuning) and IRSA-missing nights (36, all
  late-2026) are excluded from both flashes and images; within-night
  strata limit the bias this can cause, and no main night was lost to
  missing label files.
- i-band flashes are excluded from the primary test by Amendment 2 (the
  claim is g+r only); including them would be a different claim.
- Cone-edge/grid effects: 1 flash at 2.8 m from the edge, 1 image off by
  2/49 cells — negligible against E = 14,113.
- The night bootstrap alone (boot_sd 0.026) understates the true scatter
  by a factor ~3.4 vs sigma_sys (0.088) — the claim correctly does not use
  it alone.

## Verdict

**The headline number is arithmetically and geometrically correct.**
Nights (2,011 exact), the unexplained flash sample (61,289/61,289 candid
exact on 60 nights), umbra membership (20,413/20,414), image area fractions
(1,996/2,000 exact, 1 off by 2 cells), and O/E/R/placebo-mean (exact to all
printed digits) all reproduce independently; CI, sigma_sys, z and z_c agree
to within bootstrap-seed noise (≤7e-4). There is no deficit at 42,164 km in
g+r unexplained flashes by the preregistered within-night statistic
(R = 1.012, z = 0.13).

**But "no deficit" is a weak statement, and the placebo asymmetry is the
reason to phrase it that way.** The placebos are not exchangeable nulls:
−20…−60° sits at R = 1.16–1.22 while +20…+60° sits at 1.03–1.05, a
sign-coherent, period-persistent structure partly explained by within-band
galactic-latitude gradients (shadow-weighted |b| differs by ~3° between
sides; density falls ≈1.8%/deg within the >30° band) and plausibly by
residual asteroid/GEO leakage concentrated at opposition (ecliptic band 1
umbra R = 1.166 vs band 0 R = 0.995) and by unstratified observing
conditions east vs west of opposition. Against the placebo trend the umbra
is 0.072 low (z_c = −0.75); against 1 it is 0.012 high (z = 0.13). With
sigma_sys = 0.088, deficits or excesses below roughly 25–30% are simply not
decidable in this test — and the visible placebo structure suggests the
effective calibration uncertainty at zero offset is, if anything, larger
than sigma_sys admits for the specific east/west asymmetry. The claim
should be quoted as "R = 1.012 ± 0.026 (boot) ± 0.088 (sys), consistent
with no deficit and with deficits up to ~20%", not as evidence that no
deficit exists.
