# Q4: the POSS-I shadow test, preregistered version

Run 2026-12-22, on Unix server `ubuntu-shared` (nice 15, single process),
code `src/poss1.py` driven by `src/run_poss1.py`, headers fetched by
`src/fetch_poss1_headers.py`, tests `src/test_poss1.py` (10 passed). All
numbers below are measured by that run; nothing is estimated from the
literature.

## How to reproduce

```
# 1. Plate headers from IRSA (~16 min at the polite 1 request/s pace;
#    resumable - rerunning skips plates already in the output file)
python src/fetch_poss1_headers.py \
    --catalogue data/poss1/VASCO-ML/data/vasco_catalog_v2.0.0.csv \
    --out data/poss1/headers.jsonl

# 2. Full analysis (~25 min, single core; writes results/q4_poss1_*.csv
#    and results/q4_poss1.json with every number below)
python src/run_poss1.py \
    --catalogue data/poss1/VASCO-ML/data/vasco_catalog_v2.0.0.csv \
    --validated data/poss1/VASCO-ML/data/SUPERVIKTIG_HELAVASCO_validated_v4.csv \
    --headers data/poss1/headers.jsonl \
    --plates-parquet data/poss1/plates.parquet \
    --outdir results

# 3. Unit tests (synthetic plates)
python -m pytest src/test_poss1.py -q
```

Seeds are fixed (bootstrap and permutations, `--seed 0`). On 2026-12-22
the two scripts were run from scratch and every count, E and R below
matched the first run. Outputs: `results/q4_poss1.json` (everything),
`q4_poss1_{primary,sensitivity,shuffled_null,doherty,newut,centre_disc,plate_fractions}.csv`
and `poss1_plates.csv`. The catalogue files come from the VASCO-ML repo
at commit da49108; `data/` is not tracked.

## Data and provenance

- **Catalogue.** VASCO-ML v2.0.0 (dca-doherty/VASCO-ML commit da49108, MIT):
  `vasco_catalog_v2.0.0.csv`, 107,875 transients (RA, Dec, `prob`) on 635
  plates (`Name` = XE*), one `NEW_UT` per plate. Cross-checked against
  `SUPERVIKTIG_HELAVASCO_validated_v4.csv`: also 107,875 rows, with
  `obs_date` only (no plate id, no time).
- **Plate metadata (new).** STScI DSS POSSI-E plate headers from the IRSA
  bulk archive, `https://irsa.ipac.caltech.edu/data/DSS/images/dss1red/dss1red_<PLATE>.fits`,
  fetched plate-by-plate with HTTP range requests for the first 11,520 bytes
  (the 4-block FITS header; the full plate files are 374 MB each), at
  ≤1 request/s. All 932 XE plates in the IRSA index (XE002–XE936) were
  fetched; all 635 catalogue plates have headers, so **no plate needed the
  08:00 UTC fallback** (`time_source='header'` for 635/635). Keys used:
  `REGION`, `PLATEID` (e.g. XE422 = plate 08L9), `PLTLABEL`, `PLATERA`/
  `PLATEDEC` (J2000 plate centre, `EQUINOX` 2000), `DATE-OBS` (exposure
  start, UTC), `EXPOSURE` (exposure length; measured range over the 635
  plates 40–70 min, median 45), `NAXIS1/2`, `XPIXELSZ/YPIXELSZ`, `PLTSCALE`
  (scan footprint: measured 6.61° × 6.61°, solid angle ≈43.5 deg²;
  `PLTSIZEX/Y` = 355 mm agrees). The plate table is saved at
  `data/poss1/plates.parquet` on the server and
  `results/poss1_plates.csv` in the repo (plate, centre, start/mid JD,
  exposure, footprint, N, season).
- **What NEW_UT is (measured, 635 plates).** NEW_UT is **not** mid-exposure
  in either clock reading (0/635 match mid-exposure within 2 min). With the
  DATE-OBS minutes field read as hundredths of an hour, the NEW_UT time of
  day equals the **exposure start** for 390 plates (within 2 min) and the
  start minus 0.40 h for a further 237 (IQR 0.4 min); 8 plates match
  neither. NEW_UT's calendar date is DATE-OBS +1 day for 471 plates and
  the same day for 159; the other 5 are grossly wrong (XE098 +62 d, XE498
  +62 d, XE603 +365 d, XE128 −729 d, XE217 −829 d). Reading DATE-OBS as
  written (HH:MM:SS), only 8.5% of plates match NEW_UT within 2 min
  (median offset −20 min). So NEW_UT is a start-time-like quantity built
  from a hundredths-of-an-hour reading of the header clock, with an
  unexplained −24 min offset on a second group of plates and a +1-day date
  on most. Our primary times use the header as written (start +
  EXPOSURE/2); the hundredths-mid variant is in the sensitivity table and
  barely changes R (1.005 vs 1.018).
- **Shadow code.** `shadow_indep.shadow_state` (cone umbra, Palomar
  topocentric, ICRS sightlines, per-plate mid-exposure JD), exactly as for
  ZTF. Regions: umbra at geocentric radii 42,164 / 8,371 / 16,371 /
  26,371 km, and DFS = umbra at 42,164 km with geocentric angle ≥2° inside
  the geocentric umbra edge. The cone-formula geocentric edge at GEO is
  8.43° at 1 AU (Doherty's hard-coded cone is 8.50°; see below).
- **Plate fractions.** `f_p` from a 21×21 tangent-plane grid over the real
  scan footprint (solid-angle-weighted cell areas; plate rotation, <0.5°,
  not applied). Only **10 of 635 plates have f>0 in the GEO umbra** (9
  straddle it, 1 — XE422 — is wholly inside, f=1, and also f=1 in the DFS);
  5 plates have f>0 in the DFS. 99.8% of transients lie within the plate
  half-diagonal of the header centre (catalogue positions are on the
  plates, as expected).

## Doherty replication (his exact convention)

Geocentric anti-sun at 08:00 UTC on the observation date, VASCO-ML's
Meeus `sun_position`, haversine separation, cone < 8.50°
(`poss1.doherty_masks`):

| Variant | Count |
|---|---|
| Date = header DATE-OBS date | **501** |
| Date = validated `obs_date` | **501** |
| Date = NEW_UT date | 407 |
| Time = NEW_UT exact | 420 |
| Time = header mid-exposure | 507 |
| Doherty (paper) | 499 |

Centre-of-plate subset (transients within 2° of the per-plate
unit-vector-mean centre, Doherty's definition): 31,336 transients (paper:
31,525), of which **141** in-shadow under the header-date convention
(paper: 142). The counts are very sensitive at the cone edge (500 at
<8.48°, 501 at <8.50°, 503 at <8.52°; nearest separations 8.4975° and
8.5051°), so the 501 vs 499 difference is most likely small
Sun-position/algorithm differences rather than a data difference (the two
transients themselves were not identified). Our header-centre ≤2° subset
is 22,211 transients with O=130 in the GEO umbra under our convention.

## Primary result (preregistered within-plate expectation)

O = transients inside the region at their own plate's mid-exposure;
E_primary = Σ_p N_p f_p; R = O/E with a 10,000-rep plate bootstrap
(resampling plates) 95% CI.

| Region | O | E_primary | R | 95% CI | Bootstrap fraction ≤1 |
|---|---|---|---|---|---|
| Umbra 42,164 km | 498 | 489.3 | **1.018** | [0.91, 1.36] | 0.41 |
| DFS 42,164 km | 210 | 234.2 | 0.897 | [0.73, 1.03] | 0.90 |
| Umbra 26,371 km | 2,314 | 2,419.0 | 0.957 | [0.86, 1.01] | 0.93 |
| Umbra 16,371 km | 8,419 | 8,353.0 | 1.008 | [0.99, 1.04] | 0.26 |
| Umbra 8,371 km | 55,190 | 55,063.8 | 1.002 | [1.000, 1.005] | 0.04 |

(DFS bootstrap: 0.8% of resamples have E=0 and are excluded from quantiles.
The shadow is carried by very few plates: XE422, wholly in shadow, alone
holds 122 of the 498 in-shadow transients.)

## Other expectations (same O, R = O/E)

| Region | Area-weighted (635 plates) | Equal-plate (635) | Area-wtd (all 932 XE) | Hemispheric |
|---|---|---|---|---|
| Umbra 42,164 | E=698.1, R=0.713 [0.25, 1.39] | E=698.0, R=0.713 | E=1,360.3, R=0.366 | E=1,397.5, R=0.356 [0.07, 0.77] |
| DFS 42,164 | E=344.0, R=0.611 [0.06, 1.22] | E=343.9, R=0.611 | E=745.2, R=0.282 | E=819.2, R=0.256 [0.01, 0.66] |
| Umbra 26,371 | E=2,589.2, R=0.894 | R=0.894 | R=0.490 | R=0.579 |
| Umbra 16,371 | E=9,490.9, R=0.887 | R=0.887 | R=0.586 | R=0.753 |
| Umbra 8,371 | E=52,636.6, R=1.049 | R=1.048 | R=0.917 | R=1.087 |

Notes: area-weighted and equal-plate over the 635 catalogue plates are
nearly identical (all footprints have nearly the same solid angle). Both
give a deficit at GEO (E=698; Doherty's ML-repo Monte Carlo fraction
0.692% would be 746), though the plate-bootstrap intervals include 1.
They assume every plate has the average number of transients (169.9),
whereas the plates that actually cover the shadow have fewer: the
shadow-area-weighted mean is 119 transients per plate (116 for the DFS).
The all-932-plate expectations are larger still because the full XE set
has a larger in-shadow area fraction (1.26% vs 0.65% for the 635
catalogue plates, GEO umbra). Watters' area-weighted figure over 645
plates is 0.56%.

2° centre-disc variant (header centres, our convention): GEO umbra
O=130, E_primary=140.3, R=0.927 (equal-plate E=143.9, R=0.903);
DFS O=43, E_primary=49.9, R=0.861 (equal-plate R=0.717). Compare Doherty's
centre subset 142 in-shadow vs his 0.78% expectation.

## Shuffled-plate-time null

Plate times permuted among plates of the same Sep–Aug season (season
sizes 2–157 plates; 10,000 permutations; O and E_primary recomputed at
the donor times via sparse exact `(plate, donor-time)` matrices):

| Region | R_obs | Permutation median | 95% range | Fraction of perms ≤ R_obs |
|---|---|---|---|---|
| Umbra 42,164 | 1.009 | 0.988 | [0.79, 1.14] | 0.67 |
| DFS 42,164 | 0.903 | 1.009 | [0.64, 1.40] | 0.16 |

Observed R is unremarkable under the shuffled null in both regions
(DFS mildly low, p≈0.16 one-sided).

## Sensitivity (R_primary; O and E move a lot, R does not)

| Variant | Umbra 42,164: O, E, R | DFS: O, E, R |
|---|---|---|
| Primary (header mid-exposure, topocentric) | 498, 489.3, 1.018 | 210, 234.2, 0.897 |
| Plate times −2 h | 169, 180.2, 0.938 | 91, 85.5, 1.065 |
| Plate times +2 h | 1,139, 1,214.1, 0.938 | 632, 606.7, 1.042 |
| Geocentric (no parallax) | 442, 460.3, 0.960 | 167, 164.7, 1.014 |
| NEW_UT exact time | 264, 283.9, 0.930 | 129, 136.1, 0.948 |
| Hundredths-clock mid-exposure | 458, 455.8, 1.005 | 202, 216.6, 0.933 |
| Epoch-of-date mismatch (VASCO-ML) | 1,525, 1,700.2, 0.897 | 643, 715.1, 0.899 |

The ±2 h rows show why a fixed-time convention (e.g. Doherty's 08:00 UTC)
cannot be compared across conventions by O alone: the topocentric shadow
sweeps past the plates, moving O by ×0.3–2.3, while the within-plate ratio
stays between 0.89 and 1.07 in every variant.

## Plain statement

**(Too strong; see the correction at the end.) No deficit is seen under the preregistered primary (within-plate)
expectation.** At the primary region (GEO umbra) R = 1.02 with a 95%
plate-bootstrap interval [0.91, 1.36] that comfortably contains 1, and the
observed R sits at the 67th percentile of the shuffled-plate-time null.
The DFS gives R = 0.90 [0.73, 1.03], also compatible with 1. The deficit
in the earlier literature appears only under the equal-plate /
area-weighted / hemispheric expectations (R ≈ 0.71 / 0.71 / 0.36 at GEO),
which is the weighting problem the preregistration set out to remove: the
plates that cover the GEO shadow carry fewer transients than average
(shadow-area-weighted mean 119 vs 169.9 per plate; median 131), so
expecting an average count on them manufactures a shortfall. This agrees
with the seti-tools ledger (plate-weighted O/E 0.96–1.10, measured
independently). The result does not explain why those plates have fewer
transients.

## Correction (2026-12-26, after the first release)

The within-plate ratio shrinks a deficit: per plate `R = q / (1 - (1 - q) f)`, with `f` the share of the plate
inside the region. Weighted by the expected flashes `f` is 0.66 for the umbra and 0.65 for the DFS, and XE422
(f = 1) gives R = 1 for every q. `src/poss1_attenuation.py` fits one q to all plates (635 plates resampled 10,000 times):

| Region | Plates | O | E | R | q | 95% | R if q = 0.7 | R by chance (shuffled times) |
|---|---|---|---|---|---|---|---|---|
| umbra 42,164 km | 10 | 498 | 489.3 | 1.018 | 1.05 | 0.75 to 1.86 | 0.88 | 0.79 to 1.14 |
| DFS 42,164 km | 5 | 210 | 234.2 | 0.897 | 0.73 | 0.00 to 1.06 | 0.89 | 0.64 to 1.40 |

Leaving out one plate moves q between 0.91 and 1.32 (umbra) and between 0.69 and 0.90 (DFS). So the
preregistered R stands, but it had little chance of showing a deficit of 30%, and "no deficit" on the plates was too strong.
The low counts of the plates that cover the shadow (119 against 169.9) may be chance or may be a shadow effect;
ten plates cannot tell.
