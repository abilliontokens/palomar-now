# Code review for Palomar Now — reusable code survey

Read 2026-12-22 (all URLs below accessed that day unless a commit date is given).
Contract notes: claims are cited; anything not directly read is marked **[unverified]**.

## 0. Executive summary

| Need | Best reusable asset | Verdict |
|---|---|---|
| Satellite-glint trains in ZTF alerts | `fink_broker/ztf/tracklet_identification.py` in **fink-broker** (not fink-science) | Port the pure-numpy core (`extract_tracklet_number`); the Spark wrapper is not needed. |
| Earth's shadow geometry | **earthshadow** (Guy Nir), MIT | Call it directly, and cross-check with the independent implementation using the test vectors in §2.4. It is a *cylinder* at a chosen orbital radius, with refraction handled by a manual ~2° margin — there is no umbra-cone taper and no refraction model in the code. |
| POSS-I catalogue + shadow replication | Doherty 2026 paper (arXiv:2604.00056) for method; **dca-doherty/VASCO-ML** for the actual 107,875-row catalogue file | The repo URL printed in the arXiv paper (`VASCO-Replication`) returned HTTP 404 on 2026-12-22 under both owner spellings (§3.4). VASCO-ML is live, MIT, and contains the catalogue. |
| Villarroel et al. 2025 MNRAS ZTF search (`neorion`) | Paper text only (arXiv:2510.17907 = MNRAS 546, staf1158) | **No public code found.** Re-implement from §3.2/Tables 6–7 descriptions. |
| One-off (`ndethist==1`) selection | Karpov & Peloton 2022 Listing 1 + the Fink code above | Use their cuts, but note the `ndethist` trap in §5.2: it is evaluated *at alert time* and only on the same field/readout-channel. |

---

## 1. Fink satellite-glint / tracklet routine (Karpov & Peloton 2022)

### 1.1 Where the code actually lives — not in fink-science

- Repo: `astrolabsoftware/fink-science` — https://github.com/astrolabsoftware/fink-science (Apache-2.0 per repo page).
  Its `fink_science/ztf/` tree on `master` contains 17 module dirs (`ad_features`, `anomaly_detection`, `asteroids`, `blazar_extreme_state`, `fast_transient_rate`, `hostless_detection`, `kilonova`, `microlensing`, `nalerthist`, `random_forest_snia`, `snn`, `ssoft`, `standardized_flux`, `superluminous`, `transient_features`, `xmatch`) — **there is no `satellite` module and no glint module** (tree read 2026-12-22 via https://github.com/astrolabsoftware/fink-science/tree/master/fink_science/ztf).
- The glint/tracklet code is a **nightly batch job in fink-broker**, not a per-alert science module:
  - `fink_broker/ztf/tracklet_identification.py` — https://github.com/astrolabsoftware/fink-broker/blob/master/fink_broker/ztf/tracklet_identification.py (raw: https://raw.githubusercontent.com/astrolabsoftware/fink-broker/master/fink_broker/ztf/tracklet_identification.py)
  - Authors in file header: Julien Peloton, Sergey Karpov; © 2021–2024 AstroLab Software; **Apache License 2.0** (header + repo `LICENSE`).
  - Repo HEAD read 2026-12-22: `master` @ `218992da8ca6fd6f0727bd719b1abacb1f64114c` (2026-12-21).
  - Design intent: https://github.com/astrolabsoftware/fink-broker/issues/477 ("Detection of tracklets", opened 2021-08-11) — extract at end of night, push to a separate HBase index table keyed `TRCK<night>_<n>`; preliminary notebooks at https://github.com/astrolabsoftware/fink-usecases/blob/master/notebooks/tracklet_extraction.ipynb (linked from the issue; notebook contents **[unverified]**).
- STDWeb is **not** the glint routine: `karpov-sv/stdweb` (https://github.com/karpov-sv/stdweb) is a Django web UI over STDPipe for quick-look photometry/transient detection on FITS images (SExtractor/HOTPANTS/astrometry.net). Its `LICENSE` file is 34,502 bytes, consistent with GPLv3 text **[unverified — licence text not read]**. Relevant only if we do our own image-level detection (cf. NEOrion, §4); it does no alert-stream tracklet linking.

Paper: Karpov & Peloton 2022, arXiv:2202.05719 — https://arxiv.org/abs/2202.05719 , HTML: https://arxiv.org/html/2202.05719v1 (read §1, §2.1, App. B).

### 1.2 Inputs and upstream quality cuts

Two layers:

1. **Broker quality gate (paper §1.1, before science modules):** `rb > 0.55` and `nbad == 0` (no prior-tagged bad pixels in 5×5 stamp). In the paper's run this left 75,913,319 processed alerts (Nov 2019–Dec 2021, 523 nights) from ~120M ingested. *Where* this gate sits in current code (presumably `fink_broker/ztf/science.py` / stream config) is **[unverified]** — it is not in `tracklet_identification.py`.
2. **`apply_tracklet_cuts(df)`** (the function to port for candidate selection). Spark columns `candidate.*`:

```python
idx  = df["candidate.ssnamenr"] == "null"     # no MPC object (within 30" in packet)
idx &= df["candidate.ndethist"] == 1          # single detection in history
idx &= df["candidate.isdiffpos"] == "t"       # positive difference
shiftlog = F.log10(df["candidate.distnr"]) + 0.2
nidx = (df["candidate.magnr"] - df["candidate.magpsf"]) < 1.0
nidx &= (df["candidate.magnr"] - df["candidate.magpsf"]) < (-4 * shiftlog)
nidx &= df["candidate.distnr"] < 2
df_filt = df.filter(idx & ~nidx).cache()
```

i.e. keep `ndethist==1 AND isdiffpos=='t' AND ssnamenr=='null'` **and outside the stellar/subtraction-artifact locus**. The locus rejection is the conjunction above; equivalently keep if `(magnr−magpsf) ≥ 1` **OR** `(magnr−magpsf) ≥ −4·(log10(distnr)+0.2)` **OR** `distnr ≥ 2` (distnr in pixels ≲2″).

> ⚠️ **Paper/code discrepancy:** Listing 1 of arXiv:2202.05719v1 prints the second keep-condition as `(magnr-magpsf > 4*(log10(distnr)+0.2))`. The code rejects only when the difference is `< −4*(…)` (negative slope, matching the downward locus in their Fig. 1). Treat the **code as authoritative** and flag the listing sign when citing.

Paper Table 1 cut-flow (Nov 2019–Dec 2021): 75,913,319 processed → 11,384,517 single positive → 1,297,307 after MPC cut → 638,350 after locus cut → **73,368 in tracklets, 6,450 tracklets, on 5,946 exposures (3.6% of 164,163)**.

### 1.3 How trains are linked — `add_tracklet_information` / `extract_tracklet_number`

`add_tracklet_information(df)` selects `candid, candidate.jd, xpos, ypos, nid, ra, dec`, adds empty `tracklet` column, de-duplicates on `(jd, xpos, ypos)`, then `groupBy("jd").applyInPandas(extract_tracklet_number, …)` — **linking is strictly within one exposure** (same `jd` = exposure start). The pandas UDF:

1. If fewer than 5 candidates in the exposure: return unchanged.
2. Build unit vectors (RA/Dec → Cartesian). For every pair, the great-circle normal via Levi-Civita cross product (`np.einsum` over all pairs).
3. Keep pairs with angular separation **> 10″**; a "circle" is kept if **≥5 points lie within 5″** (`sin(dist) < 5/206265`) of it.
4. Sort candidate sets by decreasing size; greedy assignment with a `used` mask (each point claimed by at most one tracklet; sets with <5 still-unused points skipped).
5. Order points along-track (dot products with the circle defined by point 0 and each other point). Fit quadratic `polyfit(dots[cidx], sindists[cidx], 2)` of sine-distance vs along-track coordinate; re-capture points within **1″** of the curve; iterate ≤10 times until stable or <3 points (discard if <5 remain).
6. Endpoint rejection: if the first (resp. last) inter-point gap exceeds 10/11 of the total track length (≈10× the rest combined), drop that endpoint point.
7. Merging: sets sharing ≥3 already-used points are merged into the existing tracklet ID (paper §1.3; code has `merge = tracklet_names[cidx & used].unique()[0]` branch with TODO comments — read the exact condition before porting).
8. ID format: `TRCK_<YYYYMMDD_HHMMSS of jd>_<NN>` e.g. `TRCK_20210604_093609_00`; counter per exposure.

Output: DataFrame of `(candid, tracklet)` with empty IDs filtered out (`F.col("tracklet") != ""`). No magnitude/time-order information is used inside the exposure — purely geometric, because individual flash times within the 30 s exposure are unknown.

### 1.4 Outputs / access

- Per-alert: `tracklet` string column in the broker's indexed table (not a livestream science-module field).
- Public API (paper App. B): `POST https://fink-portal.org/api/v1/tracklet` with JSON `{"date": "2021-09-09", "output-format": "json"|"csv"}` (date may be partial, e.g. `"YYYY-MM-DD hh"`). Current API base is documented at https://api.ztf.fink-portal.org/ .
- NORAD cross-ID (paper §2.1, **not** in the broker code): daily TLEs from space-track.org propagated with Skyfield to exposure start/end; reject if start position >20° from first tracklet point, or great-circle-normal angle >1°, or mean point-to-satellite-circle distance >300″; take minimum-distance association. Result: 3,841/6,450 tracklets (60%) matched, 308 unique NORAD IDs, 97% inactive/debris.

### 1.5 Porting guidance and pitfalls

- **Port:** `apply_tracklet_cuts` logic (rewrite in pandas/parquet) and `extract_tracklet_number` (pure numpy+astropy; drop Spark `applyInPandas`). Complexity is O(N²) per exposure in pairs — fine at ~3 median candidates/exposure post-cut, but cap N (paper notes false-association probability 1e-5 at 50 candidates/exposure for ≥5-point tracks).
- **Do not port** the Spark/HBase plumbing. Group by exposure key that equals (field, rcid, jd/pid) — grouping by `jd` alone merges simultaneous quadrant exposures only if jd is identical; safer to group by the exposure identifier available in our parquet (`pid` or field+rcid+jd).
- The routine only finds **trains of ≥5 flashes in one exposure**. Isolated single flashes (our Q1/Q3 sample) are exactly what it discards — use its cuts to build the candidate pool, then keep non-tracklet members as the "unexplained/single" population, and tracklet members as the positive-control glint sample.
- `ndethist==1` caveat applies (§5.2).

---

## 2. `earthshadow` (Guy Nir)

### 2.1 Identity

- Repo: https://github.com/guynir42/earthshadow — branch `main`, **MIT licence** (repo page + `pyproject.toml` classifier "License :: OSI Approved :: MIT License").
- HEAD read 2026-12-22: `6e7d52d62205d1a0dc9117cae90e4a9b738c20a1` "update requirement for pillow", **2023-10-06** (27 commits total; nothing newer).
- Version **1.0.5** (`pyproject.toml`), `pip install earthshadow`, PyPI: https://pypi.org/project/earthshadow .
- Dependencies (`pyproject.toml`): `numpy`, `astropy`, `matplotlib`; Python ≥3.8. Single module: `src/earthshadow.py` (24,721 bytes, 729 lines) + `src/__init__.py`. Tests: `tests/test_shadow.py` (7,410 bytes). Demo: `demo.ipynb`. README: https://raw.githubusercontent.com/guynir42/earthshadow/main/README.md .

### 2.2 Shadow model — cylinder, no cone taper, refraction by hand

From `src/earthshadow.py` (read in full):

- Constants: `EARTH_RADIUS=6371 km`; `LEO=300 km+Re`; `MEDIUM=1000 km+Re`; `GPS=26600 km` (geocentric, **not** +Re — inconsistent with LEO/MEDIUM convention); `GEO=42164 km`; `HIGH=2×GEO`. Defaults: `time='now'`, `obs='Palomar'`, `orbit=GEO` (=42164 km geocentric).
- **Radius:** `get_shadow_radius()` = `arcsin(EARTH_RADIUS/orbit)` — i.e. a **cylinder** of radius Re around the anti-sun axis, evaluated at the chosen orbital distance. There is **no umbra cone taper** (no `(1 − r/L_umbra)` factor) and **no penumbra**. GEO ⇒ 8.7°.
- **Centre:** `get_anti_sun(time)` = Sun position rotated 180°: `ra = (sun.ra+180°) mod 360`, `dec = −sun.dec`, frame GCRS (obstime), with `distance=orbit` attached if orbit given. `get_shadow_center()` transforms that point to topocentric CIRS at the observer and re-labels the resulting RA/Dec as ICRS (no distance) — a parallax-shifted centre as seen from the surface.
- **Per-target distance:** `dist_from_shadow_center(ra, dec, time, orbit, obs, …)` converts each target direction to a ray from the observer (observer position obtained via a zenith AltAz→GCRS point at distance 0), intersects the ray with the sphere of radius `orbit` centred on Earth (choosing the nearer-|range| intersection), then computes the separation between that 3-D point and the anti-sun point at distance `orbit`. Default output is the **geocentric** angle (as seen from Earth's centre); multiply/compare consistently (below).
- **Refraction:** *not modelled*. The README/docstrings state atmospheric refraction lets light penetrate ~1–2° into the geometric shadow, so users should require `dist < radius − 2°` for a "safely dark" classification. `show_shadow_region(..., edge=2°)` visualises exactly this convention (0 outside geometric shadow, 1 inside `radius−edge`, linear transition in the fringe). Villarroel et al. use the same convention: geometric ≈8.5–9° at GEO, dark-full-shadow (DFS) taken as ρ<6° (§4).

### 2.3 API (exact functions to call)

```python
from earthshadow import (get_shadow_center, get_shadow_radius,
                         dist_from_shadow_center, get_anti_sun,
                         get_observer_opposite_sun, show_shadow_region)
# interpret_time / interpret_orbit / interpret_observatory also exported; src/__init__.py re-exports *
```

- `get_shadow_center(time=None, obs=None, orbit=None, geocentric_orbit=True) -> SkyCoord` (ICRS ra/dec, no distance).
- `get_shadow_radius(orbit=None, geocentric_orbit=True, geocentric_angle=True) -> Quantity[deg]`. Default angle is **geocentric**; pass `geocentric_angle=False` for topocentric (surface) angle via `geocentric_to_topocentric_angle`.
- `dist_from_shadow_center(ra, dec, time=None, orbit=None, obs=None, geocentric_orbit=True, geocentric_output=True, verbose=False)` — ra/dec scalar or array (deg or Quantity); `time` scalar only (float = JD UTC, ISO string, `"now"`, `datetime`, or astropy `Time`); `obs` = site-name string (`EarthLocation.of_site`), `EarthLocation`, or `(lon_deg, lat_deg, alt_m)` tuple. Returns Quantity[deg], same shape as input.
- `get_anti_sun(time=None, orbit=None, geocentric_orbit=True) -> SkyCoord` (GCRS).
- `get_observer_opposite_sun(time=None, latitude=0, altitude=None) -> EarthLocation` (test helper: site under the anti-sun point).
- `topocentric_to_geocentric_angle(angle, orbit=None, …)` / `geocentric_to_topocentric_angle(angle, orbit=None, …)`: `arcsin(sin(angle)·orbit/(orbit+Re))` and inverse — assumes angle measured overhead (sine law), small-angle approx. fine.
- `interpret_orbit`: strings `LEO/GPS/MEDIUM/HIGH/GEO` (also long forms, `_`/`-`/space stripped); float/Quantity = km **geocentric** unless `geocentric_orbit=False` (then +Re added). Unknown strings fall through and will error.
- `show_shadow_region(time, obs, orbit, ra_range, dec_range, edge=2deg, multiplier=4) -> Axes` (matplotlib heatmap).

> ⚠️ **README vs code drift:** README advertises `show_skymap(...)`; the current `src/earthshadow.py` on `main` contains no `show_skymap` (file ends `show_shadow_region` + `__main__` demo). README also describes MEDIUM as "1000" without clarifying it is 1000 km **above** the surface in code (7371 km geocentric).

### 2.4 Concrete test vectors (from `tests/test_shadow.py`, read in full)

Use these to cross-check the independent implementation (tolerances as asserted):

| # | Call | Expected |
|---|---|---|
| 1 | `get_shadow_radius()` (default GEO) | **8.7° ± 0.1°** |
| 2 | `get_shadow_radius(42000)` | = GEO value ±0.1° |
| 3 | `get_shadow_radius(13000)` | > 2 × GEO radius |
| 4 | `get_shadow_radius(6000)` | raises `ValueError` ("below Earth radius") |
| 5 | `get_shadow_radius(6000, geocentric_orbit=False)` | > 3 × GEO radius |
| 6 | `get_shadow_radius(300, geocentric_orbit=False)` (= LEO) | > 5 × GEO radius; `get_shadow_radius("LEO")` matches ±0.1° |
| 7 | `topocentric_to_geocentric_angle(5°)` default & `orbit=42000` | **4.31° ± 0.1°** |
| 8 | `geocentric_to_topocentric_angle(5°)` default & `orbit=42000` | **5.75° ± 0.1°** |
| 9 | same pair, `orbit=13000` | 3.35° / 7.46° (±0.1°) |
| 10 | same pair, `orbit=1e6 km` | 5.0° / 5.0° (±0.1°) |
| 11 | `dist_from_shadow_center(10, 20, time=Time("2021-09-29T08:00:00"))` | invariant (<0.01°) to: Quantity vs plain floats, list vs array inputs; `obs="Palomar"` and `obs=(-116.863, 33.356, 1700)` match default <0.01°; `obs="Paranal Observatory"` differs by **>1°** |
| 12 | `get_shadow_center(Time("2023-09-23T00:00:00"), obs=get_observer_opposite_sun(t), orbit="GEO")` vs anti-sun | separation **<0.2°** (same for `2021-05-12T18:00:00`) |
| 13 | `get_shadow_center(Time("2021-09-29T08:00:00"), obs="palomar", orbit="GEO")` vs anti-sun | separation = **5° ± 0.1°** (parallax at Palomar at local midnight, equinox) |
| 14 | `test_observer_under_shadow`, `t=2021-09-23T12:00:00`, obs = opposite-sun site | anti-sun altitude >89°; `dist(anti.ra, anti.dec) < 0.1°` (geocentric output) |
| 15 | same, target offset +5° in Dec from anti-sun | geocentric dist = 5°×0.87 ±0.2° (≈4.35°); `geocentric_output=False` ⇒ 5° ±0.2° |
| 16 | same, target offset +5° in RA | `dist/cos(dec) = 5°×0.87 ±0.2°` geocentric; =5°±0.2° topocentric |
| 17 | same t, observer offset to latitude 30° from sub-antisolar point, target at anti-sun | topocentric dist = **5° ± 0.1°** at GEO; **>8°** at GPS orbit |
| 18 | `get_anti_sun` input equivalence | `Time` vs its JD float vs default-now vs `datetime.utcnow()` agree <1″ (contemporaneous calls) |

Note vectors 15–16 encode the geocentric↔topocentric contraction factor `(orbit)/(orbit+Re)` ≈ 0.87 at GEO — the single most likely place for an independent implementation to differ if frames are mixed.

### 2.5 Pitfalls

- **Frame pairing is the whole game.** `dist_from_shadow_center(geocentric_output=True)` must be compared with `get_shadow_radius(geocentric_angle=True)`, and topocentric with topocentric. Mixing them shifts the boundary by ~13% at GEO (vector 15).
- **Cylinder vs cone:** earthshadow's 8.7° at GEO is `arcsin(Re/42164)`. Doherty's umbra-cone value is 8.50° (§3.3). Difference ≈0.2° — small vs the 2° refraction margin, but must be stated in the preregistration; our two implementations will differ by this unless both implement the same convention. Villarroel et al. quote "8–9°" total, DFS ρ<6°.
- **Altitude parameter is geocentric radius by default.** For the plan's altitude grid (2,000 / 10,000 / 20,000 km *altitude* and GEO 42,164 km *radius*), pass `orbit=altitude, geocentric_orbit=False` or `orbit=42164` geocentric — do not mix. (Plan §Phase 2 says "42,164 km orbit radius".)
- `interpret_time` treats only Python `float` as JD (numpy scalars/ints fall through unchanged and may fail downstream); scalar time only — group candidates by night/exposure before calling, or loop.
- `EarthLocation.of_site("Palomar")` relies on astropy's site registry; the tuple form `(-116.863, 33.356, 1700)` (lon, lat, alt m) is explicit and reproducible — prefer it.
- `get_shadow_center` returns ra/dec with **no distance**, fitted via CIRS→ICRS relabelling; do not feed it back into 3-D intersections expecting a distance.
- Performance: each `dist_from_shadow_center` call recomputes `get_sun` and frame transforms; for millions of alerts, cache per-exposure centre/radius and use vectorised separation on the sphere intersection — or just call per unique `jd` with arrays.

---

## 3. Doherty 2026 POSS-I replication (arXiv:2604.00056)

### 3.1 Paper

- Brian Doherty, "Independent Replication of Nuclear Test-Transient Correlations and Earth Shadow Deficit in POSS-I Photographic Plates", arXiv:2604.00056v1, 2026-03-31. https://arxiv.org/abs/2604.00056 , HTML https://arxiv.org/html/2604.00056v1 , PDF https://arxiv.org/pdf/2604.00056 . Licence on HTML: CC BY 4.0.
- Data: VASCO catalogue provided on request by Bruehl/Villarroel (not plate re-detection): **107,875 transients, 635 plates**, J2000 RA/Dec + UTC timestamps; daily-count file: 2,718 observation days 1949-11-19→1957-04-28, 107,862 transients (small discrepancy vs catalogue count is in the paper §2.1).
- Headline shadow result: **499/107,875 = 0.46%** in shadow (full), **142/31,525 = 0.45%** (centre-of-plate subset: within 2° of per-plate centre computed by unit-vector averaging of source positions per plate; retains 29.2%).

### 3.2 Shadow test as implemented in the paper (§3.4)

1. Sun apparent position via Meeus algorithm (~1′), validated vs JPL Horizons on 100 random dates to 0.02°.
2. Anti-sun: `RA_shadow = RA_sun+180°`, `Dec_shadow = −Dec_sun` (geocentric; **no topocentric parallax**).
3. Haversine separation transient↔shadow centre.
4. In-shadow iff separation **< 8.50°**, where the cone geometry is explicit:
   `R_umbra = Re·(1 − r_GEO/L_umbra) = 6234 km`, `θ = arcsin(R_umbra/r_GEO) = 8.50°`, with Re=6371 km, r_GEO=42,164 km, L_umbra≈1,380,000 km.
   This is a true **umbra-cone taper**, unlike earthshadow's cylinder (8.7°) — see §2.5.

### 3.3 Denominator (expected in-shadow fraction) — two versions in the paper (§4.6)

- **Hemispheric (naive): ~1.4%** — solid angle of shadow cone relative to visible hemisphere.
- **Plate-coverage (conservative, the one to reuse): 0.78%.** For each of the 635 plates: plate centre + observation time; check whether the plate's **2° centre-of-plate field** overlaps the shadow cone at that time; found 9 plates with any overlap (2 fully in, 7 partial), total overlap **62.4 sq deg of 7,980 sq deg** total plate area ⇒ expected fraction 0.78%, vs observed 0.45–0.46%.

Note the denominator uses a 2°-radius field per plate (area π·2²≈12.6 sq deg × 635 ≈ 7,980 ✓), i.e. it is *not* full POSS-I plate area (~6.5°×6.5°) — a deliberate conservative choice tied to the centre-of-plate subset definition.

### 3.4 Code/data availability — the printed repo is dead; VASCO-ML is the live substitute

- Paper Data Availability (HTML v1): `https://github.com/dca-doherty/VASCO-Replication.git`; PDF text shows `dcadoherty/VASCO-Replication.git`. **Both returned HTTP 404 on 2026-12-22** (repo root, `tree/main`, `tree/master`, raw README/main+master) **[observed]**. Treat as private/renamed/deleted; do not cite as accessible.
- **Live replacement:** `dca-doherty/VASCO-ML` — https://github.com/dca-doherty/VASCO-ML (companion to Bruehl, Doherty, Streblyanska & Villarroel 2026, *Scientific Reports* in press, per its README).
  - HEAD read 2026-12-22: `main` @ `da491087de97de4e024bb6ba4f7dbe850118e64a` (2026-12-10).
  - **MIT licence** (`LICENSE`: "Copyright (c) 2026 Brian …"; README: "MIT License for code. Research datasets … made available for reproducibility … cite the paper").
  - Catalogue file: `data/SUPERVIKTIG_HELAVASCO_validated_v4.csv` (15,421,549 bytes, **107,875 rows**) with columns:
    `ra, dec, obs_date, plate_quality, near_defect, psf_ratio, psf_verdict, n_comparison_stars, elongation, compactness, sharpness, snr, candidate_score, classification, diff_verdict, in_red_only, in_blue_only, ml_probability, ml_prediction, ml_confidence`.
    ⚠️ This file has **date only** (`obs_date`, e.g. `1954-09-03`), no time-of-night, no plate ID column in the header.
  - Also `data/vasco_catalog_v2.0.0.csv` (7,165,948 bytes) with columns `RA, Dec, Name, prob, NEW_UT` (e.g. `1952-08-22T09:57:00`; `Name=XE002` repeats — plate/exposure name **[unverified]**), plus `data/brian_plate_aware_control_sample.csv`, `alina_control_sample_v2.0.0.csv`, `poss_i_observing_dates_strict.csv` (370 dates), nuclear-test and weather CSVs. `reproduce.py --verify-only` checks 22 numbers including "N candidates = 107875".
  - Shadow code: `MLscripts/shadow_deficit_deciles.py` (+ exploratory `shadow_deficit_analysis_all_red.py` **[not read in full]**). Key settings as coded:
    - `EXPECTED_SHADOW_FRAC = 0.00692` (0.692% = 433/62,600; "plate-aware Monte Carlo, 626 plates × 100 positions" per README config section — **differs from the arXiv paper's 0.78%**; 626 vs 635 plates).
    - `PENUMBRA_DEG = 8.50` (hard-coded cone half-angle), GEO altitude 35,786 km.
    - Sun position via a low-precision Meeus series (`sun_position(jd)`); anti-sun taken **geocentric** (`as_ra=(sun_ra+180)%360, as_dec=−sun_dec`) at **08:00 UTC on the observation date** for every transient that date (`compute_shadow_seps` groups by unique date). A topocentric helper `topocentric_antisun()` is defined in the file but **not used** by `compute_shadow_seps`, despite log messages saying "topocentric 3D" — flag this inconsistency if reusing.
    - `precess_j2000()` is also defined but unused in the decile path (catalogue RA/Dec used as-is against the epoch-of-date anti-sun).
    - Tests: per-decile one-sided `binomtest` vs 0.692% (Bonferroni 0.005), D9-vs-pooled two-proportion z. Headline ML-repo numbers (README): D9 (top ML-probability decile) shadow fraction **0.310% vs 0.692% expected (−55.2%, p=2.0e-07)**.

### 3.5 Pitfalls for our Q4 reuse

- Catalogue has **no per-transient UT time** in the 107,875-row file: shadow separation must use an assumed time (they use 08:00 UTC ≈ Palomar midnight) — sensitivity to this choice (±0.5° anti-sun shift per ±2 h) should be tested; `vasco_catalog_v2.0.0.csv`'s `NEW_UT` may give times **[unverified column semantics]**.
- Centre-of-plate subset requires plate centres; with no plate ID in the main CSV, centres must be reconstructed by grouping (date+position clustering) or taken from `vasco_catalog_v2` `Name` **[unverified]**.
- Denominators differ across Doherty outputs (1.4% hemispheric / 0.78% paper plate-coverage / 0.692% ML-repo Monte Carlo). For Palomar Now Q4 we should recompute the denominator exposure-weighted from actual plate pointings/times with our two shadow implementations, and report Doherty's numbers only as replication targets.

---

## 4. `neorion` (Villarroel et al. 2025, MNRAS 546, staf1158)

### 4.1 Public? No code found.

- Paper: Villarroel, Watters, et al. 2025, MNRAS 546(2), staf1158 — https://doi.org/10.1093/mnras/staf1158 ; arXiv:2510.17907 https://arxiv.org/abs/2510.17907 (HTML read: https://arxiv.org/html/2510.17907v1).
- Paper §3.2: "using a software package called NEOrion that was developed in-house" (footnote: "Neorion is an ancient Greek word for 'shipyard'"). Data Availability (§5) lists only IRSA ZTF images — **no code repository, no licence**.
- Web/GitHub searches for `"NEOrion"`, `"neorion"`, `neorion photutils ZTF` on 2026-12-22 returned only the paper and unrelated photutils repos **[observed; exhaustive absence cannot be proven — mark "not public as far as searchable"]**.

### 4.2 What NEOrion does (from paper §3.2, Tables 1, 6, 7 — enough to re-implement)

Image-level (not alert-level) search on raw ZTF FITS, using `photutils` segmentation:

1. **Detection:** 3σ above adaptive (spatially varying) background; minimum segment area 9 connected pixels. Images with `INFOBITS ≥ 33554432` discarded.
2. **Characterisation per segment:** S/N `q = F/(σ·A)` (σ from 3σ-clipped image), orientation ψ, semi-major/minor σ_a/σ_b, elongation η=σ_a/σ_b, ellipticity ε=(σ_a−σ_b)/σ_a, area A, equivalent radius, Gini G, peak pixel p. (A further quantity Υ in condition c₁₂ is used but its definition is in a part of §3.2 not captured in the read range — check the PDF before re-implementing c₁₂ **[unverified definition]**.)
3. **Catalogue matching:** nearest-neighbour distances `d_nn` between unmatched detections (repeat detections at same position ⇒ likely slow/uncatalogued source — c₂ exploits this) and `d_cat` to catalogued objects.
4. **Samples:** A = alert-based (678 images within 8° of shadow centre; §5.1); B = images with `b>20°` and ρ<6.5° (224,168 images, pre-2024-04-15); C = control, ecliptic latitude β>84° (326,823 images).
5. **Filter subsets** (Table 7; conditions Table 6: c₁ p<3e4; c₂ d_nn>10″; c₃ d_cat>5″; c₃′ >20″; c₄ edge>20 pix; c₆ q>5; c₆′ q>10; c₇ ρ<6°; c₈ ε<0.15 or 5°<|ψ|<85°; c₉/c₉′/c₉″ G>0.1/0.2/0.5; c₁₀ 10<A<1000; c₁₁ η>10; c₁₂ 0.3<Υ<1.3):
   - I: c₃∧c₅∧c₇ → 3,734,423 (B)
   - II: c₁∧c₃∧c₄∧c₅∧c₇∧c₆∧c₈∧c₉∧c₁₀∧c₁₂ → 614,556
   - III (bright isolated): c₁∧c₂∧c₃′∧c₄∧c₅∧c₆′∧c₇∧c₈∧c₉′∧c₁₀∧c₁₂′ → 16,693
   - IV (bright elongated): c₁∧c₂∧c₄∧c₅∧c₆∧c₇∧c₈∧c₁₁∧c₁₂′ → 5,940
   (c₅: location visited >10 times across bands; c₇ unused for control C.)
6. **Shadow:** JD + J2000 coords via Nir's `earthshadow` (§3.1.1): Sample A ρ<8.5° (GEO geometric), B/C DFS ρ<6°. Result: 262/11,029 (2.4%) in shadow in Sample A; **no flash trains found in B**, readily found in C (ecliptic pole) — their positive/negative control pattern. Manual review only; explicitly "rather than produce an exhaustive catalogue".
7. **Sample A candidate definition** (alert-based, from Andreoni-courtesy survey, 2019-07-01→2022-08-01): one-off transients; each alert's image must contain ≥5 other single-detection alerts; discard sources within 1.5″ of a catalogued object and within 10″ of catalogued asteroids; fields with E(B−V)>0.3 (Planck, field centre) excluded. ⇒ 11,029 candidates.

### 4.3 Pitfalls if re-implementing

- NEOrion works on **science images**, not difference images/alerts — its candidate pool (including unflagged sources below alert threshold, and sources on masked/edge pixels) is *not* comparable to an alert-stream `ndethist==1` sample. For Palomar Now Q1/Q2 (alert-based, exposure-weighted denominator) we should treat NEOrion only as a completeness cross-check/method reference, and state that its code is unavailable.
- Their ρ (distance from shadow centre) for image samples is field/centre-based in places (Table 1 "images residing within 8°") vs per-detection in subsets — read the PDF §3.2 carefully before copying thresholds.

---

## 5. ZTF alert-stream single-detection selection and schema fields

### 5.1 Reference schema

- Avro schema (v4.01): https://zwickytransientfacility.github.io/ztf-avro-alert/schema.html ; repo https://github.com/ZwickyTransientFacility/ztf-avro-alert (`schema/alert.avsc`, `candidate.avsc`, `prv_candidate.avsc`, `fp_hist.avsc`, `cutout.avsc`).
- Explanatory supplement / cautionary notes: https://irsa.ipac.caltech.edu/data/ZTF/docs/ztf_explanatory_supplement.pdf , https://irsa.ipac.caltech.edu/data/ZTF/docs/ztf_extended_cautionary_notes.pdf (ndethist note §16 — snippet-verified **[unverified full text]**).

### 5.2 `ndethist==1` — what it does and the trap

Schema definition: *"Number of spatially-coincident detections falling within 1.5 arcsec going back to beginning of survey; only detections that fell on the same field and readout-channel ID where the input candidate was observed are counted. All raw detections down to photometric S/N ~3 are included."*

Pitfalls:

1. **At-alert-time value:** `ndethist` in a packet counts history *up to that packet*. A source detected again next month still had `ndethist==1` in its first packet. For a survey-wide "no other detection ever" definition (plan Phase 2), we must group all packets by position ourselves and count detections both before **and after** — do not rely on the packet field alone. Fink's tracklet code uses the packet field as-is (§1.2).
2. **Same field+rcid only:** a repeat detection on a different field/quadrant covering the same sky position does not increment `ndethist`. Cross-field repeats must be caught by our own positional grouping.
3. `prv_candidates` is only a 30-day cone search and is **not** the ndethist history (cautionary note 16). `ncovhist` (times the position fell on any field/rcid since survey start) gives the coverage count for the denominator side, again same-field/rcid-scoped per schema text for ndethist; check supplement for ncovhist scope **[partially unverified]**.
4. `jdstarthist`/`jdendhist`: earliest/latest JD among the counted history (for ndethist==1, both ≈ jd of first detection).

Public selection examples to reuse: Karpov Listing 1 + Fink code (§1.2); Villarroel Sample A (§4.2 item 7). No standalone "single-detection" library was found; the pattern is a field cut in pandas/Spark.

### 5.3 Requested fields — meaning and cut relevance

All from `ztf.alert.candidate` unless noted §5.1 (schema v4.01 wording condensed):

| Field | Contents | Use in our cuts |
|---|---|---|
| `jd` | JD at **start** of exposure [days] | Exposure time for shadow/TLE propagation; use mid-exposure jd+exptime/2 for geometry. |
| `jdstarthist` (+`jdendhist`) | Earliest/latest JD of the ndethist history | Verify single-detection span; =jd if truly first. |
| `ndethist` | # coincident detections ≤1.5″ since survey start, same field+rcid, S/N≳3 | Primary one-off cut `==1` (with §5.2 corrections via own grouping). |
| `ncovhist` | # times position fell on a field/rcid since survey start | Coverage denominator per position; isolates "never re-observed" vs "observed, not detected". |
| `rb` | RealBogus score 0–1 (original classifier; `rbversion` given) | Fink gate `rb>0.55` (Karpov §1.1). |
| `drb` | Deep-learning RealBogus 0–1 (`drbversion`) | Available from 2019-07-01 (Villarroel Sample A start); prefer for post-2019 sample, freeze version. |
| `fwhm` | Gaussian-core FWHM from SExtractor [pixels] (~2″ seeing ⇒ ~2 pix) | Star-like shape cut vs per-image stellar FWHM; cosmic-ray rejection (too narrow). |
| `elong` | `aimage/bimage` (windowed RMS major/minor axis) | Point-source cut (elong≈1); streak/glint-train members still ≈1 individually. |
| `classtar` | SExtractor star/galaxy score | Weak star-shape prior; noisy at faint mags — use with fwhm/elong, not alone. |
| `sgscore1` | PS1 star/galaxy score of nearest PS1 source (1=star) | Reject if nearest PS1 source is star-like **and** close (with distpsnr1). |
| `distpsnr1` | Distance to nearest PS1 source [arcsec] (≤30″ search) | Plan cut: no Gaia/PS source within 1.5″ ⇒ use distpsnr1>1.5 (PS1) + our own Gaia cone search (alert only carries Gaia DR1 `neargaia` ≤90″). |
| `ssdistnr` | Distance to nearest known Solar System object [arcsec]; **−999 if none** | Asteroid rejection; sentinel handling mandatory. |
| `ssmagnr` | Mag of nearest SSO (usually V, MPC); −999 if none | Brightness plausibility of SSO match. |
| `ssnamenr` | Name of nearest SSO; string `'null'` if none | Fink cut `=='null'`; equivalent to ssdistnr sentinel. |
| `isdiffpos` | `'t'`/`1` positive (sci−ref); `'f'`/`0` negative | Keep `'t'` only (flashes are positive). |
| `nbad` | # prior-tagged bad pixels in 5×5 stamp | Fink gate `nbad==0`. |
| `magpsf` (+`sigmapsf`, `diffmaglim`) | PSF-fit mag; 5σ diff-image limit | Brightness/completeness; `magpsf−diffmaglim` depth margin. |
| `field` | ZTF field ID (1,338 fields) | Exposure grouping; ndethist scope; denominator key. |
| `rcid` | Readout channel 0–63 (CCD-quadrant) | ndethist scope; quadrant-edge artifact checks (with `xpos`/`ypos`, `mindtoedge`). |
| `programid` | Program ID (public / collaboration / Caltech) | **Denominator must match alert program** (plan §5 warning): public alerts ⇒ public-program exposures only in IRSA metadata denominator. |
| `distnr`, `magnr` | Distance [pix] / mag of nearest reference-catalogue source ≤30″ | Karpov locus cut (§1.2). |
| `fid` | Filter 1=g, 2=r, 3=i | Per-filter rates; glint colour checks. |
| `pid`, `nid` | Processing ID / night ID | Exposure key (pid) for tracklet grouping and denominator join; night bootstrap unit (nid). |
| `exptime` | Integration time [s] | Mid-exposure time; flash-duration dilution. |

Top-level packet: `objectId` (same object across packets within 1.5″ assignment), `candid` (unique per subtraction candidate — use as alert key), `prv_candidates` (30-day history), `fp_hists` (forced photometry, v4/2023+ — useful for "was anything there at other epochs" on survivors), cutouts (science/template/difference FITS stamps).

### 5.4 Recommended frozen selection (synthesis of §1.2 + §4.2 + plan Phase 2)

```
isdiffpos=='t' AND nbad==0 AND drb>=thr (freeze; report rb too)
AND own-position-group count over full survey == 1   (not packet ndethist alone; also require packet ndethist==1)
AND ssnamenr=='null' AND ssdistnr>10" (own SkyBoT/MPC check on survivors)
AND outside Karpov locus (distnr/magnr/magpsf)
AND elong & fwhm consistent with same-image stars; classtar high
AND distpsnr1>1.5" AND no Gaia DR3 source <1.5" (own cross-match)
AND programid == public-programme set used for denominator
AND NOT in Fink tracklet table (or: flag tracklet_id as positive-control label)
```
Every step counted in the cut-flow (plan rule 6).

---

## 6. What to port vs re-implement (checklist for Phase 3–6)

1. **Port (with attribution/licence):**
   - Fink tracklet geometry core — `extract_tracklet_number` → plain python function `(ra, dec, jd) -> tracklet_id per point`; Apache-2.0. Keep thresholds (10″ pair, 5″ circle, ≥5 pts, 1″ quadratic refine, endpoint rule) frozen and citable.
   - earthshadow — `pip install earthshadow==1.0.5` (MIT) for the primary shadow implementation; pin commit `6e7d52d`.
   - VASCO-ML catalogue CSV + Doherty shadow *concepts* (cone angle, plate-coverage denominator) — MIT code; cite Bruehl et al. 2026 + Doherty 2026.
2. **Re-implement independently (required by plan rule 3):** shadow geometry from scratch (cylinder and cone variants), validated against §2.4 vectors 1–17 and Doherty's 8.50° cone; NEOrion-style image segmentation only if needed as completeness check (photutils `segmentation` is public Apache/BSD — the NEOrion wrapper is not).
3. **Do not rely on:** `VASCO-Replication` repo (404), NEOrion code (unavailable), packet `ndethist` alone (§5.2), README's `show_skymap` (§2.3).

## Sources (primary, read 2026-12-22)

- Fink tracklet code: https://raw.githubusercontent.com/astrolabsoftware/fink-broker/master/fink_broker/ztf/tracklet_identification.py ; issue https://github.com/astrolabsoftware/fink-broker/issues/477 ; fink-science tree https://github.com/astrolabsoftware/fink-science/tree/master/fink_science/ztf
- Karpov & Peloton 2022: https://arxiv.org/abs/2202.05719 , https://arxiv.org/html/2202.05719v1
- earthshadow: https://github.com/guynir42/earthshadow , https://raw.githubusercontent.com/guynir42/earthshadow/main/src/earthshadow.py , https://raw.githubusercontent.com/guynir42/earthshadow/main/tests/test_shadow.py , https://raw.githubusercontent.com/guynir42/earthshadow/main/pyproject.toml , https://pypi.org/project/earthshadow
- Doherty 2026: https://arxiv.org/abs/2604.00056 , https://arxiv.org/html/2604.00056v1
- VASCO-ML: https://github.com/dca-doherty/VASCO-ML , https://raw.githubusercontent.com/dca-doherty/VASCO-ML/main/MLscripts/shadow_deficit_deciles.py , https://raw.githubusercontent.com/dca-doherty/VASCO-ML/main/data/SUPERVIKTIG_HELAVASCO_validated_v4.csv (header)
- Villarroel et al. 2025 (MNRAS staf1158): https://arxiv.org/abs/2510.17907 , https://arxiv.org/html/2510.17907v1 , https://doi.org/10.1093/mnras/staf1158
- ZTF schema: https://zwickytransientfacility.github.io/ztf-avro-alert/schema.html , https://github.com/ZwickyTransientFacility/ztf-avro-alert
- STDWeb (negative result): https://github.com/karpov-sv/stdweb