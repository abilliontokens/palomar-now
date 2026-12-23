# Dossier: candid 1216356905115015011 (tuning)

- **Proposed tier: 1** -- single unexplained event
  - no checklist item explains the flash; single unexplained event
- Object: `ZTF20aaxvyjz`  band r (fid 2), magpsf 18.936309814453125, pid 1216356905115
- Position RA 217.7401117 Dec -21.7407095  (2020-05-01T08:34:11.998 mid-exposure, JD 2458970.8570833113)
- Night: 20200501 (blind: tuning); group (flash table): unexplained

## Ways to explain it away

| Check | Status | Evidence |
|---|---|---|
| Known asteroid (alert ssdistnr/ssnamenr) | **excluded** | alert ssdistnr=-999.0 arcsec (> 10 arcsec) or sentinel. |
| Known asteroid (current catalogue) | **excluded** | asteroid_now=False (run_astlabel.py, today's MPCORB+comets). |
| Known Solar System object (SkyBoT/MPChecker) | **excluded** | No object within 10 arcsec. SkyBoT: no object returned; MPChecker: no object returned. |
| Unconfirmed object (MPC NEOCP list) | **not_checked** | flash is 2427 d old: the live NEOCP list only holds current candidates, so the check does not apply (MPChecker covers its date). |
| Uncatalogued moving object (mover pair) | **inconclusive** | pair only (rate 2.436598172492277 deg/day); the pair label's false rate is large and region-dependent (docs/movers.md), so it cannot explain a flash. |
| Catalogued satellite / debris (satmatch nearest miss) | **excluded** | no catalogued object within the MEO thresholds (best NORAD 44665: d_x=1949.251542128142 arcsec vs 31.8, d_a=1848.5851350378493 arcsec vs 82.0, TLE age 0.5492855412885547 d). |
| Glint train in the same exposure (>=3 unexplained, great circle 5 arcsec) | **excluded** | this flash is in no >=3-point same-exposure great-circle group of unexplained flashes. |
| Gaia DR3 star within 1.5 arcsec (propagated) | **excluded** | no Gaia DR3 source within 5 arcsec propagated (nearest 12.107690994085594 arcsec, 18 within 90 arcsec). |
| Bright-star ghost / halo (bright Gaia source nearby) | **excluded** | no G<10 Gaia source within 90 arcsec. |
| Bad image / subtraction (infobits, alerts per image) | **excluded** | infobits=0.0; 23 alerts in this image (median over the night's images: 7.0). |
| Cosmic ray / sharp artifact (C3/C6 scores) | **excluded** | point-like: fwhm_ratio=0.9227066758545804, elong=1.1333333253860474; drb=0.8034744262695312, rb=0.6485714316368103, nbad=0. |
| Quadrant edge / defect | **excluded** | mindtoedge=1072.3094482421875 px (C4 needs >= 20), nbad=0. |
| Moon scattered light | **excluded** | Moon sep 85.9 deg, illumination 0.55. |
| Known transient (TNS within 5 arcsec) | **excluded** | no TNS entry within 5 arcsec (public search (no API credentials set)). |
| Variable star / flare (Gaia variable flag or repeats) | **excluded** | no Gaia variable flag within 30 arcsec and no other kept alert within 5 arcsec. |
| Repeat detection at the same position (Tier-2 rule) | **excluded** | no other kept alert within 1.5 arcsec (C2 isolation also holds). |
| Seen once, position empty at other epochs | **excluded** | 3 other public image(s) at least as deep as the flash cover the position within +/-3 d, and no kept alert lies within 1.5 arcsec (kept tables hold ndethist<=2 plus a 1% sample). |
| Persistent source at the position (IRSA DR history) | **excluded** | no DR object with >=2 epochs within 2.5 arcsec (0 objects, 0 epochs within 5 arcsec). |
| Aircraft / meteor streak | **excluded** | elong=1.1333333253860474, fwhm_ratio=0.9227066758545804; a streak would elongate the profile. |
| Human visual inspection of the cutouts | **not_checked** | needs a person: shape, neighbours, trail or halo in cutout_science/template/difference.png. |
| PS1 / Gaia counterpart within 5 arcsec | **excluded** | nearest PS1 source (packet) at 8.21 arcsec, sgscore1=0.6673750281333923; Gaia within 5 arcsec: 0. The deep images themselves are not inspected automatically (see the links). |

## Shadow depth (`shadow_indep`, topocentric, mid-exposure)

Geocentric angle at 42,164 km: 0.8789918511229121 deg; umbra edge 8.428680377122049 deg; **DFS margin 7.549688525999137 deg** (DFS >= 2); in DFS: True.

| Orbit radius (km) | State | Geocentric angle (deg) | Umbra depth (km) |
|---:|---|---:|---:|
| 42164 | umbra | 0.8789918511229121 | 5531.307985145545 |
| 26371 | umbra | 5.053845935597226 | 3927.7565417325463 |
| 16371 | umbra | 12.346501456812994 | 2797.337920361056 |
| 8371 | umbra | 32.796695758572696 | 1804.5755315352071 |

Moon: separation 85.85237269367411 deg, illumination 0.5496558676259499, altitude 9.421834886911514 deg.

## Cutouts

- science: cutout_science.png (source: irsa)
- template: cutout_template.png (source: irsa)
- difference: cutout_difference.png (source: irsa)

![montage](cutout_montage.png)
- Legacy Survey deep image: [legacy_cutout.jpg](legacy_cutout.jpg)

## Alert packet

- jd: 2458970.8569097
- magpsf: 18.936309814453125
- sigmapsf: 0.15784817934036255
- fwhm: 1.75
- elong: 1.1333333253860474
- nbad: 0
- mindtoedge: 1072.3094482421875
- rb: 0.6485714316368103
- drb: 0.8034744262695312
- ndethist: 1
- ncovhist: 125
- n_prv_det: 0
- n_prv_ul: 10
- n_fp_hists: 0
- ssdistnr: -999.0
- ssnamenr: null
- distpsnr1: 8.211586952209473
- sgscore1: 0.6673750281333923
- neargaia: 12.091150283813477
- maggaia: 19.875045776367188
- scorr: 16.4672145843506
- classtar: 0.9869999885559082
- forced-photometry/coverage history: ncovhist=125, n_prv_det=0, n_prv_ul=10, jd history 2458970.8569097 .. 2458970.8569097
- IRSA DR history within 5 arcsec: 0 epochs, 0 objects (see dossier.json).

## Coverage near in time

IRSA images covering the position within +/-3 d: 4 (of which 4 in the public pid lists, 0 deeper and absent). Rows: `coverage_neighbours.csv`.

## Neighbouring ZTF alerts (kept tables, 5 arcsec slab)

0 alert(s) within 5 arcsec, 0 within 1.5 arcsec: `neighbours_5arcsec.csv`, `neighbours_1p5arcsec.csv`.

## Solar system, satellite, transient checks

- SkyBoT: ok=True, nearest sep None arcsec, n=0
- MPChecker: ok=True, nearest sep None arcsec, n=0
- NEOCP: ok=False, nearest sep None arcsec, n=0
- TNS: ok=True, nearest sep None arcsec, n=0
- Satellite nearest miss: NORAD 44665 (ATLAS 5 CENTAUR DEB, MEO), d_x 1949.251542128142 arcsec, d_a 1848.5851350378493 arcsec, TLE age 0.5492855412885547 d; matches thresholds: False.
- Mover: label 'pair' (flash_table), rate 2.436598172492277 deg/day, partners 1216272935115015007.
- Gaia DR3: 18 source(s) within 90.0 arcsec (nearest propagated 12.107690994085594 arcsec).

## Deep surveys

- Legacy Survey cutout: https://www.legacysurvey.org/viewer/jpeg-cutout?ra=217.7401117&dec=-21.7407095&layer=ls-dr10&pixscale=0.262&size=96
- Legacy viewer: https://www.legacysurvey.org/viewer/?ra=217.7401117&dec=-21.7407095&layer=ls-dr10&zoom=14
- Pan-STARRS: https://ps1images.stsci.edu/cgi-bin/ps1cutouts?ra=217.7401117&dec=-21.7407095&size=240&output_size=0&red=g&green=r&blue=i&orientation=N
- Shape: elong 1.1333333253860474, fwhm_ratio 0.9227066758545804 (streak-like: False).

## Provenance

- runtime: 16.1 s (this candidate; excludes the batch neighbour scan and Gaia prefetch)
- git revision: None  (code version at dossier build)
- Tier definitions: plan section 7. Tier 3 requires independent confirmation and is never automatic.
