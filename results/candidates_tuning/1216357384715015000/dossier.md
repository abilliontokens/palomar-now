# Dossier: candid 1216357384715015000 (tuning)

- **Proposed tier: 1** -- single unexplained event
  - no checklist item explains the flash; single unexplained event
- Object: `ZTF20aaxvwig`  band r (fid 2), magpsf 17.49484634399414, pid 1216357384715
- Position RA 218.973905 Dec -23.3032839  (2020-05-01T08:34:53.004 mid-exposure, JD 2458970.857557911)
- Night: 20200501 (blind: tuning); group (flash table): unexplained

## Ways to explain it away

| Check | Status | Evidence |
|---|---|---|
| Known asteroid (alert ssdistnr/ssnamenr) | **excluded** | alert ssdistnr=-999.0 arcsec (> 10 arcsec) or sentinel. |
| Known asteroid (current catalogue) | **excluded** | asteroid_now=False (run_astlabel.py, today's MPCORB+comets). |
| Known Solar System object (SkyBoT/MPChecker) | **excluded** | No object within 10 arcsec. SkyBoT: no object returned; MPChecker: no object returned. |
| Unconfirmed object (MPC NEOCP list) | **not_checked** | flash is 2427 d old: the live NEOCP list only holds current candidates, so the check does not apply (MPChecker covers its date). |
| Uncatalogued moving object (mover tracklet, >=3 epochs) | **excluded** | no same-night partner link (flash_table). |
| Catalogued satellite / debris (satmatch nearest miss) | **excluded** | no catalogued object within the LEO thresholds (best NORAD 30841: d_x=6326.473774257387 arcsec vs 88.1, d_a=0.0 arcsec vs 580.0, TLE age 0.6015608608722687 d). |
| Glint train in the same exposure (>=3 unexplained, great circle 5 arcsec) | **excluded** | this flash is in no >=3-point same-exposure great-circle group of unexplained flashes. |
| Gaia DR3 star within 1.5 arcsec (propagated) | **inconclusive** | nearest Gaia source 6278355293185593728 at propagated 4.3 arcsec, G=19.021831512451172: outside 1.5 arcsec but inside 5 arcsec; PSF wings / a faint companion cannot be excluded. |
| Bright-star ghost / halo (bright Gaia source nearby) | **excluded** | no G<10 Gaia source within 90 arcsec. |
| Bad image / subtraction (infobits, alerts per image) | **excluded** | infobits=0.0; 13 alerts in this image (median over the night's images: 7.0). |
| Cosmic ray / sharp artifact (C3/C6 scores) | **excluded** | point-like: fwhm_ratio=0.7949605702792122, elong=1.0203620195388794; drb=0.6813748478889465, rb=0.5128571391105652, nbad=0. |
| Quadrant edge / defect | **excluded** | mindtoedge=68.79560089111328 px (C4 needs >= 20), nbad=0. |
| Moon scattered light | **excluded** | Moon sep 87.5 deg, illumination 0.55. |
| Known transient (TNS within 5 arcsec) | **excluded** | no TNS entry within 5 arcsec (public search (no API credentials set)). |
| Variable star / flare (Gaia variable flag or repeats) | **excluded** | no Gaia variable flag within 30 arcsec and no other kept alert within 5 arcsec. |
| Repeat detection at the same position (Tier-2 rule) | **excluded** | no other kept alert within 1.5 arcsec (C2 isolation also holds). |
| Seen once, position empty at other epochs | **excluded** | 1 other public image(s) at least as deep as the flash cover the position within +/-3 d, and no kept alert lies within 1.5 arcsec (kept tables hold ndethist<=2 plus a 1% sample). |
| Persistent source at the position (IRSA DR history) | **excluded** | no DR object with >=2 epochs within 2.5 arcsec (2 objects, 281 epochs within 5 arcsec). |
| Aircraft / meteor streak | **excluded** | elong=1.0203620195388794, fwhm_ratio=0.7949605702792122; a streak would elongate the profile. |
| Human visual inspection of the cutouts | **not_checked** | needs a person: shape, neighbours, trail or halo in cutout_science/template/difference.png. |
| PS1 / Gaia counterpart within 5 arcsec | **inconclusive** | nearest PS1 source (packet) at 4.38 arcsec, sgscore1=0.9165830016136169; Gaia within 5 arcsec: 1. The deep images themselves are not inspected automatically (see the links). |

## Shadow depth (`shadow_indep`, topocentric, mid-exposure)

Geocentric angle at 42,164 km: 2.034918495949827 deg; umbra edge 8.42868040837341 deg; **DFS margin 6.3937619124235825 deg** (DFS >= 2); in DFS: True.

| Orbit radius (km) | State | Geocentric angle (deg) | Umbra depth (km) |
|---:|---|---:|---:|
| 42164 | umbra | 2.034918495949827 | 4681.0492374935175 |
| 26371 | umbra | 4.365065252403448 | 4243.584011662065 |
| 16371 | umbra | 11.498866918184437 | 3034.07490874611 |
| 8371 | umbra | 32.25540121093956 | 1871.0601637679383 |

Moon: separation 87.48429981502474 deg, illumination 0.5497111222655657, altitude 9.288526804882752 deg.

## Cutouts

- science: cutout_science.png (source: irsa)
- template: cutout_template.png (source: irsa)
- difference: cutout_difference.png (source: irsa)

![montage](cutout_montage.png)
- Legacy Survey deep image: [legacy_cutout.jpg](legacy_cutout.jpg)

## Alert packet

- jd: 2458970.8573843
- magpsf: 17.49484634399414
- sigmapsf: 0.15375769138336182
- fwhm: 1.5499999523162842
- elong: 1.0203620195388794
- nbad: 0
- mindtoedge: 68.79560089111328
- rb: 0.5128571391105652
- drb: 0.6813748478889465
- ndethist: 1
- ncovhist: 64
- n_prv_det: 0
- n_prv_ul: 5
- n_fp_hists: 0
- ssdistnr: -999.0
- ssnamenr: null
- distpsnr1: 4.376235008239746
- sgscore1: 0.9165830016136169
- neargaia: 4.370307445526123
- maggaia: 18.878501892089844
- scorr: 47.5597267150879
- classtar: 0.9869999885559082
- forced-photometry/coverage history: ncovhist=64, n_prv_det=0, n_prv_ul=5, jd history 2458970.8573843 .. 2458970.8573843
- IRSA DR history within 5 arcsec: 281 epochs, 2 objects (see dossier.json).

## Coverage near in time

IRSA images covering the position within +/-3 d: 2 (of which 2 in the public pid lists, 0 deeper and absent). Rows: `coverage_neighbours.csv`.

## Neighbouring ZTF alerts (kept tables, 5 arcsec slab)

0 alert(s) within 5 arcsec, 0 within 1.5 arcsec: `neighbours_5arcsec.csv`, `neighbours_1p5arcsec.csv`.

## Solar system, satellite, transient checks

- SkyBoT: ok=True, nearest sep None arcsec, n=0
- MPChecker: ok=True, nearest sep None arcsec, n=0
- NEOCP: ok=False, nearest sep None arcsec, n=0
- TNS: ok=True, nearest sep None arcsec, n=0
- Satellite nearest miss: NORAD 30841 (FENGYUN 1C DEB, LEO), d_x 6326.473774257387 arcsec, d_a 0.0 arcsec, TLE age 0.6015608608722687 d; matches thresholds: False.
- Mover: label '' (flash_table), rate None deg/day, partners .
- Gaia DR3: 25 source(s) within 90.0 arcsec (nearest propagated 4.309794391642519 arcsec).

## Deep surveys

- Legacy Survey cutout: https://www.legacysurvey.org/viewer/jpeg-cutout?ra=218.973905&dec=-23.3032839&layer=ls-dr10&pixscale=0.262&size=96
- Legacy viewer: https://www.legacysurvey.org/viewer/?ra=218.973905&dec=-23.3032839&layer=ls-dr10&zoom=14
- Pan-STARRS: https://ps1images.stsci.edu/cgi-bin/ps1cutouts?ra=218.973905&dec=-23.3032839&size=240&output_size=0&red=g&green=r&blue=i&orientation=N
- Shape: elong 1.0203620195388794, fwhm_ratio 0.7949605702792122 (streak-like: False).

## Provenance

- runtime: 15.0 s (this candidate; excludes the batch neighbour scan and Gaia prefetch)
- git revision: None  (code version at dossier build)
- Tier definitions: plan section 7. Tier 3 requires independent confirmation and is never automatic.
