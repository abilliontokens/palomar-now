# Star-width check of the unexplained flashes

Written 2026-12-25, after the main result was known and after the blind visual check, and before any
shadow ratio was computed with this rule. This is an exploratory follow-up, not a preregistered test.

## Why

A blind look at 300 cutouts (`src/visual_sample.py`, `src/visual_zoom.py`; classes fixed before the
key was opened) called 177 of 200 unexplained flashes, but 3 of 100 known asteroids, sharper than a
star image. The look was done by an AI model, not a person. Light that came through the telescope
cannot be sharper than the star images; a cosmic-ray hit on the detector can. Cut C5 was meant to
remove these. It uses the alert field `fwhm`, which for such hits is only a little smaller than for stars.

## The rule

- Width: the alert field `bimage`, the shorter axis of the light profile. The shorter axis is used so
  that a slightly trailed real source still passes.
- Reference: one-off flashes that pass C1 to C7 and lie within 1.5 arcsec of a catalogued asteroid.
- Threshold: the 5th percentile of the reference `bimage`, in cells of filter, image seeing
  (0.1 px steps) and `magpsf` (0.25 mag steps). Cells with fewer than 200 reference flashes use the
  nearest filled magnitude cell of the same filter and seeing. If that seeing step has no filled cell,
  all magnitudes of the nearest seeing step are used.
- A flash at or above the threshold is "star-like", one below it "too sharp". By construction 95% of
  asteroids are star-like.

## What is computed

1. The star-like share of unexplained flashes, by year, and of glint-train members and flashes
   matched to geosynchronous satellites, which are real light and should pass like asteroids.
2. The primary statistic (g and r, umbra at 42,164 km, within-night estimator, twelve placebos, same
   seed) for the star-like and for the too-sharp flashes. Both are reported whatever they show. The
   too-sharp flashes should read 1 if they are detector hits.
3. The number of star-like flashes among the shadow candidates.

A known weakness: removing detector hits raises the share of asteroids that no catalogue holds. Known
asteroids read R = 1.3 because they concentrate opposite the Sun, so the star-like ratio is pushed up.

## Result of the first run (2026-12-25)

Held-out asteroids pass at 95.4%, glint-train members at 92.7%, flashes matched to geosynchronous satellites at 93.6%, unexplained flashes at 33.5%. Of the 177 unexplained flashes called sharp by eye, 31 still pass, so the star-like group is not pure. All 13 members of the three lines in `docs/q3_lines.md` pass.

| sample | O | E | R | 95% interval | z, p (against 1) | z, p (against the placebo mean) |
|---|---|---|---|---|---|---|
| all | 14,280 | 14,113.0 | 1.012 | 0.962 to 1.063 | +0.13, 0.898 | -0.75, 0.455 |
| star-like | 3,912 | 4,619.7 | 0.847 | 0.768 to 0.921 | -2.01, 0.045 | -2.53, 0.011 |
| too sharp | 10,368 | 9,493.3 | 1.092 | 1.037 to 1.150 | +0.89, 0.372 | -0.11, 0.916 |

## Follow-up, fixed after seeing the table above and before running it

1. **Purity steps.** Threshold at the 5th, 10th, 20th, 30th and 50th percentile of the asteroids. If the
   deficit belongs to real light, R should fall as the share of detector hits falls. The share is
   read from the 200 blind cutouts.
2. **Fully dark shadow** (its own twelve placebos) and the umbra at 8,371, 16,371 and 26,371 km for
   the star-like flashes.
3. **Selection control.** The share of asteroids that pass, on images inside the umbra against images
   outside it on the same nights. If the rule itself removed more flashes in the shadow, the asteroids would show it.

Expected ordinary cause of a deficit: single glints of satellites that have no usable elements or
fall outside the match limits. Karpov and Peloton estimate that at least 20% of isolated one-frame
events are satellite glints. Such glints vanish in the shadow like the trains do.

## Follow-up result (2026-12-25)

Umbra at 42,164 km, g and r. The third column counts the blind cutouts that pass the threshold and look sharp by eye.

| threshold | flashes | sharp by eye | O | E | R | 95% interval | z against 1 | z against the placebo mean |
|---|---|---|---|---|---|---|---|---|
| 0.05 | 742,034 | 31 of 51 | 3,912 | 4,619.7 | 0.847 | 0.768 to 0.921 | -2.01 | -2.53 |
| 0.10 | 552,308 | 19 of 38 | 3,128 | 3,788.8 | 0.826 | 0.742 to 0.904 | -2.54 | -3.13 |
| 0.20 | 390,306 | 12 of 30 | 2,378 | 3,013.1 | 0.789 | 0.700 to 0.872 | -3.04 | -3.55 |
| 0.30 | 314,094 | 6 of 23 | 2,008 | 2,587.7 | 0.776 | 0.683 to 0.862 | -2.87 | -3.26 |
| 0.50 | 224,055 | 2 of 18 | 1,466 | 1,967.6 | 0.745 | 0.649 to 0.835 | -3.42 | -3.82 |

Other regions, 5th percentile threshold: dfs_42164 R = 0.824 [0.732, 0.916]; umbra_8371 R = 0.955 [0.938, 0.970]; umbra_16371 R = 0.952 [0.908, 0.993]; umbra_26371 R = 0.922 [0.874, 0.969].

Selection control: the asteroid pass rate inside the umbra is 1.0010 [0.9982, 1.0036] times the rate outside on the same 1,337 nights (129,572 asteroids inside). The rule does not remove more flashes in the shadow.

The deficit deepens as detector hits are removed, and the strictest step passes both 3-sigma tests.
This is still a pattern found after the result, with five thresholds tried on the same flashes, and
not a confirmed detection.

## Two further tests, predictions fixed before running

**A. Tuning nights.** The 249 tuning nights are a separate sample of flashes. Statistic: star-like at the
50th percentile, g and r, umbra at 42,164 km, thresholds from the main-sample asteroids, unchanged.
Prediction: R below 1, near the 0.745 of the main sample. The sample is about nine times smaller, so
the bootstrap error will be about 0.15 and a 3-sigma confirmation is out of reach. It can only agree or
disagree. The 5th percentile step is printed for completeness. For all unexplained flashes the tuning
value was already known (0.949).

**B. Season.** Seen from Palomar the geosynchronous belt lies near declination -5.5 deg. The shadow crosses
it around the equinoxes and misses it around the solstices. Split of the main nights: Sun declination
within 12 deg of the equator ("equinox") against the rest ("solstice").
Prediction if ordinary geosynchronous satellites cause the deficit: it sits in the equinox nights, and the
solstice value lies closer to the placebo mean. A population on orbits of every inclination would show the
same deficit in both.

## Results of the two tests (2026-12-25)

**A. Tuning nights** (`results/shape_tuning_confirm.csv`). The prediction holds.

| tuning-night sample | flashes | O | E | R | 95% interval | z against 1 | z against the placebo mean |
|---|---|---|---|---|---|---|---|
| star-like, 50th percentile (the prediction) | 25,863 | 153 | 216.4 | 0.707 | 0.443 to 0.993 | -2.09 | -2.58 |
| star-like, 5th percentile | 84,783 | 340 | 443.8 | 0.766 | 0.594 to 0.942 | -2.62 | -3.26 |
| too sharp | 162,381 | 973 | 940.5 | 1.035 | 0.871 to 1.209 | +0.29 | -0.29 |
| all unexplained (known before) | 247,164 | 1,313 | 1,384.2 | 0.949 | 0.815 to 1.087 | -0.44 | -1.20 |

**B. Season** (`results/shape_main_season.csv`). The direction is as predicted, the split is not clean.

| main nights | R, 5th percentile | R, 50th percentile | R, too sharp |
|---|---|---|---|
| equinox (708 nights) | 0.715 [0.639, 0.795] | 0.667 [0.572, 0.762] | 1.180 [1.068, 1.297] |
| solstice (1,303 nights) | 0.906 [0.803, 1.000] | 0.785 [0.649, 0.907] | 1.040 [0.987, 1.099] |

The deficit is deeper at the equinoxes, but the seasons differ by only 1.3 sigma (5th percentile) and 0.6 sigma
(50th) once the placebo scatter is included (3.0 and 1.4 from the bootstrap alone), and the solstice value stays below 1. Geosynchronous satellites are a likely part of the cause, not
shown to be all of it.

## What can be said

- The preregistered result stands: no significant deficit in the full unexplained sample.
- That sample is mostly detector hits, so this null says little about real flashes.
- The star-like flashes are 15 to 25% rarer in the shadow on the main nights and 23 to 29% on the separate
  tuning nights. The tuning z values rest on the bootstrap alone (their placebo scatter adds nothing).
- The glint-train reference leaves out twelve nights with extremely crowded exposures. The asteroid
  selection control uses asteroids that also helped to set the thresholds.
- Unlisted satellites explain this without anything new. Nothing here points to another source.
- A claim needs a new preregistration and nights after 2026-10-25.

## Correction for the size of the deficit (2026-12-26)

The expected count of a stratum uses its density over all of its area, the shadow included, so a deficit
lowers its own expectation: `R = q / (1 - (1 - q) f)`, with `q` the true density ratio and `f` the mean area
share of the shadow in its strata (0.27 for all unexplained flashes, 0.30 for the star-like ones). `R` is unchanged; the
percentages above are `1 - R` and understate the deficit. `results/attenuation.csv` gives `q`: 0.79
[0.70, 0.89] at the 5th percentile to 0.66 [0.56, 0.77] at the 50th on the main nights, 0.71 [0.52, 0.94] and
0.65 [0.37, 0.98] on the tuning nights.

The intervals above are the night bootstrap alone. With the placebo scatter included
(`src/attenuation_total.py`, columns `q_tot_lo` and `q_tot_hi`) they are [0.61, 0.99] and [0.50, 0.84] on the
main nights, [0.52, 0.94] and [0.37, 0.98] on the tuning nights, where the placebos add no scatter. The paper quotes these total intervals.

## Where on the camera (2026-12-26)

Added after version 2 of the paper, after an outside comment that single-frame ZTF events pile up in certain readout channels. `src/focal_plane.py`
ranks the 64 channels by unexplained g and r flashes per image area. Channels 20 to 23 have 2.5 times the camera
mean (known asteroids 1.05, glint trains 0.96), and the order of the channels repeats on the tuning nights (rank correlation 0.96).
Star-like flashes show the same pile-up (2.3 times at the 5th percentile, 1.5 at the 50th, where channels 35 and 43 reach five times), so the width rule does not remove it, and "detector hit"
above should be read as "event made in the camera, cause unknown". Cosmic rays should reach all channels alike.

Prediction, stated before the run but not committed: a deficit of real light is deeper in the 32 quiet channels.

| nights | half | R, 5th percentile | R, 50th percentile | z, 50th |
|---|---|---|---|---|
| main | quiet | 0.789 [0.689, 0.889] | 0.629 [0.526, 0.731] | -5.5 |
| main | noisy | 0.883 [0.797, 0.963] | 0.810 [0.687, 0.925] | -2.5 |
| tuning | quiet | 0.766 [0.518, 1.048] | 0.715 [0.378, 1.143] | -1.3 |
| tuning | noisy | 0.752 [0.551, 0.967] | 0.693 [0.364, 1.052] | -1.7 |

Main nights: as predicted, but the halves differ by only 1.8 sigma. Tuning nights: no difference, and too few flashes to
decide (46 and 107 in the shadow). Post hoc, so not a detection.
