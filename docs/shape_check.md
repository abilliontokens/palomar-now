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
  nearest filled magnitude cell of the same filter and seeing, then all magnitudes of that seeing.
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
