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
