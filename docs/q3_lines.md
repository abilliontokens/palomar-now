# Q3: evenly spaced flash lines in the fully dark shadow

Status 2026-12-25. Scripts: `src/train_chance.py`, `src/line_ident.py`, `src/line_images.py`.
Code and inputs were frozen first (tag `q3-lines-snapshot-2026-12-25`, checksums in
`results/candidates/snapshot_2026-12-25/`).

## How they were found

The preregistered Tier-2 rule marks three or more unexplained flashes of one exposure on one great
circle within 5 arcsec. It marks 1,467 of the 10,170 candidates. Moving every flash by 0.05 to
0.2 deg in a random direction (20 null catalogues) gives 1,420 +- 31, so the rule by itself is
almost entirely chance. Two properties are not:

- **Length.** Seven candidates lie on one 7-point line. The null never exceeds 5 points.
- **Compactness.** Lines within 1.5 arcsec of straight and less than about 600 arcsec long: 4 real,
  0 to 2 in each of five nulls (3 in total). One of the four has gaps of 51.7 and 269.3 arcsec and
  is what chance gives. The other three are evenly spaced.

**Star-like flashes only** (added after the width check, `docs/shape_check.md`; `src/train_chance.py
--starlike`). All 13 flashes of the three lines pass the width rule. Among the 2,891 star-like candidates
364 sit in lines of three or more, against 351 +- 20 in 20 null catalogues, and no null has a line of
more than five. Removing detector hits brings out no further lines.

The search for compact, evenly spaced lines was made after seeing the 7-point line. It is a
follow-up, not a preregistered test, and carries no p-value.

## The three lines

| | 2020-09-26 | 2025-07-22 | 2026-01-12 |
|---|---|---|---|
| flashes, band | 3, r | 3, r | 7, r (an 8th falls on a masked star) |
| centre (deg) | 358.303, -3.970 | 307.956, -24.965 | 121.538, +15.877 |
| spacing (arcsec) | 24.8, 24.3 | 34.9, 36.0 | 17.2, 33.9 (two steps), 17.6, 17.7, 17.6, 16.3 |
| scatter across the line | 0.1 arcsec | 0.2 arcsec | 0.5 arcsec |
| magnitudes | 19.4 to 19.7 | 19.1 to 20.2 | 18.2 to 19.7 |
| speed on the sky | at least 1.6 arcsec/s | **4.75 arcsec/s, measured** | at least 4.0 arcsec/s |
| sightline leaves the umbra at a geocentric distance of | 60,000 km | 68,000 km | 56,000 km |
| fully sunlit beyond | 65,500 km | 74,000 km | 59,000 km |

All candidates of a line are point-like in the difference images (`results/candidates/lines.png`).

**2025-07-22 is seen twice.** An exposure 34.1 min later holds three more evenly spaced flashes
(38.2 and 38.0 arcsec) at 310.768, -25.893 (g band; they are not in the frozen unexplained sample).
The two groups are 2.704 deg apart at position angle 110.7 deg; the lines themselves point to 111.0
and 108.8 deg. One object moving at 4.75 arcsec/s and flashing every 7.5 to 8 s explains both.

## What they are

The most likely explanation is a tumbling satellite or rocket stage in a high elliptical orbit,
outside the shadow and lit by the Sun:

- Even spacing means a steady flash period, as a spinning body gives.
- 4 to 5 arcsec/s is too slow for the orbit radius we test (about 15 arcsec/s at 42,164 km) and
  fits a bound orbit at roughly 60,000 to 120,000 km.
- At those distances the same sightlines are sunlit. "Fully dark" in this study holds at
  42,164 km only.

Nothing requires a self-luminous source. For the 2020 line only a lower limit on the speed exists,
so its distance is not measured.

## Catalogue search

None of the three matches a known object. Checked: Space-Track elements up to 14 days old (19,759 to
29,568 objects, 51 to 61 of them beyond 50,000 km), the Project Pluto high-orbit list
(github.com/Bill-Gray/tles) and the amateur classified list (mmccants.org). The nearest object beyond
50,000 km is 1.4 deg away and moves at 1.2 arcsec/s, against at least 4.0. The Project Pluto list
does hold untracked high-orbit objects that ZTF itself reported (for example `ztf107w`, 60,600 km and
5.0 arcsec/s on 2026-01-12), so objects of this kind are known to exist outside the public catalogue.

## Consequences

- The 13 candidates of the three lines stay in Tier 2 with this explanation attached. They are not
  claimed as anything else.
- An unexplained flash in the DFS at 42,164 km is not evidence of self-luminosity. A sunlit object
  beyond roughly 56,000 to 74,000 km can produce it.
- The production train rule needs five members with `rb >= 0.55`. The 7-point line has three,
  so it stayed "unexplained". The train control (0 in the DFS) is therefore a statement about trains
  that pass that rule.
