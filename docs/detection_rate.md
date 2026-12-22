# Phase 7 part 1: detection rate of one-off point-like flashes in the ZTF alert stream

Measured numbers only; every number below is computed from
`results/detection_rate_injections.csv`, `results/detection_rate_detections.csv`
and `results/detection_rate_summary.csv`. Code: `src/inject.py`, tests:
`src/test_inject.py`. Tuning nights only (`blind.is_tuning`), per the blind
rule in the preregistration.

## Method

We cannot rerun IPAC's alert pipeline, so alert-stream recall is measured in
two linked steps on the same real difference images (`scimrefdiffimg`):

1. **Our detector on real difference images.** A matched filter with the
   image's own PSF (`diffimgpsf`, sum-normalised stamp): flux estimate
   `sum(P*D)/sum(P^2)` by FFT correlation, noise from the `1.4826*MAD` of the
   matched-filter image itself. Detections are local maxima (5 px footprint)
   with S/N >= 5, >= 25 px from every edge, on unmasked pixels. The mask is
   the `mskimg` contaminated-bit set (value 6141 per ZTF Explanatory
   Supplement §10.3; bits 1/11 mark source signal and are *not* masked — see
   `load_diff_image`). Fake flashes are the image PSF scaled to magnitudes
   15.0–21.5 (0.5-mag bins, 4 per bin per image) with the header zero point
   (`MAGZP`), injected at random positions >= 30 px from edges, on unmasked
   PSF stamps, >= 20 px from any pre-existing S/N >= 8 detection. A flash
   counts as recovered if a detection lies within 3 px. This gives
   `recall_ours(mag)`.
   Shape is measured from second moments above 20% of the peak on a stamp;
   the same estimator on the PSF stamp gives the reference FWHM, and the
   point-like test is the amended-C5 window (0.6–1.6 × PSF FWHM,
   elongation <= 1.5).
2. **Alert stream vs our detector.** On the same un-injected images, our
   S/N >= 5 detections are matched (2″, via the image WCS) to alerts of that
   `pid` in the tuning night's `oneoff.parquet` restricted to **positive,
   `ndethist == 1`** alerts. Selection stated plainly: the streamer keeps
   *all* positive `ndethist <= 2` alerts plus a 1% hash sample of everything,
   so positive `ndethist == 1` alerts are complete in our tables, but
   repeat-position sources (`ndethist >= 2`) are only in the table via
   `ndethist == 2` (complete) and the 1% sample. `f_alert(mag)` is the
   fraction of our real, isolated (no other detection within 10 px),
   point-like detections that appear in that restricted alert set. Two
   denominator variants are reported: `all`, and `not_known_repeat` =
   excluding detections matching a kept alert with `ndethist >= 2` within
   2″ (known repeats visible in our tables).
3. `recall_alert(mag) = recall_ours(mag) × f_alert(mag)`. Assumptions: IPAC's
   pipeline acts on a flash much as it acted on the real detections in the
   same images at the same magnitude (stationarity across the sample), and
   our S/N >= 5 point-like selection is the relevant subset (flashes IPAC
   alerts but we would not call point-like are outside this measurement).

## Sample

320 quadrant images sampled from tuning nights (shadow class by
`coverage.compute_coverage` at 42,164 km: 80 fully in the DFS
(`frac_dfs_42164 >= 0.9`), 80 partial-umbra, 160 out-of-shadow), spanning
2018 (42 images), 2019 (45), 2020 (49), 2021 (49), 2022 (47), 2023 (44) and
2024 (44); filters `fid` 1 (g, 164) and 2 (r, 156) — the public sample has
no fid 3 images in this draw. Image `maglimit` median 20.47, range
18.35–21.46. `infobits == 0` required. 319 of 320 images were processed
(17,864 injections); one image (pid 1248442241315) failed after 10 IRSA
retries (persistent HTTP 503) and is missing from all tables.

## Results

### Our detector (`recall_ours`)

| mag | 15.0–19.0 | 19.5 | 20.0 | 20.5 | 21.0 | 21.5 |
|---|---|---|---|---|---|---|
| recall | ≥0.995 per 0.5-mag bin | 0.964 | 0.887 | 0.727 | 0.437 | 0.122 |

(1,276 injections per bin; full table in `detection_rate_summary.csv`.)

Completeness (linear interpolation of the binned curve):

| group | 90% complete at | 50% complete at | median maglimit |
|---|---|---|---|
| all | 19.92 mag (maglimit − 0.55) | 20.89 mag (maglimit + 0.42) | 20.47 |
| fid 1 (g) | 19.98 (maglimit − 0.53) | 20.94 (maglimit + 0.43) | 20.51 |
| fid 2 (r) | 19.87 (maglimit − 0.54) | 20.84 (maglimit + 0.43) | 20.41 |

Relative to each image's own `maglimit` (curve vs `mag − maglimit`):
50% at `mag − maglimit = +0.23`, 90% at `−0.31` (all filters pooled;
fid 1: +0.24/−0.33, fid 2: +0.23/−0.29). I.e. our S/N ≥ 5 matched filter is
90% complete ~0.3 mag brighter than the IRSA `maglimit` and 50% complete
~0.25 mag fainter than it — as expected if `maglimit` is roughly a 5σ
depth for a similar PSF statistic.

### Alert stream (`f_alert`, `recall_alert`)

Our detector finds 585,043 S/N ≥ 5 detections on the 319 un-injected images
(1,834/image); 23,578 (74/image) are point-like and isolated. Against the
positive `ndethist == 1` alert set (2,033 such alerts for the sample pids):

- `f_alert` (point-like, isolated): 0.031 overall (719/23,578); by
  magnitude 0.03–0.04 at mag 15.5–19.0, 0.013 at 19.5, 0.000 at 20.0,
  0.006 at 20.5. Excluding detections matching a kept `ndethist >= 2`
  alert within 2″ (known repeats visible in our tables) changes this to
  0.031 — almost no bright detections are flagged that way, because repeat
  sources have `ndethist > 2` and are 99% absent from our kept tables.
- Literal product `recall_alert = recall_ours × f_alert`: maximum 0.042
  (at mag 18.0); it nowhere reaches 50% or 90% in 15–21.5.
- Reverse check (the same overlap from the alert side): 1,925 of the 2,033
  positive `ndethist == 1` alerts (94.7%) have *some* S/N ≥ 5 detection of
  ours within 2″, but only 719 (35.4%) have one that also passes our
  point-like + isolated tests. Our thresholded-moment FWHM test rejects
  most faint IPAC alerts (noisy stamps inflate the measured FWHM).

Interpretation, stated plainly: the literal `recall_alert` above is a
lower bound distorted by denominator composition, not a measurement that
"IPAC alerts 4% of flashes". The `f_alert` denominator (our point-like,
isolated detections) is dominated at bright magnitudes by repeat
catalogued sources and subtraction residuals — real detections that the
full alert stream does carry, but with `ndethist > 2`, so they are absent
from the prescribed `ndethist == 1` comparison set by construction; and at
the faint end by noise/residual peaks that IPAC's extraction rejects.
Neither class is a one-off flash. What the reverse check does show is that
our S/N ≥ 5 matched filter sees 95% of the flashes IPAC alerted on these
images, so the two detectors' *sensitivity* to real flashes is comparable;
the disagreement is in the point-like classification of faint sources
(35% pass ours) and in the composition of our extra detections.

### Unbiased `f_alert` from the 1% alert sample

The `ndethist == 1` restriction above biases `f_alert` down for repeat
sources that are simply absent from our kept tables. The streamer's 1%
hash sample (`sample.parquet`, `crc32(str(candid)) % 100 == 0`, all alert
kinds including `ndethist > 2`) is an unbiased 1% of all public alerts, so

`f_alert = (point-like, isolated S/N>=5 detections matched within 2" to a
positive sample alert on the same pid) / 0.01 / (point-like, isolated
detections)`,

per magnitude bin, with exact Poisson (Garwood) intervals on the sampled
count scaled by 100 (`src/inject.py: load_sample_alerts,
match_sample_alerts, f_alert_from_sample`; pixel-space matching, alert
`xpos/ypos` converted from 1-indexed; matched pairs have median separation
0.34 px and median alert−detector magnitude −0.04, validating the match).
Only 27 positive sample alerts exist for the 320 sample pids, of which 9
detections match — the estimator is unbiased but Poisson-dominated.

- Overall: `f_alert = 0.038 [0.017, 0.072]` (k=9 of 23,578), consistent
  with the `ndethist == 1` estimate 0.031 from the independent comparison
  set. Per filter: fid 1: 0.037 [0.010, 0.095] (k=4), fid 2: 0.039
  [0.013, 0.091] (k=5).
- By magnitude (2-mag bins): 16–18: 0.073 [0.027, 0.159] (k=6);
  18–20: 0.024 [0.005, 0.069] (k=3); all other bins k=0 (upper limits,
  e.g. 20–22: <0.21 at 95%).
- Product with `recall_ours`: `recall_alert` = 0.073 (mag 16–18),
  0.023 (18–20), 0 elsewhere measured. It reaches neither 50% nor 90% at
  any magnitude in 15–21.5, so no 50%/90% completeness magnitudes exist
  for the alert stream under this definition — the same conclusion as the
  `ndethist == 1` product, now without the repeat-source bias. Vs
  `mag − maglimit` (1-mag bins): `recall_alert` = 0.107 at dmag −3,
  0.023 at −2, 0 at −1 and brighter bins are k=0 upper limits; again no
  50%/90% crossing.
- Shadow: overall `f_alert` in-shadow 0.078 [0.034, 0.154] (k=8, n=10,259)
  vs out-of-shadow 0.008 [0.0002, 0.042] (k=1, n=13,319) — intervals
  overlap and there is no in-shadow deficit. At dmag −3 (the only bin
  with k≥1 on both sides pooled in 1-mag bins): in 0.202 [0.074, 0.439]
  vs out 0.028 [0.001, 0.156]. Tiny counts throughout; the shadow
  comparison for `f_alert` is inconclusive beyond "no deficit seen",
  while `recall_ours` (17,864 injections) shows no shadow dependence.

Full per-bin tables: `results/detection_rate_sample_falert.csv`. The
detections table itself now lives in `data/inject/` (gitignored, 132 MB);
`src/inject.py --detdir` defaults there.

### Known asteroids as natural injections (SkyBoT)

The two routes above measure our detector and a contaminated denominator;
known asteroids measure the alert stream directly (the standard
survey-completeness method). For each of the 320 tuning images we queried
the IMCCE SkyBoT cone search (`conesearch.php`, epoch = mid-exposure,
observer `I41`, asteroids only, paced ≤1 request/s; no `src/inject.py
--asteroids` run is needed to reproduce it — resumable per night), converted
predicted V to the ZTF band with stated mean colours (`m_g = V + 0.30`,
`m_r = V − 0.35`, from mean main-belt `g−r = 0.65` and `V−r = +0.35`;
object-to-object scatter ~0.2 mag), kept objects inside the quadrant
footprint at ≥30″ from every edge, and matched to positive (isdiffpos)
alerts of the same pid in `oneoff.parquet` within 3″ (or an `ssnamenr`
designation match). 14,407 objects in 273 images; primary sample restricts
to ephemeris error ≤3″ (12,090 objects, 270 images).

Checks: matched alerts are 91.7% `ndethist == 1` and 8.3% `ndethist == 2`
(none higher), confirming asteroid alerts sit in the kept oneoff table;
only 2/1,634 matches are name-only (positional matching carries the
result); median `alert_magpsf − band_mag = +0.06` (IQR −0.09…+0.21),
validating the colour conversion at the ~0.1 mag level; all matched alerts
have `nbad == 0`.

`recall_alert(m)` (primary sample, by `m − maglimit`, 1-mag bins):

| dmag bin | −3 | −2 | −1 | 0 | +1 |
|---|---|---|---|---|---|
| recall | 0.924 (n=330) | 0.854 (n=747) | 0.310 (n=1,685) | 0.006 (n=3,039) | 0.000 (n=3,042) |

For `dmag ≤ −2` the pooled recall is 0.917 (n=493): fid 1 (g) 0.901
(n=191), fid 2 (r) 0.927 (n=302) — a plateau just below 1, plausibly
masked/contaminated pixels, reference-image sources, and V-mag scatter
(per-pixel masks were not re-downloaded; images are `infobits == 0` and a
30″ edge margin is applied). 50% completeness is at `m − maglimit ≈ −1.35`
in both filters (fid 1: −1.33, fid 2: −1.36); there is no clean 90%
crossing because the bright-end plateau itself sits at 0.85–0.95 rather
than above 0.9 everywhere. The alert stream therefore turns on sharply
about 1–1.5 mag brighter than the IRSA `maglimit`, and is essentially
complete nowhere near `maglimit` — contrasted with our own detector's 50%
point at `maglimit + 0.23`, IPAC's effective depth for these moving-object
alerts is ~1.6 mag shallower than `maglimit` (consistent with its
extraction/flagging being stricter than a bare S/N ≥ 5 matched filter, and
with `maglimit` being a science-image depth rather than a difference-image
alert threshold). Full tables: `results/detection_rate_asteroids.csv`
(per-object) and `results/detection_rate_asteroid_summary.csv` (binned,
Wilson intervals).

Shadow: at matched `m − maglimit` the in-shadow (DFS+partial) and
out-of-shadow 50% crossings are identical (−1.35 vs −1.36) and matched-depth
differences are within 1σ everywhere (largest: dmag −1.5 bin, +0.005±0.045;
dmag<0 bins pooled: in 0.927 (n=409) vs out 0.869 (n=84) at dmag ≤ −2). No
in-shadow deficit in alert recall for known asteroids.

Fast movers: the sample is main-belt dominated (median rate 35″/h); only
3 objects have rate ≥200″/h (a ≥1.7″ trail in 30 s), all faint
(`dmag ≥ −0.5`), none matched — trailing losses are not probed by this
sample. Within the probed range (rate ≤100″/h, `dmag < 0`), recall is flat
across rate bins (0.50–0.56), so trailing at ≤100″/h does not measurably
reduce alert recall.

## Shadow comparison

Conditioning on depth (`mag − maglimit` bins), `recall_ours` is the same
in- and out-of-shadow within errors at every bin (in = DFS + partial
umbra, 160 images; out = 160):

| mag−maglimit | in | out | diff ± 1σ |
|---|---|---|---|
| −1.0 | 0.998 (n=640) | 0.998 (n=636) | +0.000 ± 0.002 |
| −0.5 | 0.992 (n=640) | 0.987 (n=636) | +0.005 ± 0.006 |
| 0.0 | 0.748 (n=640) | 0.756 (n=636) | −0.008 ± 0.024 |
| +0.5 | 0.190 (n=600) | 0.233 (n=536) | −0.043 ± 0.024 |
| +1.0 | 0.041 (n=364) | 0.029 (n=280) | +0.013 ± 0.014 |

All brighter bins are 1.000 on both sides. The largest deviation (+0.5 bin,
1.8σ) is not significant and has the opposite sign to a shadow deficit at
other bins. For `f_alert` (all variant) the in-shadow fraction is
*higher* than out-of-shadow at matched depth (overall 0.050 in vs 0.016
out; e.g. dmag −2.5: 0.074 vs 0.026, dmag −3.5: 0.044 vs 0.019) — again no
in-shadow deficit; the difference is denominator composition (the
in-shadow pointings have fewer bright repeat residuals per image), not
detection efficiency, since `recall_ours` shows no shadow dependence.

Conclusion for Phase 7: detection efficiency does not depend on being
inside Earth's shadow beyond what image depth (`maglimit`) explains.
The known-asteroid measurement agrees: identical 50% crossings in- and
out-of-shadow (−1.35 vs −1.36 in `m − maglimit`), differences within 1σ at
matched depth.

## Limitations

- Injected flashes land on clean sky (>= 20 px from bright detections,
  unmasked stamps); recall on top of bright sources or in masked regions is
  not measured.
- Positions are integer pixels; sub-pixel centroiding losses are not modelled.
- Our noise estimate is the global MAD of the matched-filter image; locally
  noisy regions (bright-star halos) will have worse true recall than the
  global curve.
- `f_alert` at the bright end is dragged down by catalogued-star residuals
  that IPAC suppresses by its own flags; the `clean` variant addresses the
  two identifiable classes (known repeats, science-source positions) but
  cannot remove repeats that only exist in the 99% of the alert stream we
  did not keep.
- The PSF stamp is a single stamp for the whole quadrant; spatial PSF
  variation across the 3k×3k quadrant is ignored (as it is by construction
  of the injected flashes, but real flashes follow the local PSF).
- Asteroid recall: per-pixel masks were not re-downloaded (30″ edge margin
  and `infobits == 0` images only), so the ~0.92 bright-end plateau may
  partly be masked pixels, reference-image sources, and V-magnitude scatter
  around the mean colours rather than pipeline losses. The sample contains
  essentially no fast movers (3 objects ≥200″/h), so trailing losses for
  fast objects are unprobed.
