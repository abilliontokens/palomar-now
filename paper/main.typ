// ============================================================================
//  Palomar Now: re-running the POSS-I Earth-shadow test on ZTF
//  Typst source.  Build:  typst compile paper/main.typ paper/main.pdf
//  Figures:  .venv/Scripts/python.exe paper/figures/make_all.py
// ============================================================================

// ----------------------------------------------------------------------------
//  MAIN-SAMPLE VALUES: written in the text as #main[key]. A key that is missing here is a compile error.
// ----------------------------------------------------------------------------
#let main-values = (
  // --- sample and cut-flow (main nights) ------------------------------------
  n_nights_main: "2,011",       // primary main nights analysed
  n_nights_excl: "68",       // main nights excluded (truncated / no metadata / no labels)
  night_range_main: "2018-06-02 to 2026-10-25",    // "YYYY-MM-DD to YYYY-MM-DD"
  n_images_main: "31,842,652",       // quadrant images in the denominator
  n_loose_main: "93,619,063",        // loose one-offs in (cut-flow start)
  n_surv_main: "36,993,911",         // C1-C7 survivors (cut-flow end)
  surv_per_image_main: "1.16",
  // --- Q1: groups on the main sample -----------------------------------------
  n_train: "141,047", f_train: "0.38%",
  n_sat: "250,507", f_sat: "0.68%",
  n_sat_geo: "19,040",
  n_ast: "34,035,178", f_ast: "92.00%",
  n_star: "150,579", f_star: "0.41%",
  n_unexpl: "2,416,600", f_unexpl: "6.53%",
  rate_unexpl_img: "0.072",     // unexplained one-offs per image (g+r)
  rate_unexpl_deg2hr: "11.4",  // per deg^2 per hour above the stated limit
  // --- Q2: primary test (unexplained, g+r, umbra, 42,164 km) -----------------
  O_primary: "14,280", E_primary: "14,113.0",
  R_primary: "1.012", R_primary_lo: "0.962", R_primary_hi: "1.063",
  boot_sd_primary: "0.026", sigma_sys: "0.088",
  z_primary: "+0.13", p_cal_primary: "0.90",
  zc_primary: "−0.75", pc_primary: "0.45",
  p_boot_primary: "0.67",
  placebo_mean: "1.08", placebo_sd: "0.10",
  verdict_q2: "neither test reaches 3σ, so there is no detection of a deficit or of an excess.",          // one sentence stating what the pre-specified rule gives
  floor_3sigma: "about 28%",        // smallest deficit reaching 3 sigma with the main-sample sigma
  // --- Q2: secondary results --------------------------------------------------
  O_dfs: "8,162", E_dfs: "8,066.2", R_dfs: "1.012", R_dfs_lo: "0.951", R_dfs_hi: "1.077", p_cal_dfs: "0.90",
  O_gri: "17,684", E_gri: "18,506.4", R_gri: "0.956", R_gri_lo: "0.903", R_gri_hi: "1.010", p_cal_gri: "0.63",
  O_i: "3,404", E_i: "4,393.4", R_i: "0.775", R_i_lo: "0.625", R_i_hi: "0.950", p_cal_i: "0.29",
  R_8371: "0.976", R_8371_lo: "0.965", R_8371_hi: "0.987",
  R_16371: "1.013", R_16371_lo: "0.984", R_16371_hi: "1.041",
  R_26371: "1.025", R_26371_lo: "0.989", R_26371_hi: "1.063",
  R_allflash: "1.321", R_allflash_lo: "1.307", R_allflash_hi: "1.335",
  R_y2018: "1.00", R_y2019: "1.01", R_y2020: "0.87", R_y2021: "1.08", R_y2022: "1.06",
  R_y2023: "1.20", R_y2024: "0.95", R_y2025: "0.97", R_y2026: "1.03",
  // --- Q2: controls on the main sample (g+r) ---------------------------------
  O_train_dfs: "0", E_train_dfs: "575.1", R_train_dfs: "0.000", R_train_umbra: "0.042", R_train_umbra_hi: "0.077",
  O_satgeo_dfs: "76", E_satgeo_dfs: "167.2", R_satgeo_dfs: "0.454", R_satgeo_dfs_hi: "0.575",
  R_star: "1.076", R_star_lo: "1.002", R_star_hi: "1.153",
  R_ast: "1.323", R_ast_lo: "1.308", R_ast_hi: "1.338",
  controls_verdict: "Every control met its expectation. The GEO-satellite control passes narrowly: its interval crosses the limit of 0.5, and its ratio is well above the tuning value.",    // one sentence: did every control behave as preregistered?
  // --- Q3 ---------------------------------------------------------------------
  n_unexpl_dfs: "10,170",        // unexplained flashes inside the DFS at 42,164 km (dossiers)
  n_dossier: "10,170",
  n_tier0: "7,360", n_tier1: "2,162", n_tier2: "648", n_tier3: "0",
  n_mover3: "19",            // of the dossiers, flagged as >= 3-epoch mover tracklets
  verdict_q3: "After all checks, 2,810 star-like flashes remain without an identification. By eye most of the flashes that pass the width rule still look like camera events, and 1,798 of the 2,810 lie in the noisier half of the camera. The rest are what unlisted satellites, uncatalogued asteroids and faint stellar flares would give. We found no candidate that needs another explanation.",
  // --- robustness, deviations, wrap-up ----------------------------------------
)

// ----------------------------------------------------------------------------
//  helpers
// ----------------------------------------------------------------------------
#let to-str(c) = {
  if type(c) == str { c }
  else if c.has("text") { c.text }
  else if c.has("children") { c.children.map(to-str).join() }
  else if c.has("body") { to-str(c.body) }
  else { "" }
}

#let used-keys = state("used-keys", ())

#let main(body) = {
  let k = to-str(body)
  assert(k in main-values, message: "unknown main-sample placeholder: " + k)
  let v = main-values.at(k)
  if v == none {
    used-keys.update(u => if k in u { u } else { u + (k,) })
    box(fill: rgb("#fff2a8"), outset: (y: 2pt), inset: (x: 1.5pt), radius: 2pt,
      text(size: 0.8em, font: "DejaVu Sans Mono", fill: rgb("#7a4b00"))[⟨#k⟩])
  } else { v }
}

// Interval "[lo, hi]" of two placeholder keys, kept on one line.
#let iv(lo, hi) = box[\[#main(lo), #main(hi)\]]


#let rule = table.hline(stroke: 0.6pt)
#let thin = table.hline(stroke: 0.3pt)

// ----------------------------------------------------------------------------
//  page and text setup
// ----------------------------------------------------------------------------
#set page(
  paper: "a4", margin: (x: 2.3cm, y: 2.4cm), numbering: "1",
  header: context {
    if counter(page).get().first() > 1 [
      #set text(size: 8pt, fill: luma(110))
      Palomar Now: the POSS-I shadow test on ZTF #h(1fr) preprint, not peer reviewed
    ]
  },
)
#set text(font: "Libertinus Serif", size: 10.5pt, lang: "en")
#set par(justify: true, leading: 0.62em, spacing: 0.9em)
#set heading(numbering: "1.1")
#show heading.where(level: 1): set text(size: 13pt)
#show heading.where(level: 1): set block(above: 1.6em, below: 0.8em)
#show heading.where(level: 2): set text(size: 11pt)
#show heading.where(level: 2): set block(above: 1.3em, below: 0.6em)
#set math.equation(numbering: "(1)")
#show figure.caption: set text(size: 9pt)
#show figure.caption: set align(left)
#set figure(gap: 0.8em)
#set table(stroke: none, inset: (x: 5pt, y: 3pt))
#show table: set text(size: 9pt)
#show table: set par(justify: false)
#show raw: set text(size: 0.9em)
#show link: set text(fill: rgb("#0b4f8a"))
#show cite: set text(fill: rgb("#0b4f8a"))
#show ref: set text(fill: rgb("#0b4f8a"))

// ----------------------------------------------------------------------------
//  title block
// ----------------------------------------------------------------------------
#set document(title: "Palomar Now: re-running the POSS-I Earth-shadow flash test on modern ZTF data", author: "Jimmy Munson")
#align(center)[
  #text(size: 17pt, weight: "bold")[Palomar Now: re-running the POSS-I Earth-shadow flash test on modern ZTF data]
  #v(0.6em)
  #text(size: 11pt)[Jimmy Munson]
  #v(0.1em)
  #text(size: 9pt)[Independent Researcher \ #link("mailto:james@909s.click")[james\@909s.click]]
  #v(0.1em)
  #text(size: 9pt)[#link("https://github.com/abilliontokens/palomar-now")]
  #v(0.3em)
  #text(size: 9pt, fill: luma(90))[#datetime(year: 2026, month: 12, day: 26).display("[day padding:none] [month repr:long] [year]"). Preregistered study. Version 3.]
]

#v(0.6em)
#v(0.6em)
#block(width: 100%)[
  #set par(justify: true)
  #align(center)[*Abstract*]
  Photographic plates of the 1950s Palomar survey (POSS-I) carry short, star-like flashes. Villarroel et al. report about 30% fewer of them inside Earth's shadow at geosynchronous distance and read this as sunlight reflected from objects in orbit before the first satellite. We repeat the shadow test on the Zwicky Transient Facility (ZTF), a digital camera on the same telescope, where real satellites supply cases with a known answer. The cuts, controls and one confirmatory statistic were preregistered and frozen on a random 10% of nights, then applied once to the other #main[n_nights_main].

  The confirmatory test finds no significant deficit: #main[O_primary] unexplained flashes in the shadow against #main[E_primary] expected, a ratio of #main[R_primary] (95% interval #iv("R_primary_lo", "R_primary_hi"), scatter between control regions #main[sigma_sys]). This says little about real flashes, because most of the sample is probably not light. A blind look at 200 of the flashes found 177 sharper than a star image, and the flashes pile up in certain readout channels of the camera, which light from the sky does not do. In an exploratory follow-up, flashes with images as wide as those of real point sources show a ratio of 0.85 to 0.75, falling as the width limit is tightened, and 0.77 to 0.71 on the separate tuning nights. This group still contains camera events; at the strictest limit the main nights give 0.63 in the quieter half of the camera and 0.81 in the noisier half, a difference of only 1.8σ that the tuning nights do not show. Unlisted satellites are the likely cause; this is not proven. Of #main[n_unexpl_dfs] unexplained flashes in the darkest part of the shadow, 13 form three evenly spaced lines, probably untracked objects in high orbits. Nothing we found needs a light source of its own.

  The same code run on the POSS-I catalogue gives a ratio of 1.02 [0.91, 1.36] when each plate is expected to contribute in proportion to its own flashes. That is only weak evidence against the reported deficit: ten plates touch the shadow, several lie mostly inside it, and such plates hide much of a deficit from this test. With that undone the density ratio is 1.05 [0.75, 1.86], and 0.73 [0.00, 1.06] in the darkest part of the shadow. A true deficit of 30% would usually not stand out from chance, so the plates are too few to settle the question. The formulas and the main table arithmetic are checked in the Lean proof assistant.
]

#v(0.4em)

// ============================================================================
= Introduction

In the 1950s the 48-inch Oschin Schmidt telescope at Palomar photographed the northern sky for the first Palomar Observatory Sky Survey (POSS-I). Villarroel and collaborators have catalogued short, star-like flashes on these plates that have no counterpart in modern surveys @villarroel2021 @solano2022, and have argued that a subset reflects sunlight from objects in orbit before the first satellite launch. A central piece of evidence is a shortfall of flashes inside Earth's shadow at geosynchronous distance: about 30% fewer than expected, quoted at 22σ against a hemispheric expectation and 7.6σ against an expectation built from plate coverage @villarroel2025pasp @villarroel2026response. A second claimed link, to atmospheric nuclear tests, is a separate question that we do not address @bruehl2025.

The claim is disputed on several grounds. Hambly and Blair find that transients on a test plate fall in a statistically distinct "spurious" class with smaller FWHM, which they read as emulsion or copy-plate artefacts @hambly2024. Watters et al. argue that the shadow expectation assumes a spatially uniform background that the plates do not have: only about eleven of the 645 plates they use touch the geosynchronous shadow at all, so the expected count depends heavily on how plates are weighted @watters2026. Doherty's replication counts 499 transients (0.46%) in the shadow against a plate-coverage expectation of 0.78% and a hemispheric one of about 1.4% @doherty2026, while the seti-tools ledger @norton_ledger finds no deficit once plates are weighted by the counts they actually carry (observed-to-expected 0.96 to 1.10). The dispute is therefore largely about the denominator, and the plates cannot settle it because nothing in them is known independently of the claim.

ZTF @bellm2019 supplies a case where the answer is partly known. It runs on the same telescope, so the optics, the site and the shadow geometry are the same. Its detectors are digital, so there are no emulsion defects. The camera makes false flashes of its own, and @sec:starlike shows how much that matters. Satellite glints are known to be present: Karpov and Peloton found about 73,000 glint events from more than 300 satellites in two years of alerts, found as trains of repeated flashes along one satellite track within one exposure @karpov2022, and later estimated that at least 20% of isolated single-frame events are satellite-related @karpov2023. Space-Track publishes where tracked objects were. And the observing history is recorded, so the expected number of flashes inside any region can be computed from where ZTF actually pointed.

Earlier ZTF work does not use these advantages for a shadow test. Villarroel et al. @villarroel2025mnras demonstrate an in-shadow search on ZTF alerts and report that 262 of 11,029 one-off candidates (2.4%) fall inside the shadow, but they present it as a proof of concept, and they do not give an expected in-shadow fraction, a deficit, a measured detection rate or a match against satellite catalogues. Nir et al. use shadow pointings to bound the rate of sub-second flares from geosynchronous satellites with a different, fast camera @nir2021. Megias Homar et al. find two isolated events deep in Earth's shadow in Rubin commissioning data, both consistent with stellar variability @megias2026fog, and Eldadi and Loeb propose comparing sunlit and shadowed exposures for millimetre-scale low-orbit debris at Rubin depth @eldadi2026. We found no publication that applies an exposure-weighted shadow statistic with satellite-catalogue controls to ZTF one-off flashes (Phase 1 dossier, `docs/prior_work.md`, searched through 2026-12-22).

We ask four questions, preregistered before any main-sample candidate was inspected:

- *Q1.* How often do one-off star-like flashes occur in the public ZTF alert stream, per image, and what fraction are satellites and debris, glint trains, asteroids, stars or none of these?
- *Q2.* Run with an expected count built from the actual ZTF pointings, does the POSS-I shadow test find a deficit inside the geosynchronous umbra, how large, and how significant?
- *Q3.* After every known cause is removed, what is left, especially inside the fully dark shadow?
- *Q4.* Does the same code, on the POSS-I catalogue, give the deficit reported in the earlier work?

We also say what we do not do. We do not re-extract flashes from the plates, test the nuclear-test correlation, or address whether any plate transient is real. A deficit found here would be a statement about one-off flashes in ZTF; it would not by itself bear on the plates.

// ============================================================================
= Data <sec:data>

== ZTF alerts and the image denominator

Alerts are the public ZTF alerts in the University of Washington nightly tarballs (`ztf_public_YYYYMMDD.tar.gz`), from 2018-06-01 onward, excluding the Caltech programme-3 tarballs. A streaming job reads each tarball without storing it and keeps three things: all positive alerts with packet `ndethist` of at most 2, a 1% hash sample of every alert (`crc32(str(candid)) % 100 == 0`) that serves as an all-alerts control, and one row per image (`pid`) that produced any public alert. A plain `candid % 100` selection is not a random 1% in this stream (it selected 6.7% in a pilot), which is why the hash is used.

The denominator must contain exactly the images that could have produced the alerts. IRSA's `ztf_current_meta_sci` table has no programme identifier, so the set of `pid` values that produced at least one public alert defines the public images, and each is joined to its IRSA row (corners, exposure time, filter, `maglimit`, seeing, airmass, `infobits`). An image that produced no alert at all could not have produced a candidate, so dropping it is correct.

Some nightly archives are truncated: the download is complete, but the tar stream inside ends early. These nights are excluded from the primary analysis, in the flashes and in the images, as are nights without IRSA metadata or label files. A sensitivity check with the truncated nights was planned but not run, because they were never labelled.

== Tuning and main nights

A night is a *tuning night* if `int(sha256("palomar-now-2026-12-22:" + YYYYMMDD).hexdigest(), 16) % 10 == 0`, which selects about 10% of nights with a fixed seed. All other nights are the *main sample*. Candidate-level data from the main sample were not read before the cuts and thresholds were frozen (@sec:prereg). The tuning set is 249 nights from 2018-06-01 on, with 11,461,758 loose one-offs (positive alerts with `ndethist` of at most 2, before any cut) and 3,805,396 quadrant images (one exposure has 64). Seven later tuning nights (2026-10-26 to 2026-12-07) were in the tuning runs but have no image metadata, so they contribute no survivors and no area. Nine truncated nights (20200203, 20200211, 20200213, 20200214, 20200216, 20200219, 20241220, 20250702, 20260914) are excluded. The main sample is #main[n_nights_main] nights (#main[night_range_main]; #main[n_nights_excl] further nights excluded, 30 with a truncated archive file and 38 without published IRSA metadata) with #main[n_loose_main] loose one-offs and #main[n_images_main] images.

== Satellites, asteroids and stars

*Satellites.* Orbital elements are Space-Track TLEs (yearly bundles to 2020 and `gp_history` in 7-day windows from 2021) with the full SATCAT including decayed objects. One Parquet snapshot per UTC day holds the latest TLE per object; a lookup returns, for each object, the last element set at or before the mid-exposure time and at most 14 days old. The lookup was checked against brute force on 21,822 objects with no mismatch.

*Known glint trains.* The Fink tracklet service (`/api/v1/tracklet`, the method of @karpov2022) provides the positive set for calibrating the satellite match (@sec:satmatch), and our port of Fink's `extract_tracklet_number` labels trains in every exposure (@sec:groups).

*Asteroids.* Two labels are used. The alert's own `ssdistnr` is the alert-time label. The second compares each flash with today's catalogue: the MPC extended orbit files (1,602,935 asteroids, 895,910 numbered, plus 986 comets; 1,603,921 objects in total) downloaded on 2026-12-22, propagated to each exposure with kete 3.3.0 (observer MPC code 675). The second label was added because the alert-time label misses known objects on some nights (@sec:groups).

*Stars.* A PS1 source within 1.5″ with `sgscore1 >= 0.5`, or a Gaia source within 1.5″ taken from the alert's own `neargaia` field (distance to the nearest Gaia source, arcsec, sentinel $-999$). A CDS cross-match to Gaia DR3 took more than ten minutes for two rows and cannot be used in bulk; Gaia DR3 is checked for each dossier candidate.

== POSS-I

The catalogue is VASCO-ML v2.0.0 (`dca-doherty/VASCO-ML`, commit da49108, MIT licence): 107,875 transients on 635 plates, cross-checked against `SUPERVIKTIG_HELAVASCO_validated_v4.csv` (also 107,875 rows). We added plate metadata that the catalogue lacks. The STScI DSS POSSI-E plate headers were fetched from the IRSA archive by HTTP range request for the first 11,520 bytes of each file, one request per second, for all 932 XE plates in the IRSA index. All 635 catalogue plates have headers, so no plate needed the 08:00 UTC fallback. The headers give the plate centre, the exposure start (`DATE-OBS`, UTC), the exposure length (40 to 70 min, median 45 min) and a scan footprint of $6.61° times 6.61°$ ($approx$ 43.5 deg²).

The catalogue's own `NEW_UT` column cannot be used as the plate time. In none of the 635 plates does it equal the mid-exposure time within 2 min. Reading the `DATE-OBS` minutes field as hundredths of an hour, `NEW_UT` equals the exposure start for 390 plates (within 2 min) and the start minus 0.40 h for another 237; 8 plates match neither. Its calendar date is the header date plus one day for 471 plates, the same day for 159, and grossly different for five (offsets of +62, +62, +365, −729 and −829 days). Our primary time is the header start plus half the exposure length; the other readings are sensitivity variants.

// ============================================================================
= Method <sec:method>

== Preregistration, blind split and amendments <sec:prereg>

`preregistration.md` (version 1.0, committed 2026-12-22 to the public repository `github.com/abilliontokens/palomar-now`) fixed the questions, sample, candidate cuts, shadow geometry, main statistic, controls and the tuning-night rule before any candidate was inspected. At that time only per-night counts printed by the download job had been looked at. Thresholds marked as tunable could change only using tuning nights, with the reason logged, and only through a dated amendment committed before the main sample was opened.

Two amendments were made, both on tuning nights and image-level data only. Neither amendment was reviewed by anyone outside the project. The freeze (Amendment 2, 2026-12-23, commit `831ecba`, tag `prereg-freeze-v2`) was committed before any main-sample candidate data were read. @tab:amend summarises what changed and why.

#figure(
  table(
    columns: (auto, 1fr, 1fr),
    align: (left, left, left),
    rule,
    table.header[*Item*][*Change*][*Evidence on tuning nights*],
    thin,
    [A1.1 Trains], [Train finder runs on Fink's production pool (`rb >= 0.55`).], [Reproduces the Fink service exactly on 2019-11-19: 14 trains, 128 alerts, identical IDs. Unrestricted pool: precision 0.48 and $O(N^3)$ runtime.],
    [A1.2 C5], [Point-like window $0.6$ to $1.6 times$ seeing (was 0.7 to 1.5).], [Train retention 39% → 68%, asteroid retention 87% → 92%.],
    [A1.3 Stars], [Gaia part of the star label uses `neargaia`.], [CDS cross-match too slow for millions of rows.],
    [A1.4 Satellite match], [Calibration set redefined as _secure_ tracklets (catalogued object within 0.05°); thresholds per altitude class.], [At the 0.5°-based thresholds LEO false matches reached 42 to 55% per flash (@sec:satmatch).],
    [A1.5 Area grid], [7 × 7 grid uses cell centres.], [Endpoint grid biased $R$ by +2.3% in simulations; cell centres give 1.002.],
    [A1.6 Placebos], [Placebos evaluated for the umbra and the DFS.], [Extra controls.],
    [A1.7 Truncated nights], [Excluded from the primary analysis.], [Source archives cut off (@sec:data).],
    [A2.A Cuts], [C1 to C7 frozen as in @tab:cuts.], [`drb >= 0.5` keeps 99.1% of known asteroids (`rb >= 0.55`: 89.5%).],
    [A2.B Asteroid label], [Adds a known object within 10″ at mid-exposure in today's catalogue.], [Alert-time label misses 40,833 flashes of known objects; they produced a spurious in-shadow excess.],
    [A2.C Strata], [Strata add ecliptic-latitude band and night (within-night estimator).], [Without ecliptic bands known asteroids give $R = 5.0$.],
    [A2.D Primary test], [Was all one-off flashes in all bands. Now: unexplained flashes in g and r; umbra at 42,164 km; detection needs two tests and a placebo-based systematic term.], [i band carried most of an unexplained deficit ($R = 0.56$ vs 0.95 for g+r), concentrated on four nights, not understood.],
    [A2.F Controls], [Asteroid expectation changed from "interval contains 1" to $R > 1$. The "contains 1" rule for placebo regions and for the 1% alert sample was dropped; placebos now set the systematic term.], [Placebos with almost no expected flashes inflate $sigma_"sys"$ for sparse groups.],
    rule,
  ),
  caption: [Amendments to the preregistration, all decided on tuning nights and image-level data. A1 = Amendment 1 (2026-12-22), A2 = Amendment 2, the freeze (2026-12-23).],
) <tab:amend>

*The primary test was changed before the main run.* Version 1.0 named all one-off flashes, with strata of filter, depth, Galactic latitude and year. On tuning nights that test turned out to measure asteroids, which make up 92% of the flashes and crowd towards the anti-solar point. Run on the main nights exactly as first written, it gives $R = 4.03$ [3.82, 4.21], an excess; with the final strata the same flashes give #main[R_allflash]. The original control rule that every placebo interval contain 1 would also have failed, both on tuning and on main nights (−30°: 1.21 [1.15, 1.27] on the main sample).

The restriction of the primary test to the g and r bands (A2.D) was chosen after seeing tuning data. It moves the tuning estimate toward 1, not toward a signal, but it is a data-dependent choice and we say so. The i band appears in the public stream only in 2025 and 2026, and is reported as a secondary result. After the freeze the pipeline ran once on the main sample; any later change is reported as a deviation together with the result before the change (@sec:robust).

== Candidate cuts and cut-flow <sec:cuts>

A one-off flash is an alert that passes the seven cuts of @tab:cuts, applied in order, with the count removed by each recorded. Nothing is dropped silently.

#figure(
  table(
    columns: (auto, 1fr, 1fr),
    align: (left, left, left),
    rule,
    table.header[*Cut*][*Frozen rule*][*Purpose*],
    thin,
    [C1], [`isdiffpos` true and packet `ndethist == 1`.], [Positive subtraction, first detection at that position.],
    [C2], [No other kept alert (`ndethist <= 2`, any filter, field or night 2018 to 2026) within 1.5″.], [Isolation: a repeat at the same position is not a one-off.],
    [C3], [`drb >= 0.5` where `drb` exists (from 2019-06-06), else `rb >= 0.55`.], [Real/bogus score.],
    [C4], [`nbad == 0` and `mindtoedge >= 20` px.], [Clean pixels, away from the quadrant edge.],
    [C5], [$0.6 <= "fwhm" / "seeing"_"px" <= 1.6$ and `elong <= 1.5`.], [Star-like shape; seeing from IRSA at 1.01″/px.],
    [C6], [Outside the Fink `distnr`/`magnr` locus: `distnr < 2` and `magnr − magpsf < 1` and `magnr − magpsf < −4 (log10 distnr + 0.2)` removes.], [Cosmic-ray and subtraction-residual locus (@karpov2022, as coded in Fink).],
    [C7], [IRSA `infobits == 0` for the image.], [Image quality.],
    rule,
  ),
  caption: [The frozen candidate cuts (Amendment 2, section A). Nothing was tuned after the freeze.],
) <tab:cuts>

@fig:cutflow shows the cut-flow on the tuning nights: 11,461,758 loose one-offs fall to 4,528,519 survivors, 1.19 per image. Three cuts matter most. C3 removes 42.1% of what reaches it. C5 removes 11.1%. C1 removes 10.7%. C3 also costs real glints. Among the members of Fink-pool trains on the 153 tuning nights that have `drb` (18,400 members, all with `rb >= 0.55` by construction), 61.1% pass `drb >= 0.5`, against 99.1% of known asteroids. The preregistered rule was kept. The union rule (`drb >= 0.5` or `rb >= 0.55`) would keep every Fink-pool train member and 99.6% of asteroids, but passes 28.4% of the remaining rows instead of 26.8%. The consequence is that this one-off sample is not a complete census of glints, and Q1 must be read with the detection-rate results of @sec:detection. On the main sample the cut-flow ends at #main[n_surv_main] survivors (#main[surv_per_image_main] per image). @fig:cutflowmain shows the steps.

#figure(
  image("figures/cutflow_main.pdf", width: 100%),
  caption: [The same funnel on the main sample (`results/main_shadow_cutflow.csv`).],
) <fig:cutflowmain>

#figure(
  image("figures/cutflow.pdf", width: 100%),
  caption: [Cut-flow funnel on the 249 tuning nights with images, split by filter. Counts are flashes remaining after each cut and the number and share removed by it (`results/tuning_final_cutflow.csv`).],
) <fig:cutflow>

== Group labels <sec:groups>

Survivors are labelled, not removed, in this priority order: train, satellite, asteroid, star, unexplained.

- *Train:* in a glint train found by our port of Fink's tracklet finder (at least 5 alerts on one great circle within 5″ in one exposure), run on Fink's production pool.
- *Satellite:* on the predicted path of a catalogued object within the calibrated thresholds (@sec:satmatch), using TLEs as of the start of each 12-hour block (at most 12 hours older than an exact as-of lookup).
- *Asteroid:* `ssdistnr` in [0″, 10″], or a known object within 10″ at mid-exposure in today's catalogue.
- *Star:* as in @sec:data.
- *Unexplained:* none of the above.

The current-catalogue asteroid label was validated against the alert-time one: it recovers 99.96% of the 4,170,527 alert-labelled flashes, with 98.4% name agreement, a median offset difference of +0.45″, and matched-object brightness within a median of +0.19 mag of the flash. Offsets of matched objects have median 0.56″ and 99th percentile 1.51″, with a clean gap between 5″ and 20″ (2,103 nearest-object offsets against 4.2 million within 2″), so the 10″ radius sits in an empty region. Against SkyBoT on 200 random survivors, 160 had an object within 10″ in both, none in SkyBoT only, and none were put outside 10″ by our matching. The extra label removes 40,833 flashes of known objects that the alert did not flag. Most (80%) are numbered asteroids, and only 1.15% of the unnumbered ones were designated after their alert year, so these objects were known when the alerts were issued. The misses are concentrated on a few nights (20260811, 20230724, 20260809), where the alert-time `ssdistnr` is visibly degraded.

A moving-object pair label (two detections 15 min or more apart on a linear track) exists in the code but is not used to remove flashes. Its chance rate depends on region: with partner positions rotated by 3° it labels 68.1% of survivors in the umbra and 49.4% outside, because opposition fields near the ecliptic are the densest on the night. Removing pairs would manufacture a deficit. The three-epoch tracklet label is used only to rank dossiers (@sec:cand).

== Satellite matching and its calibration <sec:satmatch>

For each exposure the matcher propagates every catalogued object with SGP4 @vallado2006 to the start, middle and end of the exposure, applies light-time, and computes for each flash the cross-track distance $d_x$ from the object's topocentric path and the along-track overshoot $d_a$ beyond the path's end. A flash matches if $d_x$ is below the threshold and $d_a$ below the overshoot allowance.

The calibration set is the Fink glint tracklets on the 72 tuning nights 2019-11-01 to 2021-07-25: 506 tracklets (6,274 flashes) on 46 nights with tracklets. The preregistered positive set (any catalogued object within 0.5°) turned out to admit chance neighbours in the dense low-Earth-orbit population. The 33 low-orbit tracklets that had an object within 0.5° split in two: 10 had median offsets of 5″ to 93″, and 23 had 207″ to 1,796″, with a gap between. For those 23, no catalogued object lies within about 800″ even with time shifts up to ±120 s, so they are probably uncatalogued objects whose nearest catalogued track is 0.1° to 0.5° away by chance. At thresholds taken from the 0.5° set, low-orbit false matches reached 42 to 55% per flash. The calibration set was therefore redefined (Amendment 1) as *secure* tracklets, with a catalogued object within 0.05°: 299 tracklets (GEO 233, MEO 56, LEO 10). Thresholds are set per altitude class of the matched object: $d_x$ is the secure-set per-flash 90th percentile and $d_a$ the 99th percentile (@tab:satthr). A tolerance $d_a = 0$ (the 90th percentile) is fragile, and the 99th percentile costs one extra false match in 12,763.

#figure(
  table(
    columns: (auto, auto, auto, auto, auto, auto),
    align: (left, right, right, right, right, right),
    rule,
    table.header[*Class*][*$d_x$*][*$d_a$*][*Per-flash completeness*][*False tracklets*][*False flashes*],
    thin,
    [GEO], [7.6″], [49″], [89.0%], [0], [0.02% (1 of 4,208)],
    [MEO], [31.8″], [82″], [89.5%], [0], [0.13% (4 of 3,045)],
    [LEO], [88.1″], [580″], [89.8%], [2 of 829], [2.1% (117 of 5,510)],
    [pooled], [], [], [], [0.10% (2 of 2,024)], [0.96% (122 of 12,763)],
    rule,
  ),
  caption: [Adopted satellite-match thresholds and their measured performance on the tuning nights. Completeness is per flash on the secure set. False matches repeat the match with the tracklets' times shifted by ±1 h and ±2 h, pooled. Source: `docs/satmatch_calibration.md`, Amendment 1.4.],
) <tab:satthr>

#figure(
  image("figures/satmatch.pdf", width: 100%),
  caption: [Satellite-match calibration. (a) Per-flash cross-track distance quantiles for the literal 0.5° set and the secure set, by altitude class; the adopted $d_x$ is the secure 90th percentile. (b) Per-flash completeness (left axis) and false-match rate (right axis, logarithmic) at the adopted thresholds. Values: `docs/satmatch_calibration.md`.],
) <fig:satmatch>

Two warnings follow from this calibration and are kept in the results. The low-orbit false-match rate of 2.1% per flash is not small against a satellite share of 0.7% of survivors. A separate chance test with the predictions shifted in time by ±1 h and ±2 h, on every third primary night, gives 0.61 to 0.83% of survivors matched at shifted times against 0.81% at the real times (the two rates come from different night sets); on the whole survivor set, satellite labels are mostly chance coincidences, and only the GEO class carries a shadow signature (@sec:controls). The calibration also cannot say anything about objects that have no usable element set.

== Shadow geometry <sec:geometry>

The primary region is the geometric umbra of the Earth: a cone that touches the Earth (radius $R_"Earth" = 6,371$ km) and a Sun of radius 696,000 km at its true distance $d_"Sun"$. It is evaluated on the sphere of geocentric radius 42,164 km (the geosynchronous orbit radius, altitude 35,786 km). The half-angle of the cone is $alpha = arcsin((R_"Sun" - R_"Earth") / d_"Sun") = 0.264°$. On an orbit sphere of radius $r$ the edge of the umbra lies at a geocentric angle $theta$ from the anti-solar axis with

$ r sin(theta + alpha) = R_"Earth", quad "so" quad theta = arcsin(R_"Earth" / r) - alpha. $ <eq:cone>

At $r = 42,164$ km this gives $theta = 8.43°$ at 1 AU, against 8.69° for a cylinder of Earth radius and 8.50° for the cone used by Doherty (@fig:geometry). The *fully dark shadow* (DFS) is the part at least 2° inside the umbra edge ($theta < 6.43°$), which leaves out the refraction fringe where some light still bends through the atmosphere. Other radii (8,371, 16,371 and 26,371 km, that is 2,000, 10,000 and 20,000 km altitude) are secondary results. Sightlines are taken from Palomar in ICRS at mid-exposure, `jd + exptime/2`, and those below 10° altitude are dropped.

Three implementations were compared. `shadow_es.py` wraps Nir's `earthshadow` library @nir_earthshadow (a cylinder model). `shadow_indep.py` was written from scratch, without sight of the first, and uses the cone umbra and penumbra. A vectorised numpy kernel in `coverage.py` is the one actually used for all 35.6 million images, which astropy per sightline cannot process. One finding: `earthshadow` uses its input right ascension and declination on GCRS axes although it labels them CIRS, so ICRS positions go in unchanged; converting to CIRS first would rotate sightlines by the precession since J2000. The geocentric angle from the anti-solar point from the first two agrees to at most 0.0054° over 4,396 above-horizon sightlines on 13 dates from 1952 to 2026, at orbit radii from 8,371 to 42,164 km, and the cylinder classification has no disagreement. The numpy kernel agrees with `shadow_indep` on 20,000 random sightlines near the anti-solar point: umbra state in 99.9 to 100% of cases at all four radii, and angle differences with median 0.007° and maximum 0.011°. The kernel uses $R_"Earth"$ where the exact cone has $R_"Earth" slash cos alpha$. This moves the edge by less than 0.0001°, and with the exact edge of @eq:cone none of the 17,684 unexplained flashes in the umbra or the 10,170 in the DFS changes sides.

#figure(
  image("figures/geometry.pdf", width: 88%),
  caption: [Geometry of the test. (a) Side view in the Sun-Earth plane, to scale in Earth radii: the umbra cone, the geosynchronous orbit sphere, and the arcs of that sphere inside the umbra (±8.43°) and inside the fully dark shadow (±6.43°). (b) Sky view to scale in degrees: the two regions, one ZTF field, and the 12 placebo regions of the same size displaced along the ecliptic. Computed by `figures/fig_geometry.py` from the constants in the text.],
) <fig:geometry>

== Expected count and the statistic <sec:stat>

For a group of flashes and a region, $O$ is the number of flashes inside the region at their own sightline and time. The expected number is

$ E = sum_s rho_s A_s^"region", $ <eq:E>

where $s$ runs over strata of filter, 0.5-mag bins of image `maglimit`, three bands of Galactic latitude ($|b| < 15°$, 15° to 30°, $> 30°$), year, three bands of ecliptic latitude ($|beta| < 10°$, 10° to 30°, $> 30°$), and night. Here $rho_s$ is the group's flashes per unit image area over all images in stratum $s$, and $A_s^"region"$ is the image area inside the region, computed for each quadrant from a 7 × 7 grid of cell-centre sightlines. The stratum structure matters: with Galactic bands only, known asteroids, which cluster on the ecliptic, give $R = 5.0$ [4.2, 5.4]; with ecliptic bands and night in the strata they give 1.3. The night stratum makes $R$ insensitive to night-to-night rate changes. The ratio is $R = O/E$, with a 95% percentile interval from 10,000 bootstrap resamples of whole nights.

The bootstrap does not capture everything. In 12 placebo regions (the anti-solar direction rotated by ±20°, ±30°, ±45°, ±60°, ±90° and ±120° in ecliptic longitude), the tuning nights showed scatter of $R$ well beyond the bootstrap. Amendment 2 therefore adds a systematic term,

$ sigma_"sys"^2 = max(0, "var"(R_"placebo") - chevron.l "var"_"boot"(R_"placebo") chevron.r), $ <eq:sys>

and calls a deficit or excess *detected* only if two tests both give $p < 0.0027$ (3σ, two-sided) with the same sign:

$ z = (R - 1) / sqrt("var"_"boot" + sigma_"sys"^2), quad z_c = (R - chevron.l R_"placebo" chevron.r) / sqrt("var"_"boot" + sigma_"sys"^2 + "var"(R_"placebo") / 12). $ <eq:z>

Both are required because the placebos average above 1 (1.10 for the primary sample on tuning nights) and neither reference level alone is beyond dispute. The *primary test*, the single confirmatory test of the study, is the unexplained flashes in g and r, in the geometric umbra at 42,164 km, with the within-night estimator. Everything else (DFS and other radii, the i band, per-year values, all one-off flashes together, area-only and depth-weighted variants) is secondary, with no claims attached.

*$R$ understates a deficit.* The density $rho_s$ is measured on all of a stratum's area, the shadow included, so a shadow that removes flashes also lowers its own expectation. Suppose the density inside the region is multiplied by the same $q$ in every stratum, and the region covers a fraction $f$ of its strata on average, weighted by the flashes expected there. The ratio of the mean counts is then

$ R = q / (1 - (1 - q) f), quad "with" q <= R <= 1 "for" 0 <= q <= 1 "and" 0 <= f < 1. $ <eq:shrink>

Without a shadow effect ($q = 1$) the ratio is still 1, so the test itself is valid, but $1 - R$ understates the deficit. The night strata make $f$ large: it is 0.27 for the primary sample. A true deficit of 30% then gives $R = 0.76$. We found this while checking the mathematics (@sec:lean), after the main run. $R$ stays the preregistered statistic; where the size of a deficit matters we also give $q$. It is estimated as one common factor: of the $N_s$ flashes of a stratum, each lies inside the region with probability $q f_s slash (1 - f_s + q f_s)$, and $q$ is chosen so that the summed prediction equals $O$. Its total interval is the night-bootstrap interval of $q$, with each side widened in quadrature by the change of $q$ that a shift of $1.96 sigma_"sys"$ in $R$ makes (`src/attenuation.py`, `src/attenuation_total.py`).

== Controls and what they showed on the tuning nights <sec:controls>

Each control group has a preregistered expectation (@tab:controls). If a negative control fails, the method is treated as broken and Q2 is not stated until the cause is found. The tuning-night values below are method validation, not results: they show that the test responds as it should where the answer is known.

#figure(
  table(
    columns: (auto, 1fr, auto, auto),
    align: (left, left, right, right),
    rule,
    table.header[*Control*][*Preregistered expectation*][*Tuning: umbra*][*Tuning: DFS*],
    thin,
    [train], [DFS $R < 0.25$ and umbra interval below 1], [0.089 (10 / 112.5)], [0.000 (0 / 66.2)],
    [GEO satellites], [DFS $R < 0.5$], [0.435 (13 / 29.9)], [0.182 (3 / 16.5)],
    [star], [calibrated tests both $p > 0.0027$], [1.084 [0.88, 1.30]], [1.137 [0.89, 1.41]],
    [known asteroids], [$R > 1$ (opposition excess)], [1.298 [1.25, 1.34]], [1.287 [1.24, 1.33]],
    [_unexplained (primary)_], [_no expectation_], [_0.949 [0.82, 1.09]_], [_0.986 [0.82, 1.15]_],
    rule,
  ),
  caption: [Control groups on the 255 labelled tuning nights, g+r, within-night estimator, 42,164 km (`results/tuning_cal_significance.csv`). Entries are $R$ with, for the sparse groups, observed over expected in brackets; intervals are 95% night-bootstrap. The last row is the primary sample on tuning nights and is not a confirmatory result.],
) <tab:controls>

#figure(
  image("figures/controls_tuning_cal.pdf", width: 88%),
  caption: [Control groups on the tuning nights, g+r (same numbers as @tab:controls). Glint trains and GEO-matched satellites sit well below 1, most clearly in the fully dark shadow; stars sit at 1; known asteroids sit above 1 because the survey points at opposition, where main-belt asteroids are brightest.],
) <fig:controls>

Four further checks bear on whether the machinery can produce or hide a deficit.

*1. Labels do not create a deficit.* The test with exposure times shifted (±1 day for asteroids; ±1 h and ±2 h for satellites; annulus-based rates for stars and `ssdistnr`) gives a combined chance-removal rate of 1.40% of survivors in the umbra and 1.44% outside, and 1.42% and 1.44% in the DFS. The expected $R$ with no signal is 1.0004 (umbra) and 1.0002 (DFS). Removing from the unexplained group whatever a shifted labelling would remove moves $R$ by a factor 1.003 to 1.004.

*2. The ecliptic and night strata are needed.* Known asteroids read $R = 5.0$ with Galactic strata only and 1.3 with ecliptic bands and night. The remaining 1.3 is the opposition excess: asteroid placebos 30° away read 1.07 to 1.14 in the same estimator. Asteroids are therefore a reference for "excess where expected" and not an $R = 1$ control.

*3. Placebos.* @fig:placebo shows $R$ for the primary sample in the 12 placebo regions and in the shadow. The placebo values scatter around a mean of 1.10 with standard deviation 0.15, larger than their bootstrap errors would predict; from @eq:sys, $sigma_"sys" = 0.096$ for the umbra and 0.119 for the DFS. One placebo (−30°) reads 1.30 [1.03, 1.66]. A ±30% excursion in a same-size control region is as large as the deficit being sought. The calibration is not informative for the sparse controls: the placebo at −120° has almost no expected flashes (0 to 4 for stars and GEO satellites), which inflates $sigma_"sys"$, so the controls are judged on $R$ and the bootstrap interval rather than on calibrated $p$ (Amendment 2, section F).

*4. The tuning-night primary value.* For the primary sample $R = 0.949$ [0.82, 1.09] (observed 1,321 for 1,391 expected) with $sigma_"sys" = 0.096$, giving $z = -0.43$ ($p = 0.67$) and $z_c = -1.19$ ($p = 0.23$). The bootstrap $p$ is 0.45. Including the i band, $R = 0.768$ [0.65, 0.93] with bootstrap $p = 0.007$, which becomes $p = 0.053$ once placebo scatter is included. The i band carries most of this: $R = 0.559$ [0.36, 0.75] for i alone, from 34 nights in 2025 and 2026, with four nights supplying most of the shortfall; its unexplained rate per image is 3 to 5 times that of g and r. We do not understand it. Per year the unexplained group in g+r is not uniform (0.617 [0.44, 0.85] in 2026 alone and 1.94 [1.19, 2.28] in 2024), so year-to-year scatter is about as large as the dips.

#figure(
  image("figures/placebo_tuning_cal.pdf", width: 100%),
  caption: [Placebo grid on the tuning nights. Unexplained flashes, within-night estimator, 42,164 km. Red: the shadow region (offset 0). Blue: the 12 placebo regions, same size, displaced along the ecliptic. Shaded: mean ± 1 sd of the placebo values. Annotations give $sigma_"sys"$ from @eq:sys and the calibrated $z$ and $p$ against $R = 1$. Left: g+r, the primary sample; right: g+r+i. Error bars are 95% night-bootstrap intervals (`results/tuning_cal_calibration.csv`).],
) <fig:placebo>

== Detection rate and power <sec:detection>

*Injection tests.* We cannot rerun IPAC's alert pipeline, so the alert-stream detection rate is measured in two linked steps on the same real difference images. First, fake flashes (the image's own point-spread function scaled to magnitudes 15.0 to 21.5 in 0.5-mag bins, 4 per bin per image, at random clean positions) are injected into the difference images of 319 sampled quadrant images from the tuning nights (17,864 injections; 80 images fully inside the DFS, 80 partial umbra, 160 outside; 2018 to 2024; filters g and r). They are recovered by a matched filter with the image's PSF at S/N ≥ 5. Second, known asteroids serve as natural injections for the alert stream itself: for the 320 images, SkyBoT predicted positions and magnitudes (colour terms $m_g = V + 0.30$, $m_r = V - 0.35$) were matched to the positive alerts of the same image. 12,090 objects with ephemeris error ≤ 3″ in 270 images form the primary sample.

#figure(
  image("figures/detection.pdf", width: 100%),
  caption: [Detection rate. (a) Recovery of injected flashes by our matched filter, all and by filter; dotted lines mark 90% (19.92 mag) and 50% (20.89 mag) completeness. (b) The same recovery against injected magnitude minus the image's IRSA `maglimit`, inside (DFS and partial umbra, 160 images) and outside the shadow (160 images). (c) Alert-stream recovery of known asteroids against $m - $`maglimit`, all and split by shadow. Bands and bars are Wilson intervals (`results/detection_rate_summary.csv`, `results/detection_rate_asteroid_summary.csv`).],
) <fig:detection>

*Results.* Our matched filter recovers at least 99.5% of injections per 0.5-mag bin up to magnitude 19.0, 96.4% at 19.5, 88.7% at 20.0, 72.7% at 20.5, 43.7% at 21.0 and 12.2% at 21.5. It is 90% complete at 19.92 mag (`maglimit` − 0.55) and 50% complete at 20.89 mag (`maglimit` + 0.42) for the median `maglimit` of 20.47. The shadow does not matter: at matched depth the recovery inside and outside the shadow agrees within errors in every bin. The largest difference is −0.043 ± 0.024 (inside minus outside, 1.8σ) at 0.5 mag above the limit, and the next fainter bin has the opposite sign (@fig:detection).

The alert stream is much shallower than our own detector. For known asteroids, alert recall is 0.92 at $m - "maglimit" = -3$ (n = 330), 0.85 at −2 (n = 747), 0.31 at −1 (n = 1,685), 0.006 at 0 and 0.000 at +1; the 50% point is at $-1.35$ in both g and r, about 1.6 mag brighter than our detector's 50% point measured the same way, against each image's own limit (+0.23). The recall plateaus at 0.92 for $m - "maglimit" <= -2$ (pooled n = 493) and does not reach 90% everywhere. The in-shadow and out-of-shadow 50% crossings are the same ($-1.35$ and $-1.36$) and differences at matched depth are within 1σ everywhere. The asteroid sample is dominated by slow main-belt objects (median 35″/h) and contains only 3 objects above 200″/h, so trailing losses for fast movers are not probed; below 100″/h recall is flat in rate.

A single "recall of the alert stream for flashes" cannot be read off a comparison of our detections with the one-off alerts. Our detector finds 585,043 S/N ≥ 5 detections on the 319 un-injected images, 23,578 of them point-like and isolated, but only 3.1% (719) of those appear as positive `ndethist == 1` alerts (3.8% [1.7%, 7.2%] from the unbiased 1% alert sample, 9 matches). The denominator is dominated by catalogued repeat sources and subtraction residuals that the alert stream carries with `ndethist > 2`, and by noise peaks that IPAC's extraction rejects, so this is a statement about composition and not about the recall of one-off flashes. The reverse check is more informative: 94.7% of the 2,033 positive `ndethist == 1` alerts on these images have some S/N ≥ 5 detection of ours within 2″. The operative depth for the one-off sample is therefore the asteroid-based curve, with its stated assumption that IPAC treats a flash much as it treats a moving object of the same brightness.

*Power.* We planted shadow deficits of known size in simulated catalogues built on the real tuning-night images. Flash counts follow Poisson with stratum rates from the tuning tables, and in-region flashes are thinned by the planted deficit. With the measured unexplained survivor rate of 0.0811 flashes per image and 47.76 million projected images, these simulations assume 3.86 million unexplained flashes with about 55,100 in the umbra. This was a projection made before the main run; the actual main sample is smaller, with 2,243,597 unexplained g+r flashes and 14,280 in the umbra, so its Poisson error is about twice as large and still far below the other terms. The estimator itself is unbiased (mean $R$ of 0.999 at zero deficit), the within-night Poisson error is $sigma_R = 0.0029$, and a 2% planted deficit is caught with power 0.90 and 5% or more with power 1.00 at $p < 0.0027$. These powers hold for the projected size and Poisson errors only.

This Poisson-only floor is not the operative one. The night bootstrap is far wider than Poisson (for the unexplained umbra on a 195-night snapshot $sigma_R approx 0.18$ against 0.025), because which nights point near opposition dominates $R$. Scaled by $sqrt(195 slash 3100)$ to the planned number of nights this is $sigma_R approx 0.045$. The decisive term is $sigma_"sys"$, which need not shrink with more data. On the tuning nights the total standard deviation is $sqrt(0.068^2 + 0.096^2) = 0.12$, so 3σ needs $1 - R approx 0.35$. On the main sample, with $sigma_"sys" = $ #main[sigma_sys], it needs $1 - R approx 0.28$, which by @eq:shrink is a true deficit of about 34%.

A true deficit of 30%, the size claimed for the plates, would stand 2.6σ from 1 and so just miss the rule. A weaker deficit, or a population that makes up a small part of the unexplained flashes, would not be detected.

// ============================================================================
= Results

== Q1: the one-off flash population <sec:q1>

@tab:q1 gives the composition of the C1 to C7 survivors. On the 249 tuning nights, 92.4% of one-off flashes carry a known asteroid; the "unexplained" group, which is where an unknown population would have to be, is 6.2%; satellite-matched flashes are 0.67% and glint-train members 0.33%. Most of the satellite label is chance (see @sec:satmatch), and the true satellite share cannot be read from the table without that correction. The main sample, in the right-hand columns, has the same composition to within a few tenths of a percent.

#figure(
  table(
    columns: (auto, auto, auto, auto, auto),
    align: (left, right, right, right, right),
    rule,
    table.header[*Group*][*Tuning: N*][*Tuning: share*][*Main: N*][*Main: share*],
    thin,
    [asteroid], [4,185,804], [92.43%], [#main[n_ast]], [#main[f_ast]],
    [unexplained], [279,201], [6.17%], [#main[n_unexpl]], [#main[f_unexpl]],
    [satellite], [30,552], [0.67%], [#main[n_sat]], [#main[f_sat]],
    [star], [17,919], [0.40%], [#main[n_star]], [#main[f_star]],
    [train], [15,043], [0.33%], [#main[n_train]], [#main[f_train]],
    thin,
    [all survivors], [4,528,519], [100%], [#main[n_surv_main]], [100%],
    rule,
  ),
  caption: [Group counts for the C1 to C7 survivors, in the priority order train, satellite, asteroid, star, unexplained. Tuning: 249 nights (`results/tuning_final_summary.json`, `group_counts_survivors_raw`). Of the tuning satellite-matched flashes, 2,107 are GEO, 2,471 MEO and 25,974 LEO.],
) <tab:q1>

The unexplained rate is not constant. On the tuning nights it is 0.007 flashes per image in 2018, 0.044 in 2019, 0.136 in 2020, 0.081 in 2021, 0.071 in 2022, 0.079 in 2023, 0.038 in 2024, 0.054 in 2025 and 0.099 in 2026, against a satellite-matched rate that doubles in 2026 (0.020 per image, @fig:glintrate), which by the chance test of @sec:satmatch is largely more chance matches from a larger catalogue. The unexplained rate also rises from 2025 to 2026 but does not follow it over the other years. On the main sample the unexplained rate in g and r is #main[rate_unexpl_img] per image, or #main[rate_unexpl_deg2hr] per square degree per hour of exposure, with no correction for completeness: the median image limit is 20.35 mag, the alert stream reaches half its plateau about 1.35 mag brighter than that, and the median flash has magnitude 19.6. By year it runs from 0.008 per image in 2018 to 0.104 in 2020 and 0.052 in 2026. Rates from other cameras are not comparable without a common exposure time and depth; the all-sky rates in the literature span from 4.7 deg⁻² hr⁻¹ (Tomo-e Gozen, 0.5 s frames, 11 to 16 mag) @tanaka2025 to about $10^7$ sky⁻¹ day⁻¹ (Rubin, to about 23 mag) @megias2026fog.

#figure(
  image("figures/glintrate.pdf", width: 85%),
  caption: [Satellite-matched and train flashes per 1,000 images by year on the tuning nights, against the number of tracked objects with usable elements each July (`results/tracked_objects_by_year.csv`). Matches to geosynchronous objects and train members rise slowly. Low-orbit matches jump in 2026, faster than the catalogue; most of them are chance.],
) <fig:glintrate>

The shares in @tab:q1 are shares of what survives the cuts, not of what ZTF saw. @fig:detection shows why the one-off sample cannot be complete: the alert stream turns on about 1.35 mag brighter than the image `maglimit`, and C3 removes about 39% of the members of Fink-pool glint trains. A glint rate measured from this sample is therefore a rate of glints that ZTF alerts *and* that are isolated and pass the cuts. In short, 92% of one-off ZTF flashes are known asteroids, and about one in fifteen matches nothing we checked. Most of those are probably not light at all: about two thirds are narrower than 95% of known asteroids, and a blind look called 177 of 200 sharper than a star image (@sec:starlike).

== Q2: the shadow test on ZTF <sec:q2>

The primary test on the main sample gives $O = $ #main[O_primary] unexplained g+r flashes in the umbra at 42,164 km against $E = $ #main[E_primary] expected, $R = $ #main[R_primary] with 95% night-bootstrap interval #iv("R_primary_lo", "R_primary_hi") (bootstrap standard deviation #main[boot_sd_primary]). The systematic term from the 12 placebo regions is $sigma_"sys" = $ #main[sigma_sys] (placebo mean #main[placebo_mean], standard deviation #main[placebo_sd]). The two tests of @eq:z give $z = $ #main[z_primary] ($p = $ #main[p_cal_primary]) and $z_c = $ #main[zc_primary] ($p = $ #main[pc_primary]); the plain bootstrap $p$ is #main[p_boot_primary]. Under the preregistered rule: #main[verdict_q2]

#figure(
  table(
    columns: (3.3cm, 1.9cm, 1.9cm, 1.9cm, 4.9cm, 2.5cm),
    align: (left, right, right, right, left, right),
    rule,
    table.header[*Sample, region*][*$O$*][*$E$*][*$R$*][*95% interval*][*$p$ (calibrated)*],
    thin,
    [*unexplained g+r, umbra (primary)*], [#main[O_primary]], [#main[E_primary]], [#main[R_primary]], [#iv("R_primary_lo", "R_primary_hi")], [#main[p_cal_primary]],
    [unexplained g+r, DFS], [#main[O_dfs]], [#main[E_dfs]], [#main[R_dfs]], [#iv("R_dfs_lo", "R_dfs_hi")], [#main[p_cal_dfs]],
    [unexplained g+r+i, umbra], [#main[O_gri]], [#main[E_gri]], [#main[R_gri]], [#iv("R_gri_lo", "R_gri_hi")], [#main[p_cal_gri]],
    [unexplained i alone, umbra], [#main[O_i]], [#main[E_i]], [#main[R_i]], [#iv("R_i_lo", "R_i_hi")], [#main[p_cal_i]],
    [g+r, umbra 8,371 km], [], [], [#main[R_8371]], [#iv("R_8371_lo", "R_8371_hi")], [],
    [g+r, umbra 16,371 km], [], [], [#main[R_16371]], [#iv("R_16371_lo", "R_16371_hi")], [],
    [g+r, umbra 26,371 km], [], [], [#main[R_26371]], [#iv("R_26371_lo", "R_26371_hi")], [],
    [all one-off flashes, umbra (POSS-I-style)], [], [], [#main[R_allflash]], [#iv("R_allflash_lo", "R_allflash_hi")], [],
    rule,
  ),
  caption: [Q2 on the main sample. The first row is the single confirmatory test; every other row is secondary, with no claim attached. All rows use the within-night estimator and 10,000 night-bootstrap replicates. For reference, the same rows on the tuning nights read $R = 0.949$ [0.82, 1.09] (primary), 0.986 [0.82, 1.15] (DFS), 0.768 [0.65, 0.93] (g+r+i) and 0.559 [0.36, 0.75] (i alone); these are method validation (@sec:controls), not results.],
) <tab:q2>

#figure(
  table(
    columns: (auto, auto, auto, auto, auto, auto, auto, auto, auto),
    align: center,
    rule,
    table.header[*2018*][*2019*][*2020*][*2021*][*2022*][*2023*][*2024*][*2025*][*2026*],
    thin,
    [#main[R_y2018]], [#main[R_y2019]], [#main[R_y2020]], [#main[R_y2021]], [#main[R_y2022]], [#main[R_y2023]], [#main[R_y2024]], [#main[R_y2025]], [#main[R_y2026]],
    rule,
  ),
  caption: [Per-year $R$ for the primary sample on the main sample (secondary). None of the nine values is significant after calibration. On the tuning nights they range from 0.62 to 1.94.],
) <tab:q2year>

The controls on the main sample are in @tab:q2ctrl and @fig:controlsmain. Train, star and GEO-satellite behaviour is the condition for stating the Q2 result at all. #main[controls_verdict]

#figure(
  table(
    columns: (2.6cm, 3.6cm, 2.6cm, 6.1cm),
    align: (left, left, left, left),
    rule,
    table.header[*Control (g+r)*][*Preregistered expectation*][*Tuning (@tab:controls)*][*Main*],
    thin,
    [train, DFS], [$R < 0.25$; umbra interval below 1], [0.000 (0 / 66.2)], [#main[R_train_dfs] (#main[O_train_dfs] / #main[E_train_dfs]); umbra #main[R_train_umbra] (upper limit #main[R_train_umbra_hi])],
    [GEO satellites, DFS], [$R < 0.5$], [0.182 (3 / 16.5)], [#main[R_satgeo_dfs] (#main[O_satgeo_dfs] / #main[E_satgeo_dfs]; upper limit #main[R_satgeo_dfs_hi])],
    [star, umbra], [calibrated tests both $p > 0.0027$], [1.084], [#main[R_star] #iv("R_star_lo", "R_star_hi")],
    [known asteroids, umbra], [$R > 1$], [1.298], [#main[R_ast] #iv("R_ast_lo", "R_ast_hi")],
    rule,
  ),
  caption: [Preregistered controls on the tuning nights and on the main sample. If train, star or GEO-satellite behaves otherwise, the method is treated as broken.],
) <tab:q2ctrl>

This value has limits. It is a statement about unexplained one-off ZTF flashes above the alert stream's depth (@sec:detection). It cannot detect a shift of $R$ smaller than #main[floor_3sigma], a true deficit of about 34% (@eq:shrink). It does not mean that there is no population of orbiting reflectors, nor that the plate flashes are not real (@sec:limit).

*The result.* The preregistered test finds no shadow deficit among unexplained ZTF flashes. The data agree with no effect. At the 2σ level they do not exclude $R = 0.82$, a true deficit of about 23%. Read against the placebo mean of #main[placebo_mean] instead of 1, the shadow value is 7% low, which is less than one standard deviation. Corrected for the shrinkage of @eq:shrink the density ratio is $q = 1.02$, with a 95% interval of [0.95, 1.09] from the bootstrap alone and [0.78, 1.28] with the placebo scatter.

*Two secondary values below 1.* At 8,371 km (2,000 km altitude) $R = $ #main[R_8371] #iv("R_8371_lo", "R_8371_hi") excludes 1 on the bootstrap alone. No placebo set exists at that radius, and a 2.4% shift is far smaller than the 9% placebo scatter at 42,164 km, so we do not read it as a detection. The i band alone gives #main[R_i], in the same direction as on the tuning nights but weaker, with a calibrated $p$ of #main[p_cal_i].

#figure(
  image("figures/placebo_main_shadow.pdf", width: 100%),
  caption: [Placebo grid on the main sample, layout as @fig:placebo. The placebos at −20° to −60° read 1.16 to 1.22 and those at +20° to +60° read 1.03 to 1.05 (`results/main_shadow_calibration.csv`).],
) <fig:placebomain>

#figure(
  image("figures/controls_main_shadow.pdf", width: 88%),
  caption: [Control groups on the main sample, g+r (same numbers as @tab:q2ctrl).],
) <fig:controlsmain>

== Star-like flashes: an exploratory follow-up <sec:starlike>

Everything in this section was done after the primary result was known. It is exploratory, and the confirmatory result above is unchanged. The rule and each later step were written down and committed before they were run (`docs/shape_check.md`).

*Most unexplained flashes are not star images.* The plan asked for a blind look at a random sample of survivors. An AI model classified the cutouts of 200 unexplained flashes and 100 known asteroids, shuffled and unlabelled; no person has repeated this. It called 177 of the 200 unexplained flashes sharper than a star image, against 3 of the 100 asteroids. Light that passes the telescope cannot make an image sharper than a star; an event made in the camera can, such as a cosmic ray that hits the detector. We call these camera events, whatever their cause. Cut C5 was meant to remove them. It uses the alert field `fwhm`, which is only slightly smaller for them. The field `bimage`, the shorter axis of the light profile, separates the two classes almost completely.

*The width rule.* A flash is star-like if its `bimage` is at least the 5th percentile of known asteroids in the same filter, at the same seeing (0.1 px steps) and brightness (0.25 mag steps). Of asteroids held out from setting the threshold, 95.4% pass; so do 92.7% of glint-train members (twelve nights with extremely crowded exposures left out) and 93.6% of flashes matched to geosynchronous satellites. Only 33.1% of the unexplained g and r flashes pass (33.5% in all bands), and 31 of the 51 blind cutouts that pass still look sharp, so even this group is mixed. Higher percentiles leave fewer sharp flashes and a smaller group.

#figure(
  table(
    columns: (3.1cm, auto, auto, auto, auto, auto, auto, auto, auto),
    inset: (x: 3.5pt, y: 3pt),
    align: (left, right, right, right, right, right, right, right, right),
    rule,
    table.header[*Unexplained, g+r, umbra*][*Sharp by eye*][*$O$*][*$E$*][*$R$*][*95% bootstrap*][*$z$*][*$z_c$*][*$q$, 95% total*],
    thin,
    [Main nights, too sharp], [], [10,368], [9,493.3], [1.092], [1.037, 1.150], [+0.89], [−0.11], [1.13 [0.86, 1.44]],
    [Main nights, 5th percentile], [31 of 51], [3,912], [4,619.7], [0.847], [0.768, 0.921], [−2.01], [−2.53], [0.79 [0.61, 0.99]],
    [Main nights, 10th], [19 of 38], [3,128], [3,788.8], [0.826], [0.742, 0.904], [−2.54], [−3.13], [0.76 [0.60, 0.94]],
    [Main nights, 20th], [12 of 30], [2,378], [3,013.1], [0.789], [0.700, 0.872], [−3.04], [−3.55], [0.72 [0.56, 0.89]],
    [Main nights, 30th], [6 of 23], [2,008], [2,587.7], [0.776], [0.683, 0.862], [−2.87], [−3.26], [0.70 [0.53, 0.89]],
    [Main nights, 50th], [2 of 18], [1,466], [1,967.6], [0.745], [0.649, 0.835], [−3.42], [−3.82], [0.66 [0.50, 0.84]],
    thin,
    [Tuning nights, too sharp], [], [973], [940.5], [1.035], [0.871, 1.209], [+0.29], [−0.29], [1.05 [0.73, 1.43]],
    [Tuning nights, 5th percentile], [], [340], [443.8], [0.766], [0.594, 0.942], [−2.62], [−3.26], [0.71 [0.52, 0.94]],
    [Tuning nights, 50th], [], [153], [216.4], [0.707], [0.443, 0.993], [−2.09], [−2.58], [0.65 [0.37, 0.98]],
    rule,
  ),
  caption: [The shadow ratio after the width rule, for thresholds at rising percentiles of the asteroid widths. "Sharp by eye" counts the blind cutouts that pass the threshold and were called sharper than a star. $z$ and $z_c$ are the two tests of @eq:z, with twelve placebo regions computed for each row. $q$ is the density ratio with the shrinkage of @eq:shrink undone. The interval of $R$ is the night bootstrap alone; that of $q$ also includes the placebo scatter (`results/attenuation.csv`; `results/shape_main_followup.csv`, `results/shape_tuning_confirm.csv`).],
) <tab:starlike>

*Star-like flashes avoid the shadow.* @tab:starlike gives the ratios. The flashes that are too sharp show no deficit, as expected of camera events. Their ratio of 1.09 is close to the mean of their placebo regions, 1.10. The star-like ones do. $1 - R$ grows from 15% to 25% as sharp flashes are removed, and with the shrinkage undone the best estimate of the deficit is 21% to 34%. With the placebo scatter included the 95% intervals are wide: 1 to 39% at the 5th percentile and 16 to 50% at the 50th. The rule itself does not cause this: on the same nights, asteroids pass it equally often inside and outside the umbra (ratio 1.001 [0.998, 1.004], 129,572 asteroids inside, on the 1,337 nights that have both; these asteroids are part of the sample that set the thresholds). The tuning nights are a separate sample of flashes, although cuts C1 to C7 were chosen on them. The prediction for them, a ratio below 1 and near 0.75 at the 50th percentile, was fixed beforehand and holds.

*Many of them are made in the camera.* A comment we received after version 2 pointed out that single-frame events in ZTF pile up in certain readout channels and positions on the focal plane, which light from the sky does not do. Our sample shows the same (@fig:focal, `src/focal_plane.py`). Per image area, the unexplained g and r flashes are 2.5 times as frequent in channels 20 to 23 as in the camera as a whole, and channels differ by up to a factor of ten. Known asteroids (1.05) and glint trains (0.96) are not enhanced there. The pattern is stable: ranked by rate, the channels come out in nearly the same order on the main and the tuning nights (rank correlation 0.96). The width rule does not remove it. Star-like flashes at the 5th percentile are 2.3 times as frequent in the same four channels (1.5 times at the 50th), and at the 50th percentile channels 35 and 43 stand out by a factor of five. The star-like group therefore still contains camera events, and a higher width limit removes the sharp ones only. We do not know the cause. Versions 1 and 2 called the sharp flashes probable cosmic-ray hits; cosmic rays should reach all channels alike, so they cannot be the main cause of the pattern.

*Quiet and noisy half.* Events made in the camera do not know where Earth's shadow is, so they dilute a deficit of real light. We split the camera into the 32 channels with the fewest and the 32 with the most unexplained flashes per area, on main-night data, and stated the prediction before the run: a deficit of real light is deeper in the quiet half. @tab:focal gives the result. On the main nights it goes that way. At the 50th percentile $R$ is 0.63 in the quiet half (5.5σ from 1, placebo scatter included) and 0.81 in the noisy one, but the two differ by only 1.8σ. The tuning nights have a deficit of similar size in both halves and no difference between them; with 46 and 107 flashes in the shadow they cannot decide. The split was made after several looks at the same flashes, so the 5.5σ overstates the evidence. It does show that the noisy channels alone do not produce the deficit: it is also there without them.

#figure(
  image("figures/focalplane.pdf", width: 100%),
  caption: [(a) Flashes per image area in each of the 64 readout channels, g and r, main nights. Shaded: the noisy half. (b) Shadow ratio in the two halves of the camera (`results/focal_plane_channels.csv`, `results/focal_plane_split.csv`).],
) <fig:focal>

#figure(
  table(
    columns: (auto, auto, auto, auto, auto, auto, auto),
    inset: (x: 5pt, y: 3pt),
    align: (left, right, right, right, right, right, right),
    rule,
    table.header[*Unexplained, g+r, umbra*][*$O$*][*$E$*][*$R$*][*95% bootstrap*][*$z$*][*$z_c$*],
    thin,
    [Quiet half, main: too sharp], [3,479], [3,211.0], [1.083], [1.019, 1.148], [+0.66], [−0.31],
    [Quiet half, main: star-like, 5th], [1,278], [1,619.5], [0.789], [0.689, 0.889], [−3.13], [−3.83],
    [Quiet half, main: star-like, 50th], [411], [653.2], [0.629], [0.526, 0.731], [−5.52], [−5.53],
    [Noisy half, main: too sharp], [6,889], [6,312.7], [1.091], [1.036, 1.149], [+1.08], [+0.04],
    [Noisy half, main: star-like, 5th], [2,634], [2,984.1], [0.883], [0.797, 0.963], [−1.56], [−1.97],
    [Noisy half, main: star-like, 50th], [1,055], [1,301.8], [0.810], [0.687, 0.925], [−2.45], [−2.93],
    thin,
    [Quiet half, tuning: too sharp], [352], [318.1], [1.107], [0.909, 1.326], [+1.00], [+0.11],
    [Quiet half, tuning: star-like, 5th], [108], [141.0], [0.766], [0.518, 1.048], [−0.91], [−1.45],
    [Quiet half, tuning: star-like, 50th], [46], [64.4], [0.715], [0.378, 1.143], [−1.29], [−1.99],
    [Noisy half, tuning: too sharp], [621], [626.2], [0.992], [0.831, 1.161], [−0.04], [−0.19],
    [Noisy half, tuning: star-like, 5th], [232], [308.7], [0.752], [0.551, 0.967], [−2.33], [−2.73],
    [Noisy half, tuning: star-like, 50th], [107], [154.5], [0.693], [0.364, 1.052], [−1.74], [−1.92],
    rule,
  ),
  caption: [The shadow ratio in the quiet and the noisy half of the camera. Flashes and image coverage are both restricted to the channels of the half; otherwise the test is that of @tab:starlike. The ratios understate a deficit (@eq:shrink).],
) <tab:focal>

*How strong this is.* The strictest step on the main nights passes both 3σ tests. It was found after the main result, with five thresholds tried on the same flashes, so those values overstate the evidence. The tuning nights are free of that problem and give 2.1σ, from the bootstrap error alone: their placebo regions scatter no more than the bootstrap predicts, so the systematic term is zero. We call this a repeated exploratory deficit, not a detection. A new preregistered test on nights after October 2026 would settle it.

*The likely cause is satellites.* Karpov and Peloton estimate that at least 20% of isolated one-frame events are satellite glints @karpov2023. Glints of satellites without usable elements, or outside our match limits, stay in the unexplained group and vanish in the shadow, as the trains do. If geosynchronous satellites are the cause, the deficit should sit near the equinoxes, when the shadow crosses their belt as seen from Palomar. With the Sun within 12° of the equator the ratio is 0.715 [0.639, 0.795] at the 5th percentile and 0.667 [0.572, 0.762] at the 50th; on the other nights it is 0.906 [0.803, 1.000] and 0.785 [0.649, 0.907]. The direction agrees with the prediction, but with the scatter of the placebo regions included the two seasons differ by only 1.3σ and 0.6σ, and the solstice nights keep a deficit. Geosynchronous satellites are therefore not shown to be the whole cause. Objects on inclined or higher orbits, like those of @sec:q3, are candidates for the rest.

== Q3: what is left <sec:q3>

Every unexplained flash (all bands) inside the DFS at 42,164 km gets a dossier: #main[n_dossier] in total (@sec:cand). #main[n_tier0] are explained or probably explained (Tier 0), #main[n_tier1] are single unexplained events (Tier 1) and #main[n_tier2] meet the Tier 2 rule or are mover tracklets. None is Tier 3. @fig:skymap shows where they lie.

#figure(
  image("figures/skymap.pdf", width: 90%),
  caption: [Unexplained flashes in the DFS on the sky. They follow the ecliptic, because the shadow does. The gap near right ascension 270° is where the shadow lies far south and the Galactic plane crosses it.],
) <fig:skymap>

*Most candidates are probably camera events.* Of the 10,170 flashes, 2,891 (28%) pass the width rule of @sec:starlike at the 5th percentile. The other 7,279 are marked as probable camera events (Tier 0).

*Some have ordinary names.* The dossier checks explain 100 candidates: 66 are 11 outer moons of Jupiter, Saturn, Uranus and Neptune, most often Nereid, Carme and Sinope, which the asteroid catalogue does not contain; 15 are supernovae or supernova candidates reported to the Transient Name Server; 17 lie on a Gaia star; one is a further asteroid and one a catalogued satellite. The moons and the reported transients test the width rule, since they are real light and played no part in setting it: 74 of 81 (91%) are star-like, against 28% of all candidates.

*Most Tier 2 groups are chance.* The rule marks 1,467 candidates in lines of three or more. Moving every flash by 0.05° to 0.2° in a random direction gives 1,420 ± 31 (20 trials). Crowded exposures line up three points easily. Among the star-like flashes alone it marks 364 against 351 ± 20, so removing the camera events brings out no further lines.

*Three lines are not chance* (@fig:lines, @tab:lines). All 13 flashes in them are star-like, where about 4 would be if they were a random draw. They are short, straight to within 0.5″ and evenly spaced, and one has seven points where the scrambled catalogues never exceed five. We looked for this property after noticing the seven-point line, so no significance is attached to it. The line of 2025-07-22 is seen again 34 minutes later, 2.70° away along its own direction, which gives a speed of 4.75″/s and a flash period of 7.5 to 8 s. That is too slow for the orbit radius tested here, where objects drift at about 15″/s, and fits a bound orbit at roughly 60,000 to 120,000 km. At such distances the same sightlines have left the shadow. The simplest reading of this line is a tumbling satellite or rocket stage in a high elliptical orbit, lit by the Sun. None matches the public catalogue, the Project Pluto list of high orbits or the amateur list of classified objects. For the lines of 2020 and 2026 only lower limits on the speed exist, so their distances are not measured. We suggest, without having established it, that they are similar objects.

#figure(
  image("figures/lines.png", width: 100%),
  caption: [Difference images of the evenly spaced lines, 170″ wide. Red circles are ZTF alerts. The second and third panels show the same object 34 minutes apart; the upper right alert in the second panel is unrelated. In the last panel an eighth flash would fall on a masked star.],
) <fig:lines>

#figure(
  table(
    columns: (auto, auto, auto, auto),
    align: (left, right, right, right),
    rule,
    table.header[][*2020-09-26*][*2025-07-22*][*2026-01-12*],
    thin,
    [flashes, band], [3, r], [3, r (3 more in g)], [7, r],
    [RA, Dec (deg)], [358.303, −3.970], [307.956, −24.965], [121.538, +15.877],
    [spacing (″)], [24.8, 24.3], [34.9, 36.0], [16.3 to 17.7, one double step],
    [magnitudes], [19.4 to 19.7], [19.1 to 20.2], [18.2 to 19.7],
    [speed (″/s)], [≥ 1.6], [4.75], [≥ 4.0],
    [umbra ends at (km)], [60,000], [68,000], [56,000],
    [fully sunlit beyond (km)], [65,500], [74,000], [59,000],
    rule,
  ),
  caption: [The three evenly spaced lines in the DFS (`docs/q3_lines.md`). Speeds with ≥ assume that the flashes span at most the 30 s exposure. Distances are geocentric, along the sightline.],
) <tab:lines>

An unexplained flash in the DFS is therefore not by itself evidence of a self-luminous source: the DFS is dark at 42,164 km only. #main[verdict_q3]

The expectation for what such a list contains is set by earlier work. Villarroel et al. vetted their in-shadow ZTF candidates by hand and found one object of interest, probably an uncatalogued asteroid @villarroel2025mnras; the Rubin commissioning search found two isolated events deep in the shadow, both consistent with stellar variability @megias2026fog. Objects without usable orbital elements are expected in such a list, and the three lines are examples.

== Q4: the same test on the POSS-I catalogue <sec:q4>

The test uses the same shadow code, regions and bootstrap as for ZTF, with plate mid-exposure times from the DSS headers (all 635 plates; no fallback needed) and the preregistered *within-plate* expectation $E = sum_p N_p f_p$, where $N_p$ is the plate's transient count and $f_p$ the fraction of its footprint inside the region. This removes plate-to-plate differences in the number of transients, the point raised by Watters et al. and the seti-tools ledger. Plate footprints are 21 × 21 tangent-plane grids over the real scan footprint; plate rotation (below 0.5°) is not applied. Only 10 of the 635 plates have any area inside the geosynchronous umbra: 9 straddle it and one, XE422, is wholly inside (and also wholly inside the DFS); 5 plates reach the DFS.

*Replication of the earlier count.* With Doherty's own convention (geocentric anti-Sun at 08:00 UTC on the observation date, VASCO-ML's Sun position, a cone of 8.50°) our code gives 501 transients in the shadow, against his 499; using the validated catalogue's observation date gives the same 501. In the centre-of-plate subset (within 2° of the per-plate mean position) it gives 141 against 142, among 31,336 transients (paper: 31,525). The count is sensitive at the cone edge (500 at 8.48°, 501 at 8.50°, 503 at 8.52°, nearest separations 8.4975° and 8.5051°), so the difference of two is most likely a small difference in Sun position and not a data difference.

*Primary result.* @tab:q4 and @fig:poss1 give the within-plate result. At the primary region, $R = 1.02$ [0.91, 1.36] with 498 observed against 489.3 expected; 41% of bootstrap resamples have $R <= 1$, and the observed value sits at the 67th percentile of a null in which plate times are permuted among plates of the same season (10,000 permutations; median 0.99, 95% range 0.79 to 1.14). In the DFS, $R = 0.90$ [0.73, 1.03], also compatible with 1 (16th percentile of its permutation null, 95% range 0.64 to 1.40). The preregistered test therefore finds no significant deficit. It also had little chance of finding one of the reported size, as the next paragraph shows.

*What the plates can show.* The shrinkage of @eq:shrink applies here with plates as strata, and it is strong: weighted by the expected flashes, the plates that touch the umbra have $f = 0.66$ of their area inside it, against 0.27 for ZTF. XE422 lies wholly inside, so it gives $R = 1$ whatever the shadow does. We noticed this only after the first release of this paper, so it is a correction made after the result was known. @tab:q4q gives the density ratio $q$, fitted as in @sec:stat with one factor for all plates (`src/poss1_attenuation.py`). A true deficit of 30% ($q = 0.7$) would give $R = 0.88$ in the umbra and 0.89 in the DFS, well inside the 95% ranges that shuffled plate times give by chance. In the umbra the best estimate is no deficit, and 1.4% of the bootstrap resamples reach $q <= 0.7$. In the DFS the best estimate is a deficit of 27%, close to the reported one, but the interval runs from a complete deficit to none, and the value rests mostly on one plate: without XE415 it is $q = 0.90$. Ten and five plates are also too few for a reliable bootstrap. The umbra leans against a deficit of 30% and the DFS allows it; the plates do not settle it.

#figure(
  table(
    columns: (auto, auto, auto, auto, auto, auto, auto),
    align: (left, right, right, right, left, right, left),
    rule,
    table.header[*Region*][*Plates*][*$f$*][*$R$*][*$q$, 95% plate bootstrap*][*$R$ if $q = 0.7$*][*$R$ by chance, 95%*],
    thin,
    [42,164 km, umbra], [10], [0.66], [1.018], [1.05 [0.75, 1.86]], [0.88], [0.79 to 1.14],
    [42,164 km, DFS], [5], [0.65], [0.897], [0.73 [0.00, 1.06]], [0.89], [0.64 to 1.40],
    rule,
  ),
  caption: [Q4 with the shrinkage undone. $f$ is the mean area share of the region on the plates that touch it, weighted by the expected flashes. The last column is the shuffled-plate-time null. Resamples without a partly covered plate have no $q$ and are left out (0.01% and 1.9%) (`results/q4_poss1_attenuation.csv`; plate by plate in `results/q4_poss1_attenuation_plates.csv`).],
) <tab:q4q>

#figure(
  table(
    columns: (auto, auto, auto, auto, auto, auto),
    align: (left, right, right, right, left, right),
    rule,
    table.header[*Region*][*$O$*][*$E$ (within-plate)*][*$R$*][*95% plate bootstrap*][*Resamples with $R <= 1$*],
    thin,
    [umbra 42,164 km], [498], [489.3], [*1.018*], [[0.91, 1.36]], [0.41],
    [DFS 42,164 km], [210], [234.2], [0.897], [[0.73, 1.03]], [0.90],
    [umbra 26,371 km], [2,314], [2,419.0], [0.957], [[0.86, 1.01]], [0.93],
    [umbra 16,371 km], [8,419], [8,353.0], [1.008], [[0.99, 1.04]], [0.26],
    [umbra 8,371 km], [55,190], [55,063.8], [1.002], [[1.000, 1.005]], [0.04],
    rule,
  ),
  caption: [Q4 primary result on the POSS-I catalogue (107,875 transients, 635 plates), within-plate expectation, 10,000 plate-bootstrap replicates (`results/q4_poss1_primary.csv`). In the DFS, 0.8% of resamples have $E = 0$ and are excluded from the quantiles. XE422 alone holds 122 of the 498 in-shadow transients.],
) <tab:q4>

*Other expectations.* The deficit in the earlier work appears under other expectations applied to the same counts (@tab:q4alt). Area-weighted and equal-plate expectations over the 635 plates assume every plate carries the average 169.9 transients, but the plates that cover the shadow carry fewer: the shadow-area-weighted mean is 119 transients per plate (116 for the DFS; median 131). Expecting an average count on them gives a shortfall whatever the reason for the low counts. Two reasons are possible. Counts differ strongly between plates in any case (half of them lie outside 62 to 215), and a real shadow deficit would itself lower the counts of plates that lie mostly inside the shadow. The within-plate test removes both, and ten plates cannot tell them apart: the bootstrap interval of the area-weighted ratio, 0.25 to 1.39, includes both 1 and 0.7. The all-932-plate and hemispheric expectations are larger still, because the full XE set has a larger in-shadow area fraction (1.26% against 0.65% for the 635 catalogue plates at the geosynchronous umbra; Watters et al. find 0.56% area-weighted over 645 plates). This agrees with the seti-tools ledger, which finds plate-weighted observed-to-expected between 0.96 and 1.10 @norton_ledger. Our result does not show which reason holds.

#figure(
  table(
    columns: (auto, auto, auto, auto, auto, auto),
    align: (left, right, right, right, right, right),
    rule,
    table.header[*Region*][*Within-plate*][*Area-weighted (635)*][*Equal-plate (635)*][*Area-weighted (all 932)*][*Hemispheric*],
    thin,
    [umbra 42,164 km], [1.018], [0.713 [0.25, 1.39]], [0.713], [0.366], [0.356 [0.07, 0.77]],
    [DFS 42,164 km], [0.897], [0.611 [0.06, 1.22]], [0.611], [0.282], [0.256 [0.01, 0.66]],
    rule,
  ),
  caption: [$R = O slash E$ for the same observed counts under five expectations (@fig:poss1, panel a). Intervals are 95% plate bootstrap. The equal-plate and all-932-plate columns are shown without one.],
) <tab:q4alt>

*Sensitivity.* The within-plate ratio does not depend on the time convention, although the counts do. Shifting all plate times by −2 h changes $O$ from 498 to 169 and by +2 h to 1,139 (the topocentric shadow sweeps past the plates), while $R$ moves between 0.94 and 1.06 (umbra: 0.938 and 0.938; DFS: 1.065 and 1.042). Across all variants $R$ lies between 0.90 and 1.06: geocentric sightlines 0.960 (umbra) and 1.014 (DFS); `NEW_UT` exact time 0.930 and 0.948; hundredths-of-an-hour mid-exposure 1.005 and 0.933; and the VASCO-ML epoch-of-date mismatch 0.897 and 0.899. A fixed-time convention (Doherty's 08:00 UTC) therefore cannot be compared across conventions through $O$ alone.

#figure(
  image("figures/poss1.pdf", width: 100%),
  caption: [Q4 on the POSS-I catalogue. (a) $R = O slash E$ for the same observed counts under five expectations, with 95% plate-bootstrap intervals where the run computed them. (b) Within-plate $R$ under the time and geometry conventions of the sensitivity table. (c) Observed within-plate $R$ (dot) against the shuffled-plate-time null (bar: 95% range; tick: median; number: fraction of permutations at or below the observed value). Blue: umbra; orange: fully dark shadow.],
) <fig:poss1>

*Would modern glints look like the plate flashes?* We took the 45,590 satellite and train flashes of the tuning nights (many low-orbit matches are chance, so this overstates the glint population), corrected them for the cuts and the alert-stream recall, and computed what the same population would leave on a 50-minute POSS-I plate limited at 20.0 mag (`docs/q4_glint_sim.md`). No satellites existed at the time, so this is a comparison and not a prediction. A short flash is diluted by the longer exposure and appears 5 mag fainter on the plate than in ZTF. The population that puts about 194 events on a plate area at ZTF depth therefore leaves only 0.94 detectable images per plate (16 to 84% range 0.83 to 1.05), against 170 catalogued transients, a factor of about 180. No plate parameter in its plausible range closes that gap; the most favourable, a limit of 21.0 mag, gives 3.4 per plate. About 91% of the detected images would look point-like, with median elongations of 1.0 to 1.2 by class. The catalogue-wide plate measurements have a median axis ratio of 1.21, and the small inspected subsample has 2.06. Shape alone does not separate the two; the count does.

== Robustness <sec:robust>

The checks change the thresholds, split the data by half and by year, drop fields near the Galactic plane and use fake shadow positions. The main result was also rebuilt independently. No variant passes both 3σ tests (`results/robustness_main.csv`).

- *Cuts and labels:* tighter real/bogus and shape cuts, a 2″ isolation radius, halved satellite thresholds and asteroid radii of 5″ and 20″ give $R$ between 1.004 and 1.016.
- *Splits:* odd and even nights give 1.011 and 1.013, the first and second half 1.021 and 1.007, leaving out one year 0.993 to 1.030, and $|b| > 20°$ 1.027.
- *Other expectations:* an area-only expectation gives 0.56, a depth-weighted one 0.81 and a hemispheric one, as in the first POSS-I analyses, 0.51. These are apparent deficits from ignoring where on the sky the flashes concentrate. The placebo regions shift with them, so none passes the calibrated tests. This is the ZTF version of the denominator problem raised for the plates.
- *Fake shadows:* three of the twelve placebos (−30°, −45°, −60°) differ from 1 at a calibrated $p < 0.05$, where 0.6 are expected. None differs at $p < 0.0027$.
- *Not run:* six variants. Looser cuts (real/bogus 0.4, shape 0.5 to 1.7, no C7), a doubled satellite threshold, a 1″ isolation radius and the truncated nights all need labels for flashes that were never labelled.

*Independent rerun.* A second AI agent rebuilt the result from the preregistration text without using the pipeline code, except for the train finder (`docs/independent_check.md`). It recovered the same 2,011 nights, the same 61,289 unexplained flashes on 60 random nights, and the same $O$, $E$ and $R$ to every printed digit. The main criticism from that rerun concerns the placebos: the excess at negative offsets is stable over time and strongest at $|b| > 30°$ and at ecliptic latitudes of 10° to 30°. Part of it follows from the density of flashes falling with Galactic latitude inside our wide bands, and part may be asteroids that no catalogue holds. The placebos are therefore not independent draws of noise, and $sigma_"sys"$ is only an approximate measure of this error.

*Deviations after the freeze.* (1) The main run took four attempts. Two ran out of memory or were stopped before any statistic was computed. The third included the 249 tuning nights by mistake and was stopped before any $R$, $O$ or $E$ was read. The fourth is reported here. No cut, label or threshold changed between them. (2) The preregistered repeat rule for Tier 2 can never fire, because cut C2 already removes any second flash within 1.5″. (3) For the dossiers, SkyBoT was queried only for part of the candidates, including every one near a giant planet (for seven near Neptune it has no satellite positions, and JPL Horizons was used instead), because the asteroid label already compares each flash with the same catalogue; MPChecker was likewise run for part of the list. Light curves were replaced by the ZTF DR24 object table. The checklist marks what was not queried. (4) The search for compact, evenly spaced lines in @sec:q3 was not preregistered.

== Formal check of the mathematics <sec:lean>

The formulas of @sec:method and the arithmetic of the tables were checked with the Lean 4 proof assistant @lean4 and its library Mathlib @mathlib (`lean/`). Lean accepts a statement only with a complete proof from its stated hypotheses. Whether the hypotheses hold for the real sky is not something it can check. Proved are:

- *Geometry:* @eq:cone is the edge of the exact tangent cone, and with the constants above it gives 8.43° at 1 AU to the printed digits.
- *Estimator,* for mean counts: $R = 1$ when $q = 1$, whatever the densities of the strata and nights; the shrinkage law of @eq:shrink, its bounds and its inverse; the dilution of a deficit by a second group with $R = 1$; that a stratum wholly inside the region gives $R = 1$ for every $q > 0$; that the equation for $q$ has at most one solution; and the factor that turns the within-plate ratio of Q4 into the equal-plate one.
- *Significance:* if the placebo errors are uncorrelated and the bootstrap variances are right, the difference in @eq:sys is an unbiased estimate of $sigma_"sys"^2$ before the cut at zero. The placebo regions share nights and flashes (@sec:robust), so this holds only approximately here. For $sigma_"sys" > 0$ a $k$σ result needs $|R - 1| >= k sigma_"sys"$ whatever the bootstrap variance, and asking for both tests cannot raise the false-alarm probability.
- *Arithmetic:* the ratios $R = O slash E$ printed with both counts, the main-sample shares of Q1, the sums, the primary $z$ and the 3σ bars agree with the printed inputs to half a unit in the last digit. Most of these statements are generated from the source of this paper; a few inputs are entered by hand in `lean/gen_numbers.py`. For the plates, the values of $R$ at $q = 0.7$ in @tab:q4q are proved from the plate-by-plate counts and area shares, and the equation for $q$ is proved to change sign within half a unit in the last digit of each printed $q$.

The check changed three things. It showed that @eq:shrink had been overlooked, which raises the smallest detectable deficit from 28% to about 34% and enlarges the star-like deficits. The same equation, applied to the plates only after the first release, withdrew our earlier conclusion that they show no deficit. The check also showed that an earlier form of @eq:cone was an approximation; a recount with the exact edge moved no flash (@sec:geometry). The data, the code and the bootstrap are outside the proofs. A numerical simulation with made-up strata separately recovered known values of $q$ to within 0.004.

// ============================================================================
= Candidates <sec:cand>

Each unexplained flash inside the DFS at 42,164 km gets a dossier (`results/candidates/<id>/`) containing the science, template and difference cutouts where they were fetched (all three for 2,749 of the 2,891 star-like candidates and for 3,240 of the others). It also holds links to deep Pan-STARRS and Legacy Survey images, a check against the Transient Name Server, the ZTF DR24 source history, other alerts within 5″ at any epoch, the nearest satellite and solar-system objects, quadrant and artifact checks, the width rule of @sec:starlike, its position and depth in the shadow, and a Gaia DR3 cross-match. Every check is recorded with its outcome, also when it was not made. Candidates are ranked by, in order: three-epoch mover tracklet (probably an asteroid, low priority); the Tier 2 rules; and depth inside the shadow. Flashes outside the shadow are counted and summarised but not individually followed.

The evidence tiers, recorded per candidate, are:

- *Tier 0:* explained (artifact, satellite, asteroid, star, aircraft), or probably a camera event by the width rule of @sec:starlike; the reason is recorded in the dossier.
- *Tier 1:* a single unexplained event; full dossier.
- *Tier 2:* repeats or forms a pattern, defined as three or more unexplained flashes in one exposure on one great circle within 5″ (the train rule relaxed from 5 to 3) or two or more unexplained flashes within 1.5″ of one another on different nights; dossier plus a search for linked detections in other exposures and surveys.
- *Tier 3:* independently confirmed (another telescope or archive saw it, or an orbit predicts later appearances that are then found).

No public claim is made before Tier 3, or before outside experts have looked. The blind rule applied to this paper's workflow: before the freeze, candidate-level tables were examined for tuning nights only. Main-sample candidates were looked at only after the main run.

#figure(
  table(
    columns: (auto, auto, auto, auto, auto),
    align: (left, right, right, right, right),
    rule,
    table.header[*Disposition*][*Tier 0*][*Tier 1*][*Tier 2*][*Tier 3*],
    thin,
    [DFS dossiers (#main[n_dossier])], [#main[n_tier0]], [#main[n_tier1]], [#main[n_tier2]], [#main[n_tier3]],
    rule,
  ),
  caption: [Disposition (Tier 2 here includes three-epoch mover tracklets) of the unexplained flashes inside the DFS at 42,164 km on the main sample. Every dossier is published with the catalogue. All candidates with the status of every check are in `results/candidates/q3_summary.csv`. The cutouts have not been inspected one by one; a blind look at 200 random unexplained flashes from the whole main sample is described in @sec:starlike.],
) <tab:cand>

// ============================================================================
= Limitations <sec:limit>

*What the test sees.* The sample is the public ZTF alert stream. The alert stream turns on about 1.35 mag brighter than the `maglimit` of the image, as measured with known asteroids, and the injection-measured detection curve of our own matched filter is a separate, deeper one. The assumption that IPAC treats a flash like a moving object of the same brightness is untested, and the asteroid sample has almost no fast movers. Injected flashes landed on clean sky (at least 20 px from detections of S/N ≥ 8, on unmasked pixels), so recovery on bright sources or masked regions is not measured. The one-off sample also loses about 39% of the members of Fink-pool glint trains to C3.

*The sample is mostly not light.* About two thirds of the unexplained flashes fail the width rule of @sec:starlike, and by eye the share of camera events is nearer 90%. The width rule misses part of them, because star-like flashes pile up in the same readout channels (@fig:focal). The primary test keeps them, because its cuts were frozen before we knew. They fall in the shadow as often as anywhere else, so they hide a deficit in the rest: if only a third of the flashes are real light, a drop of 0.30 in the ratio $R$ of that third moves the combined $R$ by only 0.10. The null result of @sec:q2 therefore says little about real flashes. The classes come from 21″ cutouts and one blind pass by an AI model.

*The placebos are uneven.* Control regions 20° to 60° west of the anti-solar point read about 1.20 and those 20° to 60° east of it about 1.04, for reasons we only partly understand (@sec:robust). Coarser strata move the primary ratio to 0.80 or 0.90. The null result therefore depends on the preregistered within-night comparison, and an effect below about 20% could hide in this structure. The star-like ratios of @tab:starlike rest on the same comparison.

*Known shadows only.* Flashes count as in shadow for an object at 42,164 km. An object beyond roughly 60,000 km on the same sightline is sunlit, and one below may be darker still.

*What it cannot rule out.* The test has a floor. With placebo scatter of $sigma_"sys" approx 0.09$, a 3σ result needs $R$ below about 0.73, whatever the sample size. Suppose a fraction $g$ of the flashes seen outside the shadow is reflected sunlight that vanishes inside it. Then $q = 1 - g$, and by @eq:shrink the test needs $g$ of about 34%. Smaller populations stay hidden. The test is at one orbit radius at a time, with fixed geometry.

*Labels.* The satellite label is mostly chance coincidence on the whole survivor set, and low-orbit false matches are 2.1% per flash. Satellites without a usable element set are, by construction, in the unexplained group; the calibration found that 23 of 33 literal low-orbit tracklets have no catalogued object within about 800″. The asteroid label depends on today's catalogue, and the alert-time label is degraded on some nights. The pair label's chance rate depends on the region, which is why it is not used.

*Choices made on tuning data.* The g and r restriction, the ecliptic and night strata, the current-catalogue asteroid label and the systematic term were chosen after looking at tuning data, without outside review. The i band is not understood: on the tuning nights it carried most of an unexplained deficit, concentrated on four nights. The 2026 tuning nights also differ from earlier years in the unexplained group (including i, $R = 0.57$ [0.42, 0.71]), although single earlier years also scatter widely (0.65 [0.31, 1.15] in 2023). In an earlier labelling, the median `rb` of unexplained flashes inside the shadow exceeded that outside it in 2019 to 2023 and no longer did from 2024 on, so the population itself changed character. We did not identify the cause. The tuning nights do not enter the main result, but the unexplained population is not stable across years.

*POSS-I.* The catalogue is Doherty's VASCO-ML v2.0.0; we did not re-extract flashes from the plates, and its false-positive content is not known to us. The shadow is carried by very few plates (10 of 635, with XE422 alone holding 122 of 498 in-shadow transients), so the within-plate $R$ has a wide interval, and the shrinkage of @eq:shrink is so strong that a true deficit of 30% would usually pass unnoticed (@tab:q4q). `NEW_UT` is not the exposure time, so an analysis that uses it does not use the observation time; we use the header time and report the others. The result does not explain why the plates that cover the shadow have fewer transients than average.

*Process.* The study has had no formal review by anyone outside the project. @sec:ai says which parts were done by AI.

// ============================================================================
= Conclusions

*ZTF, the preregistered test.* Of #main[n_surv_main] one-off flashes on #main[n_nights_main] nights, #main[f_ast] are known asteroids and #main[f_unexpl] match nothing we checked. The unexplained ones are as frequent in Earth's shadow at geosynchronous distance as outside it: $R = $ #main[R_primary] #iv("R_primary_lo", "R_primary_hi"), with a systematic uncertainty of #main[sigma_sys]. The test responds where the answer is known, since glint trains and geosynchronous satellites do avoid the shadow. It could have detected a true deficit of about 34% or more.

*What that sample is made of.* About two thirds of the unexplained flashes are narrower than nearly all known asteroids, and both these and the wider ones pile up in certain readout channels. Many are made in the camera, by a cause we do not know. The null result is therefore mostly a statement about the camera.

*Star-like flashes.* The rest are less frequent inside the shadow, with $R$ between 0.85 and 0.75 on the main nights and 0.77 and 0.71 on the tuning nights. With the shrinkage of the estimator undone the best estimates are 21% to 34% and 29% to 35% fewer flashes, with total 95% intervals as wide as 1 to 39% for the weakest width limit on the main nights and 2 to 63% for the strictest on the tuning nights. On the main nights the deficit is deepest in the quieter half of the camera ($R = 0.63$ at the strictest limit, against 0.81 in the noisier half), as expected if camera events dilute it, but the difference is only 1.8σ and the tuning nights do not show it. We found this after the main result, so it needs a new preregistered test. Unlisted satellites are the likely cause, and the result says nothing about the years before 1957.

*The darkest part of the shadow.* Among #main[n_unexpl_dfs] flashes, three evenly spaced lines are most likely untracked objects in high orbits. 2,810 star-like flashes remain unidentified. None needs a light source of its own.

*The plates.* With a within-plate expectation the POSS-I catalogue shows no significant deficit, $R = 1.02$ [0.91, 1.36], but this is a weak test of the reported one. With the shrinkage undone the density ratio is 1.05 [0.75, 1.86] in the umbra, which leans against a deficit of 30%, and 0.73 [0.00, 1.06] in the DFS, which allows it. A true deficit of 30% would usually look like chance. Ten plates cannot settle the question. A shortfall appears under equal-plate and hemispheric expectations ($R approx 0.71$ and 0.36), which assume that the plates covering the shadow carry the average number of transients. They carry fewer, 119 against 169.9, by chance or because of a shadow effect. ZTF flashes show the same effect, with an apparent deficit of 44 to 49% under area-only and hemispheric expectations. How the expected count is built decides the answer. Whether any plate flash is real is a separate question that this study does not address.

// ============================================================================
= Data and code availability

- *Code and preregistration:* `github.com/abilliontokens/palomar-now`. The preregistration is `preregistration.md`; version 1.0 was committed on 2026-12-22 and Amendment 2 (the freeze) on 2026-12-23 as commit `831ecba`, tag `prereg-freeze-v2`. The lab notebook (`docs/lab_notebook.md`) records each decision and each installation. Figures are regenerated by `paper/figures/make_all.py`. The code may be reused under the Apache License 2.0 (`LICENSE`, `NOTICE`).
- *Derived catalogues, candidate dossiers and results tables:* the repository holds the `results/` tables quoted here. The larger files (all dossiers, the 2.4 million unexplained flashes and the image coverage; `docs/release.md`) are on Zenodo, #link("https://doi.org/10.5281/zenodo.25643978")[doi:10.5281/zenodo.25643978] (all versions), under CC BY 4.0. This is version 3. Version 1 concluded that the plates show no deficit, which was too strong (@tab:q4q). Versions 1 and 2 explained the sharp flashes as probable cosmic-ray hits, which does not fit their pattern on the camera (@fig:focal).
- *ZTF alerts:* public, from the University of Washington nightly archive. *Image metadata:* IRSA table `ztf_current_meta_sci`. *Satellite elements:* Space-Track (`gp_history` and yearly bundles; a free account is required; the repository holds the fetch scripts, not the elements). *Known objects:* MPC extended orbit files (downloaded 2026-12-22) and IMCCE SkyBoT. *Glint tracklets:* the Fink portal.
- *POSS-I:* VASCO-ML v2.0.0 (`dca-doherty/VASCO-ML`, commit da49108, MIT licence) and STScI DSS plate headers from the IRSA archive; the plate table is `results/poss1_plates.csv`.
- *Proofs:* `lean/`, built with `lake build` (Lean 4.37.1 and the matching Mathlib).
- *Reproduction:* for Q4, `src/fetch_poss1_headers.py` then `src/run_poss1.py` (about 16 and 25 minutes, fixed seeds); for Q2 on tuning nights `src/run_shadow_test.py` as listed in `docs/control_check_tuning.md`; the main run is the same command with `--open-main`.

= Use of AI <sec:ai>

AI coding agents wrote the analysis code, the Lean proofs and the text of this paper. They also did the blind image classification of @sec:starlike, the independent rerun of @sec:robust and the comparison of the printed numbers with the result files. The author set the questions, directed the work and is responsible for the paper.

#heading(numbering: none)[Acknowledgements]

Based on observations obtained with the Samuel Oschin Telescope 48-inch and the 60-inch Telescope at the Palomar Observatory as part of the Zwicky Transient Facility project. ZTF is supported by the National Science Foundation under Grants No. AST-1440341 and AST-2034437 and a collaboration including current partners Caltech, IPAC, the Oskar Klein Center at Stockholm University, the University of Maryland, University of California, Berkeley, the University of Wisconsin at Milwaukee, University of Warwick, Ruhr University, Cornell University, Northwestern University and Drexel University. Operations are conducted by COO, IPAC, and UW. The ZTF data system is described by Masci et al. @masci2019.

This work uses the alert archive of the University of Washington, the NASA/IPAC Infrared Science Archive, the Fink broker, Space-Track, the Minor Planet Center, SkyBoT at IMCCE, JPL Horizons, the Transient Name Server, Gaia DR3, Pan-STARRS, the DESI Legacy Surveys, the STScI Digitized Sky Survey, and the VASCO-ML catalogue of D. Doherty. We thank the people who keep these services public.

#bibliography("refs.bib", style: "chicago-author-date", title: [References])
