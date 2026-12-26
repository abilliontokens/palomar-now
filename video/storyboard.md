# Palomar Now — storyboard (1080p30)

Render: `video/build.ps1` (matplotlib scenes in `video/scenes/`, ffmpeg assembly).
Every number on screen comes from `video/values.json`. `NUMBERS PENDING` = a key
whose value is null there. Schematic drawings are labelled on screen as schematic;
no real plate scans or ZTF cutouts are shown (none are in the committed repo).

| # | Scene | Length driver | Drawing | Numbers on screen (values.json keys) |
|---|---|---|---|---|
| S01 | Title | narration words | Title card over a starfield schematic + shadow disc motif | — |
| S02 | 1950s flashes | narration | Schematic plate: star field, one-way flashes highlighted; caption "schematic, not a plate scan" | telescope, poss1_n_transients, poss1_n_plates |
| S03 | Claim & dispute | narration | Two-column claim/critique card; deficit bar 30% vs expectations 0.78%/1.4% | claim_deficit_pct, claim_sigma_hemi, claim_sigma_coverage, watters_plates, doherty_n_in, doherty_exp_coverage_pct, doherty_exp_hemi_pct |
| S04 | Why ZTF | narration | Same telescope icon, digital detector vs emulsion; glint-train schematic dots | karpov_events, karpov_sats, karpov_single_sat_frac |
| S05 | Shadow cone at GEO | narration | Side view to scale: Sun, Earth, cone, GEO circle (6.6 R⊕), arcs at 8.43°/6.43°; satellite brightens/dims in cone | geo_radius_km, geo_alt_km, umb_edge_deg, umb_edge_cyl_deg, umb_edge_doherty_deg, dfs_inset_deg, dfs_edge_deg |
| S06 | Pointings sweep | narration | Sky view centred on anti-solar point: 8.43° disc, 6.43° inner disc, drifting survey tiles lighting up when overlapping | umb_edge_deg, dfs_edge_deg (tile size schematic, unlabelled) |
| S07 | Glints avoid shadow | narration | Schematic train of flashes crossing a field; flashes inside DFS dim out; callout O/E | ctrl_train_dfs_OE, ctrl_train_dfs_R |
| S08 | The data | narration | Pipeline strip: UW alerts → IRSA metadata → Space-Track TLEs / MPC+kete / PS1+Gaia; tuning seal | n_tuning_nights, night_range_tuning |
| S09 | Cut-flow | narration | Funnel bars C1–C7 from cutflow_table.csv values, removed% annotated | n_loose_tuning, cf_c*_out, cf_c3_removed_pct, cf_c5_removed_pct, train_retention_c3, asteroid_retention_c3, cf_survivors, survivors_per_image |
| S10 | Families | narration | Stacked/share bars for the five label groups | grp_*_pct, grp_unexplained_n |
| S11 | Controls | narration | Forest plot (tuning, umbra): trains, GEO sats, stars, asteroids vs R=1, with expectations | ctrl_*_umbra_R/lo/hi |
| S12 | POSS-I result | narration | O vs E bars under 3 expectations, within-plate R, corrected ratio in umbra and DFS | poss1_O, poss1_E_primary, poss1_R_primary/lo/hi, poss1_R_dfs, poss1_R_equal, poss1_R_hemi, poss1_E_equal, poss1_E_hemi, poss1_mean_per_plate, poss1_shadow_mean_per_plate, poss1_plates_touching, poss1_xe422_share, poss1_shuffled_pctile, poss1_replication_n, poss1_doherty_paper_n, poss1_sens_range |
| S13 | ZTF main result | narration | Observed and expected bars, R card, the even-sky value as a contrast, tuning value in small print | R_primary, O_primary, E_primary, sigma_sys, hemi_R_main |
| S16 | What was left in the dark | narration | Difference images of the three evenly spaced lines, chance rate, repeat after 34 min | line_*, n_unexpl_dfs |
| S14 | Limitations | narration | Four limit cards: placebo scatter, 3σ floor, depth/cut losses, i-band | placebo_mean, placebo_sd, power_3sigma_pct, alert_turnon_mag, c3_train_loss_pct, iband_R |
| S15 | Close | narration | Two-column summary card (POSS-I and ZTF) | poss1_R_primary, R_primary |

Narration track: `video/scenes/narrate.py` (Kokoro, local text-to-speech); it also sets the scene lengths.
(or `video/narration.wav` next to the script) is mixed in if present.
Subtitles: burned in from the same narration text, plus `video/subtitles.srt`.
