# Palomar Now — explainer script / narration

Rough-cut narration text. Every measured number is a bracketed token resolved from
`values.json` (the same file the scenes draw from), so a number can never disagree
between voice, subtitle and picture. Cut labels (C1–C7), question codes (Q1–Q4),
plate ids (XE422) and the words "1950s" are naming, not measurements; the lint in
`check_values.py` allow-lists exactly those.

## S01 — Title (scene: 01_title)
Narration: Palomar Now. The same telescope that photographed the sky in the nineteen-fifties now runs a digital camera. We re-ran a famous shadow test on it — and the answer changed when the bookkeeping changed. Here is what the plates and the camera each say.

## S02 — The 1950s flashes (scene: 02_poss1_flashes)
Narration: In the nineteen-fifties the {{telescope}} Oschin Schmidt at Palomar carried out the first Palomar Sky Survey. On those photographic plates sit short, star-like flashes with no counterpart in modern surveys: the catalogue we use holds {{poss1_n_transients}} transients on {{poss1_n_plates}} plates. Villarroel and collaborators argue that some of them are sunlight reflected from objects in orbit — before the first satellite had even flown. The picture here is schematic, not a plate scan.

## S03 — The claim and the dispute (scene: 03_dispute)
Narration: The central evidence is a shadow. Earth's shadow at geosynchronous distance should hide reflected sunlight, and the flashes are reported {{claim_deficit_pct}} less frequent inside it — {{claim_sigma_hemi}} against a hemispheric expectation, {{claim_sigma_coverage}} against a sky-coverage one. Critics answer on two fronts: some transients may be emulsion artefacts, and the expected count depends heavily on how plates are weighted — only {{watters_plates}} touch the geosynchronous shadow at all. An independent replication counted {{doherty_n_in}} transients in the shadow against a plate-coverage expectation of {{doherty_exp_coverage_pct}} and a hemispheric one of {{doherty_exp_hemi_pct}}.

## S04 — Why ZTF (scene: 04_why_ztf)
Narration: ZTF runs the same telescope with a digital camera, so there is no emulsion to fail, and the shadow geometry is unchanged. A camera has its own false flashes, though, and we will come to those. Satellite glints are known to be there: Karpov and Peloton found {{karpov_events}} glint events from {{karpov_sats}} satellites, as trains of flashes along one satellite track in a single exposure, and later estimated {{karpov_single_sat_frac}} of isolated single-frame events are satellite-related. Space-Track publishes where the tracked objects were, and the pointing history is recorded — so the expected number inside any region can be computed, not assumed.

## S05 — Earth's shadow cone at GEO (scene: 05_cone)
Narration: Here is the geometry. The Sun is not a point source, so Earth's shadow is a cone, not a cylinder. At the geosynchronous radius, {{geo_radius_km}} — {{geo_alt_km}} up — the umbra edge sits {{umb_edge_deg}} from the anti-solar axis; a cylinder would give {{umb_edge_cyl_deg}}, and Doherty's cone {{umb_edge_doherty_deg}}. Inside the fully dark shadow, at least {{dfs_inset_deg}} inside that edge — closer than {{dfs_edge_deg}} — refracted light no longer reaches. A reflective object crossing this cone must go dark. That dimming is the test.

## S06 — Pointings sweep through the shadow (scene: 06_sweep)
Narration: The anti-solar direction moves through the year, and the survey points near opposition, so its fields sweep through the shadow again and again. Crucially, we know every pointing. For each image we can compute what fraction of its area lay inside the region, in strata of filter, depth, Galactic and ecliptic latitude, year and night. The expected count is built from where the telescope actually looked — not from an assumed uniform sky.

## S07 — Glints avoid the shadow (scene: 07_glint_train)
Narration: A glint train is the same satellite flashing repeatedly as it crosses one exposure. The drawing is schematic. The measurement is not. On the tuning nights, glint trains in the fully dark shadow: {{ctrl_train_dfs_OE}} observed over expected. Reflective things really do vanish in the shadow. That is the positive control — the test can see the effect where it must exist.

## S08 — The data (scene: 08_data)
Narration: The data are the public ZTF alert stream from the University of Washington archive, joined to IRSA image metadata: corners, exposure, filter and depth for every quadrant image that could have produced an alert. Everything was tuned on {{n_tuning_nights}} primary nights, {{night_range_tuning}} — about ten percent of nights, chosen before the main sample was opened. Satellite elements come from Space-Track and TLE snapshots, asteroids from the alert's own label plus today's MPC catalogue propagated with kete, and stars from Pan-STARRS and Gaia. The main sample stayed sealed until the settings were frozen, and was then analysed once.

## S09 — Cutting to one-off flashes (scene: 09_cutflow)
Narration: A one-off flash must survive seven cuts, frozen in advance. The funnel starts at {{n_loose_tuning}} candidate detections on the tuning nights. The harshest cut is C3, the real-or-bogus score: it removes {{cf_c3_removed_pct}} of what reaches it. It also costs real glints, keeping only {{train_retention_c3}} of known glint-train members, against {{asteroid_retention_c3}} of known asteroids. The star-like shape cut, C5, removes {{cf_c5_removed_pct}}. After all seven, {{cf_survivors}} flashes survive, {{survivors_per_image}} per image. Every removal is counted.

## S10 — What the survivors are (scene: 10_families)
Narration: Survivors are labelled, not just counted, in priority order: glint train, satellite, asteroid, star, unexplained. On the tuning nights the asteroids dominate at {{grp_asteroid_pct}} of survivors. The unexplained group — the only place an unknown population could hide — is {{grp_unexplained_n}} flashes, {{grp_unexplained_pct}}. Satellite-matched flashes are {{grp_satellite_pct}} and train members {{grp_train_pct}}; most of the satellite label is chance coincidence. This sample is not a complete census of glints, and we do not pretend otherwise.

## S11 — Controls: the test behaves where the answer is known (scene: 11_controls)
Narration: Four control groups have preregistered expectations, measured here on the tuning nights in the umbra. Glint trains: R of {{ctrl_train_umbra_R}} — expected far below one, because reflected sunlight dies in shadow. Catalogued GEO satellites: {{ctrl_geo_umbra_R}}, below one. Stars: {{ctrl_star_umbra_R}}, interval {{ctrl_star_umbra_lo}} to {{ctrl_star_umbra_hi}} — stars should not care about Earth's shadow, and they do not. Known asteroids: {{ctrl_ast_umbra_R}}, above one, because the survey points at opposition where main-belt asteroids are brightest. And the labelling itself removes flashes equally inside and outside, so the procedure does not manufacture a deficit. Where we know the answer, the machinery gives the right answer.

## S12 — The measured POSS-I result (scene: 12_poss1_result)
Narration: Now the nineteen-fifties catalogue. Here each plate is expected to contribute in proportion to its own number of flashes, and to the part of it that lies in shadow. Observed in the shadow: {{poss1_O}}. Expected: {{poss1_E_primary}}. So R is {{poss1_R_primary}}, with an interval of {{poss1_R_primary_lo}} to {{poss1_R_primary_hi}}. No deficit. The earlier deficit comes back if every plate is assumed to carry the average {{poss1_mean_per_plate}} flashes. The plates that cover the shadow carry fewer, about {{poss1_shadow_mean_per_plate}}, so the average creates a shortfall: R of {{poss1_R_equal}}, or {{poss1_R_hemi}} for an even sky. And only {{poss1_plates_touching}} touch the shadow at all.

## S13 — The ZTF main result (scene: 13_ztf_main)
Narration: Now the modern result, from {{n_nights_main}} nights that played no part in the tuning. In Earth's shadow we counted {{O_primary}} unexplained flashes. The pointings predict {{E_primary}}. That is R of {{R_primary}}, interval {{R_primary_lo}} to {{R_primary_hi}}, with a systematic uncertainty of {{sigma_sys}}. There is no detected deficit, and no detected excess. If we ignore where the telescope pointed and assume an even sky, as the early plate analyses did, the same flashes give {{hemi_R_main}}. That looks like a large deficit, and it comes from the wrong expectation.

## S17 — Most flashes are not light (scene: 17_starlike)
Narration: Then we looked at the pictures themselves, without knowing which was which. {{eye_sharp}} unexplained flashes were sharper than any star image, against {{eye_sharp_ast}} known asteroids. Light through a telescope cannot do that. A cosmic ray hitting the detector can. So we kept only flashes as wide as real star images: {{starlike_share}} of them. The hits we removed show no shadow. The rest do: they are {{starlike_deficit}} rarer inside it. The tuning nights, a separate sample, agree. We found this after the main result, so it is a lead and not a proof. The likely cause is ordinary: single glints from satellites that are not in our catalogues.

## S16 — What was left in the dark (scene: 16_lines)
Narration: We also looked at every unexplained flash in the darkest part of the shadow: {{n_unexpl_dfs}} of them. {{line_rule_n}} sit in lines of three or more, but scrambled positions give {{line_rule_null}}, so most are coincidence. {{line_count}} lines are not. Their flashes are evenly spaced, like a spinning object catching the light, and one has {{line_flashes}} in a row. Another shows up again {{line_gap_min}} minutes later, further along the same path. It moves too slowly to be at the distance we test. Beyond {{line_sunlit_km}} kilometres, those sightlines are back in sunlight. The likely answer is untracked satellites or rocket stages in high orbits. We found no match in the catalogues we checked, and nothing that needs a light of its own.

## S14 — Honest limitations (scene: 14_limitations)
Narration: The test has limits, and we measured them. Twelve control regions of the same size scatter around a mean of {{placebo_mean_main}} with a standard deviation of {{placebo_sd_main}}, so a three-sigma claim would need a change of {{floor_main}}. A smaller deficit could hide in that scatter. The alert stream turns on {{alert_turnon_mag}} magnitudes brighter than the image depth, and the cuts lose {{c3_train_loss_pct}} of known glint-train members. The i band, on its own, gives R of {{iband_R_main}}; that is not significant, and we do not understand it. We also asked what today's glints would leave on a nineteen-fifties plate: {{sim_per_plate}} per plate, against {{sim_vasco_per_plate}} catalogued flashes. A null result does not mean there are no orbiting reflectors, or that any plate flash is unreal.

## S15 — Close (scene: 15_close)
Narration: So: same telescope, same shadow. On the nineteen-fifties plates, the claimed deficit disappears when each plate is expected to contribute according to its own contents. On the modern camera, the planned test finds no deficit either, but most of its flashes were detector hits. The ones that look like real light do avoid the shadow, as satellite glints should. What you expect, and what you count, decide what you find. The code, the preregistration and the results are public.
