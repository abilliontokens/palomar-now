# Data access probes for "Palomar Now" (Phase 1)

Probed 2026-12-22 from the PC (venv `C:/ET_Study/palomar-now/.venv`, Python 3.12).
`astroquery 0.4.12` and `pyvo 1.10.0` were **already installed** — nothing was installed for this probe.
User-Agent used throughout: `palomar-now research (github.com/abilliontokens/palomar-now)`.
Total probe downloads ≈ 45 MB (largest single items: one full SATCAT dump 33.6 MB and one day of
`gp_history` TLEs 7.6 MB — both deliberate probes, below). Throwaway probe scripts are in
`data/probe/` (gitignored) and can be deleted.

Every number below is labelled **measured** (returned by the service on 2026-12-22) or
**estimated** (derived by scaling a measured anchor; treat as ±50% unless stated).
Nothing was bulk-downloaded.

---

## 1. IRSA ZTF science-exposure metadata (the denominator)

### Endpoint and auth
- TAP sync: `https://irsa.ipac.caltech.edu/TAP/sync?query=…&format=csv&maxrec=…` — no auth.
- Alternate IBE search API: `https://irsa.ipac.caltech.edu/ibe/search/ztf/products/sci?…`
  (same underlying metadata, `WHERE=`/`POS=` spatial search, `FORMAT=METADATA` lists columns).
- Auth matters for *proprietary* data only: IRSA docs state non-public data requires a
  password (`curl --user …`), i.e. unauthenticated queries see the public archive
  ([IRSA ZTF API docs](https://irsa.ipac.caltech.edu/docs/program_interface/ztf_api.html)).
  **Pilot check still required** (see "programid" below) before trusting this for the denominator.

### Real table names (measured via `TAP_SCHEMA.tables`)
`ztf.ztf_current_meta_sci` (science), `…_meta_raw`, `…_meta_cal`, `…_meta_ref`, `…_meta_deep`,
plus `ztf_current_path_*` file-path tables and `ztf_objects_dr20`–`dr24` light-curve object tables.
There is no `ztf_nightly` table. Metadata docs:
[irsa.ipac.caltech.edu/docs/program_interface/ztf_metadata.html](https://irsa.ipac.caltech.edu/docs/program_interface/ztf_metadata.html).

### Schema of `ztf.ztf_current_meta_sci` (measured via `TAP_SCHEMA.columns`, 42 columns)
One row = one CCD quadrant image (64 rows per exposure: 16 CCDs × 4 quadrants).
Key columns: `obsjd` (double), `obsdate`, `exptime` (s), `field`, `ccdid` (1–16), `qid` (1–4),
`rcid` (0–63), `fid` + `filtercode` (zg/zr/zi), `pid` (science product ID, long), `nid`
(night ID), `expid` (exposure ID), `seeing`, `airmass`, `moonillf`, `moonesb`, `maglimit`,
`infobits` (int flags), `ra`/`dec` (quadrant centre), `ra1..dec4` (four corners),
`crpix1/2`, `crval1/2`, `cd11..cd22` (WCS), `filefracday`, `imgtype`/`imgtypecode`, `itid`,
`ipac_pub_date`, `ipac_gid`, `meta_id`, `poly`.

### The `programid` question — important negative result (measured)
**There is no `programid`/`progid` column in `ztf_current_meta_sci`** (confirmed in both TAP
schema and IBE `FORMAT=METADATA`; a query selecting `progid` returns
`column "progid" does not exist`). So "restrict to `programid=1`" cannot be done with a
`WHERE` clause on this table. Options, in order:
1. **Rely on unauthenticated = public-only** (IRSA access-control model above). *Verify in pilot:*
   take one alert month, join alert `(nid, field, rcid)` keys to TAP `nid/field/rcid` and confirm
   the TAP side contains no exposures absent from the public stream at a rate inconsistent with
   partner-programme share; also compare monthly TAP exposure counts against a DR (public-only) count.
2. If (1) fails, derive the public exposure set from the alert stream's own `nid`s plus the
   `pid`/`expid` encoding — a much weaker denominator, to be avoided if possible.

Phase I (2018-03–2020-09) observing time was split Public 40% / Partnership 40% / Caltech 20%
([DR24 release notes](https://irsa.ipac.caltech.edu/data/ZTF/docs/releases/dr24/ztf_release_notes_dr24.pdf)),
so this check matters most for 2018–2020.

### Measured test results
- Sample fetch (5 rows, JD 2460007, field 211): normal — `exptime=30`, `fid=1/filtercode=zg`,
  `seeing≈3.2`, `maglimit≈19.2`, corners populated, `infobits` mostly 0 with occasional large
  flag values (e.g. 67108864) in a minority of rows.
- **COUNT for 2024-01 (measured): 738,495 quadrant rows** in 38.1 s server time; by filter
  zg 186,419 / zr 465,460 / zi 86,616. That is ≈11.5k exposures (÷64) ≈ 23,800 quadrant rows/night.
- `infobits` distribution over 2 days in Jan 2024 (measured): 0 in 36,760/40,181 rows (91.5%);
  next most common single flags 67108864 (932), 4194304 (783), 134217728 (600). Meanings of
  individual bits are **not** decoded here — Phase 4 must map them from the ZSDS supplement
  before using `infobits` as a quality cut.
- A single grouped COUNT over all years was rejected by IRSA's ADQL dialect, and nine separate
  yearly COUNTs are slow (each is a large scan; Jan-2024 alone took 38 s). Yearly row counts
  below are therefore **estimated** from the measured Jan-2024 anchor × public-operations
  nights per year (UW alert-night counts, §2), with a Phase-I public-share derating.
  Monthly chunking (the actual Phase 3 plan) avoids the problem: one month ≈ 40 s.

### Estimated row counts and pull plan (estimated)
| Year | Quadrant rows (est.) | Basis |
|---|---|---|
| 2018 (Mar–Dec) | ~3–4 M | pilot start Mar; alerts from Jun |
| 2019 | ~5–7 M | Phase-I derating |
| 2020 | ~7–9 M | Phase I→II transition (Oct 2020) |
| 2021–2026 | ~8.5–9 M/yr | Jan-2024 measured month × 12 |

Total 2018-03…2026-12 ≈ **60–75 M rows (estimated)**.
Pull plan: one TAP sync query per calendar month (`obsjd` range, selected columns only —
drop `poly`, `ipac_*`, `meta_id`, WCS `cd*`/`crpix*` unless needed; keep corners `ra1..dec4`),
`maxrec` ≥ 1,000,000 (Jan-2024 needed 738,495), CSV → Parquet → delete CSV.
Estimated size: CSV ≈ 90–190 MB/month depending on columns (measured row width in sample);
kept Parquet ≈ 3–6 GB total (estimated). Server time ≈ 106 months × ~1 min ≈ **2 h (estimated)**.
Rate limits: none published by IRSA TAP for this table [unverified]; keep ≤1 concurrent query,
identify in User-Agent, and reuse the monthly-chunk pattern (it is also resumable).

**Recommended route:** monthly TAP chunks of `ztf.ztf_current_meta_sci`, unauthenticated,
after the public-only pilot check in §1.

---

## 2. ZTF public alerts

### 2a. UW nightly tarballs — measured sizes, why this is only a fallback
- Endpoint: `https://ztf.uw.edu/alerts/public/` — Apache directory listing, no auth.
  One tarball per UTC night: `ztf_public_YYYYMMDD.tar.gz`, each containing one AVRO file per alert
  (full 5σ stream, unfiltered, cutout stamps included) — format documented on the listing page
  itself and at [zwickytransientfacility.github.io/ztf-avro-alert](https://zwickytransientfacility.github.io/ztf-avro-alert/).
  22 `…_programid3` tarballs also exist (Caltech time) — exclude them.
- **Measured:** parsed the full index (3,131 tarballs). Index-rounded sizes sum to
  **≈20,660 GiB (≈22 TB)** for 2018–2026: 2018 (Jun–Dec, 213 nights) ≈1,106 GiB; 2019 ≈2,052;
  2020 ≈2,322; 2021 ≈2,604; 2022 ≈2,251; 2023 ≈2,302; 2024 ≈2,454; 2025 ≈2,855; 2026 ≈2,716 GiB.
  Spot-check HEAD (measured): `ztf_public_20261221.tar.gz` = 3,663,352,347 bytes.
- Server advertises `Accept-Ranges: bytes` and a range request returned 206 (measured), but the
  payload is a gzip tar stream: HTTP ranges do not give random access to members, so "partial
  reads" still mean downloading the whole night sequentially and filtering on the fly.
- Verdict: streaming-filtering all years = moving **22 TB (measured index sum)** through the
  server to keep ~10–30 GB — days of transfer plus heavy AVRO/gzip CPU, and rude to the UW
  server at that volume. Use UW **only** for date ranges Fink cannot serve (see §2b caveat):
  2018-06…(Fink start) ≈ 2.7 TB streamed (estimated from index sums), one night at a time,
  raw deleted immediately.

### 2b. Fink — recommended bulk route
Services (docs: [doc.ztf.fink-broker.org](https://doc.ztf.fink-broker.org/services/data_transfer/)):

**Data Transfer (bulk).** `https://ztf.fink-portal.org/download`
([docs](https://doc.ztf.fink-broker.org/services/data_transfer/)).
- Submit a job: pick survey ZTF, date range, optional Fink class(es), optional real-time filter,
  optional **extra SQL conditions on any alert field** — applied server-side *before* output
  (docs give `candidate.magpsf > 19.5;` style examples). So `candidate.ndethist <= 2;` is a
  legitimate server-side filter. ✔
- Output content choices: **Light packet** (~1.4 KB/alert, docs), **Full packet** (original ZTF
  alert + Fink values, incl. cutouts), or **custom field selection** — "download only the fields
  of interest … will reduce greatly the volume". ✔ Fields-only is supported; cutouts excluded
  by construction.
- Delivery is a Kafka topic on Fink's cluster (`ftransfer_ztf_…`); you poll it with
  `fink-client` ≥12 (`finkctl transfer -survey ztf -topic … -partitionby …`) which writes
  Parquet parts to your machine. Polling is resumable from the last offset. The job page shows
  a size/throughput estimate *before* submission — but that estimate does **not** account for
  extra conditions, so our `ndethist` filter makes the true volume smaller than shown.
- **Account required to consume:** yes. Registration is a Google form
  (https://forms.gle/2td4jysT4e9pkf889); credentials are emailed, then
  `finkctl auth register …` on the consuming machine
  ([fink-client README](https://github.com/astrolabsoftware/fink-client#registration),
  [client docs](https://doc.ztf.fink-broker.org/services/fink_client/)).
  Compiling the form is a user action — Phase 3 prerequisite.
- **Earliest-date risk (measured, inconclusive):** Fink docs say the portal serves data "from
  the beginning of the project (2019!)". Probes on 2026-12-22: `tracklet` for 2018-08-10 →
  empty (1 byte); for 2019-11-15 → 28,702 bytes of CSV (measured); `conesearch` for Jun-2018 →
  empty. This hints the Fink archive may start in late 2019, but a single empty night is not
  proof. **Pilot must submit a Data Transfer job for a 2018-06 night and confirm non-empty
  output before designing around Fink-only.** If 2018–2019 is missing, use UW streaming for
  that range only (§2a).
- Throughput: **not published / not measured** (no credentials yet). Pilot: 1 night, then
  1 month; measure alerts/s, GB/hour, and the true `ndethist<=2` fraction; then extrapolate.

**REST API** (`https://api.ztf.fink-portal.org/api/v1/…`, no auth for reads; measured):
- `objects` {objectId} — full light-curve history incl. `i:ndethist`, `d:tracklet`, `d:roid`.
  Measured: 3,031 bytes JSON for a 1-alert object, ~1.1 s.
- `tracklet` {date | id} — Karpov & Peloton satellite-glint tracklets by night/hour/exposure.
  Measured: 2021-08-10 → 91,335 bytes JSON in 1.0 s. This is the positive-control catalogue —
  pull it for all nights later (small).
- `sso` {n_or_d} — alerts matched to a named Solar System object. Measured: `n_or_d=433`
  (Eros) → 117,706 bytes. Negative-control source.
- `conesearch` {ra, dec, radius, startdate, stopdate} — measured working (small field, 2 s).
- `cutouts` {objectId, kind=Science|Template|Difference|All, candid?, output-format=PNG|FITS|array}
  — measured: array JSON 73,011 bytes for one stamp (use PNG/FITS for candidates; ~KBs).
  Note `kind` values are capitalised; lowercase gave HTTP 500.
- `schema`, `classes` — GET, measured working (22.6 KB / 8.0 KB). Field prefixes: `i:` ZTF
  original, `d:` Fink added values, `v:` query-time, `b:` cutouts
  ([definitions](https://doc.ztf.fink-broker.org/services/search/definitions/)).
- `explorer` on the old host path returns 404 (measured) — use `api.ztf.fink-portal.org`.
- Rate limits: **no numeric limit published**; docs warn REST "is not designed to massively
  download data" ([getting started](https://doc.ztf.fink-broker.org/services/search/getting_started/)).
  Respect that: REST only for per-candidate follow-up (cutouts, histories), bulk via Data Transfer.

### 2c. ANTARES and ALeRCE — not bulk routes (measured)
- **ALeRCE:** REST API (`api.alerce.online/ztf/v1`) is per-object/paged, no bulk single-detection
  dump documented. Their new TAP service (`tap.alerce.online`) exposes `ztf.detection` /
  `ztf.object` (with `ndethist`!) schemas — **but all tables returned 0 rows on 2026-12-22
  (measured: `COUNT(*) ztf.object = 0`, `ztf.detection` empty)**. Unusable until populated;
  recheck in Phase 3. Even then, `ztf.detection` lacks shape fields (`elong`, `chipsf`,
  `distpsnr*`, `ssdistnr`) needed for Phase 4 cuts.
- **ANTARES:** new NOIRLab site is a JS SPA; no documented bulk historical detection download;
  locus-centric realtime broker. Not suitable as the bulk source [unverified beyond landing/API
  probes returning the SPA shell].

### Recommended bulk query and size estimate
**Every public alert with `candidate.ndethist <= 2`, 2018-06…latest, custom fields only,
no cutouts, via Fink Data Transfer in monthly jobs.**
Suggested field list (~45 fields): `objectId, candid, jd, ra, dec, fid, field, rcid, nid, pid,
programid` (alert-side, to cross-check the IRSA denominator), `magpsf, sigmapsf, magap, sigmagap,
magpsf_corr, diffmaglim, chinr, chipsf, elong, classtar, sgscore1, sgscore2, distnr, distpsnr1..3,
neargaia, maggaia, rb, drb, ndethist, ncovhist, jdstarthist, jdendhist, nmtchps, isdiffpos,
ssdistnr, ssmagnr, ssnamenr, tooflag, xpos, ypos`, plus Fink `d:tracklet`, `d:roid` (class),
`d:cdsxmatch`. (Exact ZTF names per [alert schema](https://zwickytransientfacility.github.io/ztf-avro-alert/schema.html);
Fink names per `/api/v1/schema`.)

Size estimate (all **estimated** until the pilot):
- Total Fink ZTF alerts >200 M as of 2025 (Fink download page). 2018-06…2026-12 total
  ≈ 250–300 M packets (estimated by extrapolation).
- `ndethist<=2` share: unknown; assume 15–35% of packets → **40–100 M alerts (estimated)**.
  (Most packets are repeat detections of known objects; most *objects* are single-detection.
  The pilot month will replace this guess with a measurement.)
- Custom-fields Parquet ≈ 100–250 B/alert compressed (estimated) → **kept ≈ 8–25 GB**.
  (Light packet at the documented 1.4 KB/alert would be 60–140 GB — do not use it for bulk.)
- Wall time: **unknown until pilot**; budget "days" and make the monthly job the resumable unit.

---

## 3. Space-Track (satellite ground truth)

### Endpoint, auth, limits
- API: `https://www.space-track.org/basicspacedata/query/class/<CLASS>/<predicates…>/format/<fmt>`
  after session login (`POST /ajaxauth/login` with `identity`/`password` from `.env`;
  credentials never printed here). Docs: [space-track.org/documentation](https://www.space-track.org/documentation).
- **Limits (measured from docs, obeyed in probes): <30 requests/min and <300/hour**, no
  multi-account evasion; per-class guidance is stricter — `gp_history` is listed as
  **"1/lifetime"**: do not re-download; for large ranges use the yearly zip bundles (below).
  `satcat`: 1/day. Violations can suspend the account.

### The efficient bulk method: yearly TLE zips (official guidance)
The GP_HISTORY row of the docs' throttling table says, verbatim in substance: *"For queries of
many objects or large date ranges, download TLEs bundled as zip files by year from our cloud
storage site"* — `https://ln5.sync.com/dl/afd354190/c5cd2q72-a5qjzp4q-nbjdiqkr-cenajuqu`
(title "TLEs", measured landing page 2026-12-22; it is a JS app, so the per-year file listing
needs a browser/API call in Phase 3 — **[unverified listing]**, one download per year per the
1/lifetime rule). This is the recommended route; file sizes unmeasured (see estimate below).

### Measured test queries (2026-12-22)
- Login OK (HTTP 200).
- `gp_history` one day, TLE format, `EPOCH/2024-01-01--2024-01-02`: **35,555 element sets,
  7,573,286 bytes, 2.8 s (measured)** → 213 B/set as TLE. Same day in JSON probe:
  ≈1.14 KB/set → JSON bulk would be ≈5× the TLE volume. **Use TLE (or 3LE) for bulk.**
- A `"to"` date-range predicate returned a range error; the `--` range form works (measured).
- `satcat` for NORAD 25544 returns clean JSON (ISS/ZARYA) (measured).

### SATCAT
- One-request full dump measured: `class/satcat/CURRENT/Y/format/json` =
  **33.6 MB, 71,702 objects, 2.4 s (measured)**. For matching we also need decayed objects
  (glints before decay): Phase 3 should do **one** full SATCAT dump without the `CURRENT/Y`
  filter (size estimated <100 MB) and store it; per docs, refresh at most daily and keep it.

### Total size estimate 2018–2026 (estimated)
At the measured 2024 rate (35.5k sets/day): full range 2018-06…2026-12 (3,121 days) ≈
**110 M element sets ≈ 24 GB as raw TLE text (estimated upper anchor)**; earlier years had
fewer catalogued objects, so realistically ≈12–20 GB raw, zipped considerably smaller
[TLE text compresses ~3–4×, estimated]. Parsed to Parquet (norad_id, epoch, incl, ecc,
raan, argp, M, mean motion, bstar + raw lines) ≈ 8–15 GB (estimated).
Fallback if the zip route fails: daily `gp_history` TLE queries = 3,121 requests ⇒
≥10.4 h at the 300/h cap (arithmetic from measured day rate), ~7.6 MB/day at 2024 rates —
feasible but contrary to the 1/lifetime guidance for large ranges; use only for gap-fill.

**Recommended route:** yearly zips from the Sync cloud link (one download each, store
permanently), process year-by-year into Parquet, delete zip+text once parsed.
Alpha-5 caveat: post-2019 objects >99,999 get alphanumeric catalog numbers in TLE
format (docs) — parser must handle Alpha-5, or pull OMM/KVN for those objects.

---

## 4. Doherty 2026 / POSS-I flash catalogue (Q4) — correction needed

Three different things are being conflated in the plan's data table; probes disentangle them:

1. **The 107,875-transient VASCO catalogue used by Doherty** (arXiv:2604.00056).
   The paper's Data Availability says the underlying dataset *"belongs to the original research
   team and should be requested from Dr. Stephen Bruehl … or Dr. Beatriz Villarroel"*
   ([arXiv HTML](https://arxiv.org/html/2604.00056v1)). **It is not at VizieR and has no public
   download found.** Size if obtained: 107,875 rows × (RA, Dec, timestamp, plate) ≈ a few MB
   (estimated) — trivial once requested. **Phase 3 action: email request (user-approved text).**
2. **Doherty's claimed code repo** `https://github.com/dca-doherty/VASCO-Replication.git`
   (paper, Data Availability): **returns 404 via the GitHub API on 2026-12-22 (measured)** —
   private, renamed, or removed. Recheck in Phase 3; do not depend on it. The paper text itself
   (methods/results) is fully readable on arXiv and suffices to reimplement the shadow test.
3. **VizieR `J/AJ/159/8`** — measured via the Harvard mirror
   (`vizier.cfa.harvard.edu/viz-bin/votable`, since the main CDS host returned 404/SPA pages
   on 2026-12-22): this is Villarroel et al. 2020, AJ 159, 8, *"Vanishing and appearing sources
   using USNO data"*, with exactly two tables — `table2` ("~100 surviving candidates",
   RAJ2000/DEJ2000/rmag…) and `table3` ("most interesting candidates"). **This is not the
   107,875-flash catalogue and cannot substitute for it in Q4.** It is, however, a ~few-hundred-KB
   download and useful context. DOI: `10.26093/cds/vizier.51590008`.

No Zenodo record for the 107,875 catalogue was found [unverified — search Zenodo API in Phase 3
with `107875 OR VASCO transient` before emailing].

---

## 5. Proposed Phase 3 download schedule (Ubuntu server, 200 GB cap)

Runs on `ubuntu-shared` under `nice -n 15 ionice -c3`, ≤8 cores default, ≤16 GB RAM,
resumable per-unit (month/year/night) with a done-list; raw deleted after filtering;
disk guard refuses new downloads ≥95% of the 200 GB cap. All sizes below are the
**estimated** kept volumes from §1–§3 until pilots replace them.

| # | Stream | Unit | Kept volume (est.) | Raw→delete discipline |
|---|---|---|---|---|
| 0 | **Pilots & verifications** (days): Fink registration form (user); DT job for 1 night in 2021 + 1 month; DT job for a 2018-06 night (earliest-date test); IRSA public-only check (1 month alert↔TAP nid join); Space-Track Sync listing via browser; Zenodo search + Doherty catalogue request email | — | <5 GB | delete pilot raws |
| 1 | IRSA exposure metadata, monthly TAP chunks 2018-03…latest | month (~106) | 3–6 GB Parquet | CSV deleted per month |
| 2 | Fink Data Transfer, `ndethist<=2`, custom fields, monthly jobs (≤2 concurrent) | month | 8–25 GB Parquet | Kafka topic is server-side; local Parquet parts are the keep |
| 2b | *Only if pilot shows Fink starts after 2018-06:* UW tarballs streamed+filtered for the missing range | night | included above | each night's tar deleted after AVRO filter |
| 3 | Space-Track yearly TLE zips 2018…2026 (1 download/year/lifetime) → parsed Parquet; 1 full SATCAT dump | year (9) | 8–15 GB Parquet + <0.1 GB SATCAT | zip+txt deleted per year after parse; peak extra ~3 GB/year in flight |
| 4 | Fink `tracklet` by night (positive control) — REST, small | night | <1 GB | — |
| 5 | Doherty/VASCO 107,875 catalogue (on receipt) + VizieR J/AJ/159/8 tables 2–3 | once | <10 MB | — |

**Steady-state kept total ≈ 20–50 GB (estimated)** — well inside the 200 GB server cap even
if pilots land at the pessimistic end, leaving headroom for Phase-5 matching intermediates
(disk guard still enforced per plan §4.7).

Ordering rationale: (1) first — small, fast, and it is the denominator every later count is
checked against; (2) second — longest pole, starts as soon as the pilot measures throughput;
(3) can run in parallel at low priority (download is 9 files; parsing is the CPU part);
(4)–(5) opportunistic.

### Open items for the main agent / user
1. **User:** submit the Fink registration form (credentials come by email) — blocks stream 2.
2. **Pilot decision:** if Fink DT has no 2018 data, approve UW streaming for Jun-2018…start
   (~2.7 TB streamed, est.) or accept a Jun-2018…2019 shortened sample with a documented deviation.
3. **Pilot decision:** IRSA public-only verification result gates whether the denominator
   needs an alert-derived correction (§1).
4. **User-approved email** to Bruehl/Villarroel for the 107,875-transient catalogue (Q4).
5. Recheck `github.com/dca-doherty/VASCO-Replication` (404 on 2026-12-22) and ALeRCE TAP
   row counts (0 on 2026-12-22) at Phase 3 start.

### Sources
IRSA TAP/metadata/API docs (URLs in §1); UW listing + index (this probe);
Fink docs & client README (§2); ANTARES/ALeRCE (§2c); Space-Track documentation (§3, incl. the
Sync cloud link); Doherty arXiv:2604.00056 HTML (§4); VizieR Harvard mirror votable (§4).
Measured-vs-estimated labelling is inline throughout; anything not directly read is marked
[unverified].
