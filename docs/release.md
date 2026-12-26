# Release checklist

What is published where:

| Item | Place |
|---|---|
| Code, preregistration, notebook, result tables, paper, video sources | GitHub repository |
| `palomar_now_dossiers.tar` (10,170 dossiers, `q3_summary.csv`, `q3_lines.md`) | Zenodo |
| `main_shadow_flashes.parquet` (2.4 million unexplained flashes), `shape_main_*.parquet` (star-width check), `coverage_main_shadow.parquet` | Zenodo |
| Video `palomar_now.mp4` and `subtitles.srt` | Zenodo or a video site |

Not published: raw ZTF alerts (public at the UW archive), Space-Track element sets (their terms do not
allow redistribution; the fetch scripts are in `src/`), `.env`.

Build the archives with `src/make_release.sh` (writes `release/`, with checksums).

Open points for the owner:

1. Done: author is Jimmy Munson, Independent Researcher.
2. Done for the code: Apache License 2.0 (`LICENSE`, `NOTICE`). The data archives still need a licence, which is
   chosen on the Zenodo upload form.
3. A Zenodo account; upload `release/`, then put the DOI into the paper and the README.
4. Done: AI statement and acknowledgements are in the paper; change them there if you want other wording.
5. Whether to contact outside experts about the three flash lines before publishing (plan section 7).
