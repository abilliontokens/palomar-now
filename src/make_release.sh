#!/usr/bin/env bash
# Archives for the data release (docs/release.md) -> release/, with SHA-256 checksums.
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p release
tar -cf release/palomar_now_dossiers.tar docs/q3_lines.md docs/dossier_method.md results/candidates
cp results/main_shadow_flashes.parquet results/coverage_main_shadow.parquet results/shape_main_*.parquet release/
cp video/render/palomar_now.mp4 video/subtitles.srt paper/main.pdf release/
(cd release && sha256sum -- *.tar *.parquet *.mp4 *.srt *.pdf > SHA256SUMS && ls -la)
