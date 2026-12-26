"""Regenerate every paper figure.  Run from anywhere with the project venv:

    .venv/Scripts/python.exe paper/figures/make_all.py

The figure scripts read only files committed under results/ (plus constants
documented in their headers).  lines.png is made by src/line_images.py, which
downloads the images.
"""
import subprocess
import sys
from pathlib import Path

here = Path(__file__).resolve().parent
for name in ("fig_cutflow", "fig_geometry", "fig_detection", "fig_satmatch", "fig_poss1",
             "fig_placebo", "fig_controls", "fig_glintrate", "fig_skymap", "fig_focalplane"):
    subprocess.run([sys.executable, str(here / f"{name}.py")], check=True, cwd=here)
for name, *extra in (("fig_cutflow", "--out", "cutflow_main"), ("fig_placebo",), ("fig_controls",)):
    subprocess.run([sys.executable, str(here / f"{name}.py"), "--tag", "main_shadow", *extra], check=True, cwd=here)
