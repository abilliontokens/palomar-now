"""Difference-image cutouts of the evenly spaced flash lines (Q3): results/candidates/lines.png."""
import io
import sys
import time
import warnings
from pathlib import Path

import matplotlib
import numpy as np
import requests
from astropy.io import fits
from astropy.visualization import ZScaleInterval
from astropy.wcs import WCS

warnings.filterwarnings("ignore")
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pyarrow.parquet as pq  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
import dossier as D  # noqa: E402

LINES = [("2020-09-26 (3 flashes, r)", "20200926", 2459118.779433, 358.3029, -3.9700),
         ("2025-07-22 (first exposure)", "20250722", 2460878.814838, 307.9557, -24.9649),
         ("2025-07-22 (34 min later)", "20250722", None, 310.768, -25.893),
         ("2026-01-12 (7 flashes, r)", "20260112", 2461052.774803, 121.5381, 15.8768)]
fig, axes = plt.subplots(1, 4, figsize=(15, 4.2))
for ax, (title, night, jd, ra, dec) in zip(axes, LINES):
    t = pq.read_table(f"data/alerts/{night}/oneoff.parquet", columns=["candid", "jd", "ra", "dec", "pdiffimfilename", "magpsf"],
                      filters=[("dec", ">", dec - 0.03), ("dec", "<", dec + 0.03), ("ra", ">", ra - 0.03), ("ra", "<", ra + 0.03)]).to_pandas()
    if jd is None:
        jd = t["jd"].mode().iloc[0]
    t = t[np.abs(t["jd"] - jd) < 2e-6]
    url = D._irsa_paths({"alert": {"pdiffimfilename": t["pdiffimfilename"].iloc[0]}})["difference"]
    for wait in (15, 30, 60, 120, 0):
        r = requests.get(url, params={"center": f"{ra},{dec}", "size": "170arcsec", "gzip": "false"}, headers={"User-Agent": D.UA}, timeout=180)
        if r.status_code != 503:
            break
        time.sleep(wait)
    r.raise_for_status()
    h = next(x for x in fits.open(io.BytesIO(r.content)) if x.data is not None)
    lo, hi = ZScaleInterval().get_limits(h.data[np.isfinite(h.data)])
    ax.imshow(h.data, origin="lower", cmap="gray_r", vmin=lo, vmax=hi * 1.6)
    x, y = WCS(h.header).all_world2pix(t["ra"], t["dec"], 0)
    ax.scatter(x, y, s=130, facecolors="none", edgecolors="tab:red", lw=0.8)
    ax.set_xlim(0, h.data.shape[1]), ax.set_ylim(0, h.data.shape[0])
    ax.set_title(f"{title}\n{len(t)} alerts, 170 arcsec wide", fontsize=9)
    ax.set_xticks([]), ax.set_yticks([])
fig.tight_layout(rect=(0, 0, 1, 0.95))
fig.savefig("results/candidates/lines.png", dpi=110)
