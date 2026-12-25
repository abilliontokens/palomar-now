"""Zoomed contact sheets for the blind check: 21 arcsec science and difference cutouts, from the
cache filled by visual_sample.py. Uses only the running number and position, never prints the class."""
import io
import sys
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from astropy.io import fits

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
import dossier as D  # noqa: E402

OUT = Path("results/visual_check")
key = pd.read_csv(OUT / "key.csv", dtype={"night": str})[["number", "candid", "night"]]
cache = D.DiskCache(Path("data/dossier_cache"))


class Cached(D.HttpClient):
    def fetch(self, service, method, url, params=None, data=None, **_):
        b, m = self.cache.get(service, self.identity(service, method, url, params, data))
        if b is None:
            raise LookupError(url)
        return b, m


client = Cached(cache=cache, session=object())
alerts = {}
for n, g in key.groupby("night"):
    alerts.update({r["candid"]: r for r in pq.read_table(f"data/alerts/{n}/oneoff.parquet", columns=[
        "candid", "objectId", "pid", "fid", "ra", "dec", "jd", "pdiffimfilename"], filters=[("candid", "in", g["candid"].tolist())]).to_pylist()})
ROWS, COLS = 5, 6
for s in range(0, len(key), ROWS * COLS):
    fig, axes = plt.subplots(ROWS, COLS * 2, figsize=(15.6, 7.1))
    for ax in axes.ravel():
        ax.axis("off")
    for i, r in enumerate(key.iloc[s:s + ROWS * COLS].itertuples()):
        a = alerts[r.candid]
        for j, k in enumerate(("science", "difference")):
            b = D.irsa_cutout(client, {"candid": r.candid, "night": r.night, "alert": a, "jd_mid": a["jd"]}, k)
            ax = axes[i // COLS, (i % COLS) * 2 + j]
            if b is None:
                continue
            d = np.asarray(next(x for x in fits.open(io.BytesIO(b)) if x.data is not None).data, float)
            cy, cx = d.shape[0] // 2, d.shape[1] // 2
            z = d[max(0, cy - 10):cy + 11, max(0, cx - 10):cx + 11]
            fin = d[np.isfinite(d)]
            med = np.median(fin) if fin.size else 0
            sd = 1.4826 * np.median(np.abs(fin - med)) if fin.size else 1
            peak = np.nanmax(z[7:14, 7:14]) if np.isfinite(z[7:14, 7:14]).any() else med + 10 * sd
            ax.imshow(z, origin="lower", cmap="gray", vmin=med - 1.5 * sd, vmax=max(peak, med + 6 * sd), interpolation="nearest")
            if j == 0:
                ax.set_title(str(r.number), fontsize=9, loc="left", pad=2)
    fig.subplots_adjust(0.004, 0.004, 0.996, 0.97, 0.02, 0.13)
    fig.savefig(OUT / f"sheet_zoom_{s // (ROWS * COLS) + 1:02d}.png", dpi=100)
    plt.close(fig)
