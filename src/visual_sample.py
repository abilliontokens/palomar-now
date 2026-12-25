"""Blind visual check of the cut survivors (plan phase 4 gate).

Draws 200 random unexplained flashes and 100 random known-asteroid flashes of the main sample
(seed below), shuffles them and makes contact sheets: science, template and difference cutout of
each flash, marked only with a running number. The key (number -> candid, class) goes to a
separate file that is opened after the sheets are classified.
Output: results/visual_check/sheet_*.png, results/visual_check/key.csv
"""
import io
import sys
import time
import warnings
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from astropy.io import fits
from astropy.visualization import ZScaleInterval

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
import dossier as D  # noqa: E402

warnings.filterwarnings("ignore")
OUT = Path("results/visual_check")
OUT.mkdir(parents=True, exist_ok=True)
rng = np.random.default_rng(20261226)
KINDS = ("science", "template", "difference")

if not (OUT / "key.csv").exists():
    fl = pd.read_parquet("results/main_shadow_flashes.parquet", columns=["candid", "night", "group"])
    fl = fl[fl["group"] == "unexplained"].sample(200, random_state=20261226)[["candid", "night"]].assign(kind="unexplained")
    nights = sorted(set(pd.read_csv("results/main_shadow_cutflow.csv", usecols=["night"], dtype=str)["night"]))
    ast = []
    while len(ast) < 100:  # one per random night, weighted by nothing: they are only controls
        n = str(rng.choice(nights))
        f = Path(f"results/astlabels/{n}.parquet")
        if not f.exists():
            continue
        a = pq.read_table(f, columns=["candid", "asteroid_now", "ast_offset_arcsec"]).to_pandas()
        a = a[a["asteroid_now"] & (a["ast_offset_arcsec"] < 1.5)]
        if len(a):
            ast.append({"candid": int(rng.choice(a["candid"].to_numpy())), "night": n, "kind": "asteroid"})
    key = pd.concat([fl, pd.DataFrame(ast)]).sample(frac=1, random_state=7).reset_index(drop=True)
    key["night"] = key["night"].astype(str)
    key.insert(0, "number", np.arange(1, len(key) + 1))
    key.to_csv(OUT / "key.csv", index=False)
key = pd.read_csv(OUT / "key.csv", dtype={"night": str})
alerts = {}
for n, g in key.groupby("night"):
    t = pq.read_table(f"data/alerts/{n}/oneoff.parquet", columns=["candid", "objectId", "pid", "fid", "ra", "dec", "jd", "pdiffimfilename"],
                      filters=[("candid", "in", g["candid"].tolist())]).to_pylist()
    alerts.update({r["candid"]: r for r in t})


def fetch(kind):
    client = D.HttpClient(cache=D.DiskCache(Path("data/dossier_cache")))
    out = {}
    for p in range(4):
        for r in key.itertuples():
            if r.number in out:
                continue
            a = alerts[r.candid]
            b = D.irsa_cutout(client, {"candid": r.candid, "night": r.night, "alert": a, "jd_mid": a["jd"]}, kind)
            if b is not None:
                out[r.number] = b
        print(f"{time.strftime('%T')} {kind}: pass {p + 1}, {len(out)}/{len(key)}", flush=True)
        if len(out) == len(key):
            break
        time.sleep(60)
    return out


with ThreadPoolExecutor(3) as ex:
    img = dict(zip(KINDS, ex.map(fetch, KINDS)))


def pixels(b):
    h = next(x for x in fits.open(io.BytesIO(b)) if x.data is not None)
    return np.asarray(h.data, float)


PER, COLS = 30, 5  # flashes per sheet, flashes per row
for s in range(0, len(key), PER):
    part = key.iloc[s:s + PER]
    fig, axes = plt.subplots(PER // COLS, COLS * 3, figsize=(COLS * 3 * 1.02, PER // COLS * 1.16))
    for ax in axes.ravel():
        ax.axis("off")
    for i, r in enumerate(part.itertuples()):
        for j, k in enumerate(KINDS):
            ax = axes[i // COLS, (i % COLS) * 3 + j]
            if r.number in img[k]:
                d = pixels(img[k][r.number])
                lo, hi = ZScaleInterval().get_limits(d[np.isfinite(d)]) if np.isfinite(d).any() else (0, 1)
                ax.imshow(d, origin="lower", cmap="gray", vmin=lo, vmax=hi * (1.5 if k == "difference" else 1.2))
            if j == 0:
                ax.set_title(f"{r.number}", fontsize=8, loc="left", pad=2)
    fig.subplots_adjust(0.01, 0.01, 0.99, 0.965, 0.03, 0.16)
    fig.savefig(OUT / f"sheet_{s // PER + 1:02d}.png", dpi=105)
    plt.close(fig)
print("sheets written")
