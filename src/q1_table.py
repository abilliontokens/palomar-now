"""Q1: composition and rate of the one-off flashes on the main sample.

Reads the main run's outputs and the coverage cache (main nights only), writes
results/q1_main.json and prints it.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

sys.path.insert(0, str(Path(__file__).resolve().parent))
import run_shadow_test as R  # noqa: E402

root = Path(__file__).resolve().parent.parent
res = root / "results"
summary = json.loads((res / "main_shadow_summary.json").read_text())
nights, _ = R.select_primary_nights(root, None, True)
assert len(nights) == summary["n_primary_nights"]

pids = np.unique(np.concatenate([pq.read_table(root / "data/alerts" / n / "pids.parquet", columns=["pid"])
                                 .column(0).to_numpy() for n in nights]))
im = pq.read_table(res / "coverage_main_shadow.parquet",
                   columns=["pid", "fid", "area_deg2", "exptime", "maglimit", "year"]).to_pandas()
im = im[pids[np.searchsorted(pids, im["pid"]).clip(max=len(pids) - 1)] == im["pid"]]
assert len(im) == summary["n_images_cov"], (len(im), summary["n_images_cov"])

counts, n = summary["group_counts_survivors_raw"], summary["n_survivors"]
flash = pd.read_parquet(res / "main_shadow_flashes.parquet", columns=["pid", "band", "magpsf"])
f = flash[flash["band"].isin(["g", "r"])]
gr = im[im["fid"].isin([1, 2])]
deg2hr = float((gr["area_deg2"] * gr["exptime"] / 3600).sum())
year = f["pid"].map(gr.set_index("pid")["year"])
flow = pd.read_csv(res / "main_shadow_cutflow.csv")
flow = flow.groupby("cut", sort=False)[["n_in", "n_removed", "n_out"]].sum()

out = {
    "nights": len(nights), "images": len(im), "survivors": n, "survivors_per_image": n / len(im),
    "groups": {k: {"n": int(counts[k]), "share": counts[k] / n} for k in
               ("asteroid", "unexplained", "satellite", "star", "train")},
    "satellite_classes": {k: v for k, v in summary["group_counts_used"].items() if k.startswith("sat_")},
    "unexplained_by_band": {k: int(v) for k, v in flash["band"].value_counts().items()},
    "unexplained_gr": {
        "n": len(f), "images": len(gr), "per_image": len(f) / len(gr), "exposure_deg2_hr": deg2hr,
        "per_deg2_hr": len(f) / deg2hr, "median_maglimit": float(gr["maglimit"].median()),
        "median_exptime_s": float(gr["exptime"].median()),
        "mag_quantiles": {q: float(f["magpsf"].quantile(float(q))) for q in ("0.05", "0.5", "0.95")},
        "per_image_by_year": {int(y): float((year == y).sum() / c) for y, c in
                              gr["year"].value_counts().sort_index().items()}},
    "cutflow": {k: {c: int(v) for c, v in row.items()} for k, row in flow.iterrows()},
}
(res / "q1_main.json").write_text(json.dumps(out, indent=1))
print(json.dumps(out, indent=1))
