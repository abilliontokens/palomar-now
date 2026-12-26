"""Where on the camera the unexplained flashes fall, and the shadow ratio of its quiet and noisy half.

Light from the sky spreads over all 64 readout channels; events made in the camera pile up in some of
them. Channels are ranked by unexplained g and r flashes per image area on the main nights; the 32
lowest are the quiet half. Flashes and image coverage are both restricted to a half, then the
preregistered estimator and its twelve placebos run unchanged. The same halves are applied to the
tuning nights. Prediction stated before the run: a deficit of real light is deeper in the quiet half.
Exploratory. Output: results/focal_plane_channels.csv, focal_plane_split.csv, focal_plane.json.
"""
import argparse
import gc
import json
import tempfile
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

import run_robustness as rr
import run_shadow_test as rst
import shape_check as sc

OUT = sc.OUT
COVERAGE = OUT / "coverage_main_shadow.parquet"
N_CHANNELS = 64
WANTED = {}


def _night_channels(night):
    d = pq.read_table(f"data/alerts/{night}/oneoff.parquet", columns=["candid", "rcid"]).to_pandas().drop_duplicates("candid")
    return d[d["candid"].isin(WANTED[night])]


def channels_of(frame, workers=12):
    """Readout channel of every candid of ``frame`` (columns candid, night)."""
    global WANTED
    WANTED = {n: set(g) for n, g in frame.groupby("night")["candid"]}
    with Pool(workers) as p:
        t = pd.concat(p.imap_unordered(_night_channels, sorted(WANTED), chunksize=8)).drop_duplicates("candid")
    return frame["candid"].map(t.set_index("candid")["rcid"]).astype(int)


def area_per_channel(path):
    t = pq.read_table(path, columns=["rcid", "fid", "area_deg2"]).to_pandas()
    return t[t["fid"].isin((1, 2))].groupby("rcid")["area_deg2"].sum().reindex(range(N_CHANNELS))


def relative_rate(rcid, area):
    """Flashes per image area in each channel, in units of the mean over the camera."""
    n = pd.Series(rcid).value_counts().reindex(range(N_CHANNELS), fill_value=0)
    return (n / area) / (n.sum() / area.sum())


def halves(rate):
    order = rate.sort_values(kind="stable").index
    return {"quiet": sorted(order[:N_CHANNELS // 2]), "noisy": sorted(order[N_CHANNELS // 2:])}


def restrict(path, channels, out):
    writer = None
    cols = rr.IMAGE_COLS + [f"frac_{r}" for r in rr.REGION_NAMES]
    for batch in pq.ParquetFile(path).iter_batches(batch_size=500_000, columns=sorted({*cols, "rcid"})):
        t = pa.Table.from_batches([batch])
        t = t.filter(pc.is_in(t["rcid"], pa.array(channels, type=t["rcid"].type)))
        writer = writer or pq.ParquetWriter(out, t.schema)
        writer.write_table(t)
    writer.close()


def split_ratios(label, flashes, nights, coverage, parts, n_boot):
    rows = []
    for half, channels in parts.items():
        with tempfile.TemporaryDirectory() as tmp:
            cov = Path(tmp) / "coverage.parquet"
            restrict(coverage, channels, cov)
            fl = flashes[flashes["rcid"].isin(channels)].reset_index(drop=True)
            img = rr.Images(cov, nights, sc.ROOT, [], fl["pid"].to_numpy(), None)
        F = rst.prepare_flashes(fl, img.flash_images)
        est = rr.NightEstimator(img.table, rst.ECL_STRATA)
        for name, x in (("all", F), ("too sharp", F[~F["p05"]]), ("star-like 5th", F[F["p05"]]), ("star-like 50th", F[F["p50"]])):
            rows.append({"nights": label, "half": half, "sample": name,
                         **{k: v for k, v in sc._say(f"{label} {half} {name}", est, x, rr.REGION_NAMES, n_boot).items()
                            if k in ("n_flashes", "O", "E", "R", "ci_lo", "ci_hi", "boot_sd", "sigma_sys", "z_calibrated",
                                     "placebo_mean", "z_centred")}})
        del img, F, est, fl
        gc.collect()
    return rows


def difference(rows, sample):
    """Quiet minus noisy ratio and its significance with both error terms of both halves."""
    q, n = (next(r for r in rows if r["half"] == h and r["sample"] == sample) for h in ("quiet", "noisy"))
    d = q["R"] - n["R"]
    return d, d / float(np.sqrt(q["boot_sd"] ** 2 + n["boot_sd"] ** 2 + q["sigma_sys"] ** 2 + n["sigma_sys"] ** 2))


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--n-boot", type=int, default=10_000)
    a = ap.parse_args()
    u = pd.read_parquet(OUT / "shape_main_unexplained.parquet")
    r = pd.read_parquet(OUT / "shape_main_reference.parquet")
    ast = r[(r["kind"] == "asteroid") & r["seeing_px"].notna() & r["bimage"].notna()]
    u["p05"], u["p50"] = (u["bimage"] >= sc.threshold(ast, u, p) for p in (0.05, 0.50))
    u["rcid"], r["rcid"] = channels_of(u), channels_of(r)
    gr = u[u["fid"].isin((1, 2))]
    ref = r[r["fid"].isin((1, 2))]
    area = area_per_channel(COVERAGE)
    table = pd.DataFrame({
        "unexplained": relative_rate(gr["rcid"], area), "too_sharp": relative_rate(gr.loc[~gr["p05"], "rcid"], area),
        "starlike_5th": relative_rate(gr.loc[gr["p05"], "rcid"], area), "starlike_50th": relative_rate(gr.loc[gr["p50"], "rcid"], area),
        **{k: relative_rate(ref.loc[ref["kind"] == k, "rcid"], area) for k in ("asteroid", "train", "geo")}})
    parts = halves(table["unexplained"])
    table["half"] = ["quiet" if c in parts["quiet"] else "noisy" for c in table.index]
    fl = pd.read_parquet(OUT / "main_shadow_flashes.parquet", columns=[
        "candid", "pid", "ra", "dec", "jd", "fid", "sgscore1", "neargaia", "distpsnr1", "ssdistnr", "in_dfs_42164"])
    dfs = fl[fl["in_dfs_42164"]].merge(u[["candid", "p05", "rcid"]], on="candid", validate="1:1")
    left = pd.read_csv(OUT / "candidates/q3_summary.csv", usecols=["candid", "tier"]).merge(dfs, on="candid", validate="1:1")
    left = left[left["p05"] & (left["tier"] > 0)]
    lines = [int(k) for k in json.loads((OUT / "candidates/tier_notes.json").read_text())]
    main_fl = fl[fl["fid"].isin((1, 2))].drop(columns="in_dfs_42164").merge(gr[["candid", "p05", "p50", "rcid"]], on="candid", validate="1:1")
    del u, r, ast, gr, ref, fl
    gc.collect()
    rows = split_ratios("main", main_fl, rst.select_primary_nights(sc.ROOT, None, True)[0], COVERAGE, parts, a.n_boot)
    del main_fl
    U, nights, cache = sc.tuning_sample()
    tuning_rate = relative_rate(U["rcid"], area_per_channel(cache))
    table["unexplained_tuning"] = tuning_rate
    tuning = split_ratios("tuning", U, nights, cache, parts, a.n_boot)
    pd.DataFrame(rows + tuning).to_csv(OUT / "focal_plane_split.csv", index=False)
    table.rename_axis("rcid").to_csv(OUT / "focal_plane_channels.csv")
    out = {"quiet": [int(c) for c in parts["quiet"]], "noisy": [int(c) for c in parts["noisy"]],
           "rate_noisy_over_quiet": float(table.loc[parts["noisy"], "unexplained"].mean() / table.loc[parts["quiet"], "unexplained"].mean()),
           "channels_20_23": {k: float(table.loc[20:23, k].mean()) for k in table.columns if k != "half"},
           "spread": {k: float(table[k].std()) for k in table.columns if k != "half"},
           "rank_correlation_main_tuning": float(table["unexplained"].corr(tuning_rate, method="spearman")),
           "left_starlike": int(len(left)), "left_starlike_noisy": int(left["rcid"].isin(parts["noisy"]).sum()),
           "line_channels": {str(c): int(n) for c, n in dfs[dfs["candid"].isin(lines)]["rcid"].value_counts().items()},
           "difference": {f"{lab} {s}": difference(rr_, s) for lab, rr_ in (("main", rows), ("tuning", tuning))
                          for s in ("star-like 5th", "star-like 50th", "too sharp", "all")}}
    (OUT / "focal_plane.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
