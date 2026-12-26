"""Star-width check of the unexplained flashes (docs/shape_check.md).

measure: per-night widths of unexplained flashes and of the reference groups -> results/shape_main_*.parquet
test:    thresholds from the asteroids, star-like shares, primary statistic on both subsets
"""
import argparse
import json
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

sys.path.insert(0, str(Path(__file__).resolve().parent))
import cuts  # noqa: E402

ROOT = Path(".")
OUT = Path("results")
WIDTH = ["candid", "pid", "fid", "magpsf", "aimage", "bimage", "fwhm", "rb"]
FL = None
_d = pd.read_csv(OUT / "train_pool_dense_exposures.csv", dtype={"night": str})
DENSE = set(_d.loc[_d["n"] > 500, "night"])


def one_night(night):
    f = ROOT / "data/alerts" / night / "oneoff.parquet"
    df = pq.ParquetFile(f).read().to_pandas()
    ast = pq.ParquetFile(OUT / "astlabels" / f"{night}.parquet").read(["candid", "asteroid_now", "ast_offset_arcsec"]).to_pandas()
    sat = pq.ParquetFile(OUT / "satlabels" / f"{night}.parquet").read(["candid", "satellite_match", "sat_class"]).to_pandas()
    irsa = cuts._irsa_for_night(ROOT, night).drop_duplicates("pid").set_index("pid")["seeing"]
    w = df[WIDTH].drop_duplicates("candid")
    w["seeing_px"] = pd.to_numeric(w["pid"].map(irsa), errors="coerce") / cuts.PIXEL_SCALE_ARCSEC
    w["night"] = night
    unexpl = w[w["candid"].isin(FL.get(night, ()))]
    a = ast[ast["asteroid_now"].eq(True) & (ast["ast_offset_arcsec"] < 1.5)]["candid"]
    near = set(ast[ast["asteroid_now"].eq(True)]["candid"])
    a = a.sample(min(len(a), 1500), random_state=int(night))
    geo = sat[sat["satellite_match"].eq(True) & (sat["sat_class"] == "GEO") & ~sat["candid"].isin(near)]["candid"]
    # train members among the cut survivors (the label files hold exactly the survivors)
    surv = df[df["candid"].isin(ast["candid"])].reset_index(drop=True)
    if night in DENSE:  # the train finder can need an hour there; these nights add no train members
        surv = surv.iloc[:0]
    tr = surv if surv.empty else cuts.label_groups(surv.copy(), train_frame=df.loc[cuts._c1_mask(df).to_numpy()])
    tr = tr.loc[tr["is_train"].to_numpy(bool), "candid"] if len(tr) else []
    ref = pd.concat([w[w["candid"].isin(s)].assign(kind=k) for k, s in (("asteroid", a), ("geo", geo), ("train", tr))])
    return unexpl, ref


def measure(workers):
    global FL
    fl = pd.read_parquet(OUT / "main_shadow_flashes.parquet", columns=["candid", "night"])
    FL = {n: set(g) for n, g in fl.groupby("night")["candid"]}
    nights = sorted(FL)
    u, r = [], []
    with Pool(workers) as p:
        for i, (a, b) in enumerate(p.imap_unordered(one_night, nights, chunksize=4)):
            u.append(a)
            r.append(b)
            if i % 200 == 199:
                print(i + 1, "of", len(nights), "nights", flush=True)
    u, r = pd.concat(u, ignore_index=True), pd.concat(r, ignore_index=True)
    assert len(u) == len(fl), (len(u), len(fl))
    u.to_parquet(OUT / "shape_main_unexplained.parquet")
    r.to_parquet(OUT / "shape_main_reference.parquet")
    print("unexplained", len(u), "reference", r["kind"].value_counts().to_dict(), flush=True)


def cells(d):
    return (d["fid"].astype(int), np.floor(d["seeing_px"].clip(1, 6) / 0.1).astype(int),
            np.floor(d["magpsf"].clip(14, 21.5) / 0.25).astype(int))


def threshold(ref, d, pct=0.05):
    f, s, m = cells(ref)
    g = ref["bimage"].groupby([f.rename("f"), s.rename("s"), m.rename("m")])
    q = g.quantile(pct)[g.size() >= 200]
    g2 = ref["bimage"].groupby([f.rename("f"), s.rename("s")])
    q2 = g2.quantile(pct)
    by = {k: (x.index.get_level_values("m").to_numpy(), x.to_numpy()) for k, x in q.groupby(level=["f", "s"])}
    f, s, m = (x.to_numpy() for x in cells(d))
    codes, inv = np.unique(np.stack([f, s, m]), axis=1, return_inverse=True)
    val = np.empty(codes.shape[1])
    for i, (a, b, c) in enumerate(codes.T):
        if (a, b) in by:
            ms, vs = by[(a, b)]
            val[i] = vs[np.argmin(np.abs(ms - c))]
        else:  # seeing bin without a filled cell: nearest seeing bin of the filter
            x = q2.loc[a]
            val[i] = x.iloc[np.argmin(np.abs(x.index.to_numpy() - b))]
    return val[inv.ravel()]


def test(n_boot):
    import coverage as cov
    import run_robustness as rr
    import run_shadow_test as rst
    u = pd.read_parquet(OUT / "shape_main_unexplained.parquet")
    r = pd.read_parquet(OUT / "shape_main_reference.parquet")
    r = r[r["seeing_px"].notna() & r["bimage"].notna()]
    ast = r[r["kind"] == "asteroid"]
    odd = ast["night"].astype(int) % 2 == 1
    out = {"n_reference": int(len(ast))}
    # held-out check: thresholds from odd dates applied to even dates
    out["asteroid_pass_heldout"] = float((ast[~odd]["bimage"] >= threshold(ast[odd], ast[~odd])).mean())
    for k in ("geo", "train"):
        x = r[r["kind"] == k]
        out[f"{k}_pass"] = float((x["bimage"] >= threshold(ast, x)).mean())
        out[f"{k}_n"] = int(len(x))
    u["b_min"] = threshold(ast, u)
    u["starlike"] = u["bimage"] >= u["b_min"]
    u[["candid", "bimage", "b_min", "starlike"]].to_parquet(OUT / "shape_main_flags.parquet")
    gr = u["fid"].isin((1, 2))
    out["starlike_all"] = float(u["starlike"].mean())
    out["starlike_gr"] = float(u.loc[gr, "starlike"].mean())
    out["starlike_i"] = float(u.loc[~gr, "starlike"].mean())
    out["starlike_by_year"] = {k: float(v) for k, v in u.groupby(u["night"].str[:4])["starlike"].mean().items()}
    v = pd.read_csv(OUT / "visual_check/key.csv").merge(pd.read_csv(OUT / "visual_check/classes.csv"), on="number")
    v = v[v["kind"] == "unexplained"].merge(u[["candid", "starlike"]], on="candid")
    out["visual_vs_rule"] = {str(k): int(n) for k, n in v.groupby(["cls", "starlike"]).size().items()}
    fl = pd.read_parquet(OUT / "main_shadow_flashes.parquet").merge(u[["candid", "starlike"]], on="candid", validate="1:1")
    dfs = fl[fl["in_dfs_42164"]]
    out["dfs_n"], out["dfs_starlike"] = int(len(dfs)), int(dfs["starlike"].sum())
    notes = json.loads((OUT / "candidates/tier_notes.json").read_text())
    t = u[u["candid"].isin([int(k) for k in notes])]
    out["line_members_starlike"] = f"{int(t['starlike'].sum())} of {len(t)}"
    print(json.dumps(out, indent=1), flush=True)
    fl = fl[fl["fid"].isin((1, 2))].reset_index(drop=True)
    nights = [n for n in rst.select_primary_nights(ROOT, None, True)[0]]
    img = rr.Images(OUT / "coverage_main_shadow.parquet", nights, ROOT, [], fl["pid"].to_numpy(), None)
    keep = ["candid", "pid", "ra", "dec", "jd", "fid", "starlike", "sgscore1", "neargaia", "distpsnr1", "ssdistnr"]
    F = rst.prepare_flashes(fl[keep].copy(), img.flash_images)
    est = rr.NightEstimator(img.table, rst.ECL_STRATA)
    rows, plc_rows = [], []
    for name, x in (("all", F), ("star-like", F[F["starlike"]]), ("too sharp", F[~F["starlike"]])):
        res = [est.run(x, reg, n_boot, 20261222 + rr.CAL_SEED_OFFSET + i) for i, reg in enumerate(rr.REGION_NAMES)]
        row = rr.make_row(name, "shape", "docs/shape_check.md", real=res[0], cal=rr.calibrate(res[0], res[1:]), n_flashes=len(x))
        rows.append(row)
        plc_rows += [{"sample": name, "offset": o, "R": q["R"], "O": q["O"], "E": q["E"]} for o, q in zip(rr.OFFSETS, res)]
        print({k: row[k] for k in ("variant", "n_flashes", "O", "E", "R", "ci_lo", "ci_hi", "sigma_sys", "z_calibrated",
                                   "p_calibrated", "placebo_mean", "z_centred", "p_centred")}, flush=True)
    pd.DataFrame(rows).to_csv(OUT / "shape_main_shadow.csv", index=False)
    pd.DataFrame(plc_rows).to_csv(OUT / "shape_main_placebos.csv", index=False)
    (OUT / "shape_main.json").write_text(json.dumps(out, indent=1))


def followup(n_boot):
    """Purity steps, other shadow regions and the asteroid selection control (docs/shape_check.md)."""
    import run_robustness as rr
    import run_shadow_test as rst
    u = pd.read_parquet(OUT / "shape_main_unexplained.parquet")
    r = pd.read_parquet(OUT / "shape_main_reference.parquet")
    ast = r[(r["kind"] == "asteroid") & r["seeing_px"].notna() & r["bimage"].notna()]
    v = pd.read_csv(OUT / "visual_check/key.csv").merge(pd.read_csv(OUT / "visual_check/classes.csv"), on="number")
    v = v[v["kind"] == "unexplained"][["candid", "cls"]]
    steps = (0.05, 0.10, 0.20, 0.30, 0.50)
    for p in steps:
        u[f"p{p}"] = u["bimage"] >= threshold(ast, u, p)
    fl = pd.read_parquet(OUT / "main_shadow_flashes.parquet", columns=[
        "candid", "pid", "ra", "dec", "jd", "fid", "sgscore1", "neargaia", "distpsnr1", "ssdistnr"])
    fl = fl[fl["fid"].isin((1, 2))].merge(u[["candid"] + [f"p{p}" for p in steps]], on="candid", validate="1:1")
    umbra = list(rr.REGION_NAMES)
    dfs = [x.replace("umbra", "dfs") for x in umbra]
    radii = ["umbra_8371", "umbra_16371", "umbra_26371"]
    rr.REGION_NAMES = umbra + dfs + radii
    nights = rst.select_primary_nights(ROOT, None, True)[0]
    img = rr.Images(OUT / "coverage_main_shadow.parquet", nights, ROOT, [], fl["pid"].to_numpy(), None)
    F = rst.prepare_flashes(fl, img.flash_images)
    est = rr.NightEstimator(img.table, rst.ECL_STRATA)
    seed = 20261222 + rr.CAL_SEED_OFFSET
    rows = []

    def add(name, x, regions, calibrated=True):
        res = [est.run(x, g, n_boot, seed + i) for i, g in enumerate(regions)]
        cal = rr.calibrate(res[0], res[1:]) if calibrated else None
        row = rr.make_row(name, regions[0], "", real=res[0], cal=cal, n_flashes=len(x))
        rows.append(row)
        print({k: (round(row[k], 4) if isinstance(row[k], float) else row[k]) for k in (
            "variant", "family", "n_flashes", "O", "E", "R", "ci_lo", "ci_hi", "sigma_sys", "z_calibrated",
            "p_calibrated", "placebo_mean", "z_centred", "p_centred")}, flush=True)

    for p in steps:
        w = v[v["candid"].isin(u.loc[u[f"p{p}"], "candid"])]["cls"].value_counts().to_dict()
        print("step", p, "eye classes of the passing sample:", w, flush=True)
        add(f"p{p:.2f}", F[F[f"p{p}"]], umbra)
    add("p0.05", F[F["p0.05"]], dfs)
    for g in radii:
        add("p0.05", F[F["p0.05"]], [g], False)
    pd.DataFrame(rows).to_csv(OUT / "shape_main_followup.csv", index=False)
    # selection control: same nights, asteroids on images inside against outside the umbra
    cov = pd.read_parquet(OUT / "coverage_main_shadow.parquet", columns=["pid", "frac_umbra_42164"]).drop_duplicates("pid")
    a = ast[ast["fid"].isin((1, 2))].assign(ok=lambda d: d["bimage"] >= threshold(ast, d)).merge(cov, on="pid")
    a["inside"] = np.where(a["frac_umbra_42164"] > 0.99, 1, np.where(a["frac_umbra_42164"] == 0, 0, -1))
    g = a[a["inside"] >= 0].groupby(["night", "inside"])["ok"].agg(["sum", "size"]).unstack(fill_value=0)
    g = g[(g[("size", 0)] > 0) & (g[("size", 1)] > 0)]
    o = g[("sum", 1)].to_numpy(float)
    e = (g[("size", 1)] * g[("sum", 0)] / g[("size", 0)]).to_numpy(float)
    idx = np.random.default_rng(1).integers(0, len(g), (10_000, len(g)))
    b = o[idx].sum(1) / e[idx].sum(1)
    ctl = {"nights": int(len(g)), "asteroids_inside": int(g[("size", 1)].sum()), "ratio": float(o.sum() / e.sum()),
           "lo": float(np.percentile(b, 2.5)), "hi": float(np.percentile(b, 97.5))}
    print("asteroid pass rate inside / outside:", ctl, flush=True)
    (OUT / "shape_main_selection.json").write_text(json.dumps(ctl, indent=1))


def _say(name, est, x, regions, n_boot):
    import run_robustness as rr
    seed = 20261222 + rr.CAL_SEED_OFFSET
    res = [est.run(x, g, n_boot, seed + i) for i, g in enumerate(regions)]
    row = rr.make_row(name, regions[0], "", real=res[0], cal=rr.calibrate(res[0], res[1:]), n_flashes=len(x))
    print({k: (round(row[k], 4) if isinstance(row[k], float) else row[k]) for k in (
        "variant", "n_flashes", "n_nights", "O", "E", "R", "ci_lo", "ci_hi", "boot_sd", "sigma_sys", "z_calibrated",
        "placebo_mean", "z_centred", "p_centred")}, flush=True)
    return row


def _sun_dec(nights):
    from astropy.coordinates import get_sun
    from astropy.time import Time
    t = Time([f"{n[:4]}-{n[4:6]}-{n[6:]}T08:00:00" for n in nights])
    return np.asarray(get_sun(t).dec.deg)


def season(n_boot):
    """Prediction B of docs/shape_check.md."""
    import run_robustness as rr
    import run_shadow_test as rst
    u = pd.read_parquet(OUT / "shape_main_unexplained.parquet")
    r = pd.read_parquet(OUT / "shape_main_reference.parquet")
    ast = r[(r["kind"] == "asteroid") & r["seeing_px"].notna() & r["bimage"].notna()]
    steps = (0.05, 0.20, 0.50)
    for p in steps:
        u[f"p{p}"] = u["bimage"] >= threshold(ast, u, p)
    fl = pd.read_parquet(OUT / "main_shadow_flashes.parquet", columns=[
        "candid", "pid", "ra", "dec", "jd", "fid", "sgscore1", "neargaia", "distpsnr1", "ssdistnr"])
    fl = fl[fl["fid"].isin((1, 2))].merge(u[["candid"] + [f"p{p}" for p in steps]], on="candid", validate="1:1")
    img = rr.Images(OUT / "coverage_main_shadow.parquet", rst.select_primary_nights(ROOT, None, True)[0], ROOT, [],
                    fl["pid"].to_numpy(), None)
    F = rst.prepare_flashes(fl, img.flash_images)
    nights = np.unique(img.table["night"])
    lab = {n: str(n) for n in nights}
    dec = dict(zip(nights, _sun_dec([lab[n] for n in nights])))
    rows = []
    for name, want in (("equinox", True), ("solstice", False)):
        keep = {n for n in nights if (abs(dec[n]) < 12) == want}
        est = rr.NightEstimator(img.table[img.table["night"].isin(keep)], rst.ECL_STRATA)
        for p in steps:
            rows.append(_say(f"{name} p{p:.2f}", est, F[F["night"].isin(keep) & F[f"p{p}"]], rr.REGION_NAMES, n_boot))
        sharp = F[F["night"].isin(keep) & ~F["p0.05"]]
        rows.append(_say(f"{name} too sharp", est, sharp, rr.REGION_NAMES, n_boot))
    pd.DataFrame(rows).to_csv(OUT / "shape_main_season.csv", index=False)


def tuning_sample():
    """Unexplained flashes of the tuning nights with widths, readout channel and star-like flags; nights; coverage."""
    import run_robustness as rr
    import run_shadow_test as rst
    nights = rst.select_primary_nights(ROOT, None, False)[0]
    cache = OUT / "coverage_tuning_cal.parquet"
    if not cache.exists():
        rst.build_coverage(ROOT, nights, cache, rebuild=True)
    c2 = cuts.C2Table(ROOT)
    parts = []
    for i, n in enumerate(nights):
        x, _, _ = rr.process_night(ROOT, n, [rr.SPEC["base"]], {1.5: c2}, OUT / "satlabels", OUT / "astlabels", False)
        if x is None:
            continue
        w = pq.ParquetFile(ROOT / "data/alerts" / n / "oneoff.parquet").read(["candid", "magpsf", "bimage", "rcid"]).to_pandas()
        s = cuts._irsa_for_night(ROOT, n).drop_duplicates("pid").set_index("pid")["seeing"]
        x = x.merge(w.drop_duplicates("candid"), on="candid")
        x["seeing_px"] = pd.to_numeric(x["pid"].map(s), errors="coerce") / cuts.PIXEL_SCALE_ARCSEC
        parts.append(x)
        if i % 50 == 49:
            print(i + 1, "of", len(nights), "tuning nights", flush=True)
    U = pd.concat(parts, ignore_index=True)
    U = U[rr.variant_flash_mask(U, rr.Variant("baseline", "baseline", ""))].reset_index(drop=True)
    r = pd.read_parquet(OUT / "shape_main_reference.parquet")
    ast = r[(r["kind"] == "asteroid") & r["seeing_px"].notna() & r["bimage"].notna()]
    U["p05"], U["p50"] = (U["bimage"] >= threshold(ast, U, p) for p in (0.05, 0.50))
    return U, nights, cache


def confirm(n_boot):
    """Prediction A of docs/shape_check.md: the tuning nights."""
    import run_robustness as rr
    import run_shadow_test as rst
    U, nights, cache = tuning_sample()
    img = rr.Images(cache, nights, ROOT, [], U["pid"].to_numpy(), None)
    F = rst.prepare_flashes(U, img.flash_images)
    est = rr.NightEstimator(img.table, rst.ECL_STRATA)
    rows = [_say(k, est, x, rr.REGION_NAMES, n_boot) for k, x in (
        ("tuning all", F), ("tuning p0.50", F[F["p50"]]), ("tuning p0.05", F[F["p05"]]), ("tuning too sharp", F[~F["p05"]]))]
    pd.DataFrame(rows).to_csv(OUT / "shape_tuning_confirm.csv", index=False)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("step", choices=("measure", "test", "followup", "season", "confirm"))
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--n-boot", type=int, default=10_000)
    a = ap.parse_args()
    measure(a.workers) if a.step == "measure" else {"test": test, "followup": followup, "season": season, "confirm": confirm}[a.step](a.n_boot)
