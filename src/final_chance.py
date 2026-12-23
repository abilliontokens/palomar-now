"""Chance-coincidence rates per label, in vs out of umbra/DFS (tuning nights only).

Recomputes C1-C7 survivors (same pipeline as the runner), merges the
zero-shift and time-shifted label files, and reports, per label and
region, the fraction of survivors labelled under the shifted labelling
(asteroid_now: jd +/-1 d; satellite: +/-1 h, +/-2 h pooled) — the
chance-coincidence rate, restricted to nights that have the shifted
file for that shift. ssdistnr/star chance rates are estimated from
annulus densities around the match radius (packet fields; cannot be
re-run at shifted times). Asteroid_alert is ~99.96% a subset of
asteroid_now, so the combined bias excludes it (reported separately).
Also applies one extra chance-only labelling at a time to
unexplained_now flashes and measures the induced change in the
within-night R itself.
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
root = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(Path(__file__).resolve().parent))
import blind, cuts
import run_shadow_test as R
import shadow_stat as ss

primary, _ = R.select_primary_nights(root, None, False)
assert all(blind.is_tuning(n) for n in primary)
images_cov = R.build_coverage(root, primary, root/"results/coverage_tuning_ast.parquet", False)
alerts = root/"data/alerts"
paths = [alerts/n/"oneoff.parquet" for n in primary if (alerts/n/"oneoff.parquet").exists()]
neigh = cuts.neighbour_counts_for_files(paths)
SHIFT_SOURCES = [("satlabels", "satellite_match", "sat0"), ("astlabels", "asteroid_now", "ast0"),
                 ("satlabels_p1h", "satellite_match", "sat_p1h"), ("satlabels_p2h", "satellite_match", "sat_p2h"),
                 ("satlabels_m1h", "satellite_match", "sat_m1h"), ("satlabels_m2h", "satellite_match", "sat_m2h"),
                 ("astlabels_p1d", "asteroid_now", "ast_p1d"), ("astlabels_m1d", "asteroid_now", "ast_m1d")]
parts = []
for n in primary:
    p = alerts/n/"oneoff.parquet"
    if not p.exists():
        continue
    df = pq.read_table(p).to_pandas()
    surv, _ = cuts.apply_cuts(df, irsa=cuts._irsa_for_night(root, n), night=n, neighbour_count=neigh)
    for src, col, name in SHIFT_SOURCES:
        f = root/"results"/src/f"{n}.parquet"
        surv[f"has_{name}"] = f.exists()
        if f.exists():
            lab = pq.read_table(f, columns=["candid", col]).to_pandas()
            surv[name] = surv["candid"].map(dict(zip(lab["candid"], lab[col]))).fillna(False).astype(bool)
        else:
            surv[name] = False
    lab = pq.read_table(root/"results/satlabels"/f"{n}.parquet", columns=["candid", "sat_class"]).to_pandas() \
        if (root/"results/satlabels"/f"{n}.parquet").exists() else pd.DataFrame(columns=["candid", "sat_class"])
    surv["sat_class"] = surv["candid"].map(dict(zip(lab["candid"], lab["sat_class"]))).fillna("none") if len(lab) else "none"
    surv["satellite_match"] = surv["sat0"]
    surv["asteroid_now"] = surv["ast0"]
    train_frame = df.loc[cuts._c1_mask(df)]
    surv = cuts.label_groups(surv, train_frame=train_frame)
    surv["tarball"] = n
    keep = [c for c in ("tarball", "pid", "candid", "ra", "dec", "jd", "fid", "group", "ssdistnr", "magpsf",
                        "distpsnr1", "sgscore1", "neargaia", "sat0", "ast0", "sat_p1h", "sat_p2h",
                        "sat_m1h", "sat_m2h", "ast_p1d", "ast_m1d", "sat_class", "is_train") if c in surv.columns]
    keep += [c for c in surv.columns if c.startswith("has_")]
    parts.append(surv[keep])
fl = R.prepare_flashes(pd.concat(parts, ignore_index=True), images_cov)
fl.to_parquet(root/"results"/"final_all_survivors.parquet", index=False)
print("survivors", len(fl), flush=True)

def rate(mask, denom):
    return float(mask.sum()), int(denom.sum()), float(mask.sum()/max(1, denom.sum()))
rows = []
reg = {"umbra": "in_umbra_42164", "dfs": "in_dfs_42164"}
labels = {"asteroid_now_p1d": "ast_p1d", "asteroid_now_m1d": "ast_m1d",
          "satellite_p1h": "sat_p1h", "satellite_p2h": "sat_p2h",
          "satellite_m1h": "sat_m1h", "satellite_m2h": "sat_m2h"}
for rname, col in reg.items():
    inside = fl[col].to_numpy(bool)
    for lname, c in labels.items():
        has = fl[f"has_{c}"].to_numpy(bool)
        mm = fl[c].to_numpy(bool)
        (kin, nin, pin), (kout, nout, pout) = rate(mm & inside & has, pd.Series(inside & has)), \
                                              rate(mm & ~inside & has, pd.Series(~inside & has))
        rows.append({"label": lname, "region": rname, "n_in": nin, "n_out": nout,
                     "k_in": kin, "k_out": kout, "p_in": pin, "p_out": pout, "bias_R": (1-pin)/(1-pout)})
    # pooled satellite: mean of the per-shift restricted rates
    pins, pouts = [], []
    for c in ("sat_p1h", "sat_p2h", "sat_m1h", "sat_m2h"):
        has = fl[f"has_{c}"].to_numpy(bool); mm = fl[c].to_numpy(bool)
        pins.append(float(mm[inside & has].mean())); pouts.append(float(mm[~inside & has].mean()))
    rows.append({"label": "satellite_shift_pooled", "region": rname, "n_in": int(inside.sum()), "n_out": int((~inside).sum()),
                 "p_in": float(np.mean(pins)), "p_out": float(np.mean(pouts)),
                 "bias_R": (1-np.mean(pins))/(1-np.mean(pouts))})
    # annulus estimates for packet labels
    ssdist = pd.to_numeric(fl["ssdistnr"], errors="coerce")
    ann = ((ssdist > 10) & (ssdist <= 60)).to_numpy(bool)
    pin = float(ann[inside].sum()/max(1, inside.sum())*(100/3500)); pout = float(ann[~inside].sum()/max(1, (~inside).sum())*(100/3500))
    rows.append({"label": "asteroid_alert(annulus10-60)", "region": rname, "n_in": int(inside.sum()), "n_out": int((~inside).sum()),
                 "p_in": pin, "p_out": pout, "bias_R": (1-pin)/(1-pout)})
    star_ann = ((pd.to_numeric(fl["distpsnr1"], errors="coerce") > 1.5) & (pd.to_numeric(fl["distpsnr1"], errors="coerce") <= 15)
                & (pd.to_numeric(fl["sgscore1"], errors="coerce") >= 0.5)).to_numpy(bool) | \
               ((pd.to_numeric(fl["neargaia"], errors="coerce") > 1.5) & (pd.to_numeric(fl["neargaia"], errors="coerce") <= 15)).to_numpy(bool)
    scale = 1.5**2/(15**2-1.5**2)
    pin = float(star_ann[inside].sum()/max(1, inside.sum())*scale); pout = float(star_ann[~inside].sum()/max(1, (~inside).sum())*scale)
    rows.append({"label": "star(annulus1.5-15)", "region": rname, "n_in": int(inside.sum()), "n_out": int((~inside).sum()),
                 "p_in": pin, "p_out": pout, "bias_R": (1-pin)/(1-pout)})
res = pd.DataFrame(rows)
for rname in reg:
    sub = res[res.region == rname].set_index("label")
    def mean_p(names, key):
        return float(np.mean([sub.loc[nm, key] for nm in names]))
    pin = 1.0; pout = 1.0
    for names in (["asteroid_now_p1d", "asteroid_now_m1d"], ["satellite_shift_pooled"], ["star(annulus1.5-15)"]):
        pin *= (1-mean_p(names, "p_in")); pout *= (1-mean_p(names, "p_out"))
    res.loc[len(res)] = {"label": "COMBINED", "region": rname, "n_in": int(sub["n_in"].iloc[0]), "n_out": int(sub["n_out"].iloc[0]),
                         "p_in": 1-pin, "p_out": 1-pout, "bias_R": pin/pout}
res.to_csv(root/"results"/"final_chance_rates.csv", index=False)
print(res.to_string(), flush=True)

# ---------------------------------------------------------------------------
# Chance rates at unexplained_now positions + bias inside the estimator.
# For each shift, restrict flashes AND images to nights with that shift file.
# ---------------------------------------------------------------------------
now = fl[fl["group"] == "unexplained"].reset_index(drop=True)
pid_by_night = {}
for n in primary:
    pf = alerts/n/"pids.parquet"
    if pf.exists():
        pid_by_night[n] = set(pq.read_table(pf, columns=["pid"]).column(0).to_pylist())
rows = []
shifted = ["ast_p1d", "ast_m1d", "sat_p1h", "sat_p2h", "sat_m1h", "sat_m2h"]
for rname, region in (("umbra", "umbra_42164"), ("dfs", "dfs_42164")):
    inside_all = now["in_"+region].to_numpy(bool)
    factors = {}
    for c in shifted:
        has = now[f"has_{c}"].to_numpy(bool)
        m = now[c].to_numpy(bool)
        nights_c = sorted(set(now.loc[has, "tarball"].unique()))
        pids_c = set()
        for tn in nights_c:
            pids_c |= pid_by_night.get(tn, set())
        ic_c = images_cov[images_cov["pid"].isin(pids_c)]
        sub = now[has]
        msub = m[has]; insub = inside_all[has]
        base = ss.within_night_ratio(ic_c, sub, region, stratum_cols=R.ECL_STRATA, n_reps=500, seed=11)
        after = ss.within_night_ratio(ic_c, sub[~msub], region, stratum_cols=R.ECL_STRATA, n_reps=500, seed=11)
        pin, pout = float(msub[insub].mean()), float(msub[~insub].mean())
        factors[c] = after["R"]/base["R"]
        rows.append({"region": rname, "shift": c, "nights": len(nights_c), "k_in": int(msub[insub].sum()),
                     "k_out": int(msub[~insub].sum()), "p_in": pin, "p_out": pout,
                     "bias_analytic": (1-pin)/(1-pout), "R_before": base["R"], "R_after": after["R"],
                     "bias_in_estimator": factors[c]})
    comb = float(np.mean([factors["ast_p1d"], factors["ast_m1d"]]) * np.mean([factors[c] for c in shifted[2:]]))
    rows.append({"region": rname, "shift": "COMBINED(ast x sat)", "bias_in_estimator": comb})
out = pd.DataFrame(rows)
out.to_csv(root/"results"/"final_chance_unexplained_now.csv", index=False)
print(out.to_string(), flush=True)
