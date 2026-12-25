#!/usr/bin/env python
"""Independent re-derivation of the Palomar Now headline shadow test.

Definitions are taken from preregistration.md sections 3, 4, 7 and
Amendments 1 and 2 only.  This module must NOT import run_shadow_test,
shadow_stat, cuts, coverage, run_robustness, shadow_indep or shadow_es.
The only study code imported is src/tracklets.py (train labels, step 2);
src/blind.py is imported optionally, only to compare with the section 3
hash rule implemented here.

Steps (see docs/independent_check.md):
  1. main-sample nights from the section 3 hash rule;
  2. unexplained g+r+i flash rebuild (C1-C7 + labels) on random main nights;
  3. own cone-umbra geometry (astropy) for flashes and image area fractions;
  4. within-night estimator O/E/R for the umbra and 12 placebos, own
     10,000-replicate night bootstrap, sigma_sys, z and z_c;
  5. diagnostics aimed at breaking the claim (placebo asymmetry etc.).

Usage: .venv/bin/python src/independent_check.py [--out /tmp/independent_check.json]
Run with nice -n 10 on the shared server.  Writes only the --out JSON.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
import time
from datetime import date, timedelta
from pathlib import Path

import numpy as np
import pandas as pd

SEED = 20261225
ROOT = Path(__file__).resolve().parent.parent
R_ORB = 42164.0
R_EARTH = 6371.0
R_SUN = 696000.0
PLACEBO_OFFSETS = [-120, -90, -60, -45, -30, -20, 20, 30, 45, 60, 90, 120]
REGIONS = ["umbra_42164"] + [
    f"placebo_{'p' if o > 0 else 'm'}{abs(o)}_umbra_42164" for o in PLACEBO_OFFSETS
]
# flash-table flag column per region
FLAG = {r: f"in_{r}" for r in REGIONS}
FRAC = {r: f"frac_{r}" for r in REGIONS}


def log(*a):
    print(*a, flush=True)


# ---------------------------------------------------------------- step 1
def is_tuning(night: str) -> bool:
    return int(hashlib.sha256(("palomar-now-2026-12-22:" + night).encode()).hexdigest(), 16) % 10 == 0


class IrisaPidCache:
    """Small LRU cache of pid sets (and optionally rows) per IRSA half-month file."""

    def __init__(self, root: Path, max_files=3):
        self.root = root
        self.cache = {}
        self.max = max_files

    def path(self, yyyymm: str, half: str) -> Path:
        return self.root / "data" / "irsa_meta" / f"{yyyymm}-{half}.parquet"

    def pids(self, yyyymm: str, half: str) -> set:
        key = (yyyymm, half)
        if key not in self.cache:
            p = self.path(*key)
            if not p.exists():
                s = set()
            else:
                s = set(pd.read_parquet(p, columns=["pid"])["pid"].astype("int64").tolist())
            if len(self.cache) >= self.max:
                self.cache.pop(next(iter(self.cache)))
            self.cache[key] = s
        return self.cache[key]


def half_files_for_dates(dates) -> list:
    out = []
    for d in dates:
        out.append((f"{d.year:04d}-{d.month:02d}", "a" if d.day <= 15 else "b"))
    return sorted(set(out))


def derive_nights(root: Path):
    alerts = root / "data" / "alerts"
    cache = IrisaPidCache(root)
    rows = []
    for d in sorted(alerts.iterdir()):
        night = d.name
        if len(night) != 8 or not night.isdigit():
            continue
        done_p = d / "done.json"
        trunc = None
        if done_p.exists():
            try:
                trunc = bool(json.loads(done_p.read_text()).get("truncated", False))
            except Exception:
                trunc = None
        pids_p = d / "pids.parquet"
        has_pids_file = pids_p.exists()
        pids = set()
        n_pids = 0
        if has_pids_file:
            try:
                pids = set(pd.read_parquet(pids_p, columns=["pid"])["pid"].astype("int64").tolist())
                n_pids = len(pids)
            except Exception:
                has_pids_file = False
        day = int(night[6:8])
        yyyymm = night[:4] + "-" + night[4:6]
        half = "a" if day <= 15 else "b"
        irsa_primary = len(pids & cache.pids(yyyymm, half)) > 0 if pids else False
        irsa_anywhere_month = False
        if pids and not irsa_primary:
            for h in "ab":
                if len(pids & cache.pids(yyyymm, h)) > 0:
                    irsa_anywhere_month = True
                    break
        rows.append(dict(night=night, tuning=is_tuning(night), truncated=trunc,
                         has_pids_file=has_pids_file, n_pids=n_pids,
                         irsa_primary=bool(irsa_primary),
                         irsa_anywhere_month=bool(irsa_anywhere_month)))
    df = pd.DataFrame(rows)
    main_mask = (~df.tuning) & (df.truncated == False) & df.has_pids_file & df.irsa_primary  # noqa: E712
    main = sorted(df.loc[main_mask, "night"].tolist())
    # optional comparison with blind.py (only allowed use)
    blind_agree = None
    try:
        sys.path.insert(0, str(root / "src"))
        import blind as blind_mod  # noqa
        blind_agree = bool(all(blind_mod.is_tuning(n) == is_tuning(n) for n in df.night))
    except Exception as exc:  # pragma: no cover
        blind_agree = f"import failed: {exc}"
    excl = {}
    sub = df[~df.tuning]
    excl["nontuning_total"] = int(len(sub))
    excl["tuning_total"] = int(df.tuning.sum())
    excl["truncated_nontuning"] = int((sub.truncated == True).sum())  # noqa: E712
    excl["no_pids_file_nontuning_nottrunc"] = int(
        ((sub.truncated == False) & ~sub.has_pids_file).sum())  # noqa: E712
    excl["irsa_primary_fail_nontuning_nottrunc_pids"] = int(
        ((sub.truncated == False) & sub.has_pids_file & ~sub.irsa_primary).sum())  # noqa: E712
    excl["irsa_fail_but_present_elsewhere_in_month"] = int(
        ((sub.truncated == False) & sub.has_pids_file & ~sub.irsa_primary & sub.irsa_anywhere_month).sum())  # noqa: E712
    # nights lacking ast/sat label files (Amendment 2 C, diagnostic only)
    no_label = [n for n in main
                if not (root / "results" / "astlabels" / f"{n}.parquet").exists()
                or not (root / "results" / "satlabels" / f"{n}.parquet").exists()]
    info = dict(n_main=len(main), main_first_last=[main[0], main[-1]] if main else None,
                exclusions=excl, blind_agree=blind_agree,
                main_without_label_files=no_label[:20], n_main_without_label_files=len(no_label))
    return main, info, df


# ---------------------------------------------------------------- geometry
def cone_membership(ra_deg, dec_deg, jd_mid):
    """Own cone-umbra membership at orbit radius 42164 km.

    Observer: Palomar topocentric (GCRS).  Sightline: ICRS ra/dec used as
    GCRS axes (the two frames are aligned to <<1 arcsec for this purpose;
    ephemeris/sightline frame rotation is not the limiting error here).
    Sun: astropy builtin ephemeris, geocentric.  A point on the sightline
    at |P| = R_ORB is in the geometric umbra if its axial distance along
    the anti-sun axis a>0 and its perpendicular distance to that axis is
    <= R_EARTH - a*(R_SUN-R_EARTH)/D_sun.  Returns (inside, rho_minus_rcone_km).
    """
    import astropy.units as u
    from astropy.coordinates import EarthLocation, get_body
    from astropy.time import Time

    ra = np.asarray(ra_deg, dtype=float)
    dec = np.asarray(dec_deg, dtype=float)
    jd = np.asarray(jd_mid, dtype=float)
    inside = np.zeros(len(ra), dtype=bool)
    margin = np.full(len(ra), np.nan)
    loc = EarthLocation.from_geodetic(-116.865 * u.deg, 33.3564 * u.deg, 1706 * u.m)
    chunk = 5000
    for s in range(0, len(ra), chunk):
        e = min(len(ra), s + chunk)
        t = Time(jd[s:e], format="jd", scale="utc")
        obs = loc.get_gcrs_posvel(t)[0].xyz.to(u.km).value.T  # (n,3) km, geocentric
        sun = get_body("sun", t, ephemeris="builtin").cartesian.xyz.to(u.km).value.T
        rar = np.deg2rad(ra[s:e]); decr = np.deg2rad(dec[s:e])
        uv = np.column_stack([np.cos(decr) * np.cos(rar), np.cos(decr) * np.sin(rar), np.sin(decr)])
        b = np.einsum("ij,ij->i", obs, uv)
        c = np.einsum("ij,ij->i", obs, obs) - R_ORB ** 2
        tt = -b + np.sqrt(np.maximum(b * b - c, 0.0))
        good = tt > 0
        P = obs + uv * tt[:, None]
        D = np.linalg.norm(sun, axis=1)
        v = -sun / D[:, None]
        a = np.einsum("ij,ij->i", P, v)
        rho = np.sqrt(np.maximum(np.einsum("ij,ij->i", P, P) - a * a, 0.0))
        rcone = R_EARTH - a * (R_SUN - R_EARTH) / D
        inside[s:e] = good & (a > 0) & (rho <= rcone)
        margin[s:e] = rho - rcone
    return inside, margin


# ---------------------------------------------------------------- step 2
def irsa_rows_for_night(root: Path, night: str, pid_set=None):
    d0 = date(int(night[:4]), int(night[4:6]), int(night[6:8]))
    files = half_files_for_dates([d0 + timedelta(days=k) for k in (-2, -1, 0, 1, 2)])
    cols = ["pid", "seeing", "infobits", "maglimit", "obsjd", "exptime",
            "ra1", "dec1", "ra2", "dec2", "ra3", "dec3", "ra4", "dec4"]
    frames = []
    for yyyymm, half in files:
        p = root / "data" / "irsa_meta" / f"{yyyymm}-{half}.parquet"
        if p.exists():
            frames.append(pd.read_parquet(p, columns=cols))
    if not frames:
        return pd.DataFrame(columns=cols)
    out = pd.concat(frames).drop_duplicates(subset=["pid"], keep="first")
    return out


def rebuild_night(root: Path, night: str, tracklets):
    cols = ["candid", "jd", "pid", "fid", "isdiffpos", "ndethist", "ra", "dec",
            "xpos", "ypos", "rb", "drb", "nbad", "mindtoedge", "fwhm", "elong",
            "distnr", "magnr", "magpsf", "ssdistnr", "ssnamenr",
            "distpsnr1", "sgscore1", "neargaia"]
    import pyarrow.parquet as _pq
    _p = root / "data" / "alerts" / night / "oneoff.parquet"
    _have = set(_pq.ParquetFile(_p).schema_arrow.names)
    df = pd.read_parquet(_p, columns=[c for c in cols if c in _have])
    for _c in ("drb", "neargaia"):
        if _c not in df.columns:
            df[_c] = np.nan  # pre-drB era: C3 falls back to rb
    # train labels on the Amendment-1/2 pool (rb>=0.55 production pool)
    labs = tracklets.label_exposures(df, cuts="fink_rb")
    df["is_train"] = (labs.to_numpy() != "")
    irsa = irsa_rows_for_night(root, night)
    df = df.merge(irsa[["pid", "seeing", "infobits", "maglimit", "obsjd", "exptime"]],
                  on="pid", how="left")
    n_irsa_missing = int(df["seeing"].isna().sum())
    c2 = pd.read_parquet(root / "data" / "c2" / f"{night}.parquet")
    df = df.merge(c2, on="candid", how="left")
    c1 = (df["isdiffpos"] == "t") & (df["ndethist"] == 1)
    c2m = df["n_neighbours"] == 0
    c3 = np.where(df["drb"].notna(), df["drb"] >= 0.5, df["rb"] >= 0.55)
    c4 = (df["nbad"] == 0) & (df["mindtoedge"] >= 20)
    seeing_px = df["seeing"] / 1.01
    c5 = (df["fwhm"] >= 0.6 * seeing_px) & (df["fwhm"] <= 1.6 * seeing_px) & (df["elong"] <= 1.5)
    dm = df["magnr"] - df["magpsf"]
    with np.errstate(divide="ignore", invalid="ignore"):
        locus = (df["distnr"] < 2) & (dm < 1) & (dm < -4 * (np.log10(df["distnr"]) + 0.2))
    c6 = ~locus.fillna(False)
    c7 = df["infobits"] == 0
    cuts = pd.DataFrame({"C1": c1, "C2": c2m, "C3": c3, "C4": c4, "C5": c5, "C6": c6, "C7": c7})
    df["pass_cuts"] = cuts.all(axis=1)
    for c in cuts.columns:
        df["fail_" + c] = ~cuts[c]
    sel = df[df["pass_cuts"]].copy()
    ast = pd.read_parquet(root / "results" / "astlabels" / f"{night}.parquet",
                          columns=["candid", "asteroid_now", "asteroid_alert"])
    sat = pd.read_parquet(root / "results" / "satlabels" / f"{night}.parquet",
                          columns=["candid", "satellite_match"])
    sel = sel.merge(ast, on="candid", how="left").merge(sat, on="candid", how="left")
    sel["asteroid_label"] = (sel["asteroid_now"] == True) | (  # noqa: E712
        (sel["ssdistnr"] >= 0) & (sel["ssdistnr"] <= 10))
    sel["star_label"] = (((sel["distpsnr1"] >= 0) & (sel["distpsnr1"] <= 1.5)
                          & (sel["sgscore1"] >= 0.5))
                         | ((sel["neargaia"] >= 0) & (sel["neargaia"] <= 1.5)))

    def grp(r):
        if r["is_train"]:
            return "train"
        if r["satellite_match"] == True:  # noqa: E712
            return "satellite"
        if r["asteroid_label"]:
            return "asteroid"
        if r["star_label"]:
            return "star"
        return "unexplained"

    sel["group_mine"] = sel.apply(grp, axis=1)
    sel["jd_mid_irsa"] = sel["obsjd"] + sel["exptime"] / 2.0 / 86400.0
    return df, sel, n_irsa_missing


def step2_flashes(root: Path, main_nights, do_tracklets=True):
    rng = np.random.default_rng(SEED)
    frame = []
    for n in main_nights:
        base = root / "data" / "alerts" / n
        if ((base / "oneoff.parquet").exists()
                and (root / "data" / "c2" / f"{n}.parquet").exists()
                and (root / "results" / "astlabels" / f"{n}.parquet").exists()
                and (root / "results" / "satlabels" / f"{n}.parquet").exists()):
            frame.append(n)
    nights = sorted(rng.choice(frame, size=min(60, len(frame)), replace=False).tolist())
    sys.path.insert(0, str(root / "src"))
    import tracklets as tracklets_mod
    ref = pd.read_parquet(root / "results" / "main_shadow_flashes.parquet",
                          columns=["candid", "night", "group"])
    ref = ref[ref["group"] == "unexplained"]
    ref_by_night = {n: set(g["candid"].tolist()) for n, g in ref.groupby("night")}
    tot = dict(mine=0, ref=0, inter=0, mine_only=0, ref_only=0)
    exact_nights = 0
    per_night = []
    mine_only_rows = []
    ref_only_rows = []
    sel_store = []
    cutflow = []
    for n in nights:
        t0 = time.time()
        df_all, sel, n_miss = rebuild_night(root, n, tracklets_mod)
        mine = set(sel.loc[sel["group_mine"] == "unexplained", "candid"].tolist())
        refset = ref_by_night.get(n, set())
        inter = len(mine & refset)
        rec = dict(night=n, mine=len(mine), ref=len(refset), inter=inter,
                   mine_only=len(mine - refset), ref_only=len(refset - mine),
                   n_pass_cuts=int(len(sel)), n_oneoff=int(len(df_all)),
                   irsa_missing=int(n_miss), groups=sel["group_mine"].value_counts().to_dict(),
                   seconds=round(time.time() - t0, 1))
        per_night.append(rec)
        log(f" step2 {n}: mine={len(mine)} ref={len(refset)} inter={inter}")
        if mine == refset:
            exact_nights += 1
        for k in tot:
            tot[k] += rec[k if k != "ref" else "ref"] if k in rec else 0
        tot["mine"] += 0  # already via rec
        # classify discrepancies
        if mine - refset:
            mo = sel[sel["candid"].isin(mine - refset)]
            mine_only_rows.append(mo[["candid", "is_train", "satellite_match", "asteroid_now",
                                      "asteroid_alert", "asteroid_label", "star_label",
                                      "ssdistnr", "distpsnr1", "sgscore1", "neargaia"]].copy())
        if refset - mine:
            ro = df_all[df_all["candid"].isin(refset - mine)].copy()
            ro["night_ref"] = n
            keep = [c for c in ["candid", "is_train", "pass_cuts", "fail_C1", "fail_C2", "fail_C3",
                                "fail_C4", "fail_C5", "fail_C6", "fail_C7"] if c in ro.columns]
            ref_only_rows.append(ro[keep])
            # labelled (passed cuts but labelled by us): look them up in sel
            in_sel = sel[sel["candid"].isin(refset - mine)]
            if len(in_sel):
                tmp = in_sel[["candid", "is_train", "satellite_match", "asteroid_now",
                              "asteroid_alert", "asteroid_label", "star_label", "group_mine"]].copy()
                tmp["in_sel"] = True
                ref_only_rows.append(tmp)
        keep_cols = ["candid", "night" if "night" in sel.columns else "pid", "ra", "dec",
                     "jd_mid_irsa", "group_mine", "is_train", "satellite_match", "asteroid_label", "star_label"]
        s2 = sel[keep_cols].copy()
        s2["night"] = n
        sel_store.append(s2)
    # fix double counting: recompute tot cleanly
    tot = dict(mine=int(sum(r["mine"] for r in per_night)), ref=int(sum(r["ref"] for r in per_night)),
               inter=int(sum(r["inter"] for r in per_night)),
               mine_only=int(sum(r["mine_only"] for r in per_night)),
               ref_only=int(sum(r["ref_only"] for r in per_night)))
    def summarise(frames):
        if not frames:
            return {}
        x = pd.concat(frames)
        out = {"n": int(len(x))}
        for c in x.columns:
            if c in ("is_train", "satellite_match", "asteroid_now", "asteroid_alert",
                     "asteroid_label", "star_label", "pass_cuts", "in_sel"):
                out[c] = int(x[c].fillna(False).astype(bool).sum())
            if c.startswith("fail_"):
                out[c] = int(x[c].fillna(False).astype(bool).sum())
        return out
    sel_all = pd.concat(sel_store) if sel_store else pd.DataFrame()
    info = dict(sample_nights=nights, frame_size=len(frame), per_night=per_night,
                totals=tot, exact_nights=int(exact_nights), n_nights=len(nights),
                mine_only_summary=summarise(mine_only_rows),
                ref_only_summary=summarise(ref_only_rows))
    return info, sel_all


# ---------------------------------------------------------------- step 3
def step3_geometry(root: Path, main_nights, sel_all=None):
    rng = np.random.default_rng(SEED + 1)
    mainset = set(main_nights)
    fl_cols = ["candid", "night", "ra", "dec", "jd_mid", "in_umbra_42164"]
    fl = pd.read_parquet(root / "results" / "main_shadow_flashes.parquet", columns=fl_cols)
    fl = fl[fl["night"].isin(mainset)]
    idx_rand = rng.choice(len(fl), size=min(20000, len(fl)), replace=False)
    rand_part = fl.iloc[idx_rand]
    nights50 = sorted(rng.choice(main_nights, size=50, replace=False).tolist())
    tasked = fl[fl["night"].isin(nights50) & fl["in_umbra_42164"]]
    sample = pd.concat([rand_part, tasked]).drop_duplicates(subset=["candid"])
    inside, margin = cone_membership(sample["ra"].to_numpy(), sample["dec"].to_numpy(),
                                     sample["jd_mid"].to_numpy())
    flag = sample["in_umbra_42164"].to_numpy(dtype=bool)
    dis = np.where(inside != flag)[0]
    disagreements = [dict(candid=int(sample["candid"].iloc[i]), flag=bool(flag[i]),
                          mine=bool(inside[i]), rho_minus_rcone_km=float(margin[i]),
                          night=str(sample["night"].iloc[i])) for i in dis[:50]]
    flash_info = dict(n_sample=int(len(sample)), n_random=int(len(rand_part)),
                      n_inumbra_on_50nights=int(len(tasked)), nights50=nights50,
                      n_agree=int((inside == flag).sum()), n_disagree=int(len(dis)),
                      agree_frac=float((inside == flag).mean()),
                      n_disagree_within_1km=int((np.abs(margin[dis]) < 1.0).sum()) if len(dis) else 0,
                      n_disagree_within_10km=int((np.abs(margin[dis]) < 10.0).sum()) if len(dis) else 0,
                      max_abs_margin_dis_km=float(np.abs(margin[dis]).max()) if len(dis) else 0.0,
                      disagreements=disagreements)
    # ---- image area fractions, 2000 random coverage images on main nights
    cov_cols = ["pid", "night", "obsjd_mid", "frac_umbra_42164"]
    cov = pd.read_parquet(root / "results" / "coverage_main_shadow.parquet", columns=cov_cols)
    cov_m = cov[cov["night"].isin([int(x) for x in main_nights])]
    idx = rng.choice(len(cov_m), size=min(2000, len(cov_m)), replace=False)
    samp = cov_m.iloc[idx].copy()
    # group sampled pids by IRSA file (dates obsjd_mid +-2 d), load each file once
    pid_to_img = samp.set_index("pid")
    need = {}
    for pid, r in pid_to_img.iterrows():
        ts = pd.Timestamp("1858-11-17") + pd.Timedelta(days=float(r["obsjd_mid"]) - 2400000.5)
        d0 = ts.date()
        for key in half_files_for_dates([d0 + timedelta(days=k) for k in (-2, -1, 0, 1, 2)]):
            need.setdefault(key, set()).add(int(pid))
    found_by_pid = {}
    for (yyyymm, half), pids_wanted in sorted(need.items()):
        p = root / "data" / "irsa_meta" / f"{yyyymm}-{half}.parquet"
        if not p.exists():
            continue
        t = pd.read_parquet(p, columns=["pid", "obsjd", "exptime", "ra1", "dec1",
                                        "ra2", "dec2", "ra3", "dec3", "ra4", "dec4"])
        t = t[t["pid"].isin(pids_wanted)]
        for rec in t.itertuples(index=False):
            d = rec._asdict()
            found_by_pid.setdefault(int(d["pid"]), d)
    rows = []
    missing = 0
    for pid, r in pid_to_img.iterrows():
        f = found_by_pid.get(int(pid))
        if f is None:
            missing += 1
            continue
        rows.append((pid, float(r["frac_umbra_42164"]), f))
    log(f" step3 images: sampled {len(samp)}, irsa found {len(rows)}, missing {missing}")
    if rows:
        all_ra, all_dec, all_jd = [], [], []
        fracs_stored, jd_diffs = [], []
        grid_u = (np.arange(7) + 0.5) / 7.0
        for pid, fstore, f in rows:
            c = [(float(f[f"ra{i}"]), float(f[f"dec{i}"])) for i in range(1, 5)]
            ras = np.array([x[0] for x in c]); decs = np.array([x[1] for x in c])
            # unwrap RA relative to corner 1
            ras = ras[0] + ((ras - ras[0] + 180) % 360 - 180)
            jd_mid = float(f["obsjd"]) + float(f["exptime"]) / 2.0 / 86400.0
            gu, gv = np.meshgrid(grid_u, grid_u)  # gu: 1->2, gv: 1->4
            ra_g = ((1 - gu) * (1 - gv) * ras[0] + gu * (1 - gv) * ras[1]
                    + gu * gv * ras[2] + (1 - gu) * gv * ras[3])
            dec_g = ((1 - gu) * (1 - gv) * decs[0] + gu * (1 - gv) * decs[1]
                     + gu * gv * decs[2] + (1 - gu) * gv * decs[3])
            all_ra.append(ra_g.ravel() % 360.0); all_dec.append(dec_g.ravel())
            all_jd.append(np.full(49, jd_mid))
            fracs_stored.append(fstore)
            jd_diffs.append(jd_mid - float(pid_to_img.loc[pid, "obsjd_mid"]))
        all_ra = np.concatenate(all_ra); all_dec = np.concatenate(all_dec); all_jd = np.concatenate(all_jd)
        ins, _m = cone_membership(all_ra, all_dec, all_jd)
        mine_frac = ins.reshape(len(rows), 49).mean(axis=1)
        stored = np.array(fracs_stored)
        diff = mine_frac - stored
        cell = 1.0 / 49.0
        img_info = dict(n_sample=int(len(samp)), n_irsa_found=int(len(rows)), n_missing=int(missing),
                        n_exact=int((np.abs(diff) < 1e-9).sum()),
                        n_within_half_cell=int((np.abs(diff) <= cell / 2 + 1e-12).sum()),
                        n_within_one_cell=int((np.abs(diff) <= cell + 1e-12).sum()),
                        max_abs_diff=float(np.abs(diff).max()), mean_diff=float(diff.mean()),
                        rms_diff=float(np.sqrt((diff ** 2).mean())),
                        n_diff_gt_2cells=int((np.abs(diff) > 2 * cell).sum()),
                        jd_mid_diff_max_abs_s=float(np.abs(np.array(jd_diffs)).max() * 86400.0),
                        worst=[dict(pid=int(rows[i][0]), stored=float(stored[i]),
                                    mine=float(mine_frac[i]), diff=float(diff[i]))
                               for i in np.argsort(-np.abs(diff))[:20]])
    else:
        img_info = dict(n_sample=int(len(samp)), n_irsa_found=0, n_missing=int(missing))
    return dict(flashes=flash_info, images=img_info)


# ---------------------------------------------------------------- step 4
def build_strata(root: Path, main_nights):
    mainset_int = set(int(x) for x in main_nights)
    # main pids (sorted array) built from pids.parquet of main nights
    log(" step4: building main pid set from pids.parquet ...")
    parts = []
    for n in main_nights:
        p = root / "data" / "alerts" / n / "pids.parquet"
        if p.exists():
            parts.append(pd.read_parquet(p, columns=["pid"])["pid"].to_numpy(dtype=np.int64))
    main_pids = np.unique(np.concatenate(parts)) if parts else np.array([], dtype=np.int64)
    log(f" step4: {len(main_pids)} main pids")
    cov_cols = ["pid", "fid", "maglimit", "gal_band", "ecl_band", "gal_lat_deg",
                "ecl_lat_deg", "year", "night", "area_deg2"] + [FRAC[r] for r in REGIONS]
    cov = pd.read_parquet(root / "results" / "coverage_main_shadow.parquet", columns=cov_cols)
    cov_night = cov[cov["night"].isin(mainset_int)].copy()
    cov_pid = cov[np.isin(cov["pid"].to_numpy(), main_pids)].copy()
    log(f" step4: coverage rows night-filter={len(cov_night)} pid-filter={len(cov_pid)}")
    # primary per task wording: pid filter; keep night-filter for comparison
    fl_cols = ["candid", "fid", "band", "night_stat", "maglimit", "gal_band", "ecl_band"] + [FLAG[r] for r in REGIONS]
    fl = pd.read_parquet(root / "results" / "main_shadow_flashes.parquet", columns=fl_cols)
    fl = fl[(fl["band"].isin(["g", "r"]))].copy()  # group column is 'unexplained' for whole table check below
    return cov_pid, cov_night, fl, main_pids


def estimator(cov: pd.DataFrame, fl: pd.DataFrame, extra_strata=()):
    """Within-night estimator. extra_strata: tuple of column names already on
    both frames to add to the strata (used only for sensitivity variants)."""
    f = fl.copy()
    f["magbin"] = np.floor(f["maglimit"] * 2) / 2
    f["year"] = (f["night_stat"] // 10000).astype(int)
    f["night"] = f["night_stat"].astype(int)
    keys_f = ["fid", "magbin", "gal_band", "year", "ecl_band", "night"] + list(extra_strata)
    keys_c = ["fid", "magbin", "gal_band", "year", "ecl_band", "night"] + list(extra_strata)
    c = cov.copy()
    if "magbin" not in c.columns:
        c["magbin"] = np.floor(c["maglimit"] * 2) / 2
    # per-stratum flash counts and in-region counts
    agg_f = {r: f.groupby(keys_f)[FLAG[r]].sum() for r in REGIONS}
    Nf = f.groupby(keys_f).size().rename("N").reset_index()
    for r in REGIONS:
        Nf = Nf.merge(agg_f[r].rename(f"O_{r}"), left_on=keys_f, right_index=True, how="left")
    c["_area"] = c["area_deg2"]
    agg_c = {"A": c.groupby(keys_c)["_area"].sum()}
    for r in REGIONS:
        c[f"_ash_{r}"] = c["area_deg2"] * c[FRAC[r]]
        agg_c[r] = c.groupby(keys_c)[f"_ash_{r}"].sum()
    Ag = agg_c["A"].rename("A").reset_index()
    for r in REGIONS:
        Ag = Ag.merge(agg_c[r].rename(f"Ash_{r}"), left_on=keys_c, right_index=True, how="left")
    m = Nf.merge(Ag, left_on=keys_f, right_on=keys_c, how="left")
    n_unmatched = int(m.loc[m["A"].isna(), "N"].sum()) if m["A"].isna().any() else 0
    m["A"] = m["A"].fillna(0.0)
    out = {}
    per_night = {}
    nights_sorted = np.sort(m["night"].unique())
    night_index = {n: i for i, n in enumerate(nights_sorted)}
    O_mat = np.zeros((len(nights_sorted), len(REGIONS)))
    E_mat = np.zeros_like(O_mat)
    ni = m["night"].map(night_index).to_numpy()
    for j, r in enumerate(REGIONS):
        ratio = np.where(m["A"].to_numpy() > 0, m[f"Ash_{r}"].fillna(0).to_numpy() / np.where(m["A"].to_numpy() > 0, m["A"].to_numpy(), 1), 0.0)
        e_s = m["N"].to_numpy() * ratio
        o_s = m[f"O_{r}"].fillna(0).to_numpy(dtype=float)
        out[r] = dict(O=float(o_s.sum()), E=float(e_s.sum()),
                      R=float(o_s.sum() / e_s.sum()) if e_s.sum() > 0 else float("nan"))
        np.add.at(O_mat[:, j], ni, o_s)
        np.add.at(E_mat[:, j], ni, e_s)
    return out, m, nights_sorted, O_mat, E_mat, n_unmatched


def bootstrap_R(O_mat, E_mat, rng, n_boot=10000):
    n_nights = O_mat.shape[0]
    Rb = np.full((n_boot, O_mat.shape[1]), np.nan)
    chunk = 1000
    for s in range(0, n_boot, chunk):
        b = min(chunk, n_boot - s)
        idx = rng.integers(0, n_nights, size=(b, n_nights))
        Ob = O_mat[idx].sum(axis=1)
        Eb = E_mat[idx].sum(axis=1)
        Rb[s:s + b] = Ob / np.where(Eb > 0, Eb, np.nan)
    return Rb


def step4_statistic(root: Path, main_nights):
    cov_pid, cov_night, fl, main_pids = build_strata(root, main_nights)
    # verify the whole flash table is the unexplained group (band filter above
    # already applied g+r); group check:
    grp = pd.read_parquet(root / "results" / "main_shadow_flashes.parquet", columns=["group"])
    group_values = {str(k): int(v) for k, v in grp["group"].value_counts().items()}
    res_pid, m_pid, nights, O_mat, E_mat, unm_pid = estimator(cov_pid, fl)
    res_night, _m2, _n2, _O2, _E2, unm_night = estimator(cov_night, fl)
    rng = np.random.default_rng(SEED + 2)
    Rb = bootstrap_R(O_mat, E_mat, rng, n_boot=10000)
    j0 = REGIONS.index("umbra_42164")
    boot_var = np.nanvar(Rb, axis=0, ddof=1)
    ci = np.nanpercentile(Rb, [2.5, 97.5], axis=0)
    placebo_idx = [REGIONS.index(r) for r in REGIONS if r.startswith("placebo_")]
    R_placebo = np.array([res_pid[r]["R"] for r in REGIONS if r.startswith("placebo_")])
    var_p = float(np.var(R_placebo, ddof=1))
    mean_boot_var_p = float(np.mean(boot_var[placebo_idx]))
    sigma_sys = float(np.sqrt(max(0.0, var_p - mean_boot_var_p)))
    R0 = res_pid["umbra_42164"]["R"]
    bv0 = float(boot_var[j0])
    z = float((R0 - 1.0) / np.sqrt(bv0 + sigma_sys ** 2))
    pm = float(np.mean(R_placebo))
    zc = float((R0 - pm) / np.sqrt(bv0 + sigma_sys ** 2 + var_p / len(R_placebo)))
    from math import erf, sqrt
    def norm_sf2(x):
        p1 = 0.5 * (1 - erf(abs(x) / sqrt(2)))
        return float(min(1.0, 2 * p1))
    p_boot = float(2 * min(np.nanmean(Rb[:, j0] <= 1), np.nanmean(Rb[:, j0] >= 1)))
    table = {}
    for j, r in enumerate(REGIONS):
        table[r] = dict(O=res_pid[r]["O"], E=res_pid[r]["E"], R=res_pid[r]["R"],
                        ci_lo=float(ci[0, j]), ci_hi=float(ci[1, j]),
                        boot_sd=float(np.sqrt(boot_var[j])))
    info = dict(table=table, pid_filter=res_pid, night_filter=res_night,
                n_unmatched_strata_flashes_pidfilter=int(unm_pid),
                n_unmatched_strata_flashes_nightfilter=int(unm_night),
                n_cov_pid=int(len(cov_pid)), n_cov_night=int(len(cov_night)),
                n_main_pids=int(len(main_pids)), flash_group_values=group_values,
                n_nights=int(O_mat.shape[0]),
                primary=dict(O=res_pid["umbra_42164"]["O"], E=res_pid["umbra_42164"]["E"],
                             R=R0, ci_lo=float(ci[0, j0]), ci_hi=float(ci[1, j0]),
                             boot_sd=float(np.sqrt(bv0)), sigma_sys=sigma_sys,
                             z=z, p_z=norm_sf2(z),
                             placebo_mean=pm, placebo_var=var_p,
                             mean_boot_var_placebo=mean_boot_var_p,
                             z_c=zc, p_zc=norm_sf2(zc), p_bootstrap=p_boot,
                             n_placebos=int(len(R_placebo))))
    return info, (cov_pid, fl, m_pid, nights, O_mat, E_mat, Rb)


# ---------------------------------------------------------------- step 5
def step5_diagnostics(root, main_nights, step4, aux, sel_all):
    cov_pid, fl, m, nights, O_mat, E_mat, Rb = aux
    info = {}
    # (a) placebo asymmetry + shadow-area-weighted image properties per region
    props = {}
    for r in REGIONS:
        w = cov_pid["area_deg2"] * cov_pid[FRAC[r]]
        tot = w.sum()
        if tot > 0:
            props[r] = dict(
                shadow_area_deg2=float(tot),
                wmean_abs_gal_lat=float((w * cov_pid["gal_lat_deg"].abs()).sum() / tot),
                wmean_abs_ecl_lat=float((w * cov_pid["ecl_lat_deg"].abs()).sum() / tot),
                wmean_maglimit=float((w * cov_pid["maglimit"]).sum() / tot),
                frac_area_eclband0=float(w[cov_pid["ecl_band"] == 0].sum() / tot),
                frac_area_galband0=float(w[cov_pid["gal_band"] == 0].sum() / tot),
                frac_area_g=float(w[cov_pid["fid"] == 1].sum() / tot))
    info["region_image_props"] = props
    neg = [f"placebo_m{o}_umbra_42164" for o in (20, 30, 45, 60, 90, 120)]
    pos = [f"placebo_p{o}_umbra_42164" for o in (20, 30, 45, 60, 90, 120)]
    R = {r: step4["table"][r]["R"] for r in REGIONS}
    info["placebo_asymmetry"] = dict(
        mean_negative=float(np.mean([R[r] for r in neg])),
        mean_positive=float(np.mean([R[r] for r in pos])),
        mean_neg_20_60=float(np.mean([R[f"placebo_m{o}_umbra_42164"] for o in (20, 30, 45, 60)])),
        mean_pos_20_60=float(np.mean([R[f"placebo_p{o}_umbra_42164"] for o in (20, 30, 45, 60)])),
        R_by_offset={str(o): R[f"placebo_{'p' if o > 0 else 'm'}{abs(o)}_umbra_42164"] for o in PLACEBO_OFFSETS})
    # linear fit of placebo R vs signed offset, interpolated null at 0
    offs = np.array(PLACEBO_OFFSETS, dtype=float)
    pr = np.array([R[f"placebo_{'p' if o > 0 else 'm'}{abs(int(o))}_umbra_42164"] for o in offs])
    slope, intercept = np.polyfit(offs, pr, 1)
    info["placebo_asymmetry"]["linear_fit_slope_per_deg"] = float(slope)
    info["placebo_asymmetry"]["linear_intercept_at_zero"] = float(intercept)
    info["placebo_asymmetry"]["umbra_minus_intercept"] = float(R["umbra_42164"] - intercept)
    # (b) marginal R by ecl_band / gal_band / period using strata contributions
    def marginal(col, values):
        out = {}
        sub = m[m[col].isin(values)]
        for v in values:
            s = sub[sub[col] == v]
            if len(s) == 0:
                continue
            rec = {}
            for r in ["umbra_42164"] + neg[:4] + pos[:4]:
                o = float(s[f"O_{r}"].fillna(0).sum())
                e = float((s["N"] * np.where(s["A"] > 0, s[f"Ash_{r}"].fillna(0) / np.where(s["A"] > 0, s["A"], 1), 0)).sum())
                rec[r] = dict(O=o, E=e, R=o / e if e > 0 else None)
            out[str(v)] = rec
        return out
    info["marginal_by_ecl_band"] = marginal("ecl_band", [0, 1, 2])
    info["marginal_by_gal_band"] = marginal("gal_band", [0, 1, 2])
    m2 = m.copy()
    m2["period"] = np.where(m2["year"] <= 2020, "2018-2020",
                            np.where(m2["year"] <= 2023, "2021-2023", "2024-2026"))
    info["marginal_by_period"] = marginal("period", ["2018-2020", "2021-2023", "2024-2026"]) if False else {}
    # period marginal done on m2 directly (marginal() closes over m, redo inline)
    per = {}
    for v in ["2018-2020", "2021-2023", "2024-2026"]:
        s = m2[m2["period"] == v]
        rec = {}
        for r in ["umbra_42164"] + neg[:4] + pos[:4]:
            o = float(s[f"O_{r}"].fillna(0).sum())
            e = float((s["N"] * np.where(s["A"] > 0, s[f"Ash_{r}"].fillna(0) / np.where(s["A"] > 0, s["A"], 1), 0)).sum())
            rec[r] = dict(O=o, E=e, R=o / e if e > 0 else None)
        per[v] = rec
    info["marginal_by_period"] = per
    # (c) shadow vs total image means (within-night gradients not in strata)
    tot_area = cov_pid["area_deg2"].sum()
    base = dict(wmean_abs_gal_lat=float((cov_pid["area_deg2"] * cov_pid["gal_lat_deg"].abs()).sum() / tot_area),
                wmean_abs_ecl_lat=float((cov_pid["area_deg2"] * cov_pid["ecl_lat_deg"].abs()).sum() / tot_area),
                wmean_maglimit=float((cov_pid["area_deg2"] * cov_pid["maglimit"]).sum() / tot_area))
    info["image_means_all"] = base
    # (d) label rates inside vs outside umbra on step-2 sample (geometry on a
    # random 20k subset of passing flashes, stratified look at group_mine)
    if sel_all is not None and len(sel_all) > 0:
        rng = np.random.default_rng(SEED + 3)
        samp = sel_all.sample(n=min(20000, len(sel_all)), random_state=int(rng.integers(1 << 30)))
        ins, _mg = cone_membership(samp["ra"].to_numpy(), samp["dec"].to_numpy(),
                                   samp["jd_mid_irsa"].to_numpy())
        samp = samp.assign(in_umbra_mine=ins)
        lab = {}
        for g, gg in samp.groupby("group_mine"):
            lab[str(g)] = dict(n=int(len(gg)), n_in=int(gg["in_umbra_mine"].sum()),
                               frac_in=float(gg["in_umbra_mine"].mean()),
                               frac_in_among_allin=None)
        tot_in = int(samp["in_umbra_mine"].sum())
        for g in lab:
            lab[g]["frac_in_among_allin"] = lab[g]["n_in"] / tot_in if tot_in else None
        info["label_rates_step2sample"] = dict(n_sample=int(len(samp)), n_in=tot_in, by_group=lab)
    return info


def sensitivity_variants(root, main_nights, cov_pid, fl):
    """Coarser strata variants for the umbra (own implementation, sec 7 base)."""
    out = {}
    # base sec-7 strata: filter x magbin x gal x year (no ecl, no night)
    def run(keys_f, keys_c, name):
        f = fl.copy(); f["magbin"] = np.floor(f["maglimit"] * 2) / 2
        f["year"] = (f["night_stat"] // 10000).astype(int); f["night"] = f["night_stat"].astype(int)
        c = cov_pid.copy()
        if "magbin" not in c.columns:
            c["magbin"] = np.floor(c["maglimit"] * 2) / 2
        Nf = f.groupby(keys_f).size().rename("N").reset_index()
        Ag = c.groupby(keys_c).agg(A=("area_deg2", "sum"),
                                   Ash=("area_deg2", lambda s: 0)).reset_index()
        c2 = c.copy(); c2["_ash"] = c2["area_deg2"] * c2[FRAC["umbra_42164"]]
        Ag = c2.groupby(keys_c).agg(A=("area_deg2", "sum"), Ash=("_ash", "sum")).reset_index()
        mm = Nf.merge(Ag, left_on=keys_f, right_on=keys_c, how="left")
        E = float((mm["N"] * mm["Ash"].fillna(0) / mm["A"]).sum())
        O = float(fl[FLAG["umbra_42164"]].sum())
        out[name] = dict(O=O, E=E, R=O / E if E else None,
                         n_unmatched=int(mm.loc[mm["A"].isna(), "N"].sum()))
    run(["fid", "magbin", "gal_band", "year"], ["fid", "magbin", "gal_band", "year"], "sec7_base_no_ecl_no_night")
    run(["fid", "magbin", "gal_band", "year", "ecl_band"],
        ["fid", "magbin", "gal_band", "year", "ecl_band"], "eclband_no_night")
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default=str(ROOT))
    ap.add_argument("--out", default="/tmp/independent_check.json")
    ap.add_argument("--skip-step5", action="store_true")
    args = ap.parse_args()
    root = Path(args.root)
    t_start = time.time()
    results = {"seed": SEED, "root": str(root), "started": time.strftime("%Y-%m-%dT%H:%M:%S")}
    log("step 1: nights")
    main_nights, info1, _df = derive_nights(root)
    results["step1_nights"] = info1
    log(f" main nights: {len(main_nights)}")
    log("step 2: flashes")
    info2, sel_all = step2_flashes(root, main_nights)
    results["step2_flashes"] = info2
    log(f" step2 totals {info2['totals']} exact nights {info2['exact_nights']}/{info2['n_nights']}")
    log("step 3: geometry")
    results["step3_geometry"] = step3_geometry(root, main_nights, sel_all)
    log(f" step3 flashes agree {results['step3_geometry']['flashes']['agree_frac']}")
    log("step 4: statistic")
    info4, aux = step4_statistic(root, main_nights)
    results["step4_statistic"] = info4
    log(f" primary {info4['primary']}")
    cov_pid, fl_all, m_pid, _nights, _O, _E, _Rb = aux
    results["sensitivity_coarser_strata"] = sensitivity_variants(root, main_nights, cov_pid, fl_all)
    if not args.skip_step5:
        log("step 5: diagnostics")
        results["step5_diagnostics"] = step5_diagnostics(root, main_nights, info4, aux, sel_all)
    results["elapsed_s"] = round(time.time() - t_start, 1)
    Path(args.out).write_text(json.dumps(results, indent=2, default=str))
    log(f"wrote {args.out} in {results['elapsed_s']}s")


if __name__ == "__main__":
    main()
