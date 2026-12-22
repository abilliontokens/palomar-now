"""Q4 POSS-I shadow test runner: produces every number in docs/q4_poss1.md.

Pipeline (preregistration.md section 10, implementation in poss1.py):

1. Build the plate table from the DSS headers fetched by
   fetch_poss1_headers.py (635 catalogue plates; 932 for all-plate
   coverage expectations).
2. Doherty/VASCO-ML replication variants (his exact convention).
3. Flash membership and plate footprint fractions under our convention
   (shadow_indep cone umbra, Palomar topocentric, header mid-exposure),
   expectations under all four weightings, plate-bootstrap CIs, the 2 deg
   centre-disc variant, and the hemispheric expectation.
4. Sensitivities: plate times +/-2 h, geocentric vs topocentric,
   NEW_UT-as-time, hundredths-clock mid-exposure, and the VASCO-ML
   epoch-of-date mismatch.
5. Shuffled-plate-time null (10,000 within-season permutations).

Writes CSV/JSON summaries to --outdir (default results/):
q4_poss1_primary.csv, q4_poss1_sensitivity.csv,
q4_poss1_shuffled_null.csv, q4_poss1_doherty.csv,
q4_poss1_newut.csv, q4_poss1_centre_disc.csv, q4_poss1.json.
Optionally writes the plate table as Parquet to --plates-parquet.

Runtime is dominated by shadow_state calls (~25 min for the full
configuration on an idle core); use nice / a scratch directory on a
shared machine.  All randomness is seeded (bootstrap/permutations).
"""

from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

import numpy as np
import pandas as pd

import poss1
import shadow_stat as ss


def _jd08(series) -> np.ndarray:
    """JD of 08:00 UTC on the calendar date of each ISO timestamp."""
    ts = pd.to_datetime(series, format="mixed")
    return poss1._jd_from_iso(ts.dt.normalize().dt.strftime("%Y-%m-%d")) + 8.0 / 24.0


def _round_floats(obj):
    if isinstance(obj, float):
        return round(obj, 6) if np.isfinite(obj) else None
    if isinstance(obj, dict):
        return {k: _round_floats(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_round_floats(v) for v in obj]
    return obj


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--catalogue", type=Path, required=True,
                    help="vasco_catalog_v2.0.0.csv")
    ap.add_argument("--validated", type=Path, default=None,
                    help="optional SUPERVIKTIG_HELAVASCO_validated_v4.csv (Doherty variant)")
    ap.add_argument("--headers", type=Path, required=True,
                    help="headers.jsonl from fetch_poss1_headers.py")
    ap.add_argument("--outdir", type=Path, default=Path("results"))
    ap.add_argument("--plates-parquet", type=Path, default=None,
                    help="also write the 635-plate table as Parquet here")
    ap.add_argument("--grid-n", type=int, default=21, help="catalogue-plate footprint grid (per axis)")
    ap.add_argument("--grid-n-all", type=int, default=15, help="all-plate footprint grid (per axis)")
    ap.add_argument("--grid-n-disc", type=int, default=25, help="2 deg disc grid (per axis)")
    ap.add_argument("--grid-n-sparse", type=int, default=15, help="shuffled-null grid (per axis)")
    ap.add_argument("--n-boot", type=int, default=10_000)
    ap.add_argument("--n-perm", type=int, default=10_000)
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args(argv)

    t0 = time.time()

    def log(*a):
        print(f"[{time.time() - t0:8.1f}s]", *a, flush=True)

    args.outdir.mkdir(parents=True, exist_ok=True)
    cat = pd.read_csv(args.catalogue, usecols=["RA", "Dec", "Name", "prob", "NEW_UT"])
    headers = pd.DataFrame([json.loads(l) for l in args.headers.read_text().splitlines() if l.strip()])
    log("catalogue", cat.shape, "headers", headers.shape)

    plates = poss1.build_plate_table(headers, cat)
    log("plates", plates.shape, "header", int((plates.time_source == "header").sum()),
        "fallback", int((plates.time_source == "fallback08").sum()))
    if args.plates_parquet:
        args.plates_parquet.parent.mkdir(parents=True, exist_ok=True)
        plates.to_parquet(args.plates_parquet, index=False)
        log("wrote", args.plates_parquet)

    res = {
        "n_cat": int(len(cat)), "n_plates": int(len(plates)),
        "n_header": int((plates.time_source == "header").sum()),
        "n_fallback": int((plates.time_source == "fallback08").sum()),
        "exposure_min": plates.exposure_min.describe().to_dict(),
        "size_x_deg": plates.size_x_deg.describe().to_dict(),
        "newut": poss1.newut_comparison(plates),
    }

    ra = cat["RA"].to_numpy(dtype=float)
    dec = cat["Dec"].to_numpy(dtype=float)
    jd_mid_row = poss1.attach_plate_times(cat, plates)
    jd08_newutdate = _jd08(cat["NEW_UT"])
    plate_jd08_hdrdate = dict(zip(plates.plate, _jd08(plates["DATE-OBS"].fillna(plates["new_ut"]))))
    jd08_hdrdate = cat["Name"].map(plate_jd08_hdrdate).to_numpy(dtype=float)

    # ---- Doherty replication variants -------------------------------------
    doh = {}
    for name, jdvals in [("V1_newutdate08", jd08_newutdate), ("V2_hdrdate08", jd08_hdrdate),
                         ("V3_newut_exact", poss1._jd_from_iso(cat["NEW_UT"])),
                         ("V4_hdmid_geocmeeus", jd_mid_row)]:
        m = poss1.doherty_masks(ra, dec, jdvals)["doherty_umbra_42164"]
        doh[name] = int(m.sum())
    if args.validated:
        val = pd.read_csv(args.validated, usecols=["ra", "dec", "obs_date"])
        doh["V_validated_obsdate08"] = int(
            poss1.doherty_masks(val.ra.to_numpy(float), val.dec.to_numpy(float), _jd08(val.obs_date))["doherty_umbra_42164"].sum())
    # Header-centre <=2 deg subset and Doherty centre-mean subset.
    cen_ra = cat["Name"].map(dict(zip(plates.plate, plates.ra_cen))).to_numpy(dtype=float)
    cen_dec = cat["Name"].map(dict(zip(plates.plate, plates.dec_cen))).to_numpy(dtype=float)
    sep_cen = poss1._haversine_sep_deg(ra, dec, cen_ra, cen_dec)
    centre_mask = sep_cen <= 2.0
    res["centre_subset_n"] = int(centre_mask.sum())
    m_v1 = poss1.doherty_masks(ra, dec, jd08_newutdate)["doherty_umbra_42164"]
    m_v2 = poss1.doherty_masks(ra, dec, jd08_hdrdate)["doherty_umbra_42164"]
    doh["V1_newutdate08_centre2deg_header"] = int((m_v1 & centre_mask).sum())
    doh["V2_hdrdate08_centre2deg_header"] = int((m_v2 & centre_mask).sum())
    mean_cen = {}
    for name, grp in cat.groupby("Name"):
        u = poss1._unit_from_radec(grp["RA"].to_numpy(), grp["Dec"].to_numpy())
        mm = u.mean(axis=0)
        mean_cen[name] = poss1._radec_from_unit(mm / np.linalg.norm(mm))
    cra = cat["Name"].map(lambda p: mean_cen[p][0]).to_numpy(dtype=float)
    cdec = cat["Name"].map(lambda p: mean_cen[p][1]).to_numpy(dtype=float)
    sub_mean = poss1._haversine_sep_deg(ra, dec, cra, cdec) <= 2.0
    res["centre_mean_subset_n"] = int(sub_mean.sum())
    doh["V2_hdrdate08_centre2deg_centremean"] = int((m_v2 & sub_mean).sum())
    res["doherty_variants"] = doh
    log("doherty", doh)
    sun_ra, sun_dec = poss1._meeus_sun_ra_dec(jd08_hdrdate)
    sep_as = poss1._haversine_sep_deg(ra, dec, (sun_ra + 180.0) % 360.0, -sun_dec)
    res["doherty_edge"] = {
        "count_by_cone_deg": {f"{c:.2f}": int((sep_as < c).sum()) for c in (8.48, 8.50, 8.52)},
        "nearest_below_8p50": float(sep_as[sep_as < 8.50].max()),
        "nearest_above_8p50": float(sep_as[sep_as >= 8.50].min()),
    }
    log("doherty edge", res["doherty_edge"])

    # ---- NEW_UT against the hundredths-of-an-hour reading of DATE-OBS ------
    obs = pd.to_datetime(plates["DATE-OBS"], format="mixed")
    hund_start = (poss1._jd_from_iso(obs.dt.strftime("%Y-%m-%d"))
                  + (obs.dt.hour + obs.dt.minute / 100.0 + obs.dt.second / 10000.0).to_numpy() / 24.0)
    days = poss1._jd_from_iso(plates["new_ut"]) - hund_start
    tod_h = ((days * 24.0 + 12.0) % 24.0) - 12.0
    at_start = np.abs(tod_h) < 2.0 / 60.0
    at_offset = np.abs(tod_h + 0.4) < 2.0 / 60.0
    wrong = np.abs(np.round(days)) > 1
    res["newut_clusters"] = {
        "equals_start": int(at_start.sum()),
        "start_minus_0p40h": int(at_offset.sum()),
        "neither": int((~at_start & ~at_offset).sum()),
        "offset_group_iqr_min": float(np.subtract(*np.percentile(tod_h[at_offset], [75, 25])) * 60.0),
        "date_same_day": int((np.round(days) == 0).sum()),
        "date_plus_1_day": int((np.round(days) == 1).sum()),
        "wrong_dates": {p: int(d) for p, d in zip(plates.plate[wrong], np.round(days[wrong]))},
    }
    log("newut clusters", res["newut_clusters"])
    plates[["plate", "PLATEID", "PLTLABEL", "ra_cen", "dec_cen", "jd_start", "jd_mid", "exposure_min",
            "size_x_deg", "size_y_deg", "area_deg2", "n_transients", "season", "time_source",
            "new_ut", "DATE-OBS"]].rename(
        columns={"PLATEID": "plateid", "PLTLABEL": "pltlabel", "DATE-OBS": "date_obs"}
    ).to_csv(args.outdir / "poss1_plates.csv", index=False)

    # ---- Flash masks (primary convention), per plate -----------------------
    plate_idx = {p: i for i, p in enumerate(plates.plate)}
    cat_pi = cat["Name"].map(plate_idx).to_numpy(dtype=int)
    jd_plate = plates.jd_mid.to_numpy(dtype=float)

    def flash_masks_for(jd_values, radii, geocentric=False):
        """Region masks aligned with cat; jd_values is per-row or per-plate."""
        jd_arr = np.asarray(jd_values, dtype=float)
        per_plate = jd_arr.shape[0] == len(plates) and jd_arr.shape[0] != len(cat)
        out = {}
        for r in radii:
            regs = [f"umbra_{int(float(r))}"] + (["dfs_42164"] if float(r) == 42164.0 else [])
            for reg in regs:
                out[reg] = np.zeros(len(cat), dtype=bool)
            for pi in range(len(plates)):
                rows = np.where(cat_pi == pi)[0]
                if len(rows) == 0:
                    continue
                jd_v = jd_arr[pi] if per_plate else jd_arr[rows]
                m = poss1.shadow_masks(ra[rows], dec[rows], jd_v,
                                       orbit_radius_km=float(r), geocentric=geocentric)
                for reg in regs:
                    out[reg][rows] = m[reg]
        return out

    masks = flash_masks_for(jd_plate, poss1.RADII_KM)
    res["O_primary_convention"] = {k: int(v.sum()) for k, v in masks.items()}
    log("O primary", res["O_primary_convention"])
    summaries = poss1.plate_summaries(cat, plates, masks)

    # ---- Footprint fractions: catalogue plates and all XE plates ----------
    plate_f = poss1.plate_fractions(plates, radii=poss1.RADII_KM, grid_n=args.grid_n)
    plate_f.assign(n_transients=plates.n_transients).to_csv(
        args.outdir / "q4_poss1_plate_fractions.csv", index=False)
    n_p = plates.n_transients.to_numpy(dtype=float)
    f_geo = plate_f["f_umbra_42164"].to_numpy(dtype=float)
    f_dfs = plate_f["f_dfs_42164"].to_numpy(dtype=float)
    res["weighting"] = {
        "mean_N_per_plate": float(n_p.mean()),
        "median_N_per_plate": float(np.median(n_p)),
        "shadow_area_weighted_N_umbra_42164": float(np.sum(n_p * f_geo) / f_geo.sum()),
        "shadow_area_weighted_N_dfs_42164": float(np.sum(n_p * f_dfs) / f_dfs.sum()),
    }
    res["umbra_edge_geo_deg_1au"] = float(poss1.umbra_edge_deg(42164.0, 149597870.7))
    log("weighting", res["weighting"])
    log("catalogue fractions done")
    cat_all = pd.DataFrame({"RA": headers.PLATERA, "Dec": headers.PLATEDEC, "Name": headers.REGION,
                            "prob": 0.0, "NEW_UT": headers["DATE-OBS"]})
    plates_all = poss1.build_plate_table(headers, cat_all)
    plate_f_all = poss1.plate_fractions(plates_all, radii=poss1.RADII_KM, grid_n=args.grid_n_all)
    log("all-plate fractions done", plates_all.shape)

    hemi = {reg: ss.hemispheric_fractions(jd_plate, region=reg, n_samples=512) for reg in masks}
    log("hemispheric fractions done")

    primary_rows = []
    for reg in masks:
        e = poss1.expectations(summaries, plate_f, plates, reg, plate_f_all, plates_all, hemi_f=hemi[reg])
        b = poss1.bootstrap_R(summaries, plate_f, plates, reg, n_reps=args.n_boot,
                              seed=args.seed, hemi_f=hemi[reg])
        e["R_primary"] = poss1.point_R(e["O"], e["E_primary"])
        e["R_area_catalogue"] = poss1.point_R(e["O"], e["E_area_catalogue"])
        e["R_equal_catalogue"] = poss1.point_R(e["O"], e["E_equal_catalogue"])
        e["R_area_allplates"] = poss1.point_R(e["O"], e["E_area_allplates"])
        e["R_equal_allplates"] = poss1.point_R(e["O"], e["E_equal_allplates"])
        e["R_hemispheric"] = poss1.point_R(e["O"], e["E_hemispheric"])
        e["bootstrap"] = b
        primary_rows.append(e)
        log("region", reg, "O", e["O"], "E_primary", round(e["E_primary"], 1), "R", round(e["R_primary"], 3))
    res["primary_table"] = primary_rows

    geo = plate_f["f_umbra_42164"].to_numpy(dtype=float)
    dfsf = plate_f["f_dfs_42164"].to_numpy(dtype=float)
    strad = (geo > 0) & (geo < 0.999)
    res["plates_f_gt0_umbra"] = int((geo > 0).sum())
    res["plates_f_eq1_umbra"] = int((geo >= 0.999).sum())
    res["plates_f_gt0_dfs"] = int((dfsf > 0).sum())
    res["plates_f_eq1_dfs"] = int((dfsf >= 0.999).sum())
    res["straddle_detail"] = (plates.loc[strad, ["plate", "n_transients", "jd_mid"]]
                              .assign(f_umbra=geo[strad], f_dfs=dfsf[strad]).to_dict("records"))
    halfdiag_row = cat["Name"].map(dict(zip(
        plates.plate, 0.5 * np.hypot(plates.size_x_deg, plates.size_y_deg)))).to_numpy(dtype=float)
    res["frac_transients_outside_halfdiag"] = float(np.mean(sep_cen > halfdiag_row))
    res["max_sep_cen_deg"] = float(sep_cen.max())
    log("straddle plates", [d["plate"] for d in res["straddle_detail"]])

    # ---- 2 deg centre-disc variant -----------------------------------------
    disc_f = poss1.plate_fractions(plates, radii=(42164.0,), grid_n=args.grid_n_disc, disc_radius_deg=2.0)
    summ_c = summaries.copy()
    summ_c["N"] = np.bincount(cat_pi[centre_mask], minlength=len(plates)).astype(float)
    summ_c["O_umbra_42164"] = np.bincount(
        cat_pi[centre_mask & masks["umbra_42164"]], minlength=len(plates)).astype(float)
    summ_c["O_dfs_42164"] = np.bincount(
        cat_pi[centre_mask & masks["dfs_42164"]], minlength=len(plates)).astype(float)
    disc_res = {}
    for reg in ("umbra_42164", "dfs_42164"):
        ec = poss1.expectations(summ_c, disc_f, plates, reg)
        ec["R_primary"] = poss1.point_R(ec["O"], ec["E_primary"])
        ec["R_equal"] = poss1.point_R(ec["O"], ec["E_equal_catalogue"])
        disc_res[reg] = ec
    res["centre_disc2"] = disc_res
    log("disc2 done")

    # ---- Sensitivities -------------------------------------------------------
    def oe_primary(mask_geo, mask_dfs, frac_df):
        s = poss1.plate_summaries(cat, plates, {"umbra_42164": mask_geo, "dfs_42164": mask_dfs})
        out = {}
        for reg in ("umbra_42164", "dfs_42164"):
            e = poss1.expectations(s, frac_df, plates, reg)
            out[reg] = {"O": e["O"], "E_primary": e["E_primary"],
                        "R_primary": poss1.point_R(e["O"], e["E_primary"])}
        return out

    sens = {}
    for lab, shift in [("minus2h", -2.0), ("plus2h", 2.0)]:
        mk = flash_masks_for(jd_plate + shift / 24.0, (42164.0,))
        fr = poss1.plate_fractions(plates, radii=(42164.0,), grid_n=args.grid_n, time_shift_h=shift)
        sens[lab] = oe_primary(mk["umbra_42164"], mk["dfs_42164"], fr)
        log("sens", lab, sens[lab])
    mk_geo = flash_masks_for(jd_plate, (42164.0,), geocentric=True)
    fr_geo = poss1.plate_fractions(plates, radii=(42164.0,), grid_n=args.grid_n, geocentric=True)
    sens["geocentric"] = oe_primary(mk_geo["umbra_42164"], mk_geo["dfs_42164"], fr_geo)
    log("sens geocentric done")

    nu_jd = poss1._jd_from_iso(cat["NEW_UT"])
    nu_by_plate = {}
    for i, p in enumerate(cat["Name"]):
        nu_by_plate[p] = nu_jd[i]
    jd_nu_plate = plates.plate.map(nu_by_plate).to_numpy(dtype=float)
    mk_nu = flash_masks_for(jd_nu_plate, (42164.0,))
    plates_nu = plates.copy()
    plates_nu["jd_mid"] = jd_nu_plate
    fr_nu = poss1.plate_fractions(plates_nu, radii=(42164.0,), grid_n=args.grid_n)
    sens["newut_exact_time"] = oe_primary(mk_nu["umbra_42164"], mk_nu["dfs_42164"], fr_nu)
    log("sens newut done")

    dobs = pd.to_datetime(plates["DATE-OBS"], format="mixed")
    midnight_jd = poss1._jd_from_iso(dobs.dt.strftime("%Y-%m-%d"))
    hund_h = dobs.dt.hour.to_numpy() + dobs.dt.minute.to_numpy() / 100.0 + dobs.dt.second.to_numpy() / 10000.0
    jd_hund_mid = midnight_jd + hund_h / 24.0 + plates.exposure_min.to_numpy(dtype=float) / 2.0 / 1440.0
    fb = plates.time_source.to_numpy() == "fallback08"
    jd_hund_mid[fb] = jd_plate[fb]
    mk_h = flash_masks_for(jd_hund_mid, (42164.0,))
    plates_h = plates.copy()
    plates_h["jd_mid"] = jd_hund_mid
    fr_h = poss1.plate_fractions(plates_h, radii=(42164.0,), grid_n=args.grid_n)
    sens["hundredths_mid"] = oe_primary(mk_h["umbra_42164"], mk_h["dfs_42164"], fr_h)
    log("sens hundredths done")

    em = poss1.epoch_mismatch_masks(ra, dec, jd_mid_row)
    fr_em = pd.DataFrame({"plate": plates.plate})
    for reg in ("umbra_42164", "dfs_42164"):
        vals = np.zeros(len(plates))
        for pi, row in enumerate(plates.itertuples()):
            gra, gdec, gw = poss1.plate_grid_points(row.ra_cen, row.dec_cen, row.size_x_deg, row.size_y_deg, n=args.grid_n_sparse)
            mm = poss1.epoch_mismatch_masks(gra, gdec, np.full(len(gra), jd_plate[pi]))[reg]
            vals[pi] = np.sum(gw[mm]) / gw.sum()
        fr_em[f"f_{reg}"] = vals
    s_em = poss1.plate_summaries(cat, plates, {"umbra_42164": em["umbra_42164"], "dfs_42164": em["dfs_42164"]})
    sens["epoch_mismatch"] = {}
    for reg in ("umbra_42164", "dfs_42164"):
        e = poss1.expectations(s_em, fr_em, plates, reg)
        sens["epoch_mismatch"][reg] = {"O": e["O"], "E_primary": e["E_primary"],
                                       "R_primary": poss1.point_R(e["O"], e["E_primary"])}
    sens["epoch_mismatch_flashes_only"] = {reg: int(em[reg].sum()) for reg in ("umbra_42164", "dfs_42164")}
    res["sensitivity"] = sens
    log("sens epoch mismatch done")

    # ---- Shuffled-plate-time null -------------------------------------------
    M, F, _donor_ok = poss1.sparse_time_exchange(cat, plates, grid_n=args.grid_n_sparse,
                                                 screen_deg=19.0, radii=(42164.0,))
    Np = plates.n_transients.to_numpy(dtype=float)
    seasons = plates.season.to_numpy()
    perm_res = {}
    for reg in ("umbra_42164", "dfs_42164"):
        Rs = poss1.permutation_Rs(M[f"M_{reg}"], F[f"F_{reg}"], Np, seasons,
                                  n_perm=args.n_perm, seed=args.seed)
        O_sp = float(np.diag(M[f"M_{reg}"]).sum())
        E_sp = float(np.sum(Np * np.diag(F[f"F_{reg}"])))
        R_sp = poss1.point_R(O_sp, E_sp)
        perm_res[reg] = {
            "R_obs_sparse": R_sp, "O_sparse": O_sp, "E_sparse": E_sp,
            "perm_median": float(np.nanmedian(Rs)),
            "perm_q025": float(np.nanpercentile(Rs, 2.5)),
            "perm_q975": float(np.nanpercentile(Rs, 97.5)),
            "frac_le_obs": float(np.nanmean(Rs <= R_sp)),
            "frac_ge_obs": float(np.nanmean(Rs >= R_sp)),
            "frac_nan": float(np.mean(np.isnan(Rs))),
            "n_perm": int(args.n_perm),
        }
        log("perm", reg, perm_res[reg])
    res["shuffled_null"] = perm_res
    res["season_plate_counts"] = {str(int(k)): int(v) for k, v in zip(*np.unique(seasons, return_counts=True))}

    # ---- Write outputs ---------------------------------------------------------
    out = args.outdir
    prim = pd.DataFrame([{k: v for k, v in e.items() if k != "bootstrap"} for e in primary_rows])
    for name in ("primary", "area_catalogue", "equal_catalogue", "hemispheric"):
        prim[f"boot_{name}_ci_lo"] = [e["bootstrap"].get(name, {}).get("ci_lo") for e in primary_rows]
        prim[f"boot_{name}_ci_hi"] = [e["bootstrap"].get(name, {}).get("ci_hi") for e in primary_rows]
        prim[f"boot_{name}_frac_le_1"] = [e["bootstrap"].get(name, {}).get("frac_le_1") for e in primary_rows]
    prim.to_csv(out / "q4_poss1_primary.csv", index=False)

    sens_rows = []
    for lab, vals in sens.items():
        if lab == "epoch_mismatch_flashes_only":
            continue
        for reg, v in vals.items():
            sens_rows.append({"variant": lab, "region": reg, **v})
    pd.DataFrame(sens_rows).to_csv(out / "q4_poss1_sensitivity.csv", index=False)

    pd.DataFrame([{"region": r, **v} for r, v in perm_res.items()]).to_csv(
        out / "q4_poss1_shuffled_null.csv", index=False)
    pd.DataFrame([{"variant": k, "count": v} for k, v in doh.items()]).to_csv(
        out / "q4_poss1_doherty.csv", index=False)
    pd.DataFrame([
        {"hypothesis": k, **v} for k, v in res["newut"].items()
    ]).to_csv(out / "q4_poss1_newut.csv", index=False)
    pd.DataFrame([{"region": r, **v} for r, v in disc_res.items()]).to_csv(
        out / "q4_poss1_centre_disc.csv", index=False)

    with open(out / "q4_poss1.json", "w") as f:
        json.dump(_round_floats(res), f, indent=1, default=float)
    log(f"wrote outputs to {out}; DONE")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
