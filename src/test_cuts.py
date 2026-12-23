"""Synthetic tests for src/cuts.py (preregistration section 4, C1-C7 + labels).

Runnable with pytest, fast, no network, no real alert data.
"""
import sys
import types

import numpy as np
import pandas as pd
import pytest

import cuts


def good_row(candid=1, **over):
    row = dict(candid=candid, pid=100, fid=1, isdiffpos="t", ndethist=1,
               ra=10.0, dec=20.0, jd=2460000.5, xpos=float(candid), ypos=0.0,
               rb=0.9, drb=np.nan,
               nbad=0, mindtoedge=50, fwhm=2.0, elong=1.0,
               distnr=30.0, magnr=19.0, magpsf=18.0,
               seeing=2.02, infobits=0, maglimit=20.0, ssnamenr="null",
               ssdistnr=np.nan, distpsnr1=np.nan, sgscore1=np.nan, neargaia=-999.0)
    row.update(over)
    return row


def frame(rows):
    return pd.DataFrame(rows)


def surv(df, neigh=None):
    if neigh is None:
        neigh = pd.Series(0, index=df["candid"])
    s, _ = cuts.apply_cuts(df, irsa=None, neighbour_count=neigh)
    return set(s["candid"])


# ---------------------------------------------------------------- C1
def test_c1_requires_positive_and_ndethist1():
    df = frame([good_row(1), good_row(2, isdiffpos="f"), good_row(3, ndethist=2),
                good_row(4, isdiffpos="1"), good_row(5, ndethist=0)])
    assert surv(df) == {1, 4}


def test_c1_removed_count_in_cutflow():
    df = frame([good_row(1), good_row(2, ndethist=2)])
    _, flow = cuts.apply_cuts(df, neighbour_count=pd.Series(0, index=df.candid))
    c1 = flow[(flow.cut == "C1")].iloc[0]
    assert (c1.n_in, c1.n_removed, c1.n_out) == (2, 1, 1)


# ---------------------------------------------------------------- C2
def test_c2_neighbour_within_1p5arcsec_fails_far_passes():
    df = frame([good_row(1, ra=10.0, dec=20.0),
                good_row(2, ra=10.0 + 1.0 / 3600 / np.cos(np.deg2rad(20)), dec=20.0),
                good_row(3, ra=10.0 + 10.0 / 3600 / np.cos(np.deg2rad(20)), dec=20.0)])
    counts = cuts.neighbour_counts(df)
    assert counts[1] == 1 and counts[2] == 1 and counts[3] == 0
    assert surv(df, neigh=counts) == {3}


def test_c2_is_not_skipped_without_counts():
    with pytest.raises(ValueError):
        cuts.apply_cuts(frame([good_row(1)]))


def test_c2_ra_wrap_and_band_edge():
    # Pair across RA=0 and a pair straddling a declination band edge (5 deg).
    df = frame([good_row(1, ra=359.9999, dec=20.0),
                good_row(2, ra=0.0001, dec=20.0),
                good_row(3, ra=10.0, dec=4.99999),
                good_row(4, ra=10.0, dec=5.00001)])
    counts = cuts.neighbour_counts(df)
    assert counts[1] == 1 and counts[2] == 1
    assert counts[3] == 1 and counts[4] == 1


def test_c2_chunked_factory_matches_single_frame():
    a = frame([good_row(1, ra=10.0, dec=20.0), good_row(2, ra=30.0, dec=-40.0)])
    b = frame([good_row(3, ra=10.0 + 0.5 / 3600, dec=20.0)])
    via_chunks = cuts.neighbour_counts_from_chunks(lambda: [a, b])
    whole = cuts.neighbour_counts(pd.concat([a, b], ignore_index=True))
    assert via_chunks.to_dict() == whole.to_dict()


def test_c2_nonfinite_position_fails():
    df = frame([good_row(1, ra=np.nan)])
    counts = cuts.neighbour_counts(df)
    assert np.isnan(counts[1])
    assert surv(df, neigh=counts) == set()


def test_c2_matches_brute_force_on_clustered_sky():
    rng = np.random.default_rng(7)
    ra = np.concatenate([rng.uniform(0, 360, 300), (359.9995 + rng.normal(0, 1.2 / 3600, 40)) % 360,
                         rng.normal(100.0, 1.0 / 3600, 40)])
    dec = np.concatenate([rng.uniform(-89.9, 89.9, 300), rng.normal(4.9999, 1.2 / 3600, 40),
                          rng.normal(89.9997, 1.0 / 3600, 40)])
    dec = np.clip(dec, -90, 90)
    df = frame([good_row(i, ra=r, dec=d) for i, (r, d) in enumerate(zip(ra, dec))])
    counts = cuts.neighbour_counts(df)
    u = cuts._unit_vectors(ra, dec)
    chord = 2 * np.sin(np.deg2rad(1.5 / 3600) / 2)
    brute = ((np.linalg.norm(u[:, None, :] - u[None, :, :], axis=2) <= chord).sum(axis=1) - 1)
    assert counts.sort_index().to_numpy().tolist() == brute.tolist()
    assert brute.max() > 1 and (brute == 0).sum() > 100  # the sky really has clusters and loners


def _write_night(root, night, rows, done=True):
    d = root / "data" / "alerts" / night
    d.mkdir(parents=True)
    if done:
        (d / "done.json").write_text("{}")
    if rows is not None:
        frame(rows)[["candid", "ra", "dec"]].to_parquet(d / "oneoff.parquet")


def test_build_c2_tables_match_in_process_counts_across_nights(tmp_path):
    import build_c2

    arc = 1.0 / 3600
    _write_night(tmp_path, "20200101", [good_row(1, ra=10.0, dec=20.0), good_row(2, ra=50.0, dec=-10.0),
                                        good_row(3, ra=np.nan, dec=0.0), good_row(4, ra=10.0, dec=4.99999)])
    _write_night(tmp_path, "20200102", [good_row(5, ra=10.0 + arc, dec=20.0),   # repeats #1 on another night
                                        good_row(6, ra=10.0, dec=5.00001),      # across the band edge from #4
                                        good_row(7, ra=200.0, dec=60.0)])
    _write_night(tmp_path, "20200103", None)                                    # done, no alerts
    _write_night(tmp_path, "20200104", [good_row(8, ra=1.0, dec=1.0)], done=False)  # unfinished: ignored
    manifest = build_c2.build(tmp_path, cuts.c2_dir(tmp_path), None, 5.0, 1.5)
    assert manifest["nights"] == {"20200101": 4, "20200102": 3, "20200103": 0}

    c2 = cuts.C2Table(tmp_path)
    expect = cuts.neighbour_counts_for_files(
        [tmp_path / "data" / "alerts" / n / "oneoff.parquet" for n in ("20200101", "20200102")])
    got = pd.concat([c2.night_counts("20200101", [1, 2, 3, 4]), c2.night_counts("20200102", [5, 6, 7])])
    assert got.sort_index().to_dict() == pytest.approx(expect.sort_index().to_dict(), nan_ok=True)
    assert got[1] == 1 and got[5] == 1 and got[4] == 1 and got[6] == 1 and got[2] == 0 and np.isnan(got[3])


def test_c2_table_refuses_night_missing_from_manifest_and_stale_candids(tmp_path):
    import build_c2

    _write_night(tmp_path, "20200101", [good_row(1), good_row(2, ra=50.0)])
    build_c2.build(tmp_path, cuts.c2_dir(tmp_path), None, 5.0, 1.5)
    _write_night(tmp_path, "20200102", [good_row(3)])  # arrives after the build
    c2 = cuts.C2Table(tmp_path)
    with pytest.raises(SystemExit):
        c2.require(["20200101", "20200102"])
    with pytest.raises(SystemExit):
        c2.night_counts("20200102", [3])
    with pytest.raises(RuntimeError):
        c2.night_counts("20200101", [1, 2, 99])
    cuts.c2_dir(tmp_path).joinpath(cuts.C2_MANIFEST).unlink()
    with pytest.raises(FileNotFoundError):
        cuts.C2Table(tmp_path)


# ---------------------------------------------------------------- C3
def test_c3_drb_preferred_rb_fallback():
    df = frame([good_row(1, drb=0.9, rb=0.1),          # drb exists: passes
                good_row(2, drb=0.4, rb=0.99),          # drb exists: fails (rb ignored)
                good_row(3, drb=np.nan, rb=0.6),        # fallback rb: passes
                good_row(4, drb=np.nan, rb=0.5),        # fallback rb: fails
                good_row(5, drb=np.nan, rb=np.nan)])    # neither: fails
    assert surv(df) == {1, 3}


# ---------------------------------------------------------------- C4
def test_c4_nbad_and_mindtoedge():
    df = frame([good_row(1), good_row(2, nbad=1),
                good_row(3, mindtoedge=19), good_row(4, mindtoedge=20),
                good_row(5, mindtoedge=np.nan)])
    assert surv(df) == {1, 4}


# ---------------------------------------------------------------- C5
def test_c5_fwhm_window_and_elong():
    # seeing 2.02 arcsec = 2.0 px; frozen window [0.6, 1.6] x seeing_px = [1.2, 3.2] px.
    df = frame([good_row(1, fwhm=2.0), good_row(2, fwhm=1.19),
                good_row(3, fwhm=3.21), good_row(4, fwhm=1.2),
                good_row(5, elong=1.6), good_row(6, elong=1.5),
                good_row(7, fwhm=3.2)])
    assert surv(df) == {1, 4, 6, 7}


def test_c5_missing_seeing_fails():
    df = frame([good_row(1, seeing=np.nan)])
    assert surv(df) == set()


# ---------------------------------------------------------------- C6
def test_c6_karpov_locus():
    def row(c, distnr, magnr, magpsf=18.0):
        return good_row(c, distnr=distnr, magnr=magnr, magpsf=magpsf)
    # dm < 1 and dm < -4*(log10(d)+0.2): d=1 -> rhs=-0.8; dm=-1 in locus.
    in_locus = row(1, 1.0, 17.0)
    # same d but dm=0.5 not < -0.8: passes.
    out_locus = row(2, 1.0, 18.5)
    # d>=2 never in locus.
    far = row(3, 2.5, 10.0)
    # d=0.1 -> rhs = -4*(-1+0.2)=3.2; dm=0.5 <1 and <3.2: in locus.
    near = row(4, 0.1, 18.5)
    # NaN distnr passes C6.
    nan_d = row(5, np.nan, np.nan)
    df = frame([in_locus, out_locus, far, near, nan_d])
    assert surv(df) == {2, 3, 5}


# ---------------------------------------------------------------- C7 + join
def test_c7_infobits_must_be_zero():
    df = frame([good_row(1), good_row(2, infobits=8)])
    assert surv(df) == {1}


def test_irsa_join_by_pid_and_missing_image_fails_c5_c7():
    alerts = frame([good_row(1, pid=100), good_row(2, pid=999)])
    irsa = pd.DataFrame([dict(pid=100, seeing=2.02, infobits=0, maglimit=20.0)])
    alerts = alerts.drop(columns=["seeing", "infobits", "maglimit"])
    s, flow = cuts.apply_cuts(alerts, irsa=irsa,
                              neighbour_count=pd.Series(0, index=alerts.candid))
    assert set(s.candid) == {1}
    assert s.iloc[0]["seeing"] == 2.02 and bool(s.iloc[0]["irsa_matched"])


def test_cutflow_per_filter_sums():
    df = frame([good_row(1, fid=1), good_row(2, fid=2, nbad=3),
                good_row(3, fid=2, ndethist=2)])
    _, flow = cuts.apply_cuts(df, neighbour_count=pd.Series(0, index=df.candid), night="20180601")
    assert set(flow.night) == {"20180601"}
    for fid, grp in flow.groupby("fid"):
        start = grp[grp.cut == "start"].iloc[0]
        last = grp[grp.cut == "C7"].iloc[0]
        assert grp[grp.cut != "start"].n_removed.sum() == start.n_in - last.n_out
    assert flow[(flow.cut == "C4") & (flow.fid == 2)].iloc[0].n_removed == 1


# ---------------------------------------------------------------- labels
def test_labels_priority_asteroid_star_unexplained():
    df = frame([good_row(1, ssdistnr=5.0, distpsnr1=1.0, sgscore1=0.9),   # asteroid > star
                good_row(2, ssdistnr=50.0, distpsnr1=1.0, sgscore1=0.9),  # star (PS1)
                good_row(3, distpsnr1=1.0, sgscore1=0.4),                 # unexplained
                good_row(4, neargaia=1.2),                               # star (Gaia via neargaia)
                good_row(5, neargaia=-999.0),                            # sentinel: unexplained
                good_row(6, distpsnr1=-999.0, sgscore1=0.9),             # sentinel: unexplained
                good_row(7, distpsnr1=1.5, sgscore1=0.5),                # star (boundaries)
                good_row(8, neargaia=0.0)])                              # star (Gaia bound)
    out = cuts.label_groups(df)
    g = dict(zip(out.candid, out.group))
    assert g == {1: "asteroid", 2: "star", 3: "unexplained", 4: "star",
                 5: "unexplained", 6: "unexplained", 7: "star", 8: "star"}


def test_cutflow_truncated_flag():
    df = frame([good_row(1)])
    _, flow = cuts.apply_cuts(df, neighbour_count=pd.Series(0, index=df.candid), truncated=True)
    assert flow["truncated"].all()
    _, flow2 = cuts.apply_cuts(df, neighbour_count=pd.Series(0, index=df.candid))
    assert not flow2["truncated"].any()


def test_labels_train_via_tracklets_module(monkeypatch):
    fake = types.ModuleType("tracklets")

    def label_exposures(d):
        return pd.DataFrame({"candid": d["candid"], "is_train": d["candid"] == 2})

    fake.label_exposures = label_exposures
    monkeypatch.setitem(sys.modules, "tracklets", fake)
    df = frame([good_row(1, ssdistnr=1.0), good_row(2, ssdistnr=1.0)])
    out = cuts.label_groups(df)
    assert dict(zip(out.candid, out.group)) == {1: "asteroid", 2: "train"}  # train wins


def test_labels_no_tracklets_module_skips_train(monkeypatch):
    monkeypatch.setitem(sys.modules, "tracklets", None)  # forces ImportError path? None -> AttributeError guard
    # sys.modules[name]=None makes `import tracklets` raise ImportError.
    df = frame([good_row(1)])
    out = cuts.label_groups(df)
    assert out.iloc[0]["group"] == "unexplained"


def test_gaia_xmatch_batched_mock():
    df = frame([good_row(1), good_row(2), good_row(3)])
    seen = []

    def fake_query(batch, radius):
        seen.append(len(batch))
        return {"candid": [batch["candid"].iloc[0]]}

    got = cuts.gaia_xmatch_candids(df, batch_size=2, query_func=fake_query)
    assert seen == [2, 1]
    assert got == {1, 3}
