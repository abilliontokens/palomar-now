"""Unit tests for src/dossier.py and the --write-flashes output of
src/run_shadow_test.py. Offline, synthetic: network and Gaia/TAP are stubbed.

Run: python -m pytest test_dossier.py  (from src/)
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
import dossier


# --------------------------------------------------------------------------- stubs
class FakeResponse:
    def __init__(self, status=200, body=b"", headers=None):
        self.status_code = status
        self.content = body
        self.headers = headers or {"Content-Type": "text/plain"}

    def raise_for_status(self):
        if self.status_code != 200:
            raise RuntimeError(f"HTTP {self.status_code}")


class StubSession:
    """Queued responses (or exceptions), records every request."""

    def __init__(self, queue):
        self.queue = list(queue)
        self.calls = []

    def request(self, method, url, params=None, data=None, timeout=None, headers=None):
        self.calls.append({"method": method, "url": url, "params": params, "data": data,
                           "headers": headers})
        item = self.queue.pop(0)
        if isinstance(item, Exception):
            raise item
        return item


def fast_client(tmp_path, queue):
    cache = dossier.DiskCache(tmp_path / "cache")
    session = StubSession(queue)
    return dossier.HttpClient(cache=cache, limiter=dossier.RateLimiter(0.0), session=session), session


def synth_cand(ra=10.0, dec=20.0, jd=2460000.5, **alert_over):
    alert = {"candid": 111, "objectId": "ZTFxx", "pid": 999, "fid": 1, "ra": ra, "dec": dec,
             "jd": jd, "magpsf": 19.0, "ssdistnr": -999.0, "ssnamenr": "null", "rb": 0.9, "drb": 0.9,
             "nbad": 0, "mindtoedge": 100.0, "elong": 1.1, "fwhm": 1.3, "ncovhist": 5,
             "pdiffimfilename": "ztf_20240101000000_000295_zg_c13_o_q3_scimrefd_p1_c13_o_q3.ms.fits"}
    alert.update(alert_over)
    return {"candid": 111, "night": "20240101", "alert": alert, "satlabel": None, "astlabel": None,
            "flash": None, "image": {"exptime": 30.0, "seeing": 2.0, "maglimit": 20.5, "infobits": 0},
            "jd_mid": jd + 15.0 / 86400.0}


# --------------------------------------------------------------------------- limiter/cache
def test_rate_limiter_enforces_interval():
    slept = []
    clock = {"t": 0.0}
    lim = dossier.RateLimiter(1.0, clock=lambda: clock["t"], sleep=lambda s: (slept.append(s), clock.__setitem__("t", clock["t"] + s)))
    lim.wait("host")
    lim.wait("host")
    lim.wait("host")
    assert slept == [1.0, 1.0]
    lim.wait("other-host")  # a different host is not throttled
    assert slept == [1.0, 1.0]


def test_http_client_caches_and_never_caches_failures(tmp_path):
    client, session = fast_client(tmp_path, [FakeResponse(200, b"hello")])
    body, _ = client.fetch("svc", "GET", "https://h/x", params={"a": 1})
    assert body == b"hello"
    body2, _ = client.fetch("svc", "GET", "https://h/x", params={"a": 1})  # cache hit: no request
    assert body2 == b"hello" and len(session.calls) == 1 and client.n_cache_hits == 1

    client2, session2 = fast_client(tmp_path, [FakeResponse(500, b"err"), FakeResponse(200, b"ok")])
    body, _ = client2.fetch("svc", "GET", "https://h/y", retries=2)
    assert body == b"ok" and len(session2.calls) == 2


def test_diskcache_roundtrip(tmp_path):
    cache = dossier.DiskCache(tmp_path / "c")
    cache.put("svc", "identity-1", b"data", {"url": "https://h/x"})
    body, meta = cache.get("svc", "identity-1")
    assert body == b"data" and meta["url"] == "https://h/x"
    assert cache.get("svc", "missing") == (None, None)


# --------------------------------------------------------------------------- helpers
def test_angular_sep_and_point_in_quad():
    sep = dossier.angular_sep_arcsec(10.0, 20.0, 10.0 + 5.0 / 3600.0 / np.cos(np.radians(20.0)), 20.0)
    assert sep == pytest.approx(5.0, abs=0.05)
    inside = dossier._point_in_quad(10.0, 20.0, [9.8, 10.2, 10.2, 9.8], [19.8, 19.8, 20.2, 20.2])
    outside = dossier._point_in_quad(10.0, 20.0, [11.0, 11.4, 11.4, 11.0], [19.8, 19.8, 20.2, 20.2])
    assert inside and not outside


def test_fits_to_png_roundtrip(tmp_path):
    from astropy.io import fits
    import io

    hdul = fits.HDUList([fits.PrimaryHDU(np.random.default_rng(0).normal(size=(20, 20)))])
    buf = io.BytesIO()
    hdul.writeto(buf)
    path = dossier.fits_to_png(buf.getvalue(), tmp_path / "x.png")
    assert path.exists() and path.stat().st_size > 100
    assert path.read_bytes()[:4] == b"\x89PNG"


# --------------------------------------------------------------------------- neighbour scan
def test_scan_neighbours(tmp_path, monkeypatch):
    import pyarrow as pa
    import pyarrow.parquet as pq

    night = "20240101"
    d = tmp_path / "data" / "alerts" / night
    d.mkdir(parents=True)
    # real candid magnitude: these differ by less than float64 resolution
    a, b, c = 1216356905115015020, 1216356905115015022, 1216356905115015024
    rows = [
        {"candid": a, "objectId": "A", "jd": 2460000.5, "fid": 1, "pid": 1, "ra": 10.0, "dec": 20.0, "magpsf": 19.0},
        {"candid": b, "objectId": "B", "jd": 2460001.5, "fid": 2, "pid": 2, "ra": 10.0 + 3.0 / 3600.0, "dec": 20.0, "magpsf": 19.5},
        {"candid": c, "objectId": "C", "jd": 2460002.5, "fid": 1, "pid": 3, "ra": 11.0, "dec": 20.0, "magpsf": 18.0},
    ]
    pq.write_table(pa.Table.from_pylist(rows), d / "oneoff.parquet")
    pq.write_table(pa.Table.from_pylist(rows[:1]), d / "sample.parquet")
    targets = pd.DataFrame([{"candid": a, "ra": 10.0, "dec": 20.0}])
    out = dossier.scan_neighbours(tmp_path, targets, [night], radius_arcsec=5.0)
    assert list(out["candid"]) == [b]          # self excluded, 1 deg away excluded
    assert out.iloc[0]["sep_arcsec"] == pytest.approx(3.0 * float(np.cos(np.radians(20.0))), abs=0.02)
    out15 = dossier.scan_neighbours(tmp_path, targets, [night], radius_arcsec=1.5)
    assert len(out15) == 0
    # source tagging records the sample table too when the row is in both
    dup = dossier.scan_neighbours(tmp_path, pd.DataFrame([{"candid": 99, "ra": 10.0, "dec": 20.0}]),
                                  [night], radius_arcsec=5.0)
    assert set(dup["candid"]) == {a, b}
    assert dup[dup["candid"] == a].iloc[0]["source"] == "oneoff+sample"


def test_allowed_nights_blind_rule(tmp_path):
    import blind

    assert blind.is_tuning("20191119")
    with pytest.raises(SystemExit):
        dossier.allowed_nights(tmp_path, open_main=False, nights=["20191120"])
    assert dossier.allowed_nights(tmp_path, open_main=False, nights=["20191119"]) == ["20191119"]
    assert dossier.allowed_nights(tmp_path, open_main=False) == []  # no tables: filtered, not an error
def test_fink_cutout_png_only(tmp_path):
    png = b"\x89PNG\r\n\x1a\n" + b"x" * 32
    client, session = fast_client(tmp_path, [FakeResponse(200, png), FakeResponse(200, b"")])
    assert dossier.fink_cutout(client, "ZTF1", "science", candid=7) == png
    assert dossier.fink_cutout(client, "ZTF2", "template", candid=8) is None  # empty body: no cutout
    assert len(session.calls) == 2


def _gaia_votable(rows):
    import io

    from astropy.io.votable import from_table
    from astropy.table import Table

    buf = io.BytesIO()
    from_table(Table(rows)).to_xml(buf)
    return buf.getvalue()


def test_gaia_cone_propagates_and_flags(tmp_path):
    vot = _gaia_votable([
        {"source_id": 42, "ra": 10.0, "dec": 20.0, "parallax": 5.0, "parallax_error": 0.1,
         "pmra": 0.0, "pmdec": 0.0, "pmra_error": 0.1, "pmdec_error": 0.1,
         "phot_g_mean_mag": 18.0, "phot_bp_mean_mag": 18.5, "phot_rp_mean_mag": 17.5, "bp_rp": 1.0,
         "ruwe": 1.0, "phot_variable_flag": "NOT_AVAILABLE", "in_qso_candidates": False,
         "in_galaxy_candidates": False, "non_single_star": 0},
    ])
    client, session = fast_client(tmp_path, [FakeResponse(200, vot)])
    out = dossier.gaia_cone(client, synth_cand())
    assert out["n_sources"] == 1 and out["has_within_1p5"] and out["sources"][0]["within_5arcsec"]
    # cached: a second call issues no request
    out2 = dossier.gaia_cone(client, synth_cand())
    assert len(session.calls) == 1 and out2["n_sources"] == 1


def test_mpchecker_parser():
    # rows as returned by mpcheck.cgi, including a long numbered designation
    text = ("         2022 CB11       00 43 34.6 -14 56 45  23.9   0.0W   0.1S    11-     5+   75d  Desirable.\n"
            "(542061) 2012 KD44       00 43 21.3 -14 50 03  21.0   3.3W   6.6N     8-    18+   12o  None needed.\n"
            "garbage line\n")
    rows = dossier._mpchecker_rows(text)
    assert [r["designation"] for r in rows] == ["2022 CB11", "(542061) 2012 KD44"]
    assert rows[0]["ra_deg"] == pytest.approx((43 / 60 + 34.6 / 3600) * 15, abs=1e-4)
    assert rows[0]["dec_deg"] == pytest.approx(-(14 + 56 / 60 + 45 / 3600), abs=1e-4)


def test_irsa_paths_from_pdiffimfilename():
    # URLs verified against the IRSA image service on 2026-12-23
    paths = dossier._irsa_paths(synth_cand(
        pdiffimfilename="ztf_20200501356910_000274_zr_c13_o_q4_scimrefdiffimg.fits"))
    sci = f"{dossier.IRSA_IBE}/sci/2020/0501/356910/ztf_20200501356910_000274_zr_c13_o_q4_"
    assert paths["science"] == sci + "sciimg.fits"
    assert paths["difference"] == sci + "scimrefdiffimg.fits.fz"
    assert paths["template"] == (f"{dossier.IRSA_IBE}/ref/000/field000274/zr/ccd13/q4/"
                                 "ztf_000274_zr_c13_q4_refimg.fits")


def test_moon_position_is_topocentric_not_barycentric():
    # 2020-05-01 ~first quarter, the Moon in Cancer/Leo, far from the
    # anti-solar point; 2020-05-07 full Moon, next to it.
    first_quarter = dossier.moon_info(synth_cand(ra=218.0, dec=-15.0, jd=2458970.857))
    assert 0.4 < first_quarter["illumination_frac"] < 0.7
    assert first_quarter["sep_deg"] > 60.0
    full = dossier.moon_info(synth_cand(ra=225.0, dec=-17.0, jd=2458976.857))
    assert full["illumination_frac"] > 0.97
    assert full["sep_deg"] < 15.0

# --------------------------------------------------------------------------- checklist / tier
def _evidence(**over):
    ev = {"candidate": synth_cand(), "summary": dossier.candidate_summary(synth_cand()),
          "neighbours_5arcsec": pd.DataFrame(), "neighbours_1p5arcsec": pd.DataFrame(),
          "satellite": {"ok": True, "matches": False, "best_overall":
                        {"norad_id": 1, "name": "X", "sat_class": "GEO", "d_x_arcsec": 100.0,
                         "d_a_arcsec": 300.0, "dx_threshold_arcsec": 7.6, "da_threshold_arcsec": 49.0,
                         "tle_age_days": 1.0}},
          "mover": {"label": "", "source": "flash_table"},
          "gaia": {"n_sources": 0, "sources": [], "nearest_sep_epoch_arcsec": None},
          "skybot": {"ok": True, "nearest_sep_arcsec": 200.0, "within_10arcsec": []},
          "mpchecker": {"ok": True, "nearest_sep_arcsec": 240.0, "within_10arcsec": []},
          "neocp": {"ok": False, "checked": False, "note": "too old"},
          "tns": {"ok": True, "route": "public", "objects": [], "n_objects": 0},
          "lightcurve": {"ok": True, "n_epochs": 0, "n_objects": 0, "objects": []},
          "coverage": {"n_images_covering": 3, "window_days": 3, "n_in_public_pids": 2,
                       "n_deeper_not_in_public_pids": 0, "same_night_deeper_cover": True},
          "streak": {"elong": 1.1, "fwhm_ratio": 1.0, "is_streak_like": False},
          "same_exposure_train": {"n_in_train": 0, "tracklet_id": -1},
          "moon": {"sep_deg": 60.0, "illumination_frac": 0.5},
          "image_quality": {"infobits": 0, "infobits_bad": False}}
    ev.update(over)
    return ev


def test_checklist_clean_candidate_is_tier1():
    ev = _evidence()
    ev["checklist"] = dossier.build_checklist(ev)
    tier = dossier.propose_tier(ev)
    assert tier["tier"] == 1
    by_key = {i["key"]: i["status"] for i in ev["checklist"]}
    assert by_key["gaia_star"] == "excluded" and by_key["catalogue_satellite"] == "excluded"
    assert by_key["visual_cutout_inspection"] == "not_checked"


def test_checklist_gaia_star_explains_to_tier0():
    gaia = {"n_sources": 1, "nearest_sep_epoch_arcsec": 0.4,
            "sources": [{"source_id": 7, "within_1p5arcsec": True, "within_5arcsec": True,
                         "sep_epoch_arcsec": 0.4, "sep_catalogue_arcsec": 0.5,
                         "phot_g_mean_mag": 17.0, "parallax": 2.0}]}
    ev = _evidence(gaia=gaia)
    ev["checklist"] = dossier.build_checklist(ev)
    assert dossier.propose_tier(ev)["tier"] == 0


def test_checklist_mover_tracklet_is_tier2_not_explained():
    ev = _evidence(mover={"label": "tracklet", "rate_deg_day": 0.5, "dt_h": 4.0,
                          "resid_arcsec": 0.4, "partner_candids": "2,3"})
    ev["checklist"] = dossier.build_checklist(ev)
    assert dossier.propose_tier(ev)["tier"] == 2
    # a satellite match still wins over the pattern
    ev2 = _evidence(mover={"label": "tracklet", "rate_deg_day": 0.5},
                    satellite={"ok": True, "matches": True, "best_overall":
                               {"norad_id": 9, "sat_class": "GEO", "d_x_arcsec": 1.0, "d_a_arcsec": 2.0,
                                "dx_threshold_arcsec": 7.6, "da_threshold_arcsec": 49.0, "tle_age_days": 1.0}})
    ev2["checklist"] = dossier.build_checklist(ev2)
    assert dossier.propose_tier(ev2)["tier"] == 0


def test_tier_override_three():
    ev = _evidence()
    ev["tier_override"] = {"tier": 3, "reason": "confirmed by follow-up telescope"}
    ev["checklist"] = dossier.build_checklist(ev)
    tier = dossier.propose_tier(ev)
    assert tier["tier"] == 3 and tier["tier_label"] == "independently confirmed"


# --------------------------------------------------------------------------- select_q3 + flashes
def _flashes_frame():
    base = {"candid": 0, "objectId": "Z", "night": "20191119", "night_stat": 20191119, "pid": 1,
            "fid": 1, "band": "g", "ra": 10.0, "dec": 20.0, "jd": 2460000.5, "jd_mid": 2460000.5,
            "magpsf": 19.0, "group": "unexplained", "sat_class": "none", "satellite_match": False,
            "asteroid_now": False, "in_dfs_42164": True, "in_umbra_42164": True,
            "ang_geocentric_deg": 1.0, "umbra_edge_deg": 8.7, "dfs_margin_deg": 3.0,
            "reachable": True, "mover_label": ""}
    rows = []
    for cand, margin, mover in [(1, 5.0, ""), (2, 2.5, "tracklet"), (3, 7.0, "")]:
        r = dict(base, candid=cand, dfs_margin_deg=margin, mover_label=mover)
        rows.append(r)
    rows.append(dict(base, candid=4, group="star"))                 # not unexplained
    rows.append(dict(base, candid=5, in_dfs_42164=False))           # outside the DFS
    return pd.DataFrame(rows)


def test_select_q3_ranking_and_blind(tmp_path):
    frame = _flashes_frame()
    path = tmp_path / "tuning_shadow_flashes.parquet"
    frame.to_parquet(path, index=False)
    sel = dossier.select_q3(tmp_path, path, open_main=False)
    assert list(sel["candid"]) == [3, 1, 2]        # deeper first; mover tracklet last
    assert list(sel["rank"]) == [1, 2, 3]
    main_frame = frame.assign(night="20191120")
    p2 = tmp_path / "m_flashes.parquet"
    main_frame.to_parquet(p2, index=False)
    with pytest.raises(SystemExit):
        dossier.select_q3(tmp_path, p2, open_main=False)
    assert len(dossier.select_q3(tmp_path, p2, open_main=True)) == 3


def test_same_exposure_trains_finds_line():
    rows = []
    jd = 2460000.5
    for i, (ra, dec) in enumerate([(10.0, 0.0), (10.02, 0.001), (10.04, 0.002), (10.06, 0.003)]):
        rows.append({"candid": 100 + i, "night": "20191119", "jd": jd, "ra": ra, "dec": dec,
                     "group": "unexplained"})
    rows.append({"candid": 200, "night": "20191119", "jd": jd + 0.01, "ra": 5.0, "dec": 5.0,
                 "group": "unexplained"})
    out = dossier.same_exposure_trains(pd.DataFrame(rows), [100, 200])
    assert out["labels"][102][0] >= 3 and out["labels"][200][0] == 0


def test_flash_table_columns():
    import run_shadow_test as rst

    prep = _flashes_frame().assign(
        night=20191119, night_tarball="20191119", ecl_band=1, gal_band=0, maglimit=20.0,
        **{f"in_{r}": False for r in rst.FLASH_REGIONS})
    prep["in_dfs_42164"] = True
    out = rst.flash_table(prep)
    for col in ("candid", "night", "band", "group", "dfs_margin_deg", "in_dfs_42164"):
        assert col in out.columns
    assert out.iloc[0]["night"] == "20191119" and out.iloc[0]["band"] == "g"


def test_tns_report_of_the_same_detection_is_not_an_explanation():
    jd = 2459307.867  # 2021-04-03 08:48:28.8 UT
    own = {"Name": "AT 2021izs", "Obj. Type": "", "Discovery Date (UT)": "2021-04-03 08:48:28.800"}
    assert dossier._is_own_tns_report(own, jd)
    assert not dossier._is_own_tns_report({**own, "Obj. Type": "SN Ia"}, jd)
    assert not dossier._is_own_tns_report({**own, "Discovery Date (UT)": "2021-03-08 05:56:10.176"}, jd)
    assert not dossier._is_own_tns_report({"Name": "AT x"}, jd)
