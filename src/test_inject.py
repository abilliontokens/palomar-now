"""Tests for src/inject.py: flux scaling recovers injected magnitude, and the
matched-filter detector finds injected flashes (and only real ones)."""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import inject  # noqa: E402


def _gauss_psf(n=25, fwhm=2.5):
    sigma = fwhm / 2.354820045
    yy, xx = np.mgrid[0:n, 0:n]
    c = (n - 1) / 2
    p = np.exp(-((xx - c) ** 2 + (yy - c) ** 2) / (2 * sigma ** 2))
    return p / p.sum()


def test_flux_scaling_recovers_injected_magnitude():
    rng = np.random.default_rng(7)
    magzp = 27.0
    psf = _gauss_psf()
    data = rng.normal(0.0, 1.0, (300, 300))
    mags = np.array([17.0, 19.0, 20.5])
    positions = [(60, 60), (150, 150), (240, 180)]
    fluxes = np.array([inject.flux_for_mag(m, magzp) for m in mags])
    injected = inject.inject_flashes(data, psf, positions, fluxes)
    detections = inject.detect(injected, psf, magzp, snr_min=5.0, edge_margin=25)
    assert detections, "detector found nothing"
    for (x, y), mag in zip(positions, mags):
        near = [d for d in detections if abs(d.x - x) <= 2 and abs(d.y - y) <= 2]
        assert near, f"no detection near injected ({x},{y})"
        assert abs(near[0].mag - mag) < 0.05, (near[0].mag, mag)


def test_detector_quiet_on_noise_only():
    rng = np.random.default_rng(11)
    psf = _gauss_psf()
    data = rng.normal(0.0, 1.0, (300, 300))
    detections = inject.detect(data, psf, 27.0, snr_min=5.0)
    assert len(detections) <= 2  # ~nothing above 5 sigma in pure noise


def test_injection_positions_avoid_mask_and_edges():
    rng = np.random.default_rng(3)
    mask = np.zeros((200, 200), dtype=bool)
    mask[90:110, 90:110] = True
    pos = inject.random_positions(rng, (200, 200), 5, mask=mask, margin=30)
    for x, y in pos:
        assert 30 <= x < 170 and 30 <= y < 170
        assert not mask[y - 12:y + 13, x - 12:x + 13].any()


def test_parse_and_url_roundtrip():
    parts = inject.parse_pdiffimfilename(
        "ztf_20180606267998_000676_zg_c16_o_q3_scimrefdiffimg.fits")
    url = inject.product_url(parts, "diffimgpsf.fits")
    assert url.endswith(
        "/2018/0606/267998/ztf_20180606267998_000676_zg_c16_o_q3_diffimgpsf.fits")
    assert parts["field"] == 676 and parts["ccdid"] == 16 and parts["qid"] == 3


def test_psf_fwhm_and_pointlike():
    psf = _gauss_psf(fwhm=2.5)
    assert 1.0 < inject.psf_fwhm_px(psf) < 2.5  # thresholded-moment scale (< true FWHM)
    rng = np.random.default_rng(5)
    data = rng.normal(0, 1, (200, 200))
    img = inject.inject_flashes(data, psf, [(100, 100)], [inject.flux_for_mag(18.0, 27.0)])
    dets = inject.detect(img, psf, 27.0)
    assert dets and inject.pointlike(dets[0], inject.psf_fwhm_px(psf))


def test_sample_f_alert_estimator():
    import pandas as pd
    # 1000 detections on one pid, 10 of them matched by sample alerts:
    # f = 10 / 0.01 / 1000 = 1.0 (every detection alerted in the full stream)
    det_x = np.concatenate([np.arange(0, 1000, 100, dtype=float) + 0.5,
                            np.arange(5000, 5990, dtype=float)])
    dets = pd.DataFrame({
        "pid": [1] * 1000,
        "x": det_x,
        "y": np.zeros(1000),
        "mag_bin": [20.0] * 1000,
    })
    alerts = pd.DataFrame({
        "pid": [1] * 10,
        "x": np.arange(0, 1000, 100, dtype=float) + 0.5,
        "y": np.zeros(10),
    })
    matched = inject.match_sample_alerts(dets, alerts, radius_px=2.0)
    assert matched.sum() == 10
    out = inject.f_alert_from_sample(dets, matched, ["mag_bin"])
    row = out.iloc[0]
    assert row.n_dets == 1000 and row.k_sample == 10
    assert abs(row.f_alert - 1.0) < 1e-9
    assert 0.3 < row.f_lo < 1.0 < row.f_hi  # Poisson width on k=10, scaled x100
    # a detection on a different pid must not match
    dets2 = dets.copy(); dets2.loc[0, "pid"] = 2
    assert not inject.match_sample_alerts(dets2, alerts).all()
    assert inject.match_sample_alerts(dets2, alerts).sum() == 9


def test_skybot_parse_and_footprint():
    text = ("# Flag: 1\n# Ticket: 1\n"
            "# Num | Name | RA(h) | DE(deg) | Class | Mv | Err(arcsec) | d(arcsec) | dRA(arcsec/h) | dDEC(arcsec/h) | Dg(ua) | Dh(ua)\n"
            " 196305 | 2003 FN15 | 01 29 19.4805 | +09 22 40.124 | MB>Inner | 20.3 | 0.244 | 257.584 | -37.3006 | -12.140 | 1.649 | 2.640\n")
    df = inject.parse_skybot_text(text)
    assert len(df) == 1 and df.iloc[0]["name"] == "2003 FN15"
    assert abs(df.iloc[0]["ra_deg"] - (1 + 29/60 + 19.4805/3600) * 15) < 1e-6
    assert abs(df.iloc[0]["dec_deg"] - (9 + 22/60 + 40.124/3600)) < 1e-6
    assert abs(df.iloc[0]["rate_as_h"] - np.hypot(37.3006, 12.140)) < 1e-6
    # square quadrant 1 deg on a side centred at (100, 20)
    cra = [100 - 0.5, 100 - 0.5, 100 + 0.5, 100 + 0.5]
    cdec = [20 + 0.5, 20 - 0.5, 20 - 0.5, 20 + 0.5]
    cra_c, cdec_c, sr = inject.quadrant_centre_radius(cra, cdec)
    assert abs(cra_c - 100) < 0.01 and abs(cdec_c - 20) < 0.01 and 2400 < sr < 2800
    inside = inject.edge_distance_arcsec([100.0, 100.6, 100.0], [20.0, 20.0, 20.49],
                                         cra, cdec)
    assert inside[0] > 1500 and inside[1] < 0 and 0 < inside[2] < 60


def test_asteroid_colour_and_match():
    import pandas as pd
    assert inject.v_to_ztf_band(np.array([20.0]), 1)[0] == 20.30  # m_g = V + 0.30
    assert inject.v_to_ztf_band(np.array([20.0]), 2)[0] == 19.65  # m_r = V - 0.35
    objs = pd.DataFrame({
        "pid": [7, 7, 7],
        "name": ["2003 FN15", "2099 XX1", "2099 YY2"],
        "ra_deg": [100.0, 100.0005, 100.02],
        "dec_deg": [20.0, 20.0, 20.0],
    })
    alerts = pd.DataFrame({
        "pid": [7, 7],
        "ra": [100.0, 100.05],
        "dec": [20.0, 20.0],
        "magpsf": [19.9, 20.1],
        "ndethist": [1, 2],
        "isdiffpos_ok": [True, True],
        "ssnamenr": ["2003 FN15", "2099 YY2"],
        "ssdistnr": [0.5, 0.5],
        "nbad": [0, 0],
        "xpos": [1, 2], "ypos": [1, 2],
    })
    out = inject.match_asteroids(objs, alerts)
    assert out["matched"].tolist() == [True, True, True]  # positional, positional, name-only
    assert out.iloc[2]["alert_name_match"]
