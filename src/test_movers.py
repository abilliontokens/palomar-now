"""Synthetic tests for src/movers.py (pair/tracklet labelling, nulls).

Run: python -m pytest test_movers.py  (from src/)
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
import movers

JD0 = 2460000.5


def frame(rows):
    return pd.DataFrame(rows)


def det(candid, ra, dec, jd, mag=19.0, pid=1, fid=1):
    return dict(candid=candid, ra=ra, dec=dec, jd=jd, magpsf=mag, pid=pid, fid=fid)


def moving_track(rate_deg_day=0.5, n=3, dt_h=2.0, mags=None, base_ra=100.0, base_dec=20.0):
    """Detections of one linearly moving object, eastward in RA*cos(dec)."""
    rows = []
    step_deg = rate_deg_day * dt_h / 24.0
    for k in range(n):
        ra = base_ra + np.degrees(np.arctan2(k * step_deg, np.cos(np.radians(base_dec)))) \
            if False else base_ra + (k * step_deg) / np.cos(np.radians(base_dec))
        rows.append(det(k + 1, ra, base_dec + 0.1 * k * step_deg / np.cos(np.radians(base_dec)),
                        JD0 + k * dt_h / 24.0, mag=(mags[k] if mags else 19.0), pid=100 + k))
    return rows


# ---------------------------------------------------------------- pair
def test_synthetic_mover_pair_detected():
    df = frame(moving_track(n=2))
    out = movers.label_movers(df)
    assert set(out.mover_label) == {"pair"}
    assert np.allclose(out.mover_rate_deg_day, 0.5, atol=0.05)
    assert np.allclose(out.mover_dt_h, 2.0)


def test_synthetic_tracklet_three_collinear():
    df = frame(moving_track(n=3, dt_h=3.0))
    out = movers.label_movers(df)
    assert set(out.mover_label) == {"tracklet"}
    assert (out.mover_n_epochs == 3).all()
    assert np.allclose(out.mover_rate_deg_day, 0.5, atol=0.05)


def test_pair_separation_below_15min_rejected():
    rows = moving_track(n=2, dt_h=0.1)  # 6 minutes
    out = movers.label_movers(frame(rows))
    assert (out.mover_label == "").all()


def test_rate_above_max_rejected():
    df = frame(moving_track(rate_deg_day=4.0, n=2, dt_h=2.0))
    out = movers.label_movers(df)
    assert (out.mover_label == "").all()


def test_same_exposure_train_not_tracklet():
    # three collinear points in one exposure (identical jd): epoch rule kills it
    rows = moving_track(n=3, dt_h=3.0)
    for r in rows:
        r["jd"] = JD0
        r["pid"] = 7
    out = movers.label_movers(frame(rows))
    assert (out.mover_label == "").all()


def test_nonlinear_third_epoch_not_tracklet_but_pairs():
    rows = moving_track(n=3, dt_h=3.0)
    rows[2]["dec"] += 0.05  # 180 arcsec off the line
    out = movers.label_movers(frame(rows))
    assert "tracklet" not in set(out.mover_label)
    assert (out.mover_label != "").all()  # pairs still link 1-2, 1?/2-3 within rate window


def test_magnitude_tolerance():
    rows = moving_track(n=2, mags=[19.0, 21.5])  # dmag 2.5 > 1.5 default
    out = movers.label_movers(frame(rows))
    assert (out.mover_label == "").all()
    rows = moving_track(n=2, mags=[19.0, 20.4])  # within tolerance
    out = movers.label_movers(frame(rows))
    assert (out.mover_label != "").all()


def test_missing_mag_rejected_by_default():
    rows = moving_track(n=2)
    rows[1]["magpsf"] = np.nan
    out = movers.label_movers(frame(rows))
    assert (out.mover_label == "").all()
    out = movers.label_movers(frame(rows), params=movers.MoverParams(allow_missing_mag=True))
    assert (out.mover_label != "").all()


def test_no_self_pairing_single_detection():
    out = movers.label_movers(frame(moving_track(n=1)))
    assert out.iloc[0].mover_label == ""


def test_empty_and_degenerate_frames():
    empty = frame([det(1, 10.0, 20.0, JD0)])
    out = movers.label_movers(empty.iloc[0:0])
    assert len(out) == 0 and "mover_label" in out.columns
    out = movers.label_movers(frame([det(1, np.nan, 20.0, JD0), det(2, 10.0, 20.0, JD0 + 0.1)]))
    assert (out.mover_label == "").all()


# ------------------------------------------------------- partners / RA wrap
def test_external_partner_pool_loose_detections():
    targets = frame(moving_track(n=2))
    extra = [det(99, targets.ra.iloc[0] + 5.0 / np.cos(np.radians(20)), 25.0, JD0 + 1 / 24, pid=55)]
    partners = frame(list(targets.to_dict("records")) + extra)  # targets duplicated in pool
    out = movers.label_movers(targets, partners=partners)
    assert (out.mover_label != "").all()
    # partner candid of isolated far detection must not appear
    assert not any("99" in str(s).split(",") for s in out.mover_partner_candids)


def test_ra_wrap_pair():
    rows = [det(1, 359.99, 0.0, JD0, pid=1), det(2, 0.02, 0.0, JD0 + 2 / 24, pid=2)]
    out = movers.label_movers(frame(rows))
    # sep = 0.03 deg in 2 h -> 0.36 deg/day, inside window
    assert (out.mover_label != "").all()


def test_any_filter_partner_ok():
    rows = moving_track(n=2)
    rows[1]["fid"] = 2
    rows[1]["pid"] = 999
    out = movers.label_movers(frame(rows))
    assert (out.mover_label != "").all()


# ---------------------------------------------------------------- helpers
def test_ecliptic_latitude_known_points():
    # ecliptic north pole in ICRS (J2000): RA 270, Dec 66.56 -> beta +90
    assert movers.ecliptic_latitude_deg(270.0, 66.5607) == pytest.approx(90.0, abs=0.1)
    # a point on the ecliptic (vernal equinox direction) -> beta 0
    assert movers.ecliptic_latitude_deg(0.0, 0.0) == pytest.approx(0.0, abs=0.05)
    assert movers.ecliptic_latitude_deg(180.0, 0.0) == pytest.approx(0.0, abs=0.05)


def test_local_density_order_of_magnitude():
    rng = np.random.default_rng(0)
    ra = rng.uniform(0, 10, 2000)
    dec = rng.uniform(0, 10, 2000)
    dens = movers.local_density_deg2(ra, dec, k=20)
    # 2000 points in 100 deg^2 (approx, ignoring cos dec) -> ~20/deg^2
    assert 5 < np.median(dens) < 80


def test_known_pair_rates_recovers_rate():
    rows = moving_track(rate_deg_day=0.6, n=4, dt_h=2.0)
    for r in rows:
        r.update(ssdistnr=0.5, ssnamenr=12345)
    rates = movers.known_pair_rates(frame(rows))
    assert len(rates) == 3
    assert np.allclose(rates.rate_deg_day, 0.6, atol=0.05)
    # sentinel / null names excluded
    for r in rows:
        r["ssnamenr"] = "null"
    assert len(movers.known_pair_rates(frame(rows))) == 0


def test_null_helpers():
    df = frame(moving_track(n=5))
    rng = np.random.default_rng(1)
    sh = movers.shuffled_positions(df, rng)
    assert sorted(sh.ra) == sorted(df.ra) and sorted(sh.jd) == sorted(df.jd)
    rot = movers.rotated_ra(df, 3.0)
    assert np.allclose((rot.ra - df.ra) % 360, 3.0)


def test_random_field_false_tracklets_are_rare():
    """Random positions/times/mags: pair rate ~density*cone, tracklets ~0."""
    rng = np.random.default_rng(42)
    n = 3000
    df = frame([det(i, rng.uniform(100, 160), rng.uniform(-10, 50),
                    JD0 + rng.uniform(0, 0.35), mag=rng.normal(19.5, 0.8), pid=i)
                for i in range(n)])
    out = movers.label_movers(df)
    frac_pair = (out.mover_label == "pair").mean()
    frac_track = (out.mover_label == "tracklet").mean()
    assert frac_track < 0.002
    assert frac_pair < 0.45  # cone area at max dt is large; just a sanity ceiling


def test_many_synthetic_movers_recovered():
    """Completeness smoke test: 50 injected movers in a random field."""
    rng = np.random.default_rng(7)
    rows, true_ids = [], []
    cid = 1000
    for m in range(50):
        ra0, dec0 = rng.uniform(100, 130), rng.uniform(10, 40)
        rate = rng.uniform(0.05, 1.5)
        pa = rng.uniform(0, 2 * np.pi)
        ids = []
        for k, dt_h in enumerate((0.0, 1.5, 4.0)):
            step = rate * dt_h / 24.0
            ra = ra0 + (step * np.cos(pa)) / np.cos(np.radians(dec0))
            dec = dec0 + step * np.sin(pa)
            rows.append(det(cid, ra, dec, JD0 + dt_h / 24, mag=19.0 + rng.normal(0, 0.2), pid=cid))
            ids.append(cid)
            cid += 1
        true_ids.append(ids)
    for i in range(2000):  # background
        rows.append(det(cid, rng.uniform(100, 130), rng.uniform(10, 40),
                        JD0 + rng.uniform(0, 0.35), mag=rng.normal(19.5, 0.8), pid=cid))
        cid += 1
    out = movers.label_movers(frame(rows))
    lab = dict(zip(out.candid, out.mover_label))
    hit = np.mean([[lab[i] != "" for i in ids] for ids in true_ids])
    assert hit > 0.9
