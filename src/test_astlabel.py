"""Tests for run_astlabel pure helpers (synthetic, fast, no network).

Run: pytest src/test_astlabel.py
The kete-dependent checks (bulk Kepler vs propagate_two_body, HG vs
kete.flux, ecliptic rotation vs State.as_equatorial) run only when kete
is installed and skip otherwise.
"""
import numpy as np
import pytest

import run_astlabel as al


def test_jd_from_ymd_known_dates():
    assert al.jd_from_ymd(2000, 1, 1) == 2451544.5  # J2000 epoch, 12:00 TT ~ JD .0? midnight is .5
    assert al.jd_from_ymd(2018, 6, 1) == pytest.approx(2458270.5)
    assert al.jd_from_ymd(2026, 12, 22) == pytest.approx(2461396.5)


def test_reference_epochs_cover_nights():
    epochs = al.reference_epochs(["20180601", "20261222"], step_days=91.0)
    assert epochs[0] <= al.jd_from_ymd(2018, 6, 1)
    assert epochs[-1] >= al.jd_from_ymd(2026, 12, 22) + 1.0
    assert all(abs((b - a) - 91.0) < 1e-9 for a, b in zip(epochs, epochs[1:]))


def test_ecliptic_to_equatorial_ecliptic_pole():
    # Ecliptic north pole sits at RA 270 deg, Dec 90 - eps in equatorial.
    v = al.ecliptic_to_equatorial(np.array([[0.0, 0.0, 1.0]]))[0]
    ra = np.degrees(np.arctan2(v[1], v[0])) % 360.0
    dec = np.degrees(np.arcsin(v[2]))
    assert ra == pytest.approx(270.0, abs=1e-9)
    assert dec == pytest.approx(90.0 - 23.4392911, abs=1e-9)
    # Vernal equinox direction is shared.
    assert al.ecliptic_to_equatorial(np.array([[1.0, 0.0, 0.0]]))[0] == pytest.approx([1.0, 0.0, 0.0])


def test_kepler_circular_orbit():
    # Circular 1 AU orbit: after dt = period/4 the object is 90 deg along.
    mu = al.MU_SUN
    v = np.sqrt(mu / 1.0)
    pos0 = np.array([[1.0, 0.0, 0.0]])
    vel0 = np.array([[0.0, v, 0.0]])
    period = 2.0 * np.pi * np.sqrt(1.0 / mu)
    pos, vel = al.kepler_propagate(pos0, vel0, period / 4.0)
    assert pos[0] == pytest.approx([0.0, 1.0, 0.0], abs=1e-9)
    assert vel[0] == pytest.approx([-v, 0.0, 0.0], abs=1e-12)
    pos_full, _ = al.kepler_propagate(pos0, vel0, period)
    assert pos_full[0] == pytest.approx([1.0, 0.0, 0.0], abs=1e-8)
    # Backwards propagation round-trips.
    back, _ = al.kepler_propagate(pos, vel, -period / 4.0)
    assert back[0] == pytest.approx([1.0, 0.0, 0.0], abs=1e-9)


def test_kepler_eccentric_energy_and_dt_zero():
    mu = al.MU_SUN
    pos0 = np.array([[1.0, 0.0, 0.0], [2.5, 0.3, -0.2]])
    vel0 = np.array([[0.0, 0.016, 0.002], [-0.004, 0.008, 0.001]])
    p0, v0 = al.kepler_propagate(pos0, vel0, 0.0)
    assert np.array_equal(p0, pos0) and np.array_equal(v0, vel0)
    pos, vel = al.kepler_propagate(pos0, vel0, 37.5)
    e0 = 0.5 * np.einsum("ij,ij->i", vel0, vel0) - mu / np.linalg.norm(pos0, axis=1)
    e1 = 0.5 * np.einsum("ij,ij->i", vel, vel) - mu / np.linalg.norm(pos, axis=1)
    assert e1 == pytest.approx(e0, rel=5e-3)
    assert np.isfinite(pos).all()


def test_hg_vmag_zero_phase():
    # At zero phase the phase correction is -2.5*log10(1) = 0.
    v = al.hg_vmag(np.array([15.0]), np.array([0.15]), np.array([2.0]),
                   np.array([1.0]), np.array([0.0]))
    # Larger phase angle -> fainter.
    v2 = al.hg_vmag(np.array([15.0]), np.array([0.15]), np.array([2.0]),
                    np.array([1.0]), np.array([30.0]))
    assert v2[0] > v[0]
    # NaN H propagates.
    assert np.isnan(al.hg_vmag(np.array([np.nan]), np.array([0.15]),
                               np.array([2.0]), np.array([1.0]), np.array([0.0]))[0])


def test_discovery_year_parsing():
    assert al.parse_discovery_year("2019 AB12", numbered=False) == 2019.0
    assert al.parse_discovery_year("C/2020 F3", numbered=False) == 2020.0
    assert al.parse_discovery_year("2020F03", numbered=False) == 2020.0
    assert np.isnan(al.parse_discovery_year("12345", numbered=True))
    assert al.is_numbered_desig("12345")
    assert not al.is_numbered_desig("2019 AB12")
    assert not al.is_numbered_desig("C/1995 O1")


def test_angsep_and_unit_vectors():
    u = al.radec_to_unit(np.array([10.0, 10.0]), np.array([20.0, 20.0 + 10.0 / 3600.0]))
    assert al.angsep_arcsec(u[0], u[1]) == pytest.approx(10.0, rel=5e-3)
    assert al.angsep_arcsec(u[0], u[0]) == pytest.approx(0.0, abs=1e-6)


def test_kete_crosschecks_when_available():
    kete = pytest.importorskip("kete")
    rng = np.random.default_rng(42)
    # Random bound states around 1-3 AU.
    n = 200
    r = rng.uniform(0.8, 3.5, n)
    pos = np.column_stack([r, np.zeros(n), np.zeros(n)])
    speed = np.sqrt(al.MU_SUN / r) * rng.uniform(0.85, 1.05, n)
    vel = np.column_stack([np.zeros(n), speed, speed * rng.uniform(-0.1, 0.1, n)])
    states = [kete.State(str(i), 2460000.5, pos[i], vel[i], kete.Frames.Ecliptic)
              for i in range(n)]
    ref = list(kete.propagation.propagate_two_body(states, 2460042.5))
    ref_pos = np.array([np.asarray(s.pos) for s in ref])
    got_pos, _ = al.kepler_propagate(pos, vel, 42.0)
    assert np.nanmax(np.abs(got_pos - ref_pos)) < 1e-7
    # Ecliptic rotation matches kete's own conversion.
    eq = np.asarray(states[0].as_equatorial.pos)
    mine = al.ecliptic_to_equatorial(pos[:1])[0]
    assert mine == pytest.approx(eq / np.linalg.norm(eq) * np.linalg.norm(mine), abs=1e-12)
    # HG magnitudes match kete.flux.hg_apparent_mag.
    v1 = kete.Vector([2.5, 0.0, 0.0], kete.Frames.Ecliptic)
    v2 = kete.Vector([1.5, 0.0, 0.0], kete.Frames.Ecliptic)
    ref_mag = kete.flux.hg_apparent_mag(v1, v2, 15.0, 0.15)
    mine_mag = al.hg_vmag(np.array([15.0]), np.array([0.15]), np.array([2.5]),
                          np.array([1.0]), np.array([0.0]))[0]
    assert mine_mag == pytest.approx(ref_mag, abs=1e-6)
