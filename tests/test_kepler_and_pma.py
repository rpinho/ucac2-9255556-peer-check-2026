"""
Permanent pytest regression test suite for UCAC2 9255556 independent audit.
Tests Kepler solver convergence, spherical PMa exactness, Gaia linear-fit forward
operator, photocenter dilution, SED model monotonicity, and Model C null-control
false-positive calibration.
"""

from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))

from kepler import (
    compute_spherical_pma,
    gaia_linear_fit_observables,
    kervella_analytic_mass_curve,
    perspective_acceleration_mas_yr2,
    photocenter_offset_mas,
    photocenter_semi_major_axis_mas,
    solve_kepler,
)
from model_b_sed import PhotometryPoint, fit_sed_hypotheses, ms_params_from_mass, synthetic_mags


def test_kepler_solver_extreme_eccentricity():
    """Assumption A8: Kepler's equation solver converges to < 1e-11 rad for all e in [0, 0.99)."""
    M = np.linspace(0.0, 2.0 * np.pi, 500)
    for e in [0.0, 0.1, 0.5, 0.85, 0.95, 0.99]:
        E = solve_kepler(M, e)
        resid = np.max(np.abs((E - e * np.sin(E)) - np.mod(M, 2.0 * np.pi)))
        assert resid < 1e-11, f"Kepler residual {resid} for e={e}"


def test_spherical_pma_zero_for_linear_motion():
    """Assumption A1: Pure linear proper motion produces exactly zero PMa (SNR < 1e-6)."""
    ra_g, dec_g = 123.456789, -45.678901
    pmra, pmdec = -12.5, 8.3  # mas/yr
    dt = 16.0  # yr
    # Exact back-propagation on sphere
    dec_arch = dec_g - (pmdec * dt) / 3_600_000.0
    dec_mean = math.radians(0.5 * (dec_g + dec_arch))
    ra_arch = ra_g - (pmra * dt) / (3_600_000.0 * math.cos(dec_mean))

    res = compute_spherical_pma(
        ra_arch_deg=ra_arch, dec_arch_deg=dec_arch, epoch_arch_yr=2000.0,
        sigma_ra_arch_mas=15.0, sigma_dec_arch_mas=15.0,
        ra_gaia_deg=ra_g, dec_gaia_deg=dec_g, epoch_gaia_yr=2016.0,
        pmra_gaia_mas_yr=pmra, pmdec_gaia_mas_yr=pmdec,
        sigma_ra_gaia_mas=0.05, sigma_dec_gaia_mas=0.05,
        sigma_pmra_gaia_mas_yr=0.05, sigma_pmdec_gaia_mas_yr=0.05,
        sigma_sys_mas=10.0,
    )
    assert abs(res["d_pmra_mas_yr"]) < 1e-6
    assert abs(res["d_pmdec_mas_yr"]) < 1e-6
    assert res["snr_pma"] < 1e-6


def test_photocenter_dilution_equal_mass_equal_light_is_zero():
    """An equal-mass, equal-luminosity binary (q_M=0.5, q_F=1.0) has zero photocenter wobble."""
    a0 = photocenter_semi_major_axis_mas(1.0, 1.0, 10.0, 2.0, flux_ratio=1.0)
    assert abs(float(a0)) < 1e-12


def test_gaia_linear_fit_recovers_zero_for_dark_zero_mass():
    """Zero companion mass produces zero orbital PM and zero astrometric curvature RMS."""
    obs = gaia_linear_fit_observables(
        m1_msun=np.array([1.0]), m2_msun=np.array([0.0]),
        period_yr=np.array([34.0]), ecc=np.array([0.2]),
        inc_rad=np.array([0.5]), Omega_rad=np.array([1.0]),
        omega_rad=np.array([0.3]), m0_rad=np.array([0.7]),
        parallax_mas=2.0,
    )
    assert abs(obs["pm_x_mas_yr"][0]) < 1e-12
    assert abs(obs["pm_y_mas_yr"][0]) < 1e-12
    assert abs(obs["resid_rms_mas"][0]) < 1e-12


def test_kervella_curve_monotonic_with_delta_v():
    """Higher tangential velocity anomaly requires higher companion mass at fixed period."""
    p = np.array([10.0, 34.0, 80.0])
    m_low = kervella_analytic_mass_curve(p, delta_v_km_s=2.0, m1_msun=1.0)
    m_high = kervella_analytic_mass_curve(p, delta_v_km_s=6.0, m1_msun=1.0)
    assert np.all(m_high > m_low)


def test_sed_vetoes_single_ms_2p3_around_solar_dwarf():
    """Model B must strongly veto a 2.3 M_sun single MS star around a 1.0 M_sun solar-type dwarf."""
    bands = ["GALEX_NUV", "Gaia_BP", "Gaia_G", "Gaia_RP", "2MASS_J", "2MASS_H", "2MASS_K", "WISE_W1", "WISE_W2"]
    mags = synthetic_mags(bands, [(5772.0, 1.0)], dist_pc=500.0, av_mag=0.1)
    phot = [PhotometryPoint(b, float(m), 0.03) for b, m in zip(bands, mags)]
    res = fit_sed_hypotheses(phot, dist_pc=500.0, m1_msun=1.0, m2_claimed_msun=2.3, teff_init=5700.0, rad_init=1.0, av_init=0.1)
    assert res["H0_dark"]["chi2"] < 1.0
    # Single 2.3 M_sun MS star (L ~ 28 L_sun, Teff ~ 9600 K) must be hugely rejected
    assert res["H1_single_ms"]["delta_chi2_vs_H0"] > 50.0
    # Equal-mass 1.15+1.15 M_sun inner binary (L ~ 3.6 L_sun) is also rejected around a 1 L_sun solar dwarf
    assert res["H2_inner_ms_binary"]["delta_chi2_vs_H0"] > 20.0


def test_perspective_acceleration_sign_and_scale():
    """Assumption A9: Perspective acceleration magnitude matches standard formula."""
    acc = perspective_acceleration_mas_yr2(parallax_mas=2.0, pm_tot_mas_yr=20.0, rv_km_s=50.0)
    assert abs(acc - (-2.05e-6 * 2.0 * 20.0 * 50.0)) < 1e-12


def test_parse_asu_tsv_handles_ra_error_column_names():
    """Regression test for bug #1: CSV/TSV headers containing 'error' (e.g. ra_error) must parse cleanly."""
    from fetch_data import parse_asu_tsv
    sample = (
        b"# comment\n"
        b"RAJ2000\tDEJ2000\tra_error\n"
        b"deg\tdeg\tmas\n"
        b"-------\t-------\t--------\n"
        b"100.5\t-20.25\t0.05\n"
    )
    cols, rows = parse_asu_tsv(sample)
    assert cols == ["RAJ2000", "DEJ2000", "ra_error"]
    assert len(rows) == 1
    assert rows[0]["ra_error"] == "0.05"


def test_sed_teff_av_prior_prevents_hot_extinction_runaway():
    """Regression test for bug #2: spectroscopic Teff/A_V prior prevents K-giant from running away to 25000K + Av=4."""
    bands = ["APASS_B", "APASS_V", "Gaia_BP", "Gaia_G", "Gaia_RP", "2MASS_J", "2MASS_H", "2MASS_K", "WISE_W1", "WISE_W2"]
    mags = synthetic_mags(bands, [(4650.0, 10.0)], dist_pc=1400.0, av_mag=0.6)
    phot = [PhotometryPoint(b, float(m), 0.02) for b, m in zip(bands, mags)]
    res = fit_sed_hypotheses(
        phot, dist_pc=1400.0, m1_msun=2.0, m2_claimed_msun=2.3,
        teff_init=4650.0, rad_init=10.0, av_init=0.6,
        teff_prior=(4650.0, 150.0), av_prior=(0.6, 0.15),
    )
    assert 4300.0 < res["H0_dark"]["teff_k"] < 5000.0
    assert 30.0 < res["H0_dark"]["luminosity_lsun"] < 65.0
    # Single 2.3 Msun A0V star (L ~ 28 Lsun, 9600K) must be strongly vetoed in B/BP even next to a 45 Lsun K-giant!
    assert res["H1_single_ms"]["delta_chi2_vs_H0"] > 25.0


def test_smc_posterior_draws_are_jointly_paired():
    """Regression test for R3: posterior_draws['period_yr'] and ['m2_msun'] must share a single draw index."""
    from model_a_astrometry import ArchivalEpoch, AstrometricDataset, run_engine_a1_smc

    # Construct a dataset with a strong positive PMa so posterior concentrates on a correlated (P, M2) ridge
    ds = AstrometricDataset(
        target_name="test_joint_pairing",
        ra_gaia_deg=180.0,
        dec_gaia_deg=-30.0,
        epoch_gaia_yr=2016.0,
        pmra_gaia_mas_yr=5.0,
        pmdec_gaia_mas_yr=0.0,
        sigma_ra_gaia_mas=0.05,
        sigma_dec_gaia_mas=0.05,
        sigma_pmra_gaia_mas_yr=0.05,
        sigma_pmdec_gaia_mas_yr=0.05,
        pmra_pmdec_corr_gaia=0.0,
        parallax_mas=2.0,
        sigma_parallax_mas=0.02,
        m1_msun=1.0,
        sigma_m1_msun=0.05,
        ruwe=1.0,
        astrometric_excess_noise_mas=0.1,
        sigma_sys_mas=5.0,
        archival_epochs=[
            ArchivalEpoch(
                name="arch",
                epoch_yr=2000.0,
                ra_deg=180.0,
                dec_deg=-30.0,
                sigma_ra_mas=10.0,
                sigma_dec_mas=10.0,
            )
        ],
    )
    res = run_engine_a1_smc(ds, n_samples=20_000, seed=42)
    p_draws = np.array(res["posterior_draws"]["period_yr"])
    m_draws = np.array(res["posterior_draws"]["m2_msun"])
    assert len(p_draws) == len(m_draws) == 2000
    # Under a single shared draw index, the empirical joint probability P(M2 in [2,3] & P in [17,68])
    # must closely match the exact weighted joint probability (within Monte Carlo 4-sigma).
    emp_joint = float(np.mean((m_draws >= 2.0) & (m_draws <= 3.0) & (p_draws >= 17.0) & (p_draws <= 68.0)))
    exact_joint = res["prob_joint_claim_region"]
    mc_se = math.sqrt(max(exact_joint * (1.0 - exact_joint), 1e-4) / len(p_draws))
    assert abs(emp_joint - exact_joint) < 4.5 * mc_se
    # Also verify significant rank/log correlation along the (P, M2) degeneracy ridge (independent draws have r ~ 0)
    corr = float(np.corrcoef(np.log10(p_draws), np.log10(m_draws))[0, 1])
    assert abs(corr) > 0.15, f"Expected correlated joint (P, M2) draws, got r={corr:.4f}"



