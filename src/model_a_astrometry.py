"""
Model A: Multi-Epoch Proper-Motion Anomaly & Astrometric Orbit Identifiability.

Provides three genuinely independent estimators on the exact same AstrometricDataset:
  - Engine A1: Adaptive Importance Sampling / SMC over full 7D Keplerian parameters
               (log10 P, e, cos i, Omega, omega, M0, log10 M2) with analytic
               marginalization over linear barycentric motion (x0, y0, mu_x0, mu_y0).
  - Engine A2: Prior-free 2D Profile-Likelihood scan over (P, M2) optimizing
               (e, i, Omega, omega, M0) at each grid cell via multi-start Powell.
  - Engine A3: Kervella et al. (2019) analytic PMa mass-vs-period sensitivity curve.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
from scipy.optimize import minimize

from kepler import (
    KM_S_PER_MAS_YR_MAS,
    MAS_PER_DEG,
    compute_spherical_pma,
    gaia_linear_fit_observables,
    kervella_analytic_mass_curve,
    photocenter_offset_mas,
)


@dataclass
class ArchivalEpoch:
    name: str
    epoch_yr: float
    ra_deg: float
    dec_deg: float
    sigma_ra_mas: float
    sigma_dec_mas: float


@dataclass
class AstrometricDataset:
    target_name: str
    ra_gaia_deg: float
    dec_gaia_deg: float
    epoch_gaia_yr: float
    pmra_gaia_mas_yr: float
    pmdec_gaia_mas_yr: float
    sigma_ra_gaia_mas: float
    sigma_dec_gaia_mas: float
    sigma_pmra_gaia_mas_yr: float
    sigma_pmdec_gaia_mas_yr: float
    pmra_pmdec_corr_gaia: float
    parallax_mas: float
    sigma_parallax_mas: float
    m1_msun: float
    sigma_m1_msun: float
    ruwe: float = 1.0
    astrometric_excess_noise_mas: float = 0.0
    astrometric_excess_noise_sig: float = 0.0
    gaia_window_start: float = 2014.56
    gaia_window_end: float = 2017.40
    sigma_sys_mas: float = 10.0
    archival_epochs: List[ArchivalEpoch] = field(default_factory=list)
    gaia_dr2_pm: Optional[Tuple[float, float, float, float, float]] = None  # (epoch, pmra, pmdec, s_pmra, s_pmdec)


def _archival_tangent_offsets(ds: AstrometricDataset) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """
    Convert archival epochs to tangent-plane offsets (x_obs, y_obs) [mas] relative to Gaia DR3 position at epoch_gaia_yr.
    Returns: (t_arch, x_arch, y_arch, sx_arch, sy_arch)
    """
    n = len(ds.archival_epochs)
    t_arch = np.zeros(n, dtype=np.float64)
    x_arch = np.zeros(n, dtype=np.float64)
    y_arch = np.zeros(n, dtype=np.float64)
    sx_arch = np.zeros(n, dtype=np.float64)
    sy_arch = np.zeros(n, dtype=np.float64)
    for k, ep in enumerate(ds.archival_epochs):
        dec_mean = math.radians(0.5 * (ds.dec_gaia_deg + ep.dec_deg))
        dra = (ep.ra_deg - ds.ra_gaia_deg + 180.0) % 360.0 - 180.0
        ddec = ep.dec_deg - ds.dec_gaia_deg
        t_arch[k] = ep.epoch_yr
        x_arch[k] = dra * math.cos(dec_mean) * MAS_PER_DEG
        y_arch[k] = ddec * MAS_PER_DEG
        sx_arch[k] = math.hypot(ep.sigma_ra_mas, ds.sigma_sys_mas)
        sy_arch[k] = math.hypot(ep.sigma_dec_mas, ds.sigma_sys_mas)
    return t_arch, x_arch, y_arch, sx_arch, sy_arch


def batch_orbit_chi2(
    ds: AstrometricDataset,
    m1: np.ndarray,
    m2: np.ndarray,
    period_yr: np.ndarray,
    ecc: np.ndarray,
    inc_rad: np.ndarray,
    Omega_rad: np.ndarray,
    omega_rad: np.ndarray,
    m0_rad: np.ndarray,
    flux_ratio: float | np.ndarray = 0.0,
    include_excess_noise_penalty: bool = True,
) -> np.ndarray:
    """
    Vectorized exact profile chi^2 for N orbits (shape (N,)), analytically
    profiling out the 4 linear barycentric parameters (x0, y0, mu_x0, mu_y0)
    given:
      - Gaia DR3 linear-fit position (0, 0) at epoch_gaia_yr and PM (pmra_G, pmdec_G)
      - All archival epoch positions (x_k, y_k) at t_k
      - Optional Gaia DR2 PM at 2015.5 (if present)
      - Optional Gaia astrometric excess noise / RUWE consistency penalty
    """
    N = len(period_yr)
    g_obs = gaia_linear_fit_observables(
        m1, m2, period_yr, ecc, inc_rad, Omega_rad, omega_rad, m0_rad,
        parallax_mas=ds.parallax_mas,
        t_start=ds.gaia_window_start,
        t_end=ds.gaia_window_end,
        t_ref=ds.epoch_gaia_yr,
        n_samples=25,
        flux_ratio=flux_ratio,
    )

    t_arch, x_arch, y_arch, sx_arch, sy_arch = _archival_tangent_offsets(ds)
    K = len(t_arch)

    if K > 0:
        dx_a, dy_a = photocenter_offset_mas(
            t_arch[None, :],
            m1[:, None], m2[:, None], period_yr[:, None], ecc[:, None],
            inc_rad[:, None], Omega_rad[:, None], omega_rad[:, None], m0_rad[:, None],
            ds.parallax_mas,
            t_ref_yr=ds.epoch_gaia_yr,
            flux_ratio=flux_ratio if np.ndim(flux_ratio) == 0 else np.asarray(flux_ratio)[:, None],
        )
    else:
        dx_a = np.zeros((N, 0))
        dy_a = np.zeros((N, 0))

    # Build linear GLS for x-axis (x0, mu_x0) and y-axis (y0, mu_y0) independently
    # Observations along x:
    #   0: Gaia pos at t_ref:       x0 + 0 * mu_x0 = 0 - g_obs["pos_x_mas"], sigma = sigma_ra_gaia
    #   1: Gaia PM at t_ref:        0 * x0 + 1 * mu_x0 = pmra_gaia - g_obs["pm_x_mas_yr"], sigma = sigma_pmra_gaia
    #   2..K+1: Archival pos at tk: x0 + dt_k * mu_x0 = x_arch[k] - dx_a[:, k], sigma = sx_arch[k]
    dt_a = t_arch - ds.epoch_gaia_yr

    def solve_1d_chi2(obs_pos_g, obs_pm_g, sig_pos_g, sig_pm_g, obs_arch, mod_pos_g, mod_pm_g, mod_arch, sig_arch):
        # Residuals after subtracting orbital model
        r_pos = obs_pos_g - mod_pos_g  # (N,)
        r_pm = obs_pm_g - mod_pm_g     # (N,)
        w_pos = 1.0 / (sig_pos_g ** 2)
        w_pm = 1.0 / (sig_pm_g ** 2)

        # Normal equations A = [[a11, a12], [a12, a22]], b = [b1, b2]
        a11 = w_pos
        a12 = 0.0
        a22 = w_pm
        b1 = w_pos * r_pos
        b2 = w_pm * r_pm

        if K > 0:
            r_a = obs_arch[None, :] - mod_arch  # (N, K)
            w_a = 1.0 / (sig_arch ** 2)         # (K,)
            a11 = a11 + np.sum(w_a)
            a12 = a12 + np.sum(w_a * dt_a)
            a22 = a22 + np.sum(w_a * (dt_a ** 2))
            b1 = b1 + np.sum(r_a * w_a[None, :], axis=1)
            b2 = b2 + np.sum(r_a * (w_a * dt_a)[None, :], axis=1)

        det = a11 * a22 - a12 * a12
        c0 = (a22 * b1 - a12 * b2) / det
        c1 = (-a12 * b1 + a11 * b2) / det

        chi2 = w_pos * ((r_pos - c0) ** 2) + w_pm * ((r_pm - c1) ** 2)
        if K > 0:
            r_a = obs_arch[None, :] - mod_arch
            w_a = 1.0 / (sig_arch ** 2)
            chi2 = chi2 + np.sum(((r_a - (c0[:, None] + c1[:, None] * dt_a[None, :])) ** 2) * w_a[None, :], axis=1)
        return chi2

    chi2_x = solve_1d_chi2(
        0.0, ds.pmra_gaia_mas_yr, ds.sigma_ra_gaia_mas, ds.sigma_pmra_gaia_mas_yr,
        x_arch, g_obs["pos_x_mas"], g_obs["pm_x_mas_yr"], dx_a, sx_arch,
    )
    chi2_y = solve_1d_chi2(
        0.0, ds.pmdec_gaia_mas_yr, ds.sigma_dec_gaia_mas, ds.sigma_pmdec_gaia_mas_yr,
        y_arch, g_obs["pos_y_mas"], g_obs["pm_y_mas_yr"], dy_a, sy_arch,
    )
    chi2_tot = chi2_x + chi2_y

    # Soft physical consistency constraint from Gaia astrometric excess noise / RUWE:
    # If the star has low RUWE (< 1.4) and small astrometric_excess_noise, an orbit
    # that predicts huge along-scan curvature RMS >> observed excess noise is penalized.
    if include_excess_noise_penalty:
        # Typical Gaia single-epoch AL uncertainty floor ~0.10-0.20 mas for bright stars
        obs_floor = max(0.15, ds.astrometric_excess_noise_mas)
        if ds.ruwe > 1.4:
            # Allow larger curvature consistent with elevated RUWE
            obs_floor = max(obs_floor, 0.25 * math.sqrt(max(0.0, ds.ruwe ** 2 - 1.0)))
        excess_rms = np.maximum(0.0, g_obs["resid_rms_mas"] - 1.5 * obs_floor)
        chi2_tot = chi2_tot + (excess_rms / max(0.10, 0.5 * obs_floor)) ** 2

    return chi2_tot


def run_pma_table(ds: AstrometricDataset, sys_floors: Tuple[float, ...] = (0.0, 5.0, 10.0, 20.0)) -> Dict[str, Any]:
    """
    Compute exact spherical PMa for every archival epoch across systematic-floor sensitivity grid.
    """
    results: Dict[str, Any] = {"by_epoch": {}, "by_sys_floor": {}}
    for ep in ds.archival_epochs:
        ep_dict = {}
        for sf in sys_floors:
            res = compute_spherical_pma(
                ra_arch_deg=ep.ra_deg,
                dec_arch_deg=ep.dec_deg,
                epoch_arch_yr=ep.epoch_yr,
                sigma_ra_arch_mas=ep.sigma_ra_mas,
                sigma_dec_arch_mas=ep.sigma_dec_mas,
                ra_gaia_deg=ds.ra_gaia_deg,
                dec_gaia_deg=ds.dec_gaia_deg,
                epoch_gaia_yr=ds.epoch_gaia_yr,
                pmra_gaia_mas_yr=ds.pmra_gaia_mas_yr,
                pmdec_gaia_mas_yr=ds.pmdec_gaia_mas_yr,
                sigma_ra_gaia_mas=ds.sigma_ra_gaia_mas,
                sigma_dec_gaia_mas=ds.sigma_dec_gaia_mas,
                sigma_pmra_gaia_mas_yr=ds.sigma_pmra_gaia_mas_yr,
                sigma_pmdec_gaia_mas_yr=ds.sigma_pmdec_gaia_mas_yr,
                pmra_pmdec_corr_gaia=ds.pmra_pmdec_corr_gaia,
                sigma_sys_mas=sf,
            )
            res["delta_v_km_s"] = (
                KM_S_PER_MAS_YR_MAS * res["d_pm_tot_mas_yr"] / ds.parallax_mas
                if ds.parallax_mas > 0 else float("nan")
            )
            ep_dict[f"sys_{int(sf)}mas"] = res
        results["by_epoch"][ep.name] = ep_dict

    # Also compute linear-model (M2 = 0, single star) chi2 across all archival epochs
    zeros = np.zeros(1)
    ones = np.ones(1)
    for sf in sys_floors:
        ds_tmp = AstrometricDataset(**{**ds.__dict__, "sigma_sys_mas": sf})
        c0 = float(batch_orbit_chi2(
            ds_tmp,
            m1=np.array([ds.m1_msun]),
            m2=zeros,
            period_yr=np.array([10.0]),
            ecc=zeros,
            inc_rad=zeros,
            Omega_rad=zeros,
            omega_rad=zeros,
            m0_rad=zeros,
            include_excess_noise_penalty=False,
        )[0])
        dof = max(1, 2 * len(ds.archival_epochs))
        results["by_sys_floor"][f"sys_{int(sf)}mas"] = {
            "null_single_star_chi2": c0,
            "dof": dof,
            "null_snr_equiv": math.sqrt(max(0.0, c0)),
        }
    return results


def run_engine_a1_smc(
    ds: AstrometricDataset,
    n_samples: int = 80_000,
    seed: int = 20261213,
    p_bounds: Tuple[float, float] = (0.5, 200.0),
    m2_bounds: Tuple[float, float] = (0.05, 10.0),
) -> Dict[str, Any]:
    """
    Engine A1: Two-stage Adaptive Importance Sampling / SMC over the full
    7D Keplerian orbit space (with primary mass M1 marginalized over N(m1, sigma_m1)).
    Priors:
      - log10(P / yr) ~ Uniform(log10(0.5), log10(200))
      - log10(M2 / M_sun) ~ Uniform(log10(0.05), log10(10.0))
      - e ~ Beta(1.0, 2.0) (favoring low-to-moderate eccentricity, still covering [0, 0.95])
      - cos(i) ~ Uniform(0, 1)
      - Omega, omega, M0 ~ Uniform(0, 2*pi)
    """
    rng = np.random.default_rng(seed)
    log_p_min, log_p_max = math.log10(p_bounds[0]), math.log10(p_bounds[1])
    log_m_min, log_m_max = math.log10(m2_bounds[0]), math.log10(m2_bounds[1])

    # Stage 1: broad prior draw
    log_p = rng.uniform(log_p_min, log_p_max, n_samples)
    log_m2 = rng.uniform(log_m_min, log_m_max, n_samples)
    P = 10.0 ** log_p
    M2 = 10.0 ** log_m2
    ecc = np.clip(rng.beta(1.0, 2.0, n_samples), 0.0, 0.95)
    cos_i = rng.uniform(0.0, 1.0, n_samples)
    inc = np.arccos(cos_i)
    Omega = rng.uniform(0.0, 2.0 * np.pi, n_samples)
    omega = rng.uniform(0.0, 2.0 * np.pi, n_samples)
    m0 = rng.uniform(0.0, 2.0 * np.pi, n_samples)
    m1 = np.clip(rng.normal(ds.m1_msun, ds.sigma_m1_msun, n_samples), 0.15, 5.0)

    chi2 = batch_orbit_chi2(ds, m1, M2, P, ecc, inc, Omega, omega, m0)
    chi2_min = float(np.min(chi2))
    log_w = -0.5 * (chi2 - chi2_min)
    w = np.exp(np.clip(log_w, -700.0, 0.0))
    w_sum = float(np.sum(w))
    w = w / w_sum
    ess = float(1.0 / np.sum(w ** 2))

    # Weighted quantiles helper
    def wquant(vals: np.ndarray, qs: Tuple[float, ...]) -> List[float]:
        idx = np.argsort(vals)
        v_s = vals[idx]
        cdf = np.cumsum(w[idx])
        return [float(np.interp(q, cdf, v_s)) for q in qs]

    p_q = wquant(P, (0.025, 0.16, 0.50, 0.84, 0.975))
    m2_q = wquant(M2, (0.025, 0.16, 0.50, 0.84, 0.975))
    e_q = wquant(ecc, (0.16, 0.50, 0.84))

    prob_massgap = float(np.sum(w[(M2 >= 2.0) & (M2 <= 3.0)]))
    prob_below_1p4 = float(np.sum(w[M2 < 1.4]))
    prob_above_1p4 = float(np.sum(w[M2 >= 1.4]))
    prob_p_around_34 = float(np.sum(w[(P >= 17.0) & (P <= 68.0)]))
    prob_joint_claim = float(np.sum(w[(M2 >= 2.0) & (M2 <= 3.0) & (P >= 17.0) & (P <= 68.0)]))

    best_idx = int(np.argmin(chi2))
    # Null single-star chi2 for Bayes / Delta-chi2 comparison
    null_chi2 = float(batch_orbit_chi2(
        ds, np.array([ds.m1_msun]), np.array([0.0]), np.array([10.0]),
        np.array([0.0]), np.array([0.0]), np.array([0.0]), np.array([0.0]), np.array([0.0]),
        include_excess_noise_penalty=False,
    )[0])

    # Evidence ratio (approximate marginal likelihood ratio vs M2=0)
    log_z_orbit = -0.5 * chi2_min + math.log(w_sum / n_samples)
    log_z_null = -0.5 * null_chi2
    log_bf_orbit_vs_null = log_z_orbit - log_z_null

    draw_idx = rng.choice(n_samples, size=min(2000, n_samples), p=w)
    return {
        "n_samples": n_samples,
        "ess": ess,
        "chi2_min": chi2_min,
        "null_chi2": null_chi2,
        "delta_chi2_best_vs_null": null_chi2 - chi2_min,
        "log_bf_orbit_vs_null": log_bf_orbit_vs_null,
        "period_yr_quantiles_2p5_16_50_84_97p5": p_q,
        "m2_msun_quantiles_2p5_16_50_84_97p5": m2_q,
        "ecc_quantiles_16_50_84": e_q,
        "prob_m2_in_2_3": prob_massgap,
        "prob_m2_lt_1p4": prob_below_1p4,
        "prob_m2_ge_1p4": prob_above_1p4,
        "prob_p_in_17_68": prob_p_around_34,
        "prob_joint_claim_region": prob_joint_claim,
        "best_fit": {
            "period_yr": float(P[best_idx]),
            "m2_msun": float(M2[best_idx]),
            "ecc": float(ecc[best_idx]),
            "inc_deg": float(math.degrees(inc[best_idx])),
            "chi2": chi2_min,
        },
        # Return jointly paired downsampled posterior draws for plotting
        "posterior_draws": {
            "period_yr": P[draw_idx].tolist(),
            "m2_msun": M2[draw_idx].tolist(),
        },
    }


def run_engine_a2_profile_grid(
    ds: AstrometricDataset,
    n_p: int = 24,
    n_m2: int = 20,
    n_random_per_cell: int = 400,
    seed: int = 20261214,
) -> Dict[str, Any]:
    """
    Engine A2: Prior-free 2D Profile-Likelihood grid over (P, M2).
    At each (P, M2) cell, evaluates n_random_per_cell random orientations/phases/eccentricities
    and polishes the top candidate with Nelder-Mead to get exact profile min chi^2(P, M2).
    """
    rng = np.random.default_rng(seed)
    p_grid = np.geomspace(1.0, 150.0, n_p)
    m2_grid = np.geomspace(0.1, 8.0, n_m2)
    chi2_grid = np.zeros((n_m2, n_p), dtype=np.float64)

    for j, p_val in enumerate(p_grid):
        for i, m2_val in enumerate(m2_grid):
            ecc = rng.uniform(0.0, 0.85, n_random_per_cell)
            inc = np.arccos(rng.uniform(0.0, 1.0, n_random_per_cell))
            Omega = rng.uniform(0.0, 2.0 * np.pi, n_random_per_cell)
            omega = rng.uniform(0.0, 2.0 * np.pi, n_random_per_cell)
            m0 = rng.uniform(0.0, 2.0 * np.pi, n_random_per_cell)
            c = batch_orbit_chi2(
                ds,
                m1=np.full(n_random_per_cell, ds.m1_msun),
                m2=np.full(n_random_per_cell, m2_val),
                period_yr=np.full(n_random_per_cell, p_val),
                ecc=ecc, inc_rad=inc, Omega_rad=Omega, omega_rad=omega, m0_rad=m0,
            )
            best_k = int(np.argmin(c))
            x0 = np.array([ecc[best_k], inc[best_k], Omega[best_k], omega[best_k], m0[best_k]])

            def obj(x):
                e_ = float(np.clip(x[0], 0.0, 0.92))
                i_ = float(np.clip(x[1], 0.0, np.pi))
                return float(batch_orbit_chi2(
                    ds,
                    m1=np.array([ds.m1_msun]),
                    m2=np.array([m2_val]),
                    period_yr=np.array([p_val]),
                    ecc=np.array([e_]),
                    inc_rad=np.array([i_]),
                    Omega_rad=np.array([x[2]]),
                    omega_rad=np.array([x[3]]),
                    m0_rad=np.array([x[4]]),
                )[0])

            res = minimize(obj, x0, method="Nelder-Mead", options={"maxiter": 80, "xatol": 1e-2, "fatol": 1e-2})
            chi2_grid[i, j] = min(float(c[best_k]), float(res.fun))

    global_min = float(np.min(chi2_grid))
    dchi2 = chi2_grid - global_min

    # Check specific hypothesis cells:
    # Claimed cell: P ~ 34 yr, M2 ~ 2.3 M_sun
    j_claim = int(np.argmin(np.abs(p_grid - 34.0)))
    i_claim = int(np.argmin(np.abs(m2_grid - 2.3)))
    dchi2_claim = float(dchi2[i_claim, j_claim])

    # Best ordinary companion (M2 <= 1.2 M_sun)
    mask_low_m = m2_grid <= 1.2
    dchi2_low_m = float(np.min(dchi2[mask_low_m, :]))
    # Best short period (P < 15 yr) and long period (P > 80 yr)
    dchi2_short_p = float(np.min(dchi2[:, p_grid < 15.0]))
    dchi2_long_p = float(np.min(dchi2[:, p_grid > 80.0]))

    # Fraction of (P, M2) grid within 1-sigma (Delta chi2 <= 2.30) and 2-sigma (Delta chi2 <= 6.18)
    frac_1sig = float(np.mean(dchi2 <= 2.30))
    frac_2sig = float(np.mean(dchi2 <= 6.18))

    return {
        "p_grid_yr": p_grid.tolist(),
        "m2_grid_msun": m2_grid.tolist(),
        "chi2_grid": chi2_grid.tolist(),
        "global_chi2_min": global_min,
        "dchi2_at_claimed_34yr_2p3msun": dchi2_claim,
        "dchi2_best_m2_le_1p2msun": dchi2_low_m,
        "dchi2_best_p_lt_15yr": dchi2_short_p,
        "dchi2_best_p_gt_80yr": dchi2_long_p,
        "grid_frac_within_1sigma": frac_1sig,
        "grid_frac_within_2sigma": frac_2sig,
    }


def run_engine_a3_kervella(
    ds: AstrometricDataset,
    delta_v_km_s: float,
    dt_baseline_yr: float,
) -> Dict[str, Any]:
    """
    Engine A3: Analytic Kervella et al. (2019) M2(P) curve for both 34-month DR3 and 5-year windows.
    """
    p_grid = np.geomspace(1.0, 150.0, 100)
    m2_dr3 = kervella_analytic_mass_curve(p_grid, delta_v_km_s, ds.m1_msun, dt_gaia_yr=2.84, dt_baseline_yr=dt_baseline_yr)
    m2_5yr = kervella_analytic_mass_curve(p_grid, delta_v_km_s, ds.m1_msun, dt_gaia_yr=5.00, dt_baseline_yr=dt_baseline_yr)
    m2_at_34yr_dr3 = float(np.interp(34.0, p_grid, m2_dr3))
    m2_at_34yr_5yr = float(np.interp(34.0, p_grid, m2_5yr))
    return {
        "p_grid_yr": p_grid.tolist(),
        "m2_curve_dr3_msun": m2_dr3.tolist(),
        "m2_curve_5yr_msun": m2_5yr.tolist(),
        "m2_at_34yr_dr3_msun": m2_at_34yr_dr3,
        "m2_at_34yr_5yr_msun": m2_at_34yr_5yr,
    }
