"""
Exact Keplerian photocenter astrometry, Gaia linear-fit forward operator,
spherical Proper-Motion Anomaly (PMa), and Kervella-style analytic sensitivity.
"""

from __future__ import annotations

import math
from typing import Dict, Tuple

import numpy as np

MAS_PER_DEG = 3_600_000.0
KM_S_PER_MAS_YR_MAS = 4.740470463533349  # AU/yr -> km/s


def solve_kepler(mean_anom: np.ndarray, ecc: np.ndarray | float, tol: float = 1e-12, max_iter: int = 30) -> np.ndarray:
    """
    Vectorized Newton-Raphson / Halley solver for Kepler's equation M = E - e sin(E).
    Guaranteed convergence for all e in [0, 0.995) and all M.
    """
    M = np.mod(np.asarray(mean_anom, dtype=np.float64), 2.0 * np.pi)
    e = np.asarray(ecc, dtype=np.float64)
    # Robust initial guess
    E = np.where(e > 0.8, np.pi, M + e * np.sin(M) + 0.5 * (e ** 2) * np.sin(2.0 * M))
    for _ in range(max_iter):
        f = E - e * np.sin(E) - M
        fp = 1.0 - e * np.cos(E)
        fpp = e * np.sin(E)
        # Halley step
        dE = -f / (fp - 0.5 * f * fpp / fp)
        E = E + dE
        if np.max(np.abs(dE)) < tol:
            break
    return E


def photocenter_semi_major_axis_mas(
    m1_msun: np.ndarray | float,
    m2_msun: np.ndarray | float,
    period_yr: np.ndarray | float,
    parallax_mas: np.ndarray | float,
    flux_ratio: np.ndarray | float = 0.0,
) -> np.ndarray:
    """
    Photocenter semi-major axis a_0 [mas] for a binary with primary M1,
    companion M2, orbital period P [yr], parallax varpi [mas], and
    flux ratio q_F = F2 / F1 (0 for a dark compact object).
    """
    m_tot = np.asarray(m1_msun, dtype=np.float64) + np.asarray(m2_msun, dtype=np.float64)
    a_au = (m_tot * (np.asarray(period_yr, dtype=np.float64) ** 2)) ** (1.0 / 3.0)
    q_m = np.asarray(m2_msun, dtype=np.float64) / m_tot
    q_f = np.asarray(flux_ratio, dtype=np.float64)
    dilution = q_m - (q_f / (1.0 + q_f))
    return np.asarray(parallax_mas, dtype=np.float64) * a_au * dilution


def photocenter_offset_mas(
    t_yr: np.ndarray,
    m1_msun: float | np.ndarray,
    m2_msun: float | np.ndarray,
    period_yr: float | np.ndarray,
    ecc: float | np.ndarray,
    inc_rad: float | np.ndarray,
    Omega_rad: float | np.ndarray,
    omega_rad: float | np.ndarray,
    m0_rad: float | np.ndarray,
    parallax_mas: float | np.ndarray,
    t_ref_yr: float = 2016.0,
    flux_ratio: float | np.ndarray = 0.0,
) -> Tuple[np.ndarray, np.ndarray]:
    """
    Compute photocenter reflex offset (dx_east [mas], dy_north [mas]) at epoch(s) t_yr.
    Uses standard Thiele-Innes constants (A, B, F, G) where:
      dx (East, +RA*)  = B * X + G * Y
      dy (North, +Dec) = A * X + F * Y
      X = cos(E) - e,  Y = sqrt(1 - e^2) * sin(E)
    Supports broadcasting: e.g. t_yr shape (T,) and orbital params shape (N, 1) -> (N, T).
    """
    a0 = photocenter_semi_major_axis_mas(m1_msun, m2_msun, period_yr, parallax_mas, flux_ratio)
    cO, sO = np.cos(Omega_rad), np.sin(Omega_rad)
    co, so = np.cos(omega_rad), np.sin(omega_rad)
    ci = np.cos(inc_rad)

    A = a0 * (co * cO - so * sO * ci)
    B = a0 * (co * sO + so * cO * ci)
    F = a0 * (-so * cO - co * sO * ci)
    G = a0 * (-so * sO + co * cO * ci)

    M = m0_rad + (2.0 * np.pi / period_yr) * (t_yr - t_ref_yr)
    E = solve_kepler(M, ecc)
    X = np.cos(E) - ecc
    Y = np.sqrt(np.maximum(0.0, 1.0 - ecc ** 2)) * np.sin(E)

    dx_east = B * X + G * Y
    dy_north = A * X + F * Y
    return dx_east, dy_north


def gaia_linear_fit_observables(
    m1_msun: np.ndarray,
    m2_msun: np.ndarray,
    period_yr: np.ndarray,
    ecc: np.ndarray,
    inc_rad: np.ndarray,
    Omega_rad: np.ndarray,
    omega_rad: np.ndarray,
    m0_rad: np.ndarray,
    parallax_mas: float,
    t_start: float = 2014.56,
    t_end: float = 2017.40,
    t_ref: float = 2016.0,
    n_samples: int = 35,
    flux_ratio: float | np.ndarray = 0.0,
) -> Dict[str, np.ndarray]:
    """
    Simulate Gaia's linear 5-parameter astrometric fit over [t_start, t_end]
    for a batch of N orbits (shape (N,)).

    Returns dict with shape (N,):
      - pos_x_mas, pos_y_mas: linear-fit photocenter position at t_ref
      - pm_x_mas_yr, pm_y_mas_yr: linear-fit photocenter proper motion (orbital component)
      - resid_rms_mas: 1D-equivalent along-scan astrometric residual RMS from orbital curvature
    """
    t_grid = np.linspace(t_start, t_end, n_samples)[None, :]  # (1, T)
    dt = t_grid - t_ref  # (1, T)

    dx, dy = photocenter_offset_mas(
        t_grid,
        m1_msun[:, None],
        m2_msun[:, None],
        period_yr[:, None],
        ecc[:, None],
        inc_rad[:, None],
        Omega_rad[:, None],
        omega_rad[:, None],
        m0_rad[:, None],
        parallax_mas,
        t_ref_yr=t_ref,
        flux_ratio=flux_ratio if np.ndim(flux_ratio) == 0 else np.asarray(flux_ratio)[:, None],
    )

    # Exact OLS linear fit: y(t) = c0 + c1 * (t - t_ref)
    t_mean = np.mean(dt, axis=1, keepdims=True)
    dt_c = dt - t_mean
    denom = np.sum(dt_c ** 2, axis=1)  # scalar-like (1,)

    mx = np.mean(dx, axis=1, keepdims=True)
    my = np.mean(dy, axis=1, keepdims=True)

    pm_x = np.sum(dt_c * (dx - mx), axis=1) / denom
    pm_y = np.sum(dt_c * (dy - my), axis=1) / denom

    pos_x = mx[:, 0] - pm_x * t_mean[0, 0]
    pos_y = my[:, 0] - pm_y * t_mean[0, 0]

    fit_x = pos_x[:, None] + pm_x[:, None] * dt
    fit_y = pos_y[:, None] + pm_y[:, None] * dt

    # 1D along-scan RMS (average of x and y variance = 0.5 * (var_x + var_y))
    resid_var = 0.5 * (np.mean((dx - fit_x) ** 2, axis=1) + np.mean((dy - fit_y) ** 2, axis=1))
    resid_rms = np.sqrt(np.maximum(0.0, resid_var))

    return {
        "pos_x_mas": pos_x,
        "pos_y_mas": pos_y,
        "pm_x_mas_yr": pm_x,
        "pm_y_mas_yr": pm_y,
        "resid_rms_mas": resid_rms,
    }


def compute_spherical_pma(
    ra_arch_deg: float,
    dec_arch_deg: float,
    epoch_arch_yr: float,
    sigma_ra_arch_mas: float,
    sigma_dec_arch_mas: float,
    ra_gaia_deg: float,
    dec_gaia_deg: float,
    epoch_gaia_yr: float,
    pmra_gaia_mas_yr: float,
    pmdec_gaia_mas_yr: float,
    sigma_ra_gaia_mas: float,
    sigma_dec_gaia_mas: float,
    sigma_pmra_gaia_mas_yr: float,
    sigma_pmdec_gaia_mas_yr: float,
    pmra_pmdec_corr_gaia: float = 0.0,
    sigma_sys_mas: float = 10.0,
) -> Dict[str, float]:
    """
    Exact spherical tangent-plane long-baseline proper motion and Proper Motion Anomaly (PMa).
    """
    dt = epoch_gaia_yr - epoch_arch_yr
    if dt <= 0:
        raise ValueError(f"Non-positive baseline dt={dt}")

    dec_mean_rad = math.radians(0.5 * (dec_gaia_deg + dec_arch_deg))
    dra_deg = (ra_gaia_deg - ra_arch_deg + 180.0) % 360.0 - 180.0
    ddec_deg = dec_gaia_deg - dec_arch_deg

    dx_mas = dra_deg * math.cos(dec_mean_rad) * MAS_PER_DEG
    dy_mas = ddec_deg * MAS_PER_DEG

    pmra_long = dx_mas / dt
    pmdec_long = dy_mas / dt

    # Propagate positional errors + systematic reference-frame floor
    var_pmra_long = (sigma_ra_arch_mas ** 2 + sigma_ra_gaia_mas ** 2 + sigma_sys_mas ** 2) / (dt ** 2)
    var_pmdec_long = (sigma_dec_arch_mas ** 2 + sigma_dec_gaia_mas ** 2 + sigma_sys_mas ** 2) / (dt ** 2)

    d_pmra = pmra_gaia_mas_yr - pmra_long
    d_pmdec = pmdec_gaia_mas_yr - pmdec_long

    # Full 2x2 covariance of Delta mu = mu_Gaia - mu_long
    cov_xx = var_pmra_long + sigma_pmra_gaia_mas_yr ** 2
    cov_yy = var_pmdec_long + sigma_pmdec_gaia_mas_yr ** 2
    cov_xy = pmra_pmdec_corr_gaia * sigma_pmra_gaia_mas_yr * sigma_pmdec_gaia_mas_yr

    cov = np.array([[cov_xx, cov_xy], [cov_xy, cov_yy]], dtype=np.float64)
    vec = np.array([d_pmra, d_pmdec], dtype=np.float64)
    chi2 = float(vec @ np.linalg.solve(cov, vec))
    snr = math.sqrt(max(0.0, chi2))
    # 2-DOF chi2 p-value: exp(-chi2 / 2)
    p_value = math.exp(-0.5 * chi2)

    return {
        "dt_yr": dt,
        "pmra_long_mas_yr": pmra_long,
        "pmdec_long_mas_yr": pmdec_long,
        "sigma_pmra_long_mas_yr": math.sqrt(var_pmra_long),
        "sigma_pmdec_long_mas_yr": math.sqrt(var_pmdec_long),
        "d_pmra_mas_yr": d_pmra,
        "d_pmdec_mas_yr": d_pmdec,
        "d_pm_tot_mas_yr": math.hypot(d_pmra, d_pmdec),
        "sigma_d_pmra_mas_yr": math.sqrt(cov_xx),
        "sigma_d_pmdec_mas_yr": math.sqrt(cov_yy),
        "chi2_pma": chi2,
        "snr_pma": snr,
        "p_value_pma": p_value,
        "sigma_sys_mas": sigma_sys_mas,
    }


def kervella_analytic_mass_curve(
    period_yr: np.ndarray,
    delta_v_km_s: float,
    m1_msun: float,
    dt_gaia_yr: float = 2.84,
    dt_baseline_yr: float = 16.0,
) -> np.ndarray:
    """
    Kervella et al. (2019, A&A 623, A72) analytic circular-orbit PMa sensitivity curve:
    solves for companion mass M2(P) [M_sun] that produces an average projected
    tangential velocity anomaly delta_v_km_s, accounting for:
      - Gaia window smearing gamma(P, dt_gaia) = sinc(dt_gaia / P)
      - Long-baseline subtraction factor zeta(P, dt_baseline) = |1 - sinc(dt_baseline / P)|
      - Mean inclination/phase projection factor eta = 0.87 (Kervella et al. 2019)
    Returns M2 [M_sun] for each period in period_yr.
    """
    P = np.asarray(period_yr, dtype=np.float64)
    # Time-smearing window function (np.sinc(x) = sin(pi x)/(pi x))
    gamma_g = np.abs(np.sinc(dt_gaia_yr / P))
    # Long-baseline subtraction reduces sensitivity for P >> dt_baseline
    # For a circular orbit of angular freq w = 2 pi / P,
    # RMS |v_inst - (x(t2)-x(t1))/(t2-t1)| / v_orb = sqrt(1 + sinc^2(dt/P) - 2 sinc(dt/P) cos(pi dt/P))
    # More simply, exact RMS of (v_G - v_long) / v_orb over orbital phase:
    u_g = np.pi * dt_gaia_yr / P
    u_b = np.pi * dt_baseline_yr / P
    # v_G(phi) = v_orb * (sin(u_g)/u_g) * cos(phi)
    # v_long(phi) = v_orb * (sin(u_b)/u_b) * cos(phi - u_b)
    # Difference amplitude squared = g^2 + b^2 - 2*g*b*cos(u_b)
    g = np.sinc(dt_gaia_yr / P)
    b = np.sinc(dt_baseline_yr / P)
    window = np.sqrt(np.maximum(1e-10, g ** 2 + b ** 2 - 2.0 * g * b * np.cos(u_b)))
    eta = 0.87  # isotropic inclination + phase projection factor

    # Circular orbital speed of primary:
    # v1 = 29.7847 * (M2 / (M1 + M2)^(2/3)) * P^(-1/3) [km/s]
    # Solve: 29.7847 * eta * window * M2 / (M1 + M2)^(2/3) * P^(-1/3) = delta_v_km_s
    # Fixed-point / Newton iteration in M2
    rhs = (delta_v_km_s * (P ** (1.0 / 3.0))) / (29.7846918 * eta * window)
    m2 = np.maximum(0.01, rhs * (m1_msun ** (2.0 / 3.0)))
    for _ in range(30):
        f = m2 / ((m1_msun + m2) ** (2.0 / 3.0)) - rhs
        fp = (m1_msun + m2 / 3.0) / ((m1_msun + m2) ** (5.0 / 3.0))
        m2 = np.maximum(1e-4, m2 - f / fp)
    return m2


def perspective_acceleration_mas_yr2(parallax_mas: float, pm_tot_mas_yr: float, rv_km_s: float) -> float:
    """
    Secular perspective acceleration: d(mu)/dt = -2.05e-6 * varpi [mas] * mu [mas/yr] * rv [km/s] [mas/yr^2].
    """
    return -2.05e-6 * parallax_mas * pm_tot_mas_yr * rv_km_s
