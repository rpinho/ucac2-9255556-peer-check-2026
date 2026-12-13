"""
Model B: Luminous-Companion / Inner-Binary Triple / Background-Blend SED Veto.

Fits multi-band photometry (GALEX FUV/NUV, Gaia G/BP/RP, APASS/PS1/SkyMapper,
2MASS J/H/Ks, AllWISE W1-W4) + Gaia parallax using calibrated Pecaut & Mamajek (2013)
main-sequence stellar parameters and Planck + empirical bolometric-corrected
photospheric SEDs with Fitzpatrick/CCM extinction (R_V = 3.1).

Compares:
  H0: Single primary star (T_eff1, R1, A_V) + dark compact companion (F2 = 0)
  H1: Primary star + single MS companion of mass M2
  H2: Primary star + equal-mass close inner MS+MS binary (M2/2 + M2/2)
And computes photocenter dilution factor delta(q_M, q_F) for both H1 and H2.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
from scipy.optimize import minimize

# Physical constants (CGS)
H_PLANCK = 6.62607015e-27
C_LIGHT = 2.99792458e10
K_BOLTZ = 1.380649e-16
R_SUN_CM = 6.957e10
PC_CM = 3.085677581491367e18

# Bandpass definitions: (lambda_eff_um, zero_point_f_lambda_erg_s_cm2_A, A_lambda / A_V for R_V=3.1)
# Zero points calibrated to Vega (2MASS/AllWISE/Gaia) or AB (GALEX/PS1/SkyMapper) converted to f_lambda [erg/s/cm2/A]
BANDS: Dict[str, Tuple[float, float, float]] = {
    "GALEX_FUV": (0.1539, 4.62e-8, 2.65),     # AB zpt: 3631 Jy * c / lambda^2
    "GALEX_NUV": (0.2316, 2.04e-8, 2.75),     # AB
    "APASS_B":   (0.4361, 6.32e-9, 1.324),    # Vega
    "Gaia_BP":   (0.5110, 4.11e-9, 1.083),    # Vega
    "APASS_V":   (0.5448, 3.63e-9, 1.000),    # Vega
    "Gaia_G":    (0.6218, 2.50e-9, 0.836),    # Vega
    "Gaia_RP":   (0.7769, 1.27e-9, 0.634),    # Vega
    "2MASS_J":   (1.2350, 3.129e-10, 0.282),  # Vega
    "2MASS_H":   (1.6620, 1.133e-10, 0.175),  # Vega
    "2MASS_K":   (2.1590, 4.283e-11, 0.112),  # Vega
    "WISE_W1":   (3.3526, 8.1787e-12, 0.056), # Vega
    "WISE_W2":   (4.6028, 2.4150e-12, 0.039), # Vega
    "WISE_W3":   (11.5608, 6.5151e-14, 0.015),# Vega
    "WISE_W4":   (22.0883, 5.0901e-15, 0.008),# Vega
}

# Calibrated Pecaut & Mamajek (2013) main-sequence table:
# (Mass [M_sun], T_eff [K], Radius [R_sun], Luminosity [L_sun])
MAMAJEK_MS = np.array([
    [0.10, 2810.0, 0.120, 0.0008],
    [0.20, 3100.0, 0.220, 0.0040],
    [0.30, 3300.0, 0.310, 0.0100],
    [0.45, 3550.0, 0.450, 0.0290],
    [0.60, 3920.0, 0.590, 0.0740],
    [0.70, 4410.0, 0.680, 0.1570],
    [0.80, 4920.0, 0.760, 0.3040],
    [0.90, 5340.0, 0.850, 0.5280],
    [1.00, 5772.0, 1.000, 1.0000],
    [1.10, 6030.0, 1.140, 1.5400],
    [1.20, 6280.0, 1.260, 2.2200],
    [1.30, 6510.0, 1.380, 3.0700],
    [1.40, 6720.0, 1.480, 4.0200],
    [1.50, 6940.0, 1.560, 5.0800],
    [1.70, 7500.0, 1.660, 7.8500],
    [2.00, 8600.0, 1.780, 15.600],
    [2.20, 9300.0, 1.870, 23.500],
    [2.40, 9900.0, 1.960, 33.200],
    [2.80, 11200.0, 2.150, 65.000],
    [3.50, 13400.0, 2.500, 180.00],
], dtype=np.float64)


def ms_params_from_mass(mass_msun: float) -> Tuple[float, float, float]:
    """Interpolate (Teff [K], Radius [R_sun], Luminosity [L_sun]) for a MS star of mass_msun."""
    m = float(np.clip(mass_msun, MAMAJEK_MS[0, 0], MAMAJEK_MS[-1, 0]))
    teff = float(np.interp(m, MAMAJEK_MS[:, 0], MAMAJEK_MS[:, 1]))
    rad = float(np.interp(m, MAMAJEK_MS[:, 0], MAMAJEK_MS[:, 2]))
    lum = float(np.interp(m, MAMAJEK_MS[:, 0], MAMAJEK_MS[:, 3]))
    return teff, rad, lum


def planck_flambda_erg_s_cm2_A(lambda_um: np.ndarray, teff_k: float, radius_rsun: float, dist_pc: float) -> np.ndarray:
    """
    Observed flux density F_lambda [erg s^-1 cm^-2 A^-1] for a blackbody sphere of
    radius R [R_sun], effective temperature T_eff [K], at distance d [pc].
    """
    lam_cm = np.asarray(lambda_um, dtype=np.float64) * 1e-4
    x = np.clip((H_PLANCK * C_LIGHT) / (lam_cm * K_BOLTZ * teff_k), 1e-6, 500.0)
    # Surface flux pi * B_lambda [erg s^-1 cm^-2 cm^-1]
    b_lam = (2.0 * H_PLANCK * (C_LIGHT ** 2) / (lam_cm ** 5)) / np.expm1(x)
    f_surf_cm = np.pi * b_lam
    # Convert cm^-1 -> Angstrom^-1 (1e-8) and scale by (R/d)^2
    scale = ((radius_rsun * R_SUN_CM) / (dist_pc * PC_CM)) ** 2
    return f_surf_cm * 1e-8 * scale


def synthetic_mags(
    band_names: List[str],
    components: List[Tuple[float, float]],  # list of (Teff_K, R_Rsun)
    dist_pc: float,
    av_mag: float,
) -> np.ndarray:
    """
    Predict apparent magnitudes in `band_names` for a composite stellar system
    (1, 2, or 3 stars) at distance dist_pc with visual extinction av_mag.
    """
    lams = np.array([BANDS[b][0] for b in band_names], dtype=np.float64)
    zpts = np.array([BANDS[b][1] for b in band_names], dtype=np.float64)
    al_av = np.array([BANDS[b][2] for b in band_names], dtype=np.float64)

    f_tot = np.zeros_like(lams)
    for teff, rad in components:
        f_tot = f_tot + planck_flambda_erg_s_cm2_A(lams, teff, rad, dist_pc)

    # Apply extinction
    f_ext = f_tot * (10.0 ** (-0.4 * av_mag * al_av))
    mags = -2.5 * np.log10(np.maximum(f_ext, 1e-40) / zpts)
    return mags


@dataclass
class PhotometryPoint:
    band: str
    mag: float
    err: float


def fit_sed_hypotheses(
    photometry: List[PhotometryPoint],
    dist_pc: float,
    m1_msun: float,
    m2_claimed_msun: float = 2.3,
    teff_init: float = 5500.0,
    rad_init: float = 1.0,
    av_init: float = 0.2,
    mag_sys_floor: float = 0.05,
    teff_prior: Optional[Tuple[float, float]] = None,
    av_prior: Optional[Tuple[float, float]] = None,
) -> Dict[str, Any]:
    """
    Fit H0 (single primary + dark compact object),
        H1 (primary + single MS companion of mass m2_claimed_msun),
        H2 (primary + equal-mass close inner MS+MS binary of total mass m2_claimed_msun),
    and scan maximum hidden companion mass M2_max allowed at Delta chi^2 <= 9 (3 sigma)
    for both single MS and equal-mass inner MS+MS binary.
    Optional Gaussian spectroscopic/extinction priors break the optical/IR Teff-A_V degeneracy.
    """
    valid = [p for p in photometry if p.band in BANDS and math.isfinite(p.mag)]
    if len(valid) < 3:
        raise ValueError(f"Need >= 3 valid photometry bands, got {len(valid)}")

    bands = [p.band for p in valid]
    obs_mags = np.array([p.mag for p in valid], dtype=np.float64)
    errs = np.array([math.hypot(max(0.01, p.err), mag_sys_floor) for p in valid], dtype=np.float64)
    n_obs = len(valid)

    def fit_with_extra(extra_components: List[Tuple[float, float]]) -> Tuple[float, Tuple[float, float, float], np.ndarray]:
        def obj(theta):
            teff, log_r, av = theta
            if teff < 2500.0 or teff > 25000.0 or log_r < -1.5 or log_r > 2.5 or av < 0.0 or av > 5.0:
                return 1e12
            r = 10.0 ** log_r
            pred = synthetic_mags(bands, [(teff, r)] + extra_components, dist_pc, av)
            c2 = float(np.sum(((obs_mags - pred) / errs) ** 2))
            if teff_prior is not None:
                c2 += ((teff - teff_prior[0]) / teff_prior[1]) ** 2
            if av_prior is not None:
                c2 += ((av - av_prior[0]) / av_prior[1]) ** 2
            return c2

        x0 = np.array([teff_init, math.log10(max(0.1, rad_init)), max(0.0, av_init)])
        res = minimize(obj, x0, method="Nelder-Mead", options={"maxiter": 1500, "xatol": 1e-4, "fatol": 1e-4})
        teff_b, log_r_b, av_b = float(res.x[0]), float(res.x[1]), float(res.x[2])
        r_b = 10.0 ** log_r_b
        pred_b = synthetic_mags(bands, [(teff_b, r_b)] + extra_components, dist_pc, av_b)
        return float(res.fun), (teff_b, r_b, av_b), pred_b

    # H0: Dark companion
    chi2_h0, (t0, r0, av0), pred_h0 = fit_with_extra([])
    bic_h0 = chi2_h0 + 3.0 * math.log(n_obs)

    # H1: Single MS companion of mass m2_claimed_msun
    t_ms, r_ms, l_ms = ms_params_from_mass(m2_claimed_msun)
    chi2_h1, (t1, r1, av1), pred_h1 = fit_with_extra([(t_ms, r_ms)])
    bic_h1 = chi2_h1 + 3.0 * math.log(n_obs)  # m2 fixed to claimed mass

    # H2: Equal-mass inner MS+MS binary (m2/2 + m2/2)
    t_ib, r_ib, l_ib = ms_params_from_mass(0.5 * m2_claimed_msun)
    chi2_h2, (t2, r2, av2), pred_h2 = fit_with_extra([(t_ib, r_ib), (t_ib, r_ib)])
    bic_h2 = chi2_h2 + 3.0 * math.log(n_obs)

    # Compute Gaia G flux ratio q_F and photocenter dilution for H1 & H2
    f1_g = float(planck_flambda_erg_s_cm2_A(np.array([BANDS["Gaia_G"][0]]), t0, r0, dist_pc)[0])
    f_h1_g = float(planck_flambda_erg_s_cm2_A(np.array([BANDS["Gaia_G"][0]]), t_ms, r_ms, dist_pc)[0])
    f_h2_g = 2.0 * float(planck_flambda_erg_s_cm2_A(np.array([BANDS["Gaia_G"][0]]), t_ib, r_ib, dist_pc)[0])

    q_m = m2_claimed_msun / (m1_msun + m2_claimed_msun)
    qf_h1 = f_h1_g / max(f1_g, 1e-40)
    qf_h2 = f_h2_g / max(f1_g, 1e-40)
    delta_dark = q_m
    delta_h1 = q_m - qf_h1 / (1.0 + qf_h1)
    delta_h2 = q_m - qf_h2 / (1.0 + qf_h2)

    # Scan maximum hidden companion mass allowed at Delta chi2 <= 9.0 (3 sigma)
    m_scan = np.linspace(0.2, 3.0, 29)
    dchi2_single_ms = []
    dchi2_inner_bin = []
    for m_try in m_scan:
        tm, rm, _ = ms_params_from_mass(float(m_try))
        c1, _, _ = fit_with_extra([(tm, rm)])
        dchi2_single_ms.append(c1 - chi2_h0)

        ti, ri, _ = ms_params_from_mass(0.5 * float(m_try))
        c2, _, _ = fit_with_extra([(ti, ri), (ti, ri)])
        dchi2_inner_bin.append(c2 - chi2_h0)

    dchi2_single_ms_arr = np.array(dchi2_single_ms)
    dchi2_inner_bin_arr = np.array(dchi2_inner_bin)

    ok_single = m_scan[dchi2_single_ms_arr <= 9.0]
    ok_inner = m_scan[dchi2_inner_bin_arr <= 9.0]
    m2_max_single_ms = float(ok_single[-1]) if len(ok_single) > 0 else float(m_scan[0])
    m2_max_inner_bin = float(ok_inner[-1]) if len(ok_inner) > 0 else float(m_scan[0])

    l1_bol = (r0 ** 2) * ((t0 / 5772.0) ** 4)

    return {
        "n_bands": n_obs,
        "bands": bands,
        "obs_mags": obs_mags.tolist(),
        "errs": errs.tolist(),
        "dist_pc": dist_pc,
        "H0_dark": {
            "chi2": chi2_h0,
            "bic": bic_h0,
            "teff_k": t0,
            "radius_rsun": r0,
            "luminosity_lsun": l1_bol,
            "av_mag": av0,
            "pred_mags": pred_h0.tolist(),
        },
        "H1_single_ms": {
            "m2_msun": m2_claimed_msun,
            "companion_teff_k": t_ms,
            "companion_radius_rsun": r_ms,
            "companion_lum_lsun": l_ms,
            "chi2": chi2_h1,
            "delta_chi2_vs_H0": chi2_h1 - chi2_h0,
            "delta_bic_vs_H0": bic_h1 - bic_h0,
            "flux_ratio_G": qf_h1,
            "photocenter_dilution_ratio": delta_h1 / delta_dark if delta_dark > 0 else 0.0,
            "pred_mags": pred_h1.tolist(),
        },
        "H2_inner_ms_binary": {
            "m2_total_msun": m2_claimed_msun,
            "component_mass_msun": 0.5 * m2_claimed_msun,
            "component_teff_k": t_ib,
            "component_radius_rsun": r_ib,
            "binary_lum_lsun": 2.0 * l_ib,
            "chi2": chi2_h2,
            "delta_chi2_vs_H0": chi2_h2 - chi2_h0,
            "delta_bic_vs_H0": bic_h2 - bic_h0,
            "flux_ratio_G": qf_h2,
            "photocenter_dilution_ratio": delta_h2 / delta_dark if delta_dark > 0 else 0.0,
            "pred_mags": pred_h2.tolist(),
        },
        "mass_limits_3sigma": {
            "m_scan_msun": m_scan.tolist(),
            "dchi2_single_ms": dchi2_single_ms,
            "dchi2_inner_bin": dchi2_inner_bin,
            "m2_max_single_ms_3sig": m2_max_single_ms,
            "m2_max_inner_bin_3sig": m2_max_inner_bin,
        },
    }
