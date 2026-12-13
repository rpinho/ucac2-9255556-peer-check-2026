#!/usr/bin/env python3
"""
Unblinded Independent Peer Audit of UCAC2 9255556.

MUST ONLY BE RUN AFTER:
  1. FREEZE.md is committed to git
  2. Model C synthetic control swarm (N >= 4,500) passes all pre-registered gates.

Reads exclusively from data/raw/ (offline, deterministic, reproducible from fresh clone).
Runs Model A (PMa sensitivity, Engine A1 SMC for DR3 & 5-yr windows, Engine A2 2D Profile
Likelihood, Engine A3 Kervella analytic curve, perspective acceleration check) and
Model B (Multi-band SED H0 vs H1 single-MS vs H2 equal-mass inner MS+MS binary,
photocenter dilution, Gaia neighbor blend check, X-ray non-detection summary),
evaluates the pre-registered verdict rubric, and produces:
  - results/unblind_audit.json
  - fig1_ucac2_9255556_audit.png
"""

from __future__ import annotations

import argparse
import csv
import io
import json
import math
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from fetch_data import parse_asu_tsv
from kepler import KM_S_PER_MAS_YR_MAS, MAS_PER_DEG, perspective_acceleration_mas_yr2
from model_a_astrometry import (
    ArchivalEpoch,
    AstrometricDataset,
    run_engine_a1_smc,
    run_engine_a2_profile_grid,
    run_engine_a3_kervella,
    run_pma_table,
)
from model_b_sed import PhotometryPoint, fit_sed_hypotheses


def _f(row: Dict[str, str], keys: List[str], default: Optional[float] = None) -> Optional[float]:
    for k in keys:
        if k in row and row[k] not in ("", "null", "NaN", "nan", "---"):
            try:
                v = float(row[k])
                if math.isfinite(v):
                    return v
            except ValueError:
                continue
    return default


def _s(row: Dict[str, str], keys: List[str], default: str = "") -> str:
    for k in keys:
        if k in row and row[k].strip() not in ("", "---"):
            return row[k].strip()
    return default


def load_tsv(path: Path) -> List[Dict[str, str]]:
    if not path.exists():
        return []
    _, rows = parse_asu_tsv(path.read_bytes())
    return rows


def load_csv(path: Path) -> List[Dict[str, str]]:
    if not path.exists():
        return []
    text = path.read_text(encoding="utf-8", errors="replace")
    return [dict(r) for r in csv.DictReader(io.StringIO(text))]


def angular_sep_arcsec(ra1: float, dec1: float, ra2: float, dec2: float) -> float:
    dec_m = math.radians(0.5 * (dec1 + dec2))
    dra = ((ra1 - ra2 + 180.0) % 360.0 - 180.0) * math.cos(dec_m)
    ddec = dec1 - dec2
    return math.hypot(dra, ddec) * 3600.0


def match_closest_row(rows: List[Dict[str, str]], ra_ref: float, dec_ref: float, ra_keys: List[str], dec_keys: List[str], max_arcsec: float = 5.0) -> Optional[Tuple[Dict[str, str], float]]:
    best = None
    best_sep = 1e9
    for r in rows:
        ra = _f(r, ra_keys)
        dec = _f(r, dec_keys)
        if ra is None or dec is None:
            continue
        sep = angular_sep_arcsec(ra, dec, ra_ref, dec_ref)
        if sep < best_sep:
            best_sep = sep
            best = r
    if best is not None and best_sep <= max_arcsec:
        return best, best_sep
    return None


def build_target_record(raw_dir: Path) -> Dict[str, Any]:
    ucac2_rows = load_tsv(raw_dir / "vizier_ucac2.tsv")
    if not ucac2_rows:
        raise RuntimeError("Missing vizier_ucac2.tsv")
    ucac2 = ucac2_rows[0]
    ra_u2 = _f(ucac2, ["RAJ2000", "_RAJ2000"])
    dec_u2 = _f(ucac2, ["DEJ2000", "_DEJ2000"])
    ep_ra_u2 = _f(ucac2, ["EpRA"], 2000.0)
    ep_de_u2 = _f(ucac2, ["EpDE"], 2000.0)
    ep_u2 = 0.5 * (ep_ra_u2 + ep_de_u2)
    # UCAC2 positions in I/289/out are at J2000.0 (propagated using UCAC2 PM) OR at mean epoch?
    # CRITICAL CHECK: In VizieR I/289/out, RAJ2000/DEJ2000 are at J2000.0, while EpRA/EpDE are the
    # mean observation epochs! We must propagate RAJ2000/DEJ2000 back to EpRA/EpDE using UCAC2's own
    # pmRA/pmDE to recover the EXACT raw observed position at mean epoch EpRA/EpDE (avoiding PM bias)!
    pmra_u2 = _f(ucac2, ["pmRA"], 0.0)
    pmde_u2 = _f(ucac2, ["pmDE"], 0.0)
    e_ra_u2 = _f(ucac2, ["e_RAJ2000"], 20.0)
    e_de_u2 = _f(ucac2, ["e_DEJ2000"], 20.0)
    # Recover raw position at observation epoch EpRA, EpDE:
    # pos(Ep) = pos(2000.0) + pm_u2 * (Ep - 2000.0)
    cosd = math.cos(math.radians(dec_u2))
    ra_u2_at_ep = ra_u2 + (pmra_u2 * (ep_ra_u2 - 2000.0)) / (MAS_PER_DEG * cosd)
    dec_u2_at_ep = dec_u2 + (pmde_u2 * (ep_de_u2 - 2000.0)) / MAS_PER_DEG

    # Expected 2016.0 position for matching Gaia DR3
    ra_2016_est = ra_u2 + (pmra_u2 * 16.0) / (MAS_PER_DEG * cosd)
    dec_2016_est = dec_u2 + (pmde_u2 * 16.0) / MAS_PER_DEG

    # Gaia DR3 from VizieR I/355/gaiadr3 (or ESA TAP CSV if present)
    g3_rows = load_tsv(raw_dir / "vizier_gaiadr3_30arcsec.tsv")
    g3_match = match_closest_row(g3_rows, ra_2016_est, dec_2016_est, ["RA_ICRS", "ra"], ["DE_ICRS", "dec"], max_arcsec=5.0)
    if g3_match is None:
        g3_match = match_closest_row(g3_rows, ra_u2, dec_u2, ["RA_ICRS", "ra"], ["DE_ICRS", "dec"], max_arcsec=10.0)
    if g3_match is None:
        raise RuntimeError("Could not match UCAC2 9255556 in Gaia DR3")
    g3, g3_sep = g3_match

    source_id = _s(g3, ["Source", "source_id"])
    ra_g3 = _f(g3, ["RA_ICRS", "ra"])
    dec_g3 = _f(g3, ["DE_ICRS", "dec"])
    e_ra_g3 = _f(g3, ["e_RA_ICRS", "ra_error"], 0.05)
    e_dec_g3 = _f(g3, ["e_DE_ICRS", "dec_error"], 0.05)
    plx = _f(g3, ["Plx", "parallax"])
    e_plx = _f(g3, ["e_Plx", "parallax_error"], 0.05)
    pmra_g3 = _f(g3, ["pmRA", "pmra"])
    e_pmra_g3 = _f(g3, ["e_pmRA", "pmra_error"], 0.05)
    pmde_g3 = _f(g3, ["pmDE", "pmdec"])
    e_pmde_g3 = _f(g3, ["e_pmDE", "pmdec_error"], 0.05)
    pm_corr_g3 = _f(g3, ["pmRApmDEcor", "pmra_pmdec_corr"], 0.0)
    ruwe = _f(g3, ["RUWE", "ruwe"], 1.0)
    aen = _f(g3, ["epsi", "astrometric_excess_noise"], 0.0)
    aen_sig = _f(g3, ["sepsi", "astrometric_excess_noise_sig"], 0.0)
    ipd_fmp = _f(g3, ["IPDfmp", "ipd_frac_multi_peak"], 0.0)
    ipd_gof = _f(g3, ["IPDgofha", "ipd_gof_harmonic_amplitude"], 0.0)
    nss_flag = _f(g3, ["NSS", "non_single_star"], 0.0)
    rv = _f(g3, ["RV", "radial_velocity"])
    e_rv = _f(g3, ["e_RV", "radial_velocity_error"])
    g_mag = _f(g3, ["Gmag", "phot_g_mean_mag"])
    bp_mag = _f(g3, ["BPmag", "phot_bp_mean_mag"])
    rp_mag = _f(g3, ["RPmag", "phot_rp_mean_mag"])
    teff_g3 = _f(g3, ["Teff", "teff_gspphot"])
    logg_g3 = _f(g3, ["logg", "logg_gspphot"])
    feh_g3 = _f(g3, ["[Fe/H]", "mh_gspphot"])
    ag_g3 = _f(g3, ["AG", "ag_gspphot"], 0.1)

    # Check Gaia DR3 neighbors within 30 arcsec for blend audit
    neighbors = []
    for r in g3_rows:
        sid = _s(r, ["Source", "source_id"])
        if sid == source_id:
            continue
        r_ra = _f(r, ["RA_ICRS", "ra"])
        r_de = _f(r, ["DE_ICRS", "dec"])
        if r_ra is None or r_de is None:
            continue
        sep = angular_sep_arcsec(r_ra, r_de, ra_g3, dec_g3)
        neighbors.append({
            "source_id": sid,
            "sep_arcsec": sep,
            "Gmag": _f(r, ["Gmag", "phot_g_mean_mag"]),
            "Plx": _f(r, ["Plx", "parallax"]),
            "pmRA": _f(r, ["pmRA", "pmra"]),
            "pmDE": _f(r, ["pmDE", "pmdec"]),
        })
    neighbors.sort(key=lambda x: x["sep_arcsec"])

    # Gaia DR3 Astrophysical Parameters (I/355/paramp)
    paramp_rows = load_tsv(raw_dir / "vizier_gaiadr3_paramp.tsv")
    paramp = None
    for r in paramp_rows:
        if _s(r, ["Source", "source_id"]) == source_id:
            paramp = r
            break
    if paramp is None and paramp_rows:
        m = match_closest_row(paramp_rows, ra_g3, dec_g3, ["RA_ICRS", "_RA.icrs"], ["DE_ICRS", "_DE.icrs"], max_arcsec=3.0)
        if m:
            paramp = m[0]

    mass_flame = _f(paramp or {}, ["Mass-Flame", "mass_flame"])
    rad_flame = _f(paramp or {}, ["Rad-Flame", "radius_flame"])
    lum_flame = _f(paramp or {}, ["Lum-Flame", "lum_flame"])
    age_flame = _f(paramp or {}, ["Age-Flame", "age_flame"])
    teff_gspspec = _f(paramp or {}, ["Teff-S", "teff_gspspec"])
    logg_gspspec = _f(paramp or {}, ["logg-S", "logg_gspspec"])

    # Bailer-Jones distance
    bj_rows = load_tsv(raw_dir / "vizier_bailerjones_edr3.tsv")
    bj = None
    for r in bj_rows:
        if _s(r, ["Source", "source_id"]) == source_id:
            bj = r
            break
    r_med_geo = _f(bj or {}, ["rgeo", "r_med_geo"])
    r_med_phot = _f(bj or {}, ["rpgeo", "r_med_photogeo"])

    # Gaia DR2
    g2_rows = load_tsv(raw_dir / "vizier_gaiadr2_15arcsec.tsv")
    g2_m = match_closest_row(g2_rows, ra_g3, dec_g3, ["RA_ICRS", "ra"], ["DE_ICRS", "dec"], max_arcsec=2.0)
    g2 = g2_m[0] if g2_m else None

    # Gaia DR1
    g1_rows = load_tsv(raw_dir / "vizier_gaiadr1_15arcsec.tsv")
    g1_m = match_closest_row(g1_rows, ra_g3, dec_g3, ["RA_ICRS", "ra"], ["DE_ICRS", "dec"], max_arcsec=2.0)
    g1 = g1_m[0] if g1_m else None

    # Archival epochs
    archival_epochs: List[ArchivalEpoch] = []

    # 1. UCAC2 (at raw mean epoch EpRA/EpDE)
    archival_epochs.append(ArchivalEpoch(
        name="UCAC2",
        epoch_yr=ep_u2,
        ra_deg=ra_u2_at_ep,
        dec_deg=dec_u2_at_ep,
        sigma_ra_mas=max(10.0, e_ra_u2),
        sigma_dec_mas=max(10.0, e_de_u2),
    ))

    # 2. UCAC4 (recover raw position at mean epoch EpRA/EpDE using UCAC4 PM)
    u4_rows = load_tsv(raw_dir / "vizier_ucac4.tsv")
    u4_m = match_closest_row(u4_rows, ra_u2, dec_u2, ["RAJ2000", "_RAJ2000"], ["DEJ2000", "_DEJ2000"], max_arcsec=3.0)
    u4 = u4_m[0] if u4_m else None
    if u4:
        ra_u4 = _f(u4, ["RAJ2000"])
        dec_u4 = _f(u4, ["DEJ2000"])
        ep_ra_u4 = _f(u4, ["EpRA"], 2000.0)
        ep_de_u4 = _f(u4, ["EpDE"], 2000.0)
        pmra_u4 = _f(u4, ["pmRA"], 0.0)
        pmde_u4 = _f(u4, ["pmDE"], 0.0)
        e_ra_u4 = _f(u4, ["e_RAJ2000"], 20.0)
        e_de_u4 = _f(u4, ["e_DEJ2000"], 20.0)
        ra_u4_ep = ra_u4 + (pmra_u4 * (ep_ra_u4 - 2000.0)) / (MAS_PER_DEG * cosd)
        dec_u4_ep = dec_u4 + (pmde_u4 * (ep_de_u4 - 2000.0)) / MAS_PER_DEG
        archival_epochs.append(ArchivalEpoch(
            name="UCAC4",
            epoch_yr=0.5 * (ep_ra_u4 + ep_de_u4),
            ra_deg=ra_u4_ep,
            dec_deg=dec_u4_ep,
            sigma_ra_mas=max(10.0, e_ra_u4),
            sigma_dec_mas=max(10.0, e_de_u4),
        ))

    # 3. 2MASS (direct observation epoch JD!)
    tm_rows = load_tsv(raw_dir / "vizier_2mass.tsv")
    tm_m = match_closest_row(tm_rows, ra_u2, dec_u2, ["RAJ2000"], ["DEJ2000"], max_arcsec=3.0)
    tm = tm_m[0] if tm_m else None
    if tm:
        ra_tm = _f(tm, ["RAJ2000"])
        dec_tm = _f(tm, ["DEJ2000"])
        jd_tm = _f(tm, ["JD"], 2451545.0)
        ep_tm = 2000.0 + (jd_tm - 2451545.0) / 365.25
        err_maj = _f(tm, ["errMaj"], 0.08) * 1000.0  # arcsec -> mas
        err_min = _f(tm, ["errMin"], 0.08) * 1000.0
        sig_tm = max(40.0, 0.5 * (err_maj + err_min))
        archival_epochs.append(ArchivalEpoch(
            name="2MASS",
            epoch_yr=ep_tm,
            ra_deg=ra_tm,
            dec_deg=dec_tm,
            sigma_ra_mas=sig_tm,
            sigma_dec_mas=sig_tm,
        ))

    # 4. DENIS (direct observation epoch if present)
    denis_rows = load_tsv(raw_dir / "vizier_denis.tsv")
    denis_m = match_closest_row(denis_rows, ra_u2, dec_u2, ["RAJ2000"], ["DEJ2000"], max_arcsec=3.0)
    denis = denis_m[0] if denis_m else None

    # 5. AllWISE & CatWISE2020
    aw_rows = load_tsv(raw_dir / "vizier_allwise.tsv")
    aw_m = match_closest_row(aw_rows, ra_g3, dec_g3, ["RAJ2000"], ["DEJ2000"], max_arcsec=3.0)
    aw = aw_m[0] if aw_m else None

    cw_rows = load_tsv(raw_dir / "vizier_catwise2020.tsv")
    cw_m = match_closest_row(cw_rows, ra_g3, dec_g3, ["RA_ICRS"], ["DE_ICRS"], max_arcsec=3.0)
    cw = cw_m[0] if cw_m else None

    # 6. APASS9, SkyMapper DR4, TIC 8.2
    apass_rows = load_tsv(raw_dir / "vizier_apass9.tsv")
    apass_m = match_closest_row(apass_rows, ra_u2, dec_u2, ["RAJ2000"], ["DEJ2000"], max_arcsec=3.0)
    apass = apass_m[0] if apass_m else None

    sm_rows = load_tsv(raw_dir / "vizier_skymapper_dr4.tsv")
    sm_m = match_closest_row(sm_rows, ra_g3, dec_g3, ["RAICRS"], ["DEICRS"], max_arcsec=3.0)
    sm = sm_m[0] if sm_m else None

    tic_rows = load_tsv(raw_dir / "vizier_tic82.tsv")
    tic_m = match_closest_row(tic_rows, ra_u2, dec_u2, ["RAJ2000"], ["DEJ2000"], max_arcsec=3.0)
    tic = tic_m[0] if tic_m else None

    # Collect photometry for Model B
    photometry: List[PhotometryPoint] = []
    if apass:
        bmag = _f(apass, ["Bmag"])
        ebmag = _f(apass, ["e_Bmag"], 0.05)
        vmag = _f(apass, ["Vmag"])
        evmag = _f(apass, ["e_Vmag"], 0.05)
        if bmag is not None:
            photometry.append(PhotometryPoint("APASS_B", bmag, ebmag))
        if vmag is not None:
            photometry.append(PhotometryPoint("APASS_V", vmag, evmag))
    if bp_mag is not None:
        photometry.append(PhotometryPoint("Gaia_BP", bp_mag, 0.02))
    if g_mag is not None:
        photometry.append(PhotometryPoint("Gaia_G", g_mag, 0.02))
    if rp_mag is not None:
        photometry.append(PhotometryPoint("Gaia_RP", rp_mag, 0.02))
    if tm:
        for bname, col, ecol in [("2MASS_J", "Jmag", "e_Jmag"), ("2MASS_H", "Hmag", "e_Hmag"), ("2MASS_K", "Kmag", "e_Kmag")]:
            mval = _f(tm, [col])
            eval_ = _f(tm, [ecol], 0.03)
            if mval is not None:
                photometry.append(PhotometryPoint(bname, mval, eval_))
    if aw:
        for bname, col, ecol in [("WISE_W1", "W1mag", "e_W1mag"), ("WISE_W2", "W2mag", "e_W2mag"), ("WISE_W3", "W3mag", "e_W3mag")]:
            mval = _f(aw, [col])
            eval_ = _f(aw, [ecol], 0.05)
            # Only include W3 if SNR > 5 (error < 0.22 mag)
            if mval is not None and (bname != "WISE_W3" or eval_ < 0.22):
                photometry.append(PhotometryPoint(bname, mval, eval_))

    # Gaia DR3 NSS non-linear spectroscopic solution (SecondDegreeTrendSB1)
    nss_nls_rows = load_csv(raw_dir / "gaia_dr3_nss_non_linear_spectro.csv")
    nss_nls = None
    if nss_nls_rows:
        r0 = nss_nls_rows[0]
        dv_day = _f(r0, ["first_deriv_velocity"])
        e_dv_day = _f(r0, ["first_deriv_velocity_error"])
        ddv_day2 = _f(r0, ["second_deriv_velocity"])
        e_ddv_day2 = _f(r0, ["second_deriv_velocity_error"])
        dv_yr = dv_day * 365.25 if dv_day is not None else None
        e_dv_yr = e_dv_day * 365.25 if e_dv_day is not None else None
        ddv_yr2 = ddv_day2 * (365.25 ** 2) if ddv_day2 is not None else None
        e_ddv_yr2 = e_ddv_day2 * (365.25 ** 2) if e_ddv_day2 is not None else None
        # Exact model-independent upper bound r <= sqrt(187.14 * M2 / |dv_r/dt|)
        r_max_au_2p3 = math.sqrt(187.14 * 2.3 / abs(dv_yr)) if (dv_yr and dv_yr != 0) else None
        # Circular semi-major axis at P=34 yr for M1=2.80 (FLAME) and M1=1.20 (RC giant)
        a_34_m1_2p8 = ((2.80 + 2.30) * (34.0 ** 2)) ** (1.0 / 3.0)
        a_34_m1_1p2 = ((1.20 + 2.30) * (34.0 ** 2)) ** (1.0 / 3.0)
        dv_max_circ_2p8 = 187.14 * 2.3 / (a_34_m1_2p8 ** 2)
        dv_max_circ_1p2 = 187.14 * 2.3 / (a_34_m1_1p2 ** 2)
        nss_nls = {
            "nss_solution_type": _s(r0, ["nss_solution_type"]),
            "mean_velocity_km_s": _f(r0, ["mean_velocity"]),
            "mean_velocity_err_km_s": _f(r0, ["mean_velocity_error"]),
            "dv_dt_km_s_yr": dv_yr,
            "dv_dt_err_km_s_yr": e_dv_yr,
            "dv_dt_snr": abs(dv_yr / e_dv_yr) if (dv_yr is not None and e_dv_yr) else None,
            "d2v_dt2_km_s_yr2": ddv_yr2,
            "d2v_dt2_err_km_s_yr2": e_ddv_yr2,
            "rv_n_obs": _f(r0, ["rv_n_obs_primary"]),
            "goodness_of_fit": _f(r0, ["goodness_of_fit"]),
            "r_max_au_for_m2_2p3": r_max_au_2p3,
            "a_34yr_au_m1_2p8": a_34_m1_2p8,
            "a_34yr_au_m1_1p2": a_34_m1_1p2,
            "max_circ_dv_dt_34yr_m1_2p8": dv_max_circ_2p8,
            "max_circ_dv_dt_34yr_m1_1p2": dv_max_circ_1p2,
            "e_min_34yr_m1_2p8": max(0.0, 1.0 - r_max_au_2p3 / a_34_m1_2p8) if r_max_au_2p3 else None,
            "e_min_34yr_m1_1p2": max(0.0, 1.0 - r_max_au_2p3 / a_34_m1_1p2) if r_max_au_2p3 else None,
        }

    # Check X-ray / NSS / Variability detections
    xray_hits = {}
    for xname in ["vizier_xmm_4xmm_dr13", "vizier_chandra_csc21", "vizier_erosita_erass1", "vizier_rosat_2rxs"]:
        xray_hits[xname] = len(load_tsv(raw_dir / f"{xname}.tsv"))

    nss_hits = {}
    for nname in ["vizier_gaiadr3_nss_tbo", "vizier_gaiadr3_nss_sb1", "vizier_gaiadr3_nss_acc7", "vizier_gaiadr3_nss_acc9"]:
        nss_hits[nname] = len(load_tsv(raw_dir / f"{nname}.tsv"))

    vari_hits = {
        "vizier_gaiadr3_vari": len(load_tsv(raw_dir / "vizier_gaiadr3_vari.tsv")),
        "vizier_asassn_var": len(load_tsv(raw_dir / "vizier_asassn_var.tsv")),
        "vizier_ztf_var": len(load_tsv(raw_dir / "vizier_ztf_var.tsv")),
    }

    # Primary mass estimate: prefer Gaia FLAME, fallback to TIC 8.2, fallback to 1.0 Msun
    tic_mass = _f(tic or {}, ["Mass"])
    tic_rad = _f(tic or {}, ["Rad"])
    tic_teff = _f(tic or {}, ["Teff"])
    m1_est = mass_flame or tic_mass or 1.0
    sigma_m1 = max(0.10, 0.12 * m1_est)

    dist_pc = r_med_geo if (r_med_geo is not None and r_med_geo > 0) else (1000.0 / plx if (plx and plx > 0) else 500.0)

    return {
        "gaia_dr3": {
            "source_id": source_id,
            "sep_arcsec_from_ucac2_prop": g3_sep,
            "ra_deg": ra_g3,
            "dec_deg": dec_g3,
            "e_ra_mas": e_ra_g3,
            "e_dec_mas": e_dec_g3,
            "parallax_mas": plx,
            "e_parallax_mas": e_plx,
            "dist_pc_inv_plx": 1000.0 / plx if (plx and plx > 0) else None,
            "dist_pc_bj_geo": r_med_geo,
            "dist_pc_bj_photogeo": r_med_phot,
            "pmra_mas_yr": pmra_g3,
            "e_pmra_mas_yr": e_pmra_g3,
            "pmdec_mas_yr": pmde_g3,
            "e_pmdec_mas_yr": e_pmde_g3,
            "pm_corr": pm_corr_g3,
            "ruwe": ruwe,
            "astrometric_excess_noise_mas": aen,
            "astrometric_excess_noise_sig": aen_sig,
            "ipd_frac_multi_peak": ipd_fmp,
            "ipd_gof_harmonic_amplitude": ipd_gof,
            "non_single_star_flag": nss_flag,
            "rv_km_s": rv,
            "e_rv_km_s": e_rv,
            "Gmag": g_mag,
            "BPmag": bp_mag,
            "RPmag": rp_mag,
            "Teff_gspphot": teff_g3,
            "logg_gspphot": logg_g3,
            "FeH_gspphot": feh_g3,
            "AG_gspphot": ag_g3,
            "Mass_Flame": mass_flame,
            "Rad_Flame": rad_flame,
            "Lum_Flame": lum_flame,
            "Age_Flame": age_flame,
            "Teff_gspspec": teff_gspspec,
            "logg_gspspec": logg_gspspec,
        },
        "gaia_dr2": {
            "pmra_mas_yr": _f(g2 or {}, ["pmRA"]),
            "e_pmra_mas_yr": _f(g2 or {}, ["e_pmRA"]),
            "pmdec_mas_yr": _f(g2 or {}, ["pmDE"]),
            "e_pmdec_mas_yr": _f(g2 or {}, ["e_pmDE"]),
            "parallax_mas": _f(g2 or {}, ["Plx"]),
            "e_parallax_mas": _f(g2 or {}, ["e_Plx"]),
            "astrometric_excess_noise_mas": _f(g2 or {}, ["epsi"]),
        } if g2 else None,
        "tic82": {
            "TIC": _s(tic or {}, ["TIC"]),
            "Teff": tic_teff,
            "Mass": tic_mass,
            "Rad": tic_rad,
        } if tic else None,
        "ucac2_raw": {
            "RAJ2000": ra_u2,
            "DEJ2000": dec_u2,
            "EpRA": ep_ra_u2,
            "EpDE": ep_de_u2,
            "pmRA": pmra_u2,
            "pmDE": pmde_u2,
            "e_RAJ2000": e_ra_u2,
            "e_DEJ2000": e_de_u2,
        },
        "archival_epochs": archival_epochs,
        "photometry": photometry,
        "neighbors_30arcsec": neighbors[:10],
        "xray_hits": xray_hits,
        "nss_hits": nss_hits,
        "nss_non_linear_spectro": nss_nls,
        "vari_hits": vari_hits,
        "m1_est_msun": m1_est,
        "sigma_m1_msun": sigma_m1,
        "dist_pc": dist_pc,
    }


def evaluate_verdict(pma_res: Dict[str, Any], smc_res: Dict[str, Any], prof_res: Dict[str, Any], sed_res: Dict[str, Any], g3: Dict[str, Any]) -> Dict[str, Any]:
    """Apply the pre-registered FREEZE.md decision rubric strictly."""
    # Max PMa SNR at conservative 10 mas systematic floor
    snr_list = [v["sys_10mas"]["snr_pma"] for v in pma_res["by_epoch"].values()]
    max_snr_10mas = max(snr_list) if snr_list else 0.0
    null_snr_10mas = pma_res["by_sys_floor"]["sys_10mas"]["null_snr_equiv"]
    ruwe = g3["ruwe"] or 1.0
    nss_flag = g3["non_single_star_flag"] or 0.0

    has_strong_anom = (max_snr_10mas >= 5.0) or (null_snr_10mas >= 5.0) or (ruwe > 1.4) or (nss_flag > 0)
    has_mod_anom = (max_snr_10mas >= 3.0) or (null_snr_10mas >= 3.0) or (ruwe > 1.4) or (nss_flag > 0)

    dchi2_claim = prof_res["dchi2_at_claimed_34yr_2p3msun"]
    dchi2_low_m = prof_res["dchi2_best_m2_le_1p2msun"]
    prob_lt_1p4 = smc_res["prob_m2_lt_1p4"]
    pq = smc_res["period_yr_quantiles_2p5_16_50_84_97p5"]
    mq = smc_res["m2_msun_quantiles_2p5_16_50_84_97p5"]
    p_width = pq[3] / max(pq[1], 1e-3)

    dbic_h1 = sed_res["H1_single_ms"]["delta_bic_vs_H0"]
    dbic_h2 = sed_res["H2_inner_ms_binary"]["delta_bic_vs_H0"]
    dil_h2 = sed_res["H2_inner_ms_binary"]["photocenter_dilution_ratio"]

    if not has_mod_anom:
        verdict = "CHALLENGED"
        reason = (
            f"No statistically significant multi-epoch astrometric anomaly survives conservative "
            f"10 mas systematic floor (max epoch SNR_PMA={max_snr_10mas:.2f}, joint null SNR={null_snr_10mas:.2f}, "
            f"RUWE={ruwe:.3f}, NSS={int(nss_flag)})."
        )
    elif dchi2_claim > 11.83:
        verdict = "CHALLENGED"
        reason = (
            f"Claimed (P=34 yr, M2=2.3 Msun) dark-companion solution is disfavored by "
            f"Delta chi^2={dchi2_claim:.2f} (> 3 sigma) relative to the best astrometric fit."
        )
    elif has_strong_anom and (mq[1] <= 2.6 and mq[3] >= 2.0) and (prob_lt_1p4 <= 0.05) and (p_width <= 4.0) and (dbic_h1 > 10.0) and (dbic_h2 > 10.0 or dil_h2 < 0.25):
        verdict = "CONFIRMED"
        reason = "Strong astrometric reflex motion, well-localized mass-gap companion posterior excluding M2 < 1.4 Msun at >= 95%, and SED/photocenter veto of single MS and inner MS+MS binary."
    elif dchi2_low_m <= 4.0 and (prob_lt_1p4 >= 0.20):
        verdict = "DEGENERATE WITH MS BINARY OR PERIOD"
        reason = (
            f"Genuine astrometric signal is present (max SNR_PMA={max_snr_10mas:.2f}, RUWE={ruwe:.3f}), "
            f"but public astrometry exhibits severe (P, M2) degeneracy: M2 <= 1.2 Msun fits within "
            f"Delta chi^2={dchi2_low_m:.2f} (P(M2 < 1.4 Msun)={prob_lt_1p4:.2%}, 68% P width x{p_width:.1f})."
        )
    else:
        verdict = "PARTIALLY SUPPORTED"
        reason = (
            f"Genuine astrometric reflex motion is present (max SNR_PMA={max_snr_10mas:.2f}, RUWE={ruwe:.3f}) "
            f"and (34 yr, 2.3 Msun) lies within the allowed region (Delta chi^2={dchi2_claim:.2f}), "
            f"but period/mass degeneracy (P_68% width x{p_width:.1f}, P(M2<1.4)={prob_lt_1p4:.2%}) "
            f"and/or inner-binary triple degeneracy (Delta BIC H2={dbic_h2:.1f}) cannot be ruled out by public catalogs alone."
        )

    return {
        "verdict": verdict,
        "reason": reason,
        "max_epoch_snr_10mas": max_snr_10mas,
        "joint_null_snr_10mas": null_snr_10mas,
        "dchi2_claim": dchi2_claim,
        "dchi2_low_m": dchi2_low_m,
        "prob_m2_lt_1p4": prob_lt_1p4,
        "p_68_width_factor": p_width,
        "delta_bic_h1_single_ms": dbic_h1,
        "delta_bic_h2_inner_bin": dbic_h2,
    }


def make_figure(out_png: Path, audit: Dict[str, Any], swarm: Optional[Dict[str, Any]]) -> None:
    fig, axes = plt.subplots(2, 2, figsize=(13.5, 10.2), dpi=160)
    fig.suptitle(
        f"Independent Blind Peer Audit of UCAC2 9255556 (Gaia DR3 {audit['target']['gaia_dr3']['source_id']})\n"
        f"Verdict: {audit['verdict']['verdict']}",
        fontsize=13, fontweight="bold", y=0.98,
    )

    # Panel A: 2D Profile Likelihood + SMC posterior + Kervella curve
    ax = axes[0, 0]
    prof = audit["model_a"]["engine_a2_profile"]
    p_g = np.array(prof["p_grid_yr"])
    m_g = np.array(prof["m2_grid_msun"])
    dchi2 = np.array(prof["chi2_grid"]) - prof["global_chi2_min"]
    cs = ax.contourf(p_g, m_g, np.clip(dchi2, 0, 25), levels=np.linspace(0, 25, 26), cmap="viridis_r", alpha=0.85)
    ax.contour(p_g, m_g, dchi2, levels=[2.30, 6.18, 11.83], colors=["white", "yellow", "orange"], linewidths=[1.5, 1.3, 1.1])
    kerv = audit["model_a"]["engine_a3_kervella"]
    ax.plot(kerv["p_grid_yr"], kerv["m2_curve_dr3_msun"], "c--", lw=1.8, label="Kervella M2(P) (DR3 34m)")
    ax.plot(kerv["p_grid_yr"], kerv["m2_curve_5yr_msun"], "m:", lw=1.8, label="Kervella M2(P) (5 yr)")
    ax.axhspan(2.2, 2.4, color="red", alpha=0.18, label="Claimed 2.2–2.4 M☉")
    ax.plot([34.0], [2.3], "r*", ms=13, mec="white", mew=0.8, label="Claimed (34 yr, 2.3 M☉)")
    ax.axhline(1.4, color="white", ls=":", lw=1.0, alpha=0.8)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(1.0, 150.0)
    ax.set_ylim(0.1, 8.0)
    ax.set_xlabel("Orbital Period P [yr]")
    ax.set_ylabel("Dark Companion Mass M₂ [M☉]")
    ax.set_title("A. Astrometric Orbit Identifiability: Δχ²(P, M₂)")
    ax.legend(fontsize=7.5, loc="lower right", framealpha=0.85)
    cbar = fig.colorbar(cs, ax=ax, pad=0.02)
    cbar.set_label("Δχ² from Best Fit")

    # Panel B: Multi-Epoch PMa Sensitivity across Systematic Floor
    ax = axes[0, 1]
    pma = audit["model_a"]["pma_table"]["by_epoch"]
    sfs = [0, 5, 10, 20]
    for ep_name, ep_vals in pma.items():
        snrs = [ep_vals[f"sys_{sf}mas"]["snr_pma"] for sf in sfs]
        ax.plot(sfs, snrs, "o-", lw=2.0, ms=6, label=f"{ep_name} (Δt={ep_vals['sys_10mas']['dt_yr']:.1f} yr)")
    joint_snrs = [audit["model_a"]["pma_table"]["by_sys_floor"][f"sys_{sf}mas"]["null_snr_equiv"] for sf in sfs]
    ax.plot(sfs, joint_snrs, "ks--", lw=2.2, ms=6, label="Joint multi-epoch null √χ²")
    ax.axhline(3.0, color="orange", ls="--", lw=1.2, label="3σ threshold")
    ax.axhline(5.0, color="red", ls="--", lw=1.2, label="5σ threshold")
    ax.set_xlabel("Archival Reference-Frame Systematic Floor σ_sys [mas]")
    ax.set_ylabel("Proper-Motion Anomaly Significance (SNR)")
    ax.set_title("B. Multi-Epoch PMa Robustness vs Systematic Floor")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8, loc="upper right")

    # Panel C: Multi-Band SED Veto (H0 dark vs H1 single MS vs H2 inner MS+MS binary)
    ax = axes[1, 0]
    sed = audit["model_b_sed"]
    from model_b_sed import BANDS
    lams = [BANDS[b][0] for b in sed["bands"]]
    obs = np.array(sed["obs_mags"])
    errs = np.array(sed["errs"])
    h0 = np.array(sed["H0_dark"]["pred_mags"])
    h1 = np.array(sed["H1_single_ms"]["pred_mags"])
    h2 = np.array(sed["H2_inner_ms_binary"]["pred_mags"])

    ax.errorbar(lams, obs, yerr=errs, fmt="ko", ms=6, capsize=3, label="Observed Photometry", zorder=5)
    ax.plot(lams, h0, "b-o", lw=1.8, ms=4, label=f"H0: Dark comp. (χ²={sed['H0_dark']['chi2']:.1f})")
    ax.plot(lams, h1, "r--s", lw=1.6, ms=4, label=f"H1: +2.3 M☉ MS (Δχ²={sed['H1_single_ms']['delta_chi2_vs_H0']:.1f})")
    ax.plot(lams, h2, "g-.^", lw=1.6, ms=4, label=f"H2: +1.15+1.15 M☉ bin (Δχ²={sed['H2_inner_ms_binary']['delta_chi2_vs_H0']:.1f})")
    ax.invert_yaxis()
    ax.set_xscale("log")
    ax.set_xlabel("Effective Wavelength λ [μm]")
    ax.set_ylabel("Apparent Magnitude [mag]")
    ax.set_title(f"C. Multi-Band SED Veto (d={sed['dist_pc']:.0f} pc, L₁={sed['H0_dark']['luminosity_lsun']:.2f} L☉)")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7.8, loc="best")

    # Panel D: Model C Synthetic Control Swarm (N = 5,000 trials)
    ax = axes[1, 1]
    if swarm and "regimes" in swarm:
        regs = ["neg_single_star", "neg_ordinary_ms", "neg_inner_triple", "pos_massgap_34yr", "pos_bench_bh_ns"]
        labels = ["Single Star\n(Null)", "Ordinary MS\nBinary", "Inner MS+MS\nTriple (2.2M☉)", "Planted 34yr\n2.3M☉ Dark", "Gaia BH1/BH3\n/NS1 Bench"]
        r3 = [swarm["regimes"][r]["rate_snr_ge_3"] * 100 for r in regs]
        r5 = [swarm["regimes"][r]["rate_snr_ge_5"] * 100 for r in regs]
        rr = [swarm["regimes"][r]["rate_ruwe_gt_1p4"] * 100 for r in regs]
        x = np.arange(len(regs))
        w = 0.25
        ax.bar(x - w, r3, width=w, color="#4c78a8", label="PMa SNR ≥ 3")
        ax.bar(x, r5, width=w, color="#e45756", label="PMa SNR ≥ 5")
        ax.bar(x + w, rr, width=w, color="#54a24b", label="RUWE > 1.4")
        ax.set_xticks(x)
        ax.set_xticklabels(labels, fontsize=8)
        ax.set_ylabel("Detection / Trigger Rate [%]")
        ax.set_ylim(0, 108)
        ax.set_title(f"D. Model C Synthetic Control Swarm (N = {swarm['total_trials']:,} trials)")
        ax.grid(True, axis="y", alpha=0.3)
        ax.legend(fontsize=8, loc="upper left")
    else:
        ax.text(0.5, 0.5, "Model C Swarm not loaded", ha="center", va="center")

    fig.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(out_png)
    plt.close(fig)


def main() -> int:
    parser = argparse.ArgumentParser(description="Unblinded Independent Peer Audit of UCAC2 9255556")
    parser.add_argument("--raw-dir", type=Path, default=Path("data/raw"))
    parser.add_argument("--swarm-json", type=Path, default=Path("results/model_c_swarm.json"))
    parser.add_argument("--out-json", type=Path, default=Path("results/unblind_audit.json"))
    parser.add_argument("--out-fig", type=Path, default=Path("fig1_ucac2_9255556_audit.png"))
    args = parser.parse_args()

    rec = build_target_record(args.raw_dir)
    g3 = rec["gaia_dr3"]

    ds_dr3 = AstrometricDataset(
        target_name="UCAC2 9255556",
        ra_gaia_deg=g3["ra_deg"],
        dec_gaia_deg=g3["dec_deg"],
        epoch_gaia_yr=2016.0,
        pmra_gaia_mas_yr=g3["pmra_mas_yr"],
        pmdec_gaia_mas_yr=g3["pmdec_mas_yr"],
        sigma_ra_gaia_mas=g3["e_ra_mas"],
        sigma_dec_gaia_mas=g3["e_dec_mas"],
        sigma_pmra_gaia_mas_yr=g3["e_pmra_mas_yr"],
        sigma_pmdec_gaia_mas_yr=g3["e_pmdec_mas_yr"],
        pmra_pmdec_corr_gaia=g3["pm_corr"],
        parallax_mas=g3["parallax_mas"],
        sigma_parallax_mas=g3["e_parallax_mas"],
        m1_msun=rec["m1_est_msun"],
        sigma_m1_msun=rec["sigma_m1_msun"],
        ruwe=g3["ruwe"],
        astrometric_excess_noise_mas=g3["astrometric_excess_noise_mas"],
        astrometric_excess_noise_sig=g3["astrometric_excess_noise_sig"],
        gaia_window_start=2014.56,
        gaia_window_end=2017.40,
        sigma_sys_mas=10.0,
        archival_epochs=rec["archival_epochs"],
    )
    ds_5yr = AstrometricDataset(**{**ds_dr3.__dict__, "gaia_window_start": 2014.56, "gaia_window_end": 2019.56})
    ds_rc_giant = AstrometricDataset(**{**ds_dr3.__dict__, "m1_msun": 1.20, "sigma_m1_msun": 0.25})

    # Model A
    pma_table = run_pma_table(ds_dr3)
    smc_dr3 = run_engine_a1_smc(ds_dr3, n_samples=120_000, seed=20261213)
    smc_5yr = run_engine_a1_smc(ds_5yr, n_samples=80_000, seed=20261215)
    smc_rc = run_engine_a1_smc(ds_rc_giant, n_samples=80_000, seed=20261216)
    prof_dr3 = run_engine_a2_profile_grid(ds_dr3, n_p=24, n_m2=20, n_random_per_cell=400, seed=20261214)

    # Pick primary archival epoch (UCAC2) for Kervella analytic curve
    u2_pma = pma_table["by_epoch"]["UCAC2"]["sys_10mas"]
    kerv = run_engine_a3_kervella(ds_dr3, delta_v_km_s=max(0.05, u2_pma["delta_v_km_s"]), dt_baseline_yr=u2_pma["dt_yr"])

    # Perspective acceleration check (Assumption A9)
    pm_tot = math.hypot(g3["pmra_mas_yr"], g3["pmdec_mas_yr"])
    rv_val = g3["rv_km_s"] if g3["rv_km_s"] is not None else 0.0
    persp_acc = perspective_acceleration_mas_yr2(g3["parallax_mas"], pm_tot, rv_val)

    # Gaia DR2 vs DR3 proper motion comparison
    dr2_vs_dr3 = None
    if rec["gaia_dr2"] and rec["gaia_dr2"]["pmra_mas_yr"] is not None:
        g2 = rec["gaia_dr2"]
        d_pmra = g3["pmra_mas_yr"] - g2["pmra_mas_yr"]
        d_pmde = g3["pmdec_mas_yr"] - g2["pmdec_mas_yr"]
        s_ra = math.hypot(g3["e_pmra_mas_yr"], g2["e_pmra_mas_yr"] or 0.1)
        s_de = math.hypot(g3["e_pmdec_mas_yr"], g2["e_pmdec_mas_yr"] or 0.1)
        dr2_vs_dr3 = {
            "d_pmra_dr3_minus_dr2_mas_yr": d_pmra,
            "d_pmdec_dr3_minus_dr2_mas_yr": d_pmde,
            "sigma_d_pmra": s_ra,
            "sigma_d_pmdec": s_de,
            "snr_dr3_vs_dr2": math.hypot(d_pmra / s_ra, d_pmde / s_de),
        }

    # Model B: SED Veto (with spectroscopic Teff & extinction prior from Gaia DR3 GSP-Spec/GSP-Phot)
    teff_spec = g3["Teff_gspspec"]
    teff_phot = g3["Teff_gspphot"]
    teff_center = 0.5 * (teff_spec + teff_phot) if (teff_spec and teff_phot) else (teff_spec or teff_phot or 4650.0)
    av_center = (g3["AG_gspphot"] / 0.789) if g3["AG_gspphot"] else 0.60
    sed_res = fit_sed_hypotheses(
        photometry=rec["photometry"],
        dist_pc=rec["dist_pc"],
        m1_msun=rec["m1_est_msun"],
        m2_claimed_msun=2.3,
        teff_init=teff_center,
        rad_init=g3["Rad_Flame"] or 10.0,
        av_init=av_center,
        teff_prior=(teff_center, 150.0),
        av_prior=(av_center, 0.15),
    )

    verdict = evaluate_verdict(pma_table, smc_dr3, prof_dr3, sed_res, g3)

    # Strip non-serializable dataclass objects from rec
    target_out = {
        k: v for k, v in rec.items() if k not in ("archival_epochs", "photometry")
    }
    target_out["archival_epochs"] = [ep.__dict__ for ep in rec["archival_epochs"]]
    target_out["photometry"] = [p.__dict__ for p in rec["photometry"]]

    audit = {
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "target_name": "UCAC2 9255556",
        "target": target_out,
        "model_a": {
            "pma_table": pma_table,
            "dr2_vs_dr3_pm": dr2_vs_dr3,
            "perspective_acc_mas_yr2": persp_acc,
            "engine_a1_smc_dr3": {k: v for k, v in smc_dr3.items() if k != "posterior_draws"},
            "engine_a1_smc_5yr": {k: v for k, v in smc_5yr.items() if k != "posterior_draws"},
            "engine_a1_smc_rc_giant_m1_1p2": {k: v for k, v in smc_rc.items() if k != "posterior_draws"},
            "engine_a2_profile": prof_dr3,
            "engine_a3_kervella": kerv,
        },
        "model_b_sed": sed_res,
        "verdict": verdict,
    }

    args.out_json.parent.mkdir(parents=True, exist_ok=True)
    args.out_json.write_text(json.dumps(audit, indent=2) + "\n")

    swarm = json.loads(args.swarm_json.read_text()) if args.swarm_json.exists() else None
    make_figure(args.out_fig, audit, swarm)

    # Print crisp executive summary
    print("=" * 72)
    print(f"UNBLINDED PEER AUDIT: UCAC2 9255556 (Gaia DR3 {g3['source_id']})")
    print(f"  RA={g3['ra_deg']:.6f}, Dec={g3['dec_deg']:.6f}, Plx={g3['parallax_mas']:.4f} +/- {g3['e_parallax_mas']:.4f} mas (d={rec['dist_pc']:.1f} pc)")
    print(f"  PM_DR3=({g3['pmra_mas_yr']:.3f}, {g3['pmdec_mas_yr']:.3f}) mas/yr, RUWE={g3['ruwe']:.3f}, AEN={g3['astrometric_excess_noise_mas']:.3f} mas (sig={g3['astrometric_excess_noise_sig']:.1f}), NSS={g3['non_single_star_flag']}")
    print(f"  G={g3['Gmag']}, BP={g3['BPmag']}, RP={g3['RPmag']}, Teff={g3['Teff_gspphot']}, M1={rec['m1_est_msun']:.2f} Msun, RV={g3['rv_km_s']} +/- {g3['e_rv_km_s']} km/s")
    print("-" * 72)
    for ep_name, ep_vals in pma_table["by_epoch"].items():
        r10 = ep_vals["sys_10mas"]
        r0 = ep_vals["sys_0mas"]
        print(f"  PMa [{ep_name:6s}, dt={r10['dt_yr']:5.2f} yr]: dmu=({r10['d_pmra_mas_yr']:+.2f}, {r10['d_pmdec_mas_yr']:+.2f}) mas/yr, dv={r10['delta_v_km_s']:.2f} km/s | SNR(0mas)={r0['snr_pma']:.2f}, SNR(10mas)={r10['snr_pma']:.2f}")
    if dr2_vs_dr3:
        print(f"  DR3-DR2 PM: dmu=({dr2_vs_dr3['d_pmra_dr3_minus_dr2_mas_yr']:+.3f}, {dr2_vs_dr3['d_pmdec_dr3_minus_dr2_mas_yr']:+.3f}) mas/yr, SNR={dr2_vs_dr3['snr_dr3_vs_dr2']:.2f}")
    pq = smc_dr3["period_yr_quantiles_2p5_16_50_84_97p5"]
    mq = smc_dr3["m2_msun_quantiles_2p5_16_50_84_97p5"]
    print(f"  Engine A1 (SMC DR3): P={pq[2]:.1f} [{pq[1]:.1f}, {pq[3]:.1f}] yr, M2={mq[2]:.2f} [{mq[1]:.2f}, {mq[3]:.2f}] Msun, P(M2 in [2,3])={smc_dr3['prob_m2_in_2_3']:.3f}, P(M2<1.4)={smc_dr3['prob_m2_lt_1p4']:.3f}")
    print(f"  Engine A2 (Profile): dchi2(34yr,2.3Msun)={prof_dr3['dchi2_at_claimed_34yr_2p3msun']:.2f}, dchi2(M2<=1.2)={prof_dr3['dchi2_best_m2_le_1p2msun']:.2f}")
    print(f"  Engine A3 (Kervella): M2(34yr, DR3)={kerv['m2_at_34yr_dr3_msun']:.2f} Msun, M2(34yr, 5yr)={kerv['m2_at_34yr_5yr_msun']:.2f} Msun")
    print(f"  Model B (SED): H0 chi2={sed_res['H0_dark']['chi2']:.1f} (L1={sed_res['H0_dark']['luminosity_lsun']:.2f} Lsun), H1(2.3MS) dchi2={sed_res['H1_single_ms']['delta_chi2_vs_H0']:.1f}, H2(1.15+1.15) dchi2={sed_res['H2_inner_ms_binary']['delta_chi2_vs_H0']:.1f}, dil_H2={sed_res['H2_inner_ms_binary']['photocenter_dilution_ratio']:.2f}")
    print(f"  VERDICT: {verdict['verdict']} — {verdict['reason']}")
    print("=" * 72)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
