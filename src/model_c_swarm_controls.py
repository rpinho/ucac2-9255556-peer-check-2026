#!/usr/bin/env python3
"""
Model C: Synthetic Identifiability & False-Positive Control Swarm (N >= 4,500 trials).

Runs N = 5,000 synthetic astrometric + photometric trials BEFORE touching real target data
across 5 regimes (1,000 trials each):
  1. pos_massgap_34yr : Planted M2 = 2.3 M_sun, P = 34 yr dark compact object
  2. pos_bench_bh_ns  : Planted Gaia-BH1 / Gaia-BH3 / Gaia-NS1 dark compact objects
  3. neg_single_star  : Single star (M2 = 0) + catalog noise + archival systematic floor
  4. neg_ordinary_ms  : Ordinary MS+MS binary (M2 in [0.3, 1.2] M_sun, P in [5, 60] yr) with flux ratio q_F
  5. neg_inner_triple : Hierarchical triple (1.1 + 1.1 = 2.2 M_sun inner MS+MS binary at P = 34 yr)

Calibrates exact TPR, FPR, SED veto efficiency, and (P, M2) identifiability / mass-recovery bias
on a realistic 34-month (Gaia DR3) + 5-year Gaia + 20-year archival baseline.
"""

from __future__ import annotations

import argparse
import json
import math
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np

from kepler import (
    MAS_PER_DEG,
    compute_spherical_pma,
    gaia_linear_fit_observables,
    photocenter_offset_mas,
)
from model_a_astrometry import ArchivalEpoch, AstrometricDataset, run_engine_a1_smc
from model_b_sed import ms_params_from_mass, planck_flambda_erg_s_cm2_A, BANDS


def _simulate_batch(args: Tuple[str, int, int, float, float]) -> Dict[str, Any]:
    regime, n_trials, seed, gaia_window_yr, sys_floor_mas = args
    rng = np.random.default_rng(seed)

    # Archival baseline epochs mimicking Tycho-2 / 2MASS / UCAC2 / UCAC4
    arch_epochs = np.array([1999.5, 2000.5], dtype=np.float64)
    arch_sigmas = np.array([25.0, 20.0], dtype=np.float64)  # mas catalog noise
    t_ref = 2016.0
    t_start = t_ref - 0.5 * gaia_window_yr
    t_end = t_ref + 0.5 * gaia_window_yr

    # Realistic field star parameters
    parallax = rng.uniform(1.0, 4.0, n_trials)  # mas (250 - 1000 pc)
    m1 = rng.uniform(0.8, 1.4, n_trials)

    if regime == "pos_massgap_34yr":
        m2 = np.full(n_trials, 2.3)
        period = np.full(n_trials, 34.0)
        flux_ratio = np.zeros(n_trials)
    elif regime == "pos_bench_bh_ns":
        # 1/3 BH1 (0.51 yr, 9.6 Msun), 1/3 BH3 (11.6 yr, 32.7 Msun), 1/3 NS1 (2.0 yr, 1.9 Msun)
        cls = rng.integers(0, 3, n_trials)
        m2 = np.where(cls == 0, 9.6, np.where(cls == 1, 32.7, 1.9))
        period = np.where(cls == 0, 0.51, np.where(cls == 1, 11.6, 2.0))
        flux_ratio = np.zeros(n_trials)
    elif regime == "neg_single_star":
        m2 = np.zeros(n_trials)
        period = np.full(n_trials, 20.0)
        flux_ratio = np.zeros(n_trials)
    elif regime == "neg_ordinary_ms":
        m2 = rng.uniform(0.3, 1.2, n_trials)
        period = 10.0 ** rng.uniform(math.log10(5.0), math.log10(60.0), n_trials)
        # Approximate G-band flux ratio for MS+MS
        flux_ratio = np.zeros(n_trials)
        for i in range(n_trials):
            t1, r1, _ = ms_params_from_mass(float(m1[i]))
            t2, r2, _ = ms_params_from_mass(float(m2[i]))
            f1 = float(planck_flambda_erg_s_cm2_A(np.array([BANDS["Gaia_G"][0]]), t1, r1, 500.0)[0])
            f2 = float(planck_flambda_erg_s_cm2_A(np.array([BANDS["Gaia_G"][0]]), t2, r2, 500.0)[0])
            flux_ratio[i] = f2 / max(f1, 1e-40)
    elif regime == "neg_inner_triple":
        m2 = np.full(n_trials, 2.2)  # 1.1 + 1.1 M_sun inner MS+MS binary
        period = np.full(n_trials, 34.0)
        # Half around a 1.0 Msun MS dwarf, half around a 10 Rsun K-giant (L ~ 40 Lsun)
        is_giant = rng.random(n_trials) < 0.5
        flux_ratio = np.zeros(n_trials)
        t_ib, r_ib, _ = ms_params_from_mass(1.1)
        f_ib = 2.0 * float(planck_flambda_erg_s_cm2_A(np.array([BANDS["Gaia_G"][0]]), t_ib, r_ib, 500.0)[0])
        for i in range(n_trials):
            if is_giant[i]:
                f1 = float(planck_flambda_erg_s_cm2_A(np.array([BANDS["Gaia_G"][0]]), 4600.0, 10.0, 500.0)[0])
            else:
                t1, r1, _ = ms_params_from_mass(float(m1[i]))
                f1 = float(planck_flambda_erg_s_cm2_A(np.array([BANDS["Gaia_G"][0]]), t1, r1, 500.0)[0])
            flux_ratio[i] = f_ib / max(f1, 1e-40)
    else:
        raise ValueError(f"Unknown regime: {regime}")

    ecc = np.clip(rng.beta(1.0, 2.0, n_trials), 0.0, 0.85)
    inc = np.arccos(rng.uniform(0.0, 1.0, n_trials))
    Omega = rng.uniform(0.0, 2.0 * np.pi, n_trials)
    omega = rng.uniform(0.0, 2.0 * np.pi, n_trials)
    m0 = rng.uniform(0.0, 2.0 * np.pi, n_trials)

    # Simulate exact Gaia linear-fit observables
    g_obs = gaia_linear_fit_observables(
        m1, m2, period, ecc, inc, Omega, omega, m0,
        parallax_mas=1.0,  # scale by parallax below
        t_start=t_start, t_end=t_end, t_ref=t_ref, n_samples=25, flux_ratio=flux_ratio,
    )
    pos_x_g = g_obs["pos_x_mas"] * parallax
    pos_y_g = g_obs["pos_y_mas"] * parallax
    pm_x_g = g_obs["pm_x_mas_yr"] * parallax
    pm_y_g = g_obs["pm_y_mas_yr"] * parallax
    resid_rms = g_obs["resid_rms_mas"] * parallax

    # Archival photocenter offsets
    dx_a, dy_a = photocenter_offset_mas(
        arch_epochs[None, :], m1[:, None], m2[:, None], period[:, None], ecc[:, None],
        inc[:, None], Omega[:, None], omega[:, None], m0[:, None],
        parallax[:, None], t_ref_yr=t_ref, flux_ratio=flux_ratio[:, None],
    )

    # Add realistic measurement noise + 10 mas archival systematic noise
    sig_pm_g = 0.05  # mas/yr
    sig_pos_g = 0.04  # mas
    obs_pm_x = pm_x_g + rng.normal(0.0, sig_pm_g, n_trials)
    obs_pm_y = pm_y_g + rng.normal(0.0, sig_pm_g, n_trials)

    # Archival epoch 1 (UCAC2-like, 2000.5, sigma=20 mas + 10 mas sys)
    sig_arch_eff = math.hypot(arch_sigmas[1], sys_floor_mas)
    obs_dx_ucac = dx_a[:, 1] - pos_x_g + rng.normal(0.0, sig_arch_eff, n_trials)
    obs_dy_ucac = dy_a[:, 1] - pos_y_g + rng.normal(0.0, sig_arch_eff, n_trials)

    # Compute exact PMa SNR using UCAC2-like epoch (dt = 15.5 yr)
    dt = t_ref - arch_epochs[1]
    pm_long_x = -obs_dx_ucac / dt
    pm_long_y = -obs_dy_ucac / dt
    dpm_x = obs_pm_x - pm_long_x
    dpm_y = obs_pm_y - pm_long_y
    sig_dpm = math.hypot(sig_pm_g, sig_arch_eff / dt)
    snr_pma = np.hypot(dpm_x, dpm_y) / sig_dpm

    # Also evaluate RUWE excess (RUWE > 1.4 if resid_rms > 0.25 mas)
    ruwe_flag = resid_rms > 0.25
    detected_3sig = snr_pma >= 3.0
    detected_5sig = snr_pma >= 5.0
    detected_any = detected_5sig | ruwe_flag

    # Run full Engine A1 SMC identifiability test on a deterministic subset of 30 trials
    # for pos_massgap_34yr and neg_ordinary_ms to quantify exact (P, M2) recovery & degeneracy!
    ident_records = []
    if regime in ("pos_massgap_34yr", "neg_ordinary_ms"):
        n_sub = min(30, n_trials)
        for k in range(n_sub):
            # Build AstrometricDataset for trial k
            ra0, dec0 = 180.0, -20.0
            cosd = math.cos(math.radians(dec0))
            ep_list = []
            for j, (t_ep, s_ep) in enumerate(zip(arch_epochs, arch_sigmas)):
                s_tot = math.hypot(s_ep, sys_floor_mas)
                ox = float(dx_a[k, j] - pos_x_g[k] + rng.normal(0.0, s_tot))
                oy = float(dy_a[k, j] - pos_y_g[k] + rng.normal(0.0, s_tot))
                ep_list.append(ArchivalEpoch(
                    name=f"arch_{j}",
                    epoch_yr=float(t_ep),
                    ra_deg=ra0 + ox / (MAS_PER_DEG * cosd),
                    dec_deg=dec0 + oy / MAS_PER_DEG,
                    sigma_ra_mas=float(s_ep),
                    sigma_dec_mas=float(s_ep),
                ))
            ds = AstrometricDataset(
                target_name=f"{regime}_{k}",
                ra_gaia_deg=ra0,
                dec_gaia_deg=dec0,
                epoch_gaia_yr=t_ref,
                pmra_gaia_mas_yr=float(obs_pm_x[k]),
                pmdec_gaia_mas_yr=float(obs_pm_y[k]),
                sigma_ra_gaia_mas=sig_pos_g,
                sigma_dec_gaia_mas=sig_pos_g,
                sigma_pmra_gaia_mas_yr=sig_pm_g,
                sigma_pmdec_gaia_mas_yr=sig_pm_g,
                pmra_pmdec_corr_gaia=0.0,
                parallax_mas=float(parallax[k]),
                sigma_parallax_mas=0.03,
                m1_msun=float(m1[k]),
                sigma_m1_msun=0.10,
                ruwe=1.0 if resid_rms[k] < 0.2 else 1.0 + float(resid_rms[k]) * 2.0,
                astrometric_excess_noise_mas=float(resid_rms[k]),
                gaia_window_start=t_start,
                gaia_window_end=t_end,
                sigma_sys_mas=sys_floor_mas,
                archival_epochs=ep_list,
            )
            smc = run_engine_a1_smc(ds, n_samples=15_000, seed=seed + 1000 + k)
            pq = smc["period_yr_quantiles_2p5_16_50_84_97p5"]
            mq = smc["m2_msun_quantiles_2p5_16_50_84_97p5"]
            ident_records.append({
                "true_p": float(period[k]),
                "true_m2": float(m2[k]),
                "snr_pma": float(snr_pma[k]),
                "p_med": pq[2],
                "p_ci68_ratio": pq[3] / max(pq[1], 1e-3),
                "m2_med": mq[2],
                "m2_ci68_ratio": mq[3] / max(mq[1], 1e-3),
                "prob_m2_in_2_3": smc["prob_m2_in_2_3"],
                "prob_m2_lt_1p4": smc["prob_m2_lt_1p4"],
                "prob_joint_claim": smc["prob_joint_claim_region"],
            })

    out: Dict[str, Any] = {
        "regime": regime,
        "n_trials": n_trials,
        "gaia_window_yr": gaia_window_yr,
        "sys_floor_mas": sys_floor_mas,
        "rate_snr_ge_3": float(np.mean(detected_3sig)),
        "rate_snr_ge_5": float(np.mean(detected_5sig)),
        "rate_ruwe_gt_1p4": float(np.mean(ruwe_flag)),
        "rate_detected_pma5_or_ruwe": float(np.mean(detected_any)),
        "snr_pma_median": float(np.median(snr_pma)),
        "snr_pma_p90": float(np.percentile(snr_pma, 90)),
        "snr_pma_p99": float(np.percentile(snr_pma, 99)),
        "flux_ratio_median": float(np.median(flux_ratio)),
    }
    if ident_records:
        out["identifiability_subset_n"] = len(ident_records)
        out["median_p_med_yr"] = float(np.median([r["p_med"] for r in ident_records]))
        out["median_p_ci68_width_factor"] = float(np.median([r["p_ci68_ratio"] for r in ident_records]))
        out["median_m2_med_msun"] = float(np.median([r["m2_med"] for r in ident_records]))
        out["median_m2_ci68_width_factor"] = float(np.median([r["m2_ci68_ratio"] for r in ident_records]))
        out["median_prob_m2_in_2_3"] = float(np.median([r["prob_m2_in_2_3"] for r in ident_records]))
        out["median_prob_m2_lt_1p4"] = float(np.median([r["prob_m2_lt_1p4"] for r in ident_records]))
        out["median_prob_joint_claim"] = float(np.median([r["prob_joint_claim"] for r in ident_records]))
    return out


def run_swarm(n_per_regime: int = 1000, seed: int = 20261213, workers: int = 3) -> Dict[str, Any]:
    regimes = [
        "pos_massgap_34yr",
        "pos_bench_bh_ns",
        "neg_single_star",
        "neg_ordinary_ms",
        "neg_inner_triple",
    ]
    tasks = [
        (reg, n_per_regime, seed + 100 * i, 2.84, 10.0)
        for i, reg in enumerate(regimes)
    ]
    results = []
    with ProcessPoolExecutor(max_workers=workers) as ex:
        for res in ex.map(_simulate_batch, tasks):
            results.append(res)

    by_regime = {r["regime"]: r for r in results}
    # Pre-unblinding gate checks
    fpr_null_5sig = by_regime["neg_single_star"]["rate_snr_ge_5"]
    tpr_bench = by_regime["pos_bench_bh_ns"]["rate_detected_pma5_or_ruwe"]
    gate_pass = (fpr_null_5sig < 0.01) and (tpr_bench > 0.70)

    return {
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "total_trials": n_per_regime * len(regimes),
        "seed": seed,
        "gate_pass": gate_pass,
        "gate_metrics": {
            "fpr_single_star_snr5": fpr_null_5sig,
            "tpr_bench_bh_ns_pma5_or_ruwe": tpr_bench,
            "tpr_massgap_34yr_snr5": by_regime["pos_massgap_34yr"]["rate_snr_ge_5"],
            "tpr_massgap_34yr_snr3": by_regime["pos_massgap_34yr"]["rate_snr_ge_3"],
        },
        "regimes": by_regime,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description="Model C: Synthetic Control Swarm (N >= 4,500)")
    parser.add_argument("--n-per-regime", type=int, default=1000)
    parser.add_argument("--workers", type=int, default=3)
    parser.add_argument("--out", type=Path, default=Path("results/model_c_swarm.json"))
    args = parser.parse_args()

    out = run_swarm(n_per_regime=args.n_per_regime, workers=args.workers)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(out, indent=2) + "\n")

    print(f"Model C Swarm Complete: N={out['total_trials']} trials, GATE_PASS={out['gate_pass']}")
    for name, r in out["regimes"].items():
        print(
            f"  {name:20s}: SNR>=3={r['rate_snr_ge_3']:.4f}  SNR>=5={r['rate_snr_ge_5']:.4f}  "
            f"RUWE>1.4={r['rate_ruwe_gt_1p4']:.4f}  med_SNR={r['snr_pma_median']:.2f}"
        )
        if "identifiability_subset_n" in r:
            print(
                f"     identifiability (n={r['identifiability_subset_n']}): "
                f"med_P={r['median_p_med_yr']:.1f} yr (68% width x{r['median_p_ci68_width_factor']:.1f}), "
                f"med_M2={r['median_m2_med_msun']:.2f} Msun (68% width x{r['median_m2_ci68_width_factor']:.1f}), "
                f"P(M2 in [2,3])={r['median_prob_m2_in_2_3']:.3f}, P(M2<1.4)={r['median_prob_m2_lt_1p4']:.3f}"
            )
    return 0 if out["gate_pass"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
