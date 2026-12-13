# Blind Clean-Room Referee Report (R1) — `UCAC2 9255556` Independent Peer Audit

- **Repository Audited:** `rpinho/ucac2-9255556-peer-check-2026` (pre-release audit repo)
- **Audited Commit:** `fe39baae14eb6b04a5c7ed24026553bec0959db4`
- **Pre-Unblinding Freeze Commit:** `a0c04246736aaaccfd4653b527cc186fb6b0bb87`
- **Verification Compute Host:** Clean-room Apple Silicon host (isolated `.venv`)
- **Referee Verdict:** **`VERDICT: MINOR REVISION`**

---

## 1. Executive Summary

The core scientific analysis, data integrity, pre-registration discipline, physical derivations, and fresh-clone reproducibility are **verified and sound**. The main conclusion — **`DEGENERATE WITH MS BINARY OR PERIOD`** (real accelerating K-giant binary confirmed across 4 independent channels; single `2.3 M☉` A0V star ruled out at `Δχ² = +41.1`; `1.15 + 1.15 M☉` close inner MS+MS binary permitted at `Δχ² = +1.7`; severe astrometric `(P, M₂)` degeneracy; Newton's-law RV acceleration bound `r ≤ 7.49 AU` vs circular `34 yr` `a = 15.9–18.1 AU`) — holds without qualification.

However, a **`MINOR REVISION`** is required before final acceptance to fix:
1. A **wrong TIC identifier** (`TIC 451936374` instead of the true **`TIC 15530449`**) in `RESULTS.md`, `STATUS.md`, and `LAUNCH_FACTS.md`;
2. **Five prose-vs-JSON transcription discrepancies** in `RESULTS.md` / `STATUS.md` / `LAUNCH_FACTS.md` / `README.md` (including Gaia DR3 PM uncertainties and `H1` photocenter dilution);
3. A **concrete resampling bug** in `src/model_a_astrometry.py:362-363` where `posterior_draws` independently resamples `period_yr` and `m2_msun` (breaking their joint correlation).

---

## 2. Independent Verification Checklist

### 2.1 Git Pre-Registration Ordering & Post-Freeze Diff
- **PASSED.** `a0c04246736aaaccfd4653b527cc186fb6b0bb87` (`2026-12-13 17:55:28 -0500`) committed `FREEZE.md`, `ASSUMPTIONS.md`, `data/metadata/manifest.json`, `results/model_c_swarm.json` (`N = 5,000` trials, `GATE_PASS = True`), and all 3 models prior to unblinding (`0ee0a02c` at `18:01:01 -0500`, `fe39baae` at `18:02:54 -0500`).
- **Post-freeze code diff (`git diff a0c04246..fe39baae -- src/ tests/`):** Audited line-by-line. Only two changes occurred:
  1. `src/model_b_sed.py:141-176`: Added optional Gaussian spectroscopic `teff_prior` and `av_prior` to break the optical/IR `Teff–A_V` runaway degeneracy (`25,000 K + A_V = 4.2`), transparently disclosed in `GRIEF.md:7-9` and locked with permanent regression test `tests/test_kepler_and_pma.py:127-141`.
  2. `src/unblind_audit.py:346-384,694-700,728-743`: Added Gaia DR3 `nss_non_linear_spectro.csv` (`SecondDegreeTrendSB1`) parsing, Newton's-law RV acceleration bound, and red-clump giant sensitivity run (`M₁ = 1.20 ± 0.25 M☉`). The pre-registered rubric in `evaluate_verdict` (`src/unblind_audit.py:488-554`) was untouched.
- **Raw Data Manifest Integrity:** Verified `49/50` catalog queries `status == "ok"` (`simbad_basic_30arcsec` failed, disclosed in `GRIEF.md:23-24`) with **`0` SHA-256 mismatches** across all 49 files in `data/raw/`.

### 2.2 Fresh-Clone `pytest` & Bit-for-Bit Reproduction on M4
- **PASSED.** Created a fresh `git clone` at `fe39baae14eb6b04a5c7ed24026553bec0959db4` in a clean temporary directory:
  - `pytest -v`: **`9/9` PASSED** (`7.44 s`).
  - `PYTHONPATH=src python src/unblind_audit.py --raw-dir data/raw --swarm-json results/model_c_swarm.json --out-json /tmp/referee_r1_unblind.json --out-fig /tmp/referee_r1_fig1.png`:
  - `diff -u results/unblind_audit.json /tmp/referee_r1_unblind.json`: **Bit-for-bit identical across all 1,747 non-timestamp lines**; only line 2 (`"timestamp_utc"`) differed.

### 2.3 Primary Catalog & Physics Verification
- **Gaia DR3 (`6077537779376095104`):** Independently verified against `data/raw/gaia_dr3_source_30arcsec.csv`, `data/raw/gaia_dr3_astrophysical_parameters.csv`, and `data/raw/gaia_dr3_nss_non_linear_spectro.csv`:
  - `parallax = 0.6956 ± 0.0225 mas`, `RUWE = 1.520`, `astrometric_excess_noise = 0.147 mas` (`43.99σ`), `non_single_star = 2`.
  - `SecondDegreeTrendSB1`: `first_deriv_velocity = -0.02102729 ± 0.00384285 km/s/day` → **`dv_r/dt = -7.680 ± 1.404 km/s/yr`** (`5.47σ`, `49` transits, `GoF = 0.556`).
  - `GSP-Spec`: `Teff = 4562 K`, `log g = 2.11`, `[M/H] = +0.09`; `FLAME`: `M₁ = 2.802 M☉`, `R₁ = 10.05 R☉`, `L₁ = 45.42 L☉`.
  - `DR3 - DR2` PM shift: `(-0.006, +0.295) mas/yr` (`SNR = 6.79`).
- **UCAC2 / UCAC4 PMa:** Back-propagation from J2000.0 to mean epochs `1998.121` (UCAC2) and `1990.03` (UCAC4) in `src/unblind_audit.py:125-127,256-257` is mathematically exact. Spherical tangent-plane PMa gives UCAC2 `SNR = 3.15` (`σ_sys = 0`) / `2.62` (`σ_sys = 10 mas`), UCAC4 `SNR = 2.77` / `2.20`, joint multi-epoch null `SNR = 4.31` / `3.57`.
- **11-Band SED (`Model B`):** Confirmed `H0` (`L₁ = 51.64 L☉`, `χ² = 79.47`), `H1` single `2.3 M☉` A0V (`Δχ² = +41.07`), `H2` equal-mass `1.15 + 1.15 M☉` inner MS+MS binary (`Δχ² = +1.71`, `q_F = 0.080`, `δ/δ_dark = 0.835`).
- **Exact Newton's-Law RV Acceleration Bound:** Confirmed `G M☉ / (1 AU)² = 187.139 km/s/yr`, yielding `r ≤ sqrt(187.14 × 2.3 / 7.6802) = 7.49 AU` vs circular 34-yr semi-major axis `a = 18.07 AU` (`M₁ = 2.80 M☉`, `e_min = 0.59`) and `a = 15.93 AU` (`M₁ = 1.20 M☉`, `e_min = 0.53`). Even at a `2σ` downward fluctuation of `|dv_r/dt|` (`4.87 km/s/yr`), `r ≤ 9.40 AU` still requires `e ≥ 0.41–0.48`, ruling out a circular 34-yr orbit (`max |dv_r/dt| = 1.32–1.70 km/s/yr`, `4.3σ–4.5σ` discrepant).

---

## 3. Required Minor Revisions (Exact `file:line` Citations)

### R1 — Wrong TIC Identifier in Prose & Fact Sheet (Factual Error)
- **Locations:** `RESULTS.md:11`, `STATUS.md:4`, `LAUNCH_FACTS.md:3`
- **Issue:** All three files identify the target as `TIC 451936374`.
- **Ground Truth:** `data/raw/vizier_tic82.tsv:160` (`_r = 0.035"`, `GAIA = 6077537779376095104`, `UCAC4 = 189-070699`) and `results/unblind_audit.json:54` give **`TIC 15530449`**.
- **Required Fix:** Replace `TIC 451936374` with **`TIC 15530449`** in `RESULTS.md:11`, `STATUS.md:4`, and `LAUNCH_FACTS.md:3`.

### R2 — Prose-vs-JSON Numerical Transcription Mismatches
- **R2a (`RESULTS.md:16`):** Gaia DR3 PM is written as `(-7.820 ± 0.021, -2.282 ± 0.024) mas/yr`. Actual values in `data/raw/gaia_dr3_source_30arcsec.csv` and `results/unblind_audit.json:17-20` are **`(-7.820 ± 0.015, -2.282 ± 0.017) mas/yr`**.
- **R2b (`RESULTS.md:70`):** `H1` SED row states `χ² = 120.6`, `q_F = 0.40`, `δ/δ_dark = 0.44`. Actual values in `results/unblind_audit.json:1594-1598` are **`χ² = 120.5`**, **`q_F = 0.42`**, and **`δ/δ_dark = 0.34`** (`0.10` error on photocenter dilution).
- **R2c (`RESULTS.md:48-49`):** `P(M₂ ∈ [2, 3])` is listed as `13.9%` (5-yr window) and `14.1%` (RC giant `M₁ = 1.20`). Actual values in `results/unblind_audit.json:584,623` are **`14.1%`** (5-yr) and **`16.3%`** (RC giant).
- **R2d (`RESULTS.md:88`, `STATUS.md:7`, `LAUNCH_FACTS.md:17`):** Model C `TPR(BH1/BH3/NS1)` is reported as `99.8%` (`0.9980`), which is `rate_ruwe_gt_1p4`, whereas the combined gate metric `tpr_bench_bh_ns_pma5_or_ruwe` in `results/model_c_swarm.json:8,43` is **`0.9990` (`99.9%`)**.
- **R2e (`RESULTS.md:40`, `README.md:15`, `LAUNCH_FACTS.md:12`):** Joint multi-epoch null `SNR (σ_sys = 10 mas)` is written as `3.56`, whereas `results/unblind_audit.json:502,1740` is `3.5660`, which rounds to **`3.57`**.

### R3 — Independent Resampling Bug in `posterior_draws`
- **Location:** `src/model_a_astrometry.py:361-364`
- **Issue:**
  ```python
  "posterior_draws": {
      "period_yr": P[rng.choice(n_samples, size=min(2000, n_samples), p=w)].tolist(),
      "m2_msun": M2[rng.choice(n_samples, size=min(2000, n_samples), p=w)].tolist(),
  },
  ```
  Calling `rng.choice` twice independently breaks the joint `(P, M₂)` pairing in `posterior_draws`. While this does not affect any reported summary statistics or `fig1` (which use `P, M2, w` directly and `engine_a2_profile`), it is a genuine code bug.
- **Required Fix:** Draw a single shared index vector `idx = rng.choice(n_samples, size=min(2000, n_samples), p=w)` and index `P[idx]` and `M2[idx]`, and add a permanent pytest regression test in `tests/test_kepler_and_pma.py` verifying that `posterior_draws` preserves paired draws (and note: since `posterior_draws` is stripped before writing `results/unblind_audit.json`, this will not alter any JSON numbers).

---

## 4. Non-Blocking Hygiene Notes (Informational)
1. `src/model_a_astrometry.py:66,111`: `AstrometricDataset.gaia_dr2_pm` is listed in the docstring of `batch_orbit_chi2` but unused. Leaving DR2 out of `batch_orbit_chi2` is scientifically appropriate because DR2 and DR3 share overlapping Gaia transits; simply align the docstring.
2. `src/model_a_astrometry.py:141-190`: `batch_orbit_chi2` decouples RA and Dec (omitting `pmra_pmdec_corr_gaia = 0.6255`), whereas `compute_spherical_pma` includes it. Because archival positional errors (`~1 mas/yr`) exceed Gaia PM errors (`~0.016 mas/yr`) by `> 60×`, the numerical impact on `chi2` is `< 10⁻⁴`, so this is negligible for this target.
3. `src/model_a_astrometry.py:274`: `run_engine_a1_smc` implements single-stage importance sampling rather than two-stage adaptive SMC, though its effective sample size is very healthy (`ESS = 7,792` / `4,820` / `5,354`).

---

## 5. Final Ruling

**`VERDICT: MINOR REVISION`**

Once **R1**, **R2a–R2e**, and **R3** are fixed, committed, and verified with `pytest` (`10/10`) and fresh-clone rerun on M4, this audit will be ready for immediate **`ACCEPT`**.
