# Pre-Registered Analysis Freeze — `UCAC2 9255556` Independent Peer Audit

- **Freeze Timestamp (UTC):** 2026-12-13 (committed to git BEFORE unblinding `UCAC2 9255556`)
- **Target:** `UCAC2 9255556`
- **Claim Under Friendly Independent Peer Check:** `@varun_mathur` (Varun Mathur, Dec 13, 2026) reports a quiet `~2.2–2.4 M_sun` mass-gap compact object (heaviest neutron star or lightest black hole) on a `~34-year` orbit around `UCAC2 9255556`, inferred from 5-year ESA Gaia + archival astrometry.
- **Blinding Status at Freeze:** Raw public catalog files are fetched into `data/raw/` via blind manifest logging (file names, row counts, SHA-256 only). Zero astrometric, photometric, spectroscopic, or orbital parameters of `UCAC2 9255556` have been inspected, printed, plotted, or fitted prior to this freeze commit.

---

## 1. Pre-Registered Decision Criteria (Verdict Rubric)

We will issue one of four pre-registered peer-check verdicts based strictly on the quantitative outputs of Models A, B, and C:

1. **CONFIRMED:**
   - Significant multi-epoch proper-motion anomaly (`SNR_PMA >= 5.0` with conservative archival systematic floor `sigma_sys = 10 mas`) AND/OR significant Gaia DR3 non-single-star astrometric acceleration/orbit;
   - Model A (SMC posterior & profile-likelihood scan) yields a well-localized dark-companion mass posterior whose 68% credible interval overlaps `[2.0, 2.6] M_sun`, excludes `M_2 < 1.4 M_sun` at `>= 95%` posterior probability, and constrains orbital period `P` within a factor of `<= 2x` around `34 yr` (i.e., `17 <= P_68% <= 68 yr`);
   - Model B rules out both a single MS companion (`Delta_BIC > 10`) AND an equal-mass inner MS+MS binary of total mass `2.2–2.4 M_sun` (`Delta_BIC > 10` or photocenter-suppression veto), AND finds no unresolved background blend (`sep < 3 arcsec`) or X-ray/UV excess inconsistent with a quiet compact object;
   - Model C confirms `FPR < 0.01` at the observed threshold and unbiased recovery in the matched synthetic regime.

2. **PARTIALLY SUPPORTED:**
   - Significant genuine astrometric reflex motion (`SNR_PMA >= 3.5` or Gaia NSS/RUWE/acceleration confirmation) requiring a companion;
   - The `~2.2–2.4 M_sun`, `~34 yr` dark-companion solution lies within the `95%` credible region of Model A (`Delta chi^2 <= 6.18` from global best fit);
   - **HOWEVER**, either (i) `P` and `M_2` have substantial posterior degeneracy (68% CI spans `> 2x` in `P` or includes `M_2 < 1.4 M_sun`), OR (ii) an inner MS+MS binary / WD+WD triple impostor cannot be ruled out at `3 sigma` by public photometry alone (requiring RV monitoring or high-contrast imaging).

3. **DEGENERATE WITH MS BINARY OR PERIOD:**
   - Genuine astrometric anomaly is present (`SNR_PMA >= 3.5` or Gaia NSS/RUWE),
   - **AND** Model A shows severe `(P, M_2)` degeneracy such that an ordinary lower-mass companion (`M_2 <= 1.2 M_sun`, e.g., MS star or single WD) or a substantially different period (`P < 15 yr` or `P > 80 yr`) fits the public astrometry equally well (`Delta chi^2 <= 4.0`) AND is permitted by Model B's SED/photocenter audit.

4. **CHALLENGED:**
   - Either no statistically significant astrometric anomaly survives conservative error/systematic-floor propagation (`SNR_PMA < 3.0` and `RUWE < 1.4` and no Gaia NSS acceleration/orbit),
   - **OR** the `~2.2–2.4 M_sun`, `~34 yr` dark-companion hypothesis is ruled out by the public data (`Delta chi^2 > 11.83`, i.e., `> 3 sigma` worse than best fit, or falsified by Gaia DR3 NSS / SED / blend / parallax / primary mass constraints).

---

## 2. Three Independent Audit Models

### Model A — Multi-Epoch Proper-Motion Anomaly & Astrometric Orbit Identifiability (`src/model_a_astrometry.py`)
- **Data inputs:** Exact positions, epochs, proper motions, parallaxes, and covariances from ESA Gaia DR3 (`gaiadr3.gaia_source`, `nss_two_body_orbit`, `nss_acceleration_astro`), Gaia DR2, UCAC2, UCAC4, 2MASS, Tycho-2, Hipparcos (if present), CatWISE/AllWISE, Pan-STARRS/SkyMapper.
- **Exact PMa statistic:** Spherical tangent-plane projection `Delta_alpha* = (alpha_G - alpha_0) cos(dec_mean)`, `Delta_delta = dec_G - dec_0`, with conservative archival reference-frame systematic floor `sigma_sys = 10 mas` added in quadrature to catalog positional uncertainties (and sensitivity sweep at `sigma_sys = 0, 5, 10, 20 mas`).
- **Three independent estimators inside Model A:**
  1. **Engine A1 (SMC / Adaptive Importance Sampling):** Full 7-parameter Keplerian photocenter orbit `(log10 P, e, cos i, Omega, omega, M0, log10 M2)` predicting both the exact Gaia linear-fit astrometry (over both 34-month DR3 baseline `[2014.56, 2017.40]` and 5-year baseline `[2014.56, 2019.56]` as a sensitivity check) and all archival epoch positions + Gaia astrometric excess noise / RUWE constraint.
  2. **Engine A2 (Profile-Likelihood Grid Scan):** 2D `(P, M_2)` grid optimizing `(e, i, Omega, omega, M0)` with multi-start Powell/Nelder-Mead to map exact `Delta chi^2(P, M_2)` contours independent of priors.
  3. **Engine A3 (Kervella Analytic PMa Mass-Period Curve):** Closed-form `M_2(P)` inversion of `Delta v_perp` with exact time-smearing window function `gamma(P)` and inclination projection averaging.

### Model B — Luminous-Companion / Inner-Binary Triple / Background-Blend SED Veto (`src/model_b_sed.py`)
- **Data inputs:** Multi-band photometry (`GALEX FUV/NUV`, `Gaia G/BP/RP`, `APASS/PS1/SkyMapper`, `2MASS J/H/Ks`, `AllWISE W1-W4`), Gaia DR3 parallax (with zero-point check) & `astrophysical_parameters`, nearby Gaia DR3 sources within 30 arcsec, and X-ray catalogs (`4XMM-DR13`, `CSC 2.1`, `eRASS1`, `2RXS`).
- **Models compared:**
  - `H0`: Single primary star (`T_eff,1, R_1, A_V`) + dark companion (`F_2 = 0`).
  - `H1`: Primary star + single MS companion (`M_2`), using calibrated Pecaut & Mamajek (2013) MS mass-luminosity-temperature relations + Fitzpatrick/CCM extinction (`R_V = 3.1`).
  - `H2`: Primary star + equal-mass close inner MS+MS binary (`M_2/2 + M_2/2`), the minimal-luminosity non-degenerate impostor for total mass `M_2`.
  - `H3`: Photocenter dilution check `delta = q_M/(1+q_M) - q_F/(1+q_F)` and Gaia neighbor / IPD blend check.

### Model C — Synthetic Identifiability & False-Positive Control Swarm (`src/model_c_swarm_controls.py`)
- **Total trials:** `N = 5,000` (`>= 4,500`), deterministic RNG seed `20261213`.
- **5 regimes (1,000 trials each):**
  1. `pos_massgap_34yr`: Planted `M_2 = 2.3 M_sun`, `P = 34 yr` dark companion.
  2. `pos_bench_bh_ns`: Planted Gaia-BH1 (`0.51 yr, 9.6 M_sun`), Gaia-BH3 (`11.6 yr, 32.7 M_sun`), and Gaia-NS1 (`2.0 yr, 1.9 M_sun`) dark companions.
  3. `neg_single_star`: Single star (`M_2 = 0`) + catalog measurement noise + `10 mas` archival systematic floor.
  4. `neg_ordinary_ms`: Ordinary MS+MS binary (`M_2 in [0.3, 1.2] M_sun`, `P in [5, 60] yr`) with self-consistent `q_F`.
  5. `neg_inner_triple`: Hierarchical triple (`M_2 = 1.1 + 1.1 = 2.2 M_sun` inner MS+MS binary, `P = 34 yr`) around dwarf & giant primaries.
- **Pre-unblinding gate:** Model C MUST pass before unblinding `UCAC2 9255556`:
  - `FPR(neg_single_star, SNR_PMA > 5) < 0.01`,
  - `TPR(pos_bench_bh_ns) > 0.70`,
  - `TPR(pos_massgap_34yr)` and `(P, M_2)` identifiability metrics recorded quantitatively.

---

## 3. Reproducibility & Fresh-Clone Contract
- All scripts are deterministic (fixed seeds) and read exclusively from `data/raw/`.
- A clean `git clone` of this repository re-running `pytest` and the audit pipeline must reproduce identical JSON outputs to machine precision.
