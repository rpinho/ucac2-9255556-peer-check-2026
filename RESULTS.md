# Independent Blind Peer Audit Results — `UCAC2 9255556` (`Gaia DR3 6077537779376095104`)

- **Claim Audited (Friendly Peer Check):** `@varun_mathur` (Varun Mathur, Dec 13, 2026) — quiet `~2.2–2.4 M☉` mass-gap compact object on a `~34-year` orbit around `UCAC2 9255556`, inferred from 5-year ESA Gaia + archival astrometry.
- **Pre-Unblinding Freeze Commit:** `a0c04246736aaaccfd4653b527cc186fb6b0bb87`
- **Pre-Registered Verdict:** **`DEGENERATE WITH MS BINARY OR PERIOD`** *(Real massive unseen companion strongly confirmed by 4 independent Gaia/archival channels; `(P ≈ 34 yr, M₂ ≈ 2.3 M☉)` is astrometrically consistent (`Δχ² = 0.95`) and a single `2.3 M☉` MS star is ruled out (`Δχ² = +41.1`), **but** public catalogs alone cannot uniquely pin down `(P, M₂)` or rule out a `1.15 + 1.15 M☉` close inner MS+MS binary hiding next to this `~45–52 L☉` K-giant!)*

---

## 1. Target Properties from Public Catalogs (`data/raw/`)

`UCAC2 9255556` matches **`Gaia DR3 6077537779376095104`** (`TIC 15530449`, `RA = 185.436372°`, `Dec = -52.343029°`):

| Parameter | Value | Source |
|---|---|---|
| Parallax `ϖ` | `0.6956 ± 0.0225 mas` (`d = 1401.5 pc` Bailer-Jones geo; `1438 pc` `1/ϖ`) | Gaia DR3 / Bailer-Jones eDR3 |
| Proper motion (Gaia DR3, 2016.0) | `(-7.820 ± 0.015, -2.282 ± 0.017) mas/yr` | Gaia DR3 (`I/355/gaiadr3`) |
| Proper motion (Gaia DR2, 2015.5) | `(-7.814, -2.577) mas/yr` (`Δμ_DR3-DR2 = (-0.006, +0.295) mas/yr`, **`SNR = 6.79`**) | Gaia DR2 (`I/345/gaia2`) |
| Astrometric quality | `RUWE = 1.520`, `astrometric_excess_noise = 0.147 mas` (**`44.0σ`**), `NSS = 2` | Gaia DR3 |
| Gaia DR3 NSS Spectroscopic Trend | **`SecondDegreeTrendSB1`** (`49` RVS transits, GoF = `0.556`) | `gaiadr3.nss_non_linear_spectro` |
| RV mean & linear acceleration | `v_r = -74.97 ± 1.02 km/s`, **`dv_r/dt = -7.680 ± 1.404 km/s/yr`** (**`5.47σ`**) | `gaiadr3.nss_non_linear_spectro` |
| RV quadratic curvature | `d²v_r/dt² = +1.90 ± 4.38 km/s/yr²` (`0.43σ`) | `gaiadr3.nss_non_linear_spectro` |
| Primary stellar parameters | K-giant: `Teff = 4562 K` (GSP-Spec) / `4728 K` (GSP-Phot), `log g = 2.11` / `2.58`, `[Fe/H] = +0.09` | Gaia DR3 `astrophysical_parameters` |
| Primary radius, luminosity, mass | `R₁ = 10.05 ± 0.36 R☉`, `L₁ = 45.4 ± 2.7 L☉`, `M₁ = 2.80 ± 0.11 M☉` (FLAME; red-clump sensitivity `M₁ = 1.20 ± 0.25 M☉`) | Gaia DR3 FLAME |
| Photometry (`11` bands) | `B = 13.60`, `V = 12.30`, `BP = 12.56`, `G = 11.88`, `RP = 11.08`, `J = 10.00`, `H = 9.40`, `K = 9.24`, `W1 = 9.13`, `W2 = 9.26`, `W3 = 9.08` | APASS9, Gaia DR3, 2MASS, AllWISE |
| X-ray detections (`60"` radius) | **None** (`0` hits in `4XMM-DR13`, `CSC 2.1`, `eRASS1`, `2RXS`) | VizieR X-ray catalogs |
| Blend check (`30"` radius) | Nearest Gaia DR3 neighbor is `3.17"` away at `G = 20.82` (`ΔG = 8.94 mag`, negligible flux `< 0.03%`) | Gaia DR3 |

---

## 2. Model A — Multi-Epoch Proper-Motion Anomaly & Astrometric Orbit Identifiability

### 2.1 Multi-Epoch PMa Table (Spherical Tangent-Plane Projection)
Perspective acceleration is completely negligible (`-2.05×10⁻⁶ × 0.6956 × 8.15 × (-74.4) = +8.6×10⁻⁴ mas/yr²`, `> 300×` smaller than observed).

| Archival Epoch | Baseline `Δt` | `Δμ_α*` [mas/yr] | `Δμ_δ` [mas/yr] | `Δv_⊥` [km/s] | `SNR (σ_sys=0)` | `SNR (σ_sys=10 mas)` |
|---|---|---|---|---|---|---|
| **UCAC2** (`1998.12`) | `17.88 yr` | `+2.40` | `-1.10` | `17.99` | **`3.15`** | **`2.62`** |
| **UCAC4** (`1990.03`) | `25.97 yr` | `+0.97` | `-0.99` | `9.47` | **`2.77`** | **`2.20`** |
| **2MASS** (`1999.55`) | `16.45 yr` | `+2.54` | `+2.76` | `25.60` | `1.03` | `1.02` |
| **Joint multi-epoch null** | — | — | — | — | **`4.31`** | **`3.57`** |
| **Gaia DR3 vs DR2 PM** | `0.50 yr` | `-0.006` | `+0.295` | `2.01` (`~4.0 km/s/yr`) | **`6.79`** | — |

### 2.2 Independent Orbit Inference Engines (A1 SMC, A2 Profile Likelihood, A3 Kervella)

| Engine / Sensitivity Case | Period `P` [yr] (16–50–84%) | Mass `M₂` [M☉] (16–50–84%) | `P(M₂ ∈ [2, 3])` | `P(M₂ < 1.4 M☉)` | Key Finding |
|---|---|---|---|---|---|
| **Engine A1 (SMC, DR3 34m, `M₁=2.80`)** | `4.5 – 15.1 – 54.6` (`×12.1`) | `0.49 – 2.63 – 5.86` | `15.4%` | **`29.9%`** | Broad `(P, M₂)` valley |
| **Engine A1 (SMC, 5-yr window, `M₁=2.80`)** | `6.1 – 22.4 – 68.4` (`×11.3`) | `0.33 – 2.37 – 5.80` | `14.1%` | **`35.6%`** | Nearly identical degeneracy |
| **Engine A1 (SMC, RC giant `M₁=1.20`)** | `5.0 – 16.0 – 56.1` (`×11.2`) | `0.48 – 2.08 – 5.19` | `16.3%` | **`36.9%`** | Shifts median `M₂` down `~21%` |
| **Engine A2 (2D Profile Likelihood)** | — | — | — | — | `Δχ²(34 yr, 2.3 M☉) = 0.95` (consistent), **but** `Δχ²(M₂ ≤ 1.2 M☉) = 1.84` (degenerate!) |
| **Engine A3 (Kervella Analytic)** | `P = 34 yr` | `M₂ = 10.58 M☉` (DR3) / `10.97 M☉` (5-yr) | — | — | High `UCAC2 Δv_⊥ = 18 km/s` is noisy (`2.6σ`) |

### 2.3 Crucial Independent Check from Gaia DR3 `SecondDegreeTrendSB1` RV Acceleration
Gaia DR3's own 49-transit RVS solution measures **`dv_r/dt = -7.680 ± 1.404 km/s/yr`** (`5.47σ`). By Newton's law ($|\dot{v}_r| \le G M_2 / r^2 = 187.14\,M_2 / r_{\text{AU}}^2$), a companion of mass `M₂ = 2.3 M☉` MUST currently be at instantaneous separation:
$$r \le \sqrt{\frac{187.14 \times 2.3}{7.680}} = \mathbf{7.49\text{ AU}}$$
Compare this to the semi-major axis of a `P = 34 yr` orbit:
- For `M₁ = 2.80 M☉` (Gaia FLAME): `a = 18.07 AU` → max circular `|dv_r/dt| = 1.32 km/s/yr` (`5.8×` smaller than observed!) → requires **`e ≥ 0.59`** near periastron!
- For `M₁ = 1.20 M☉` (red-clump giant): `a = 15.93 AU` → max circular `|dv_r/dt| = 1.70 km/s/yr` (`4.5×` smaller than observed!) → requires **`e ≥ 0.53`** near periastron!
- **Alternatively**, a **shorter period (`P ~ 5–12 yr`)** naturally produces BOTH `|dv_r/dt| = 7.68 km/s/yr` AND `RUWE = 1.520` + `Δμ_DR3-DR2 = 0.295 mas/yr` (`6.79σ`) without fine-tuned periastron timing!

---

## 3. Model B — Multi-Band SED & Luminous-Companion / Triple-Star Veto

Using `11` photometric bands (`APASS B/V + Gaia BP/G/RP + 2MASS J/H/Ks + AllWISE W1–W3`) at `d = 1401.5 pc` with Gaia DR3 spectroscopic priors (`Teff = 4645 ± 150 K`, `A_V = 0.58 ± 0.15 mag`):

| Hypothesis | `χ²` | `Δχ² vs H0` | `ΔBIC vs H0` | Gaia `G` Flux Ratio `q_F` | Photocenter Dilution `δ/δ_dark` | Status |
|---|---|---|---|---|---|---|
| **`H0`: K-giant (`L₁ = 51.6 L☉`) + dark companion** | `79.5` | `0.0` | `0.0` | `0.000` | `1.00` | Baseline |
| **`H1`: + single `2.3 M☉` A0V MS star (`28 L☉`, `9600 K`)** | `120.5` | **`+41.1`** | **`+41.1`** | `0.42` | `0.34` | **RULED OUT (`> 6σ`)** |
| **`H2`: + equal-mass inner MS+MS binary (`1.15+1.15 M☉`, `3.7 L☉`)** | `81.2` | **`+1.7`** | **`+1.7`** | `0.08` | **`0.83`** | **ALLOWED (impostor survives!)** |

- **3σ upper limit on hidden single MS companion:** `M₂,max = 1.70 M☉` (rules out a single `2.2–2.4 M☉` MS star!).
- **3σ upper limit on hidden equal-mass inner MS+MS binary:** `M₂,max > 3.00 M☉` (an equal-mass `1.15 + 1.15 M☉` inner MS binary contributes only `~8%` of the K-giant's `G`-band light, leaves `83%` of the astrometric photocenter wobble intact, and is **completely invisible** in broadband photometry!).

---

## 4. Model C — Pre-Unblinding Synthetic Control Swarm (`N = 5,000` trials)

Executed on M4 BEFORE unblinding (`GATE_PASS = True`):

| Regime (`1,000` trials each) | `SNR_PMA ≥ 3` | `SNR_PMA ≥ 5` | `RUWE > 1.4` | Median `SNR_PMA` | Identifiability (`n=30` SMC subset) |
|---|---|---|---|---|---|
| `neg_single_star` (null) | `1.00%` | **`0.00%`** | **`0.00%`** | `1.20` | Exact Rayleigh calibration (`0/1000` FPs) |
| `neg_ordinary_ms` (`0.3–1.2 M☉`) | `5.80%` | `0.00%` | `18.30%` | `1.45` | `P(M₂<1.4) = 84.0%`, `P(M₂∈[2,3]) = 3.8%` |
| `neg_inner_triple` (`1.1+1.1 M☉`, `34 yr`) | `19.40%` | `4.30%` | `5.90%` | `1.67` | Giant-host triples readily trigger PMa |
| `pos_massgap_34yr` (`2.3 M☉`, `34 yr`) | `49.70%` | `14.20%` | `18.50%` | `2.96` | Median `P_68%` width `×5.6`, `M₂_68%` width `×7.5`, `P(M₂<1.4) = 40.1%` |
| `pos_bench_bh_ns` (BH1/BH3/NS1) | `32.80%` | `26.90%` | **`99.80%`** | `1.71` | `99.9%` TPR (`PMa ≥ 5σ` or `RUWE > 1.4`) |

---

## 5. Summary & Friendly Recommendations for Follow-Up

1. **What is independently confirmed:** `UCAC2 9255556` (`Gaia DR3 6077537779376095104`) is a **genuinely exciting, high-priority accelerating K-giant binary** with independent detections in Gaia DR3 `SecondDegreeTrendSB1` (`5.47σ` RV acceleration), Gaia DR3-vs-DR2 PM (`6.79σ`), Gaia `RUWE = 1.520` / `AEN = 44σ`, and archival PMa (`3.57–4.31σ`), with zero X-ray emission and no single `2.3 M☉` MS companion (`Δχ² = +41.1`). Credit to `@varun_mathur` for flagging a real, non-trivial accelerating giant!
2. **What remains unconfirmed / degenerate in public catalogs:**
   - **Period & mass degeneracy:** Public Gaia DR3 + archival astrometry cannot distinguish `(P = 34 yr, M₂ = 2.3 M☉)` (`Δχ² = 0.95`) from shorter periods (`P ~ 5–15 yr`) or ordinary lower-mass companions (`M₂ ≤ 1.2 M☉`, `Δχ² = 1.84`, `P(M₂ < 1.4 M☉) = 30–37%`).
   - **RV acceleration tension with a circular 34-yr orbit:** Gaia's `-7.68 km/s/yr` RV trend requires `r ≤ 7.49 AU` for `M₂ = 2.3 M☉` — either high eccentricity (`e ≥ 0.53–0.59`) near periastron of a 34-yr orbit OR a shorter-period orbit (`P ~ 5–12 yr`).
   - **Inner MS+MS binary triple impostor:** Because the primary is a `~45–52 L☉` K-giant, a close `1.15 + 1.15 M☉` MS+MS binary (`3.7 L☉`) is completely permitted by the 11-band SED (`Δχ² = +1.7`) and preserves `83%` of the astrometric reflex signal.
3. **Decisive next observations:** (a) Multi-year high-resolution optical RV monitoring (e.g., FEROS/CHIRON/HARPS, southern sky `Dec = -52.3°`) to measure the exact orbital curvature and check for double-lined SB2/SB3 signatures of an inner binary; (b) deep UV photometry (HST/Swift-UVOT) to constrain an F/G-type inner binary; (c) **Gaia DR4 epoch astrometry & RVS time series**, which will break the `(P, e, M₂)` degeneracy decisively.
