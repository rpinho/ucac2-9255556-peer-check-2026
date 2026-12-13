# LAUNCH_FACTS — Independent Peer Check of `UCAC2 9255556` (`@varun_mathur`)

- **Target:** `UCAC2 9255556` = `Gaia DR3 6077537779376095104` = `TIC 15530449` (`RA = 185.436372°`, `Dec = -52.343029°`, `d = 1401.5 pc`, `G = 11.88`)
- **Primary Star:** Luminous K-giant (`Teff = 4562 K` GSP-Spec / `4728 K` GSP-Phot, `log g = 2.11–2.58`, `R₁ = 10.05 R☉`, `L₁ = 45.4–51.6 L☉`, `M₁ = 2.80 M☉` FLAME / `1.20 M☉` RC-giant sensitivity)
- **Claim Audited:** Quiet `~2.2–2.4 M☉` mass-gap compact object on a `~34-yr` orbit (`@varun_mathur`, Dec 13, 2026)
- **Pre-Unblinding Freeze Commit:** `a0c04246736aaaccfd4653b527cc186fb6b0bb87`
- **Peer-Check Verdict:** **`DEGENERATE WITH MS BINARY OR PERIOD`**
- **Four Confirmed Independent Binary Signals:**
  1. Gaia DR3 `SecondDegreeTrendSB1`: `dv_r/dt = -7.680 ± 1.404 km/s/yr` (`5.47σ`, 49 RVS transits, GoF = `0.556`)
  2. Gaia DR3 vs DR2 PM shift: `Δμ = (-0.006, +0.295) mas/yr` (`6.79σ`, `~4.0 km/s/yr`)
  3. Gaia DR3 astrometry: `RUWE = 1.520`, `astrometric_excess_noise = 0.147 mas` (`44.0σ`)
  4. Archival PMa (`UCAC2/UCAC4/2MASS → Gaia DR3`): joint null `SNR = 3.57` (`σ_sys = 10 mas`) / `4.31` (`σ_sys = 0 mas`)
- **Three Quantitative Degeneracies / Caveats Identified:**
  1. **Astrometric `(P, M₂)` degeneracy:** `(34 yr, 2.3 M☉)` fits (`Δχ² = 0.95`), but `M₂ ≤ 1.2 M☉` also fits within `Δχ² = 1.84` (`P(M₂ < 1.4 M☉) = 29.9%–36.9%`; 68% period CI `4.5–54.6 yr`, factor `×12.1`).
  2. **RV acceleration tension with circular 34-yr orbit:** `|dv_r/dt| = 7.68 km/s/yr` enforces `r ≤ 7.49 AU` for `M₂ = 2.3 M☉`, requiring either `e ≥ 0.53–0.59` near periastron of a 34-yr orbit OR a shorter period (`P ~ 5–12 yr`).
  3. **Triple-star inner MS+MS binary impostor:** While a single `2.3 M☉` MS star is ruled out (`Δχ² = +41.1`, `> 6σ`), a close `1.15 + 1.15 M☉` MS+MS binary (`3.7 L☉`) hides effortlessly inside the `~45–52 L☉` K-giant SED (`Δχ² = +1.7`) and preserves `83%` of the dark-companion photocenter wobble.
- **Control Swarm (Model C):** `N = 5,000` trials (`GATE_PASS = True`, `FPR(SNR>=5) = 0.0000`, `TPR(BH1/BH3/NS1) = 0.9990`).
- **Tests:** `10/10` pytest passing (`100%`).
- **Tone:** Friendly, constructive, credits `@varun_mathur` for flagging a genuinely accelerating K-giant system; highlights concrete follow-up tests (optical RV monitoring, deep UV photometry, Gaia DR4 epoch astrometry).
