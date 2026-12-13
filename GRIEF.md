# Adversarial Self-Critique (`GRIEF.md`)

Attacking our own independent audit of `UCAC2 9255556` as the harshest referee would — listing every weakness, limitation, and potential counter-argument, and disclosing what was fixed vs what remains genuinely uncertain.

---

## 1. "Why did your first unblinded Model B SED fit give `L₁ = 6,315 L☉` before you added the Gaia `Teff`/`A_V` prior?"
- **Valid critique — FIXED & TESTED.** Pure broadband optical+IR photometry (`B` through `W3`, with no UV band since GALEX has 0 coverage at this position) exhibits the well-known extinction–temperature degeneracy (`Teff = 25,000 K, A_V = 4.2 mag` mimics a reddened K-giant). We caught this immediately via Rule 5 (checking fitted `L₁` against Gaia FLAME `45.4 L☉`), added Gaia DR3 GSP-Spec/GSP-Phot Gaussian priors (`Teff = 4645 ± 150 K`, `A_V = 0.58 ± 0.15 mag`), and locked a permanent pytest regression test (`test_sed_teff_av_prior_prevents_hot_extinction_runaway`).
- **Residual limitation:** Our SED uses Planck blackbodies rather than MARCS/PHOENIX giant model atmospheres, which accounts for the baseline `H0` `χ² = 79.5` across `11` bands (primarily K-giant TiO/CO/H⁻ opacity bumps at `H`/`W2`). However, the **relative** rejection of a `9600 K` A0V companion (`Δχ² = +41.1`) and non-rejection of a `6150 K` `3.7 L☉` inner binary (`Δχ² = +1.7`) are dominated by bolometric luminosity and optical-blue color excess, which are robust to photospheric model choice.

## 2. "Could `@varun_mathur` have used Gaia DR4-like 5-year astrometry, Gaia epoch-level data, or additional archival epochs (e.g., SkyMapper, DENIS, USNO-B1, or private RV) that you didn't include in Model A?"
- **Valid critique — PARTIALLY MITIGATED, EXPLICITLY DISCLOSED.**
  - We explicitly tested a **5-year Gaia observation window** (`[2014.56, 2019.56]`) in `engine_a1_smc_5yr` and found virtually identical `(P, M₂)` degeneracy (`P = 22.4 [6.1, 68.4] yr`, `M₂ = 2.37 [0.33, 5.80] M☉`, `P(M₂ < 1.4 M☉) = 35.6%`).
  - Public Gaia DR3 does **not** release individual epoch astrometry or epoch RVs (only the 5-parameter astrometric solution + `SecondDegreeTrendSB1` polynomial). If `@varun_mathur` jointly fitted `SecondDegreeTrendSB1` (`dv_r/dt = -7.68 ± 1.40 km/s/yr`) + `DR3-DR2` PM (`6.79σ`) + `UCAC2/UCAC4` + `RUWE = 1.520`, that constrains the instantaneous 3D acceleration much tighter than archival PMa alone!
  - **HOWEVER**, even WITH `SecondDegreeTrendSB1` included, our Newton's-law bound (`r ≤ 7.49 AU` for `M₂ = 2.3 M☉`) shows that a `34 yr` orbit MUST be eccentric (`e ≥ 0.53–0.59`) near periastron, AND **neither** astrometry nor single-lined RV acceleration can distinguish a `2.3 M☉` compact object from a `1.15 + 1.15 M☉` close inner MS+MS binary (total `L = 3.7 L☉` next to a `45–52 L☉` K-giant)!

## 3. "Are `UCAC2` and `UCAC4` truly independent archival epochs?"
- **Valid critique — DISCLOSED.** `UCAC4` shares underlying astrograph CCD observations with `UCAC2` (though with different mean epochs `EpRA = 1998.12` vs `1990.03` because `UCAC4` incorporates earlier SPM/AC2000 plates). Treating `UCAC2` and `UCAC4` as strictly independent slightly overstates the joint archival PMa (`3.57σ` at `σ_sys = 10 mas`); using `UCAC2` alone gives `SNR = 2.62` (`3.15` at `σ_sys = 0`), which **strengthens** our conclusion that archival PMa alone is modest and `(P, M₂)` is degenerate without Gaia DR4 epoch astrometry!

## 4. "What about Gaia FLAME `M₁ = 2.80 M☉` vs red-clump giant mass `M₁ ≈ 1.2 M☉`?"
- **Valid critique — TESTED EXPLICITLY.** Gaia DR3 FLAME is known to overestimate masses of solar-metallicity red-clump giants near `L ≈ 45 L☉, Teff ≈ 4650 K` (`M₁ ~ 1.0–1.5 M☉` on standard MIST/PARSEC red-clump tracks vs `2.80 M☉` on young core-He-burning tracks). We ran a full sensitivity SMC (`engine_a1_smc_rc_giant_m1_1p2`) at `M₁ = 1.20 ± 0.25 M☉`: the median inferred `M₂` shifts down from `2.63 M☉` to `2.08 M☉` (`[0.48, 5.19] M☉`), and `P(M₂ < 1.4 M☉)` increases from `29.9%` to `36.9%`. Thus, our verdict (`DEGENERATE WITH MS BINARY OR PERIOD`) is **completely invariant** to the primary mass uncertainty.

## 5. "Did you verify `SIMBAD`?"
- **Minor data-fetch gap — DISCLOSED.** `simbad_basic_30arcsec` returned `HTTP 404` on the TAP endpoint during blind fetch (`49/50` queries succeeded). All astrometry, photometry, spectroscopy, NSS, X-ray, and variability catalogs were retrieved directly from primary VizieR & ESA Gaia DR3 archives with SHA-256 checksums logged in `data/metadata/manifest.json`.
