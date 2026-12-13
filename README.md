# Independent Blind Peer Verification of `UCAC2 9255556`

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25168950.svg)](https://doi.org/10.5281/zenodo.25168950)
[![License: CC BY 4.0](https://img.shields.io/badge/License-CC%20BY%204.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)

A friendly, respectful, pre-registered independent peer check of Varun Mathur's (`@varun_mathur`, Dec 13, 2026) discovery claim of a quiet `~2.2–2.4 M☉` mass-gap compact object on a `~34-year` orbit around **`UCAC2 9255556`** (`Gaia DR3 6077537779376095104` / `TIC 15530449`).

![Independent Peer Audit of UCAC2 9255556](fig1_ucac2_9255556_audit.png)

## Executive Summary

- **Target:** `UCAC2 9255556` = `Gaia DR3 6077537779376095104` / `TIC 15530449` (`d = 1401.5 pc`, luminous K-giant `Teff ≈ 4645 K`, `R₁ = 10.05 R☉`, `L₁ = 45.4–51.6 L☉`)
- **Pre-Registered Verdict ([FREEZE.md](FREEZE.md)):** **`DEGENERATE WITH MS BINARY OR PERIOD`**
- **Blind Clean-Room Referee:** **`VERDICT: ACCEPT`** (Round 2, [`REFEREE_R2.md`](REFEREE_R2.md), audited commit `9346644d3baae53f99e3b2042f29349f9fd91841`)

### What We Independently Confirm (Full Credit to Varun Mathur / `@varun_mathur`)
- **Real, strongly accelerating companion confirmed across four independent channels:**
  1. **Gaia DR3 `SecondDegreeTrendSB1` RV trend:** `dv_r/dt = -7.680 ± 1.404 km/s/yr` (**`5.47σ`**, `49` RVS transits, GoF = `0.556`).
  2. **Gaia DR3 vs DR2 proper-motion shift:** `Δμ = (-0.006, +0.295) mas/yr` (**`6.79σ`**, `~4.0 km/s/yr` transverse acceleration).
  3. **Gaia DR3 astrometric excess:** `RUWE = 1.520`, `astrometric_excess_noise = 0.147 mas` (**`44.0σ`**).
  4. **Multi-epoch archival PMa (`UCAC2/UCAC4/2MASS → Gaia DR3`):** joint null `SNR = 3.57` (`σ_sys = 10 mas`) to `4.31` (`σ_sys = 0 mas`).
- **X-ray quiet:** `0` detections in `4XMM-DR13`, `CSC 2.1`, `eRASS1`, and `2RXS` (`60"` radius), and no bright Gaia neighbor (`3.17"`, `ΔG = 8.94 mag`).
- **Single `2.3 M☉` A0V main-sequence star ruled out:** `Δχ² = +41.1` (`> 6σ`) in our 11-band SED fit (`APASS B/V + Gaia BP/G/RP + 2MASS J/H/Ks + AllWISE W1–W3`).

### Two Open Degeneracies Remaining in Public Catalogs
1. **Orbital period / eccentricity & `(P, M₂)` degeneracy:** By Newton's law, matching `|dv_r/dt| = 7.68 km/s/yr` with `M₂ = 2.3 M☉` enforces instantaneous separation **`r ≤ 7.49 AU`**, requiring either high eccentricity (**`e ≥ 0.53–0.59`**) near periastron of a `34 yr` orbit OR a shorter period (**`P ~ 5–12 yr`**). In public astrometry, `(34 yr, 2.3 M☉)` is consistent (`Δχ² = 0.95`), but `M₂ ≤ 1.2 M☉` also fits within `Δχ² = 1.84` (`P(M₂ < 1.4 M☉) = 29.9%–36.9%`; 68% period CI `4.5–54.6 yr`, factor `×12.1`).
2. **Close inner MS+MS binary impostor:** Because the primary is a `~45–52 L☉` K-giant, a close equal-mass **`1.15 + 1.15 M☉` inner MS+MS binary** (`3.7 L☉`, `q_F = 0.08`) fits the 11-band SED within **`Δχ² = +1.7`** while retaining **`83%`** of the dark-companion photocenter wobble.

Follow-up optical RV monitoring, deep UV photometry (or high-resolution spectroscopy for F/G-type line contamination), and Gaia DR4 epoch astrometry can cleanly break both degeneracies and confirm whether the companion is a genuine mass-gap compact object or a triple-star system.

## Reproducing from a Fresh Clone

All raw public catalog downloads (`49/50` queries OK) are archived in `data/raw/` with SHA-256 checksums in `data/metadata/manifest.json`.

```bash
pytest -v
PYTHONPATH=src python src/model_c_swarm_controls.py --n-per-regime 1000 --workers 3 --out results/model_c_swarm.json
PYTHONPATH=src python src/unblind_audit.py --raw-dir data/raw --swarm-json results/model_c_swarm.json --out-json results/unblind_audit.json --out-fig fig1_ucac2_9255556_audit.png
```

## Key Files
- [`FREEZE.md`](FREEZE.md) — Pre-registered audit protocol & verdict rubric (committed at `a0c0424` before unblinding).
- [`ASSUMPTIONS.md`](ASSUMPTIONS.md) — Explicit audit of 9 implicit physical/statistical assumptions.
- [`RESULTS.md`](RESULTS.md) — Full quantitative results for Models A, B, and C.
- [`GRIEF.md`](GRIEF.md) — Adversarial referee self-critique & disclosures.
- [`LAUNCH_FACTS.md`](LAUNCH_FACTS.md) — Compact peer-check fact sheet.
- [`REFEREE_R1.md`](REFEREE_R1.md) — Independent blind clean-room referee report (Round 1, `MINOR REVISION`).
- [`REFEREE_R2.md`](REFEREE_R2.md) — Independent blind clean-room referee report (Round 2, `VERDICT: ACCEPT`).
- [`STATUS.md`](STATUS.md) — Audit & verification status summary.

## Authorship, AI-Assistance Disclosure & License

- **Author:** Ricardo Pinho (ORCID: [0009-0006-2744-2599](https://orcid.org/0009-0006-2744-2599))
- **Credit:** Original target identification and mass-gap compact-object hypothesis by Varun Mathur (`@varun_mathur`).
- **AI-Assistance Disclosure:** Directed and reviewed by Ricardo Pinho; pipeline implementation, statistical modeling, and independent blind clean-room refereeing were performed with AI assistance. All measurements are reproduced directly from public ESA Gaia DR2/DR3, VizieR (UCAC2/UCAC4/2MASS/APASS/AllWISE/TIC), and X-ray archives and locked by 10 automated `pytest` regression tests. Not externally peer-reviewed.
- **License:** [CC BY 4.0](LICENSE)

## Citation

If you use this code, protocol, or independent peer check, please cite the Zenodo archive (see [`CITATION.cff`](CITATION.cff)):

```bibtex
@software{pinho_2026_ucac2_9255556,
  author       = {Pinho, Ricardo},
  title        = {{Independent Blind Peer Verification of UCAC2 9255556 (Gaia DR3 6077537779376095104 / TIC 15530449)}},
  month        = dec,
  year         = 2026,
  publisher    = {Zenodo},
  version      = {1.0.0},
  doi          = {10.5281/zenodo.25168950},
  url          = {https://doi.org/10.5281/zenodo.25168950}
}
```

- **Version DOI (v1.0.0):** [10.5281/zenodo.25168950](https://doi.org/10.5281/zenodo.25168950)
- **Concept DOI (all versions):** [10.5281/zenodo.25168949](https://doi.org/10.5281/zenodo.25168949)
