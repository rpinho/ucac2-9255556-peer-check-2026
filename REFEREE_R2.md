# Blind Clean-Room Referee Report (R2) — `UCAC2 9255556` Independent Peer Audit

- **Repository Audited:** `rpinho/ucac2-9255556-peer-check-2026` (pre-release audit repo)
- **Audited Commit:** `9346644d3baae53f99e3b2042f29349f9fd91841`
- **Pre-Unblinding Freeze Commit:** `a0c04246736aaaccfd4653b527cc186fb6b0bb87`
- **Revision Diff Audited:** `git diff fe39baae14eb6b04a5c7ed24026553bec0959db4..9346644d3baae53f99e3b2042f29349f9fd91841`
- **Verification Compute Host:** Clean-room Apple Silicon host (isolated `.venv`)
- **Final Referee Verdict:** **`VERDICT: ACCEPT`**

---

## 1. Verification of R1 Required Revisions (`fe39baae..9346644d`)

| R1 Item | Requirement | R2 Audit Result |
|---|---|---|
| **R1** | Replace erroneous `TIC 451936374` with true `TIC 15530449` (`data/raw/vizier_tic82.tsv:160`) | **RESOLVED** in `RESULTS.md:11`, `STATUS.md:4`, `LAUNCH_FACTS.md:3`. |
| **R2a** | Fix Gaia DR3 PM uncertainties to `(-7.820 ± 0.015, -2.282 ± 0.017) mas/yr` | **RESOLVED** in `RESULTS.md:16`. |
| **R2b** | Fix `H1` SED row to `χ² = 120.5`, `q_F = 0.42`, `δ/δ_dark = 0.34` | **RESOLVED** in `RESULTS.md:70`. |
| **R2c** | Fix `P(M₂ ∈ [2, 3])` to `14.1%` (5-yr) and `16.3%` (RC giant) | **RESOLVED** in `RESULTS.md:48-49`. |
| **R2d** | Fix Model C `TPR(BH1/BH3/NS1)` to `99.9%` (`0.9990`, combined `PMa ≥ 5σ` or `RUWE > 1.4`) | **RESOLVED** in `RESULTS.md:88`, `STATUS.md:7`, `LAUNCH_FACTS.md:17`. |
| **R2e** | Fix joint multi-epoch null `SNR (σ_sys = 10 mas)` rounding from `3.56` to `3.57` (`3.5660`) | **RESOLVED** in `RESULTS.md:40,94`, `README.md:15`, `LAUNCH_FACTS.md:12`, `GRIEF.md:18`. |
| **R3** | Fix independent resampling of `period_yr` and `m2_msun` in `src/model_a_astrometry.py:361-364` using shared `draw_idx` + permanent pytest regression test | **RESOLVED** in `src/model_a_astrometry.py:338,361-365` and `tests/test_kepler_and_pma.py:143-190` (`test_smc_posterior_draws_are_jointly_paired`). |

---

## 2. Independent Fresh-Clone Verification on M4 (`9346644d`)

Executed from a clean `git clone` of commit `9346644d3baae53f99e3b2042f29349f9fd91841` on M4:
- **`pytest -v`:** **`10/10` PASSED** (`7.07 s`), including `test_smc_posterior_draws_are_jointly_paired`.
- **`src/unblind_audit.py` rerun:** **`BIT_FOR_BIT_EXACT_MATCH_R2=TRUE`** — zero diff across all 1,747 non-timestamp lines of `results/unblind_audit.json` (only `timestamp_utc` on line 2 differs).

---

## 3. Final Ruling

**`VERDICT: ACCEPT`**

All R1 items are cleanly resolved, all 10 unit/regression tests pass from a fresh clone on M4, and the full audit JSON reproduces bit-for-bit identically. Approved for release/archival.
