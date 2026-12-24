# Stage 4.5: Final Pre-Packaging Integrity & Reproducibility Report

> **Historical Scope Note (Important):** This report was generated on **2026-12-20** and covers **only scripts `01–04`, Figures `1–5`, and the original 30 references**. Subsequent additions (`scripts/06–08`, 19-event Shigefuji validation, `OpenAmp` HVSR law, corrected Vucetic & Dobry 1991 curves from `pyStrata`, 5% Tukey taper, and References `[31–37]`) are **not** audited by this file. Do not cite this file as an audit of the current manuscript.

**Target Manuscript:** `05_Final_Paper/Revised_Manuscript_Final.md`  
**Audit Date:** 2026-12-20 (pre-Step 6/7/8 historical snapshot)  
**Status:** **HISTORICAL PASS (Scripts 01–04 only — superseded)**

---

## 1. Automated Verification Matrix

| Audit Criterion | Verification Tool / Source | Observed Outcome | Status |
|---|---|---|---|
| **Raw Data Immutability** | File-tree separation (`MDAN\MDAN` untouched; `data\raw_selected` read-only) | Zero edits to source archives; all derived outputs live in `data\processed`, `tables`, `figures`, `05_Final_Paper`. | **PASS** |
| **Executable Pipeline Reproducibility** | `01_decode_and_audit_signals.py`, `02_shm_oma_analysis.py`, `03_site_response_and_ssi.py`, `04_generate_figures.py` | All four scripts executed end-to-end with exit code `0` producing all CSVs, JSONs, and 5 × `300 dpi` PNGs (`Fig1..Fig5`). | **PASS** |
| **Numeric Traceability (Text & Tables 1–6 vs. CSV/JSON)** | Cross-checked against `signal_audit_inventory.csv` (`163` rows), `oma_building_modal_summary.csv`, `oma_ssi_efdd_damping.csv`, `coherence_bias_audit.csv`, `soil_column_definitions.csv`, `eql_depth_vsrock_sensitivity.csv`, `site_response_1d_summary.csv`, `soil_structure_resonance_matrix.csv`, and `shm_oma_detailed_results.json` | Every statistic (`33.5–126.5x`, `gamma^2_Z = 0.0161`, `EFDD 0.785–1.255%`, `SSI 1.657–2.226%`, `THM 4.0 s GM = 541.62 cm/s^2`, `3.30x` NBC-D / `4.68x` EC8-D, `R_T = 0.722`, `Apeiron SSR = 3.95 / 4.12`, `RATNA_BH2_120m = 1.525–1.584x`) matches CSV/JSON ground truth exactly. | **PASS** |
| **Citation & Bibliography Integrity** | Automated regex extraction of `[n]` in body vs. numbered `## References` | `30` sequential references (`[1]`–`[30]`); `Cited - Refs = []` (0 dangling citations); `Refs - Cited = []` (0 un-cited orphans). Verified persistent handles/DOIs (`hdl.handle.net/20.500.14083/29864`, SAFER `10.5523/bris.3gjcvx51lnpuv269xsa1yrb0rw`, `10.1006/mssp.1999.1249`, `10.1109/TAU.1973.1162496`, `10.1002/9781118032428`). | **PASS** |
| **Journal Formatting Constraints (`SDEE`)** | Python character/word counter on `Revised_Manuscript_Final.md` | Highlights: `5` bullets, lengths `[81, 76, 78, 78, 76]` chars (`<= 85`). Abstract: `242` words (`<= 250`). AI-use, CRediT, Competing Interest, and Data Availability declarations complete. | **PASS** |
| **Zero AI/ML & Zero ETABS Constraint** | Full-text audit of scripts `01–04` and manuscript body | Strictly zero ML regressors, classifiers, SHAP, or conformal predictors; zero structural FE (`ETABS`/SAP) modeling claims. | **PASS** |
| **Visual Figure QA** | Direct visual inspection (`read_file`) of `Fig1..Fig5` (`300 dpi`) | Zero clipped spectra (`EC8` `1158.4 cm/s^2` cleanly inside `ylim(0, 1260)`), zero label/inset overlap (`Fig 1(b)` red box cleared `GRILLA31` inset), `EFDD/SSI-COV` + `1b EW` overlays crisp and readable. | **PASS** |
