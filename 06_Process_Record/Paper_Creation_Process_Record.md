# Process Record: Kathmandu Valley SHM–SSI & 1D EQL Q1 Manuscript Package

**Project Workspace:** `Kathmandu_SHM_SSI_Q1/`  
**Target Journal:** *Soil Dynamics and Earthquake Engineering* (Elsevier, Q1)  
**Scope Policy:** Zero AI/ML estimators; zero ETABS/commercial structural FE software; original raw files in `MDAN\MDAN\` and `data\raw_selected\` preserved strictly read-only.  
**Completion Date:** 2026-12-20

---

## Stage-by-Stage Execution Log

1. **Stage 0 — Data Separation & Isolation:**
   - Staged `3,399` required raw survey, strong-motion, borehole, and subsoil files (`702.92 MB`) into `data/raw_selected/` leaving `MDAN\MDAN\` completely unmodified.
2. **Stage 1 — Deep Literature & Forensic Synthesis (`01_Deep_Research/Stage1_Research_Brief_and_Verified_Literature.md`):**
   - Verified persistent OGS handle `https://hdl.handle.net/20.500.14083/29864`, SAFER/GEO-591 DOI `10.5523/bris.3gjcvx51lnpuv269xsa1yrb0rw`, DMG/N-SHAKE strong-motion literature (`Takai et al., 2016`; `Bhattarai et al., 2015, 2016`; `Galetzka et al., 2015`; `Dixit et al., 2015`), Kathmandu microzonation/building studies (`Paudyal et al., 2012a, 2012b, 2013`; `Sandron et al., 2019`; `Pettenati et al., 2023`; `Yu et al., 2017`; `Gautam, 2018`), OMA/coherence methodology (`Brincker et al., 2001` FDD & EFDD; `Peeters & De Roeck, 1999` `doi:10.1006/mssp.1999.1249`; `Carter et al., 1973` `doi:10.1109/TAU.1973.1162496`; `Bendat & Piersol, 2010` `doi:10.1002/9781118032428`), and geotechnical/structural standards (`Vucetic & Dobry, 1991`; `Kramer, 1996`; `Chopra, 2017`; `NBC 105:2020`; `EN 1998-1:2004`).
3. **Stages 2 & 2.5 — Executable Physics Pipeline & Integrity Gate:**
   - `scripts/01_decode_and_audit_signals.py` audited `163` records (`118 OK`, `21 METADATA_ONLY`, `21 SPECTRA_ONLY`, `1` truncated `rem=4B` `GRILLA46 2017`, `1` misplaced `TimeCollageBasement`, `1` corrupt non-MiniSEED `TRIBUVAN pri2`).
   - `03_Integrity_Checks/Stage2_5_PreReview_Integrity_Report.md` verified Round 2 **PASS** prior to peer review.
4. **Stage 3 — Five-Seat Peer Review Panel (`04_Peer_Review/Stage3_5Seat_Peer_Review_Report.md`):**
   - Identified P0–P2 requirements across five independent seats (`Journal-Fit SDEE`, `Geotechnical Site Response`, `Structural OMA/SHM`, `Instrumentation Forensics`, and `Devil's Advocate`) -> **Major Revision**.
5. **Stage 4 — Physics & Signal Processing Upgrades + Manuscript Revision:**
   - `scripts/02_shm_oma_analysis.py` (exit code `0`): Added unbiased **EFDD** and **SSI-COV** damping estimators (`tables/oma_ssi_efdd_damping.csv`), Welch $K_{\text{eff}}$ statistical coherence bounds (`tables/coherence_bias_audit.csv`), `DT_basement2` fundamental isolation + `TE3/TEP` Z-SSR parity (`0.785–1.110`), and DataCube `1 Hz/4.5 Hz` theoretical response + `RATNA` coherence audit ($\gamma^2_Z(0.25\text{ Hz}) = 0.0161 < 0.0237$).
   - `scripts/03_site_response_and_ssi.py` (exit code `0`): Fixed fundamental-mode tracking around $f_{\text{qw}}$ (`mode_jump_flagged` audit), exported `tables/soil_column_definitions.csv`, executed 3×3 `Depth x Vs_rock` matrix (`tables/eql_depth_vsrock_sensitivity.csv`), unified Mitutoyo `JEP-6A3-2` corrected observed PSA (`obs_corr_*`), and fixed Table 4 (`BALU_c0844_deep`, standardized `Apeiron_2F` FDD `4.1719 Hz`).
   - `scripts/04_generate_figures.py` (exit code `0`): Upgraded all 5 figures (`300 dpi`) and visually verified zero clipping/overlap via `read_file`.
   - `04_Peer_Review/Stage4_Revision_and_Response_to_Reviewers.md` and `05_Final_Paper/Revised_Manuscript_Final.md` drafted with Highlights `[81, 76, 78, 78, 76]` chars (`<=85`), Abstract `242` words (`<=250`), and `30` sequential verified references.
6. **Stages 3' & 4.5 — Re-Review & Final Integrity Verification:**
   - `04_Peer_Review/Stage3prime_ReReview_Verification.md` (**PASS** across all 5 seats).
   - `03_Integrity_Checks/Stage4_5_Final_Integrity_Report.md` (**PASS**, 0 dangling/orphan citations, 100% CSV/JSON agreement).
7. **Stage 5 — Archival Publication Packaging:**
   - `scripts/05_compile_q1_package.py` compiled `Full_Q1_Publishable_Manuscript.docx`, `.pdf`, `.tex`, `Supplementary_Information.docx`, `.pdf`, and `Cover_Letter_to_Editor_SDEE.md` inside `05_Final_Paper/`.

---

## Reproducibility Environment & Execution Order

- **Python:** Windows `py` launcher (`numpy`, `scipy`, `pandas`, `matplotlib`, `openpyxl`, `python-docx`, `pymupdf`, `pywin32` Word/Excel COM).
- **Execution Sequence (all scripts deterministic, zero RNG dependence):**
  1. `py Kathmandu_SHM_SSI_Q1/scripts/01_decode_and_audit_signals.py`
  2. `py Kathmandu_SHM_SSI_Q1/scripts/02_shm_oma_analysis.py`
  3. `py Kathmandu_SHM_SSI_Q1/scripts/03_site_response_and_ssi.py`
  4. `py Kathmandu_SHM_SSI_Q1/scripts/04_generate_figures.py`
  5. `py Kathmandu_SHM_SSI_Q1/scripts/05_compile_q1_package.py`
