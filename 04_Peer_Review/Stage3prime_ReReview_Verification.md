# Stage 3' Re-Review Verification Report (Five-Seat Peer Review Panel)

**Manuscript Audited:** `05_Final_Paper/Revised_Manuscript_Final.md`  
**Reviewer Response Audited:** `04_Peer_Review/Stage4_Revision_and_Response_to_Reviewers.md`  
**Overall Panel Verdict:** **PASS — Scientifically Defensible for *Soil Dynamics and Earthquake Engineering* Submission**

---

## 1. Independent Verification of Stage 4 Fixes

| Priority Fix | Seat Responsible | Independent Verification Result | Verdict |
|---|---|---|---|
| **P0.1 EQL Fundamental Mode Tracking** | Seat 2 & Seat 5 | Inspected `03_site_response_and_ssi.py` + `site_response_1d_summary.csv`: `RATNA_BH2_120m` tracks `T_fund_0 = 1.343 s -> T_fund_eq = 2.048–2.128 s` (`1.525–1.584x`); `RATNA_BH2_Basin_340m` tracks `2.308 s -> 4.428–4.819 s` (`1.919–2.088x`). Zero spurious harmonic-to-fundamental jump in elongation ratio. | **VERIFIED** |
| **P0.2 Stratigraphic Provenance & Depth × $V_{s,\text{rock}}$ Sensitivity** | Seat 2 & Seat 5 | Inspected `soil_column_definitions.csv`, `eql_depth_vsrock_sensitivity.csv`, Revised Tables 4–5: logged strata (`0–111 m`, `49 m`, `82 m`) explicitly separated from extended synthetic basin extensions (`340 m`, `250 m`); 3×3 matrix shows smooth monotonic `PSA(1s)` (`161.7–271.4 cm/s^2`) and `PSA(3s)` (`116.9–195.2 cm/s^2`) bounds. | **VERIFIED** |
| **P0.3 Unbiased EFDD & SSI-COV Damping + Mode Splitting** | Seat 3 & Seat 5 | Inspected `oma_ssi_efdd_damping.csv` & Fig. 3(c): `Downtown 14F` splits into `Mode 1a` (`0.977–0.989 Hz` EFDD, `22–33°`, `zeta_EFDD = 0.785–1.255%`, `zeta_SSI = 1.657–2.226%`) & `Mode 1b` (`1.090–1.100 Hz`, `48–56°`, `zeta_EFDD = 0.982–1.965%`, `zeta_SSI = 3.258–4.225%`) with beating (`min SV1/SV2 = 1.195–1.888 @ 1.00 Hz`). `TimeCollege 7F` EFDD (`1.538–2.204%` EW; `1.790–4.317%` NS) & SSI (`1.910–2.101%` EW; `2.652–3.406%` NS) resolve HPB under-estimation. | **VERIFIED** |
| **P0.4 Unified Mitutoyo-Corrected PSA (`obs_corr_*`)** | Seat 4 & Seat 5 | Inspected `site_response_detailed.json` & Fig. 4(a): unified `Mitutoyo JEP-6A3-2` spectra plotted (`THM` `4.0 s` GM = `541.62 cm/s^2`, `3.30x` NBC-D, `4.68x` EC8-D; `TVU` `3.0 s` `495.71 cm/s^2`; `PTN` `4.0 s` `284.47 cm/s^2`) with unclipped `ylim(0, 1260)`. | **VERIFIED** |
| **P1.1 Coherence Statistical Bound (`K_eff`)** | Seat 3 & Seat 4 | Inspected `coherence_bias_audit.csv`: `TC_5p <-> BH2_2015` (`K=4`, `0.6465`) fails $\gamma^2_{95\%}=0.6518$ and collapses to `0.1488 / 0.0009` at `nperseg=2048`. All `Downtown` synchronous pairs (`<= 0.124`) confirm indeterminate modal phases. | **VERIFIED** |
| **P1.2 DataCube Theory + `RATNA` Z-Coherence + `TE3/TEP` Parity** | Seat 4 | Inspected Fig. 1(b) & `shm_oma_detailed_results.json`: `4*|H_1Hz|/|H_4.5Hz|` band (`55.6–80.4x`) overlaid cleanly; `RATNA Z coh(0.25 Hz) = 0.0161 < 0.0237`; `TE3/TEP` Z-SSR at $f_1$ spans `0.785–1.110`. | **VERIFIED** |
| **P1.3–P2.2 Scope, Code Provisions, Highlights, Abstract, & Figures** | Seat 1–5 | `f2/f1 = 3.43` interpreted via Chopra (`2017`); `NBC 105:2020` *Very Soft Soil* (`166.9 < 180 m/s`) & `EC8` $1/T^2$ explained; `BALU_c0844_deep` & `Apeiron_2F` (`4.1719 Hz`) unified in Table 6 & Fig. 5; Highlights `[81, 76, 78, 78, 76]` chars (`<=85`), Abstract `242` words (`<=250`), all `30` references mapped 1:1. | **VERIFIED** |

---

## 2. Final Seat-by-Seat Decision

1. **Seat 1 (SDEE Editor / Journal-Fit):** *Accept pending clean DOCX/PDF/LaTeX typesetting.* Journal constraints (`<=85` char Highlights, `<=250` word Abstract, international SSI/microtremor relevance, transparent data availability handle) are fully met.
2. **Seat 2 (Geotechnical Earthquake Engineering):** *Satisfied.* EQL fundamental-mode tracking, stratigraphic uncertainty bounds, and 1D vs. 2D/3D Kathmandu basin physics are quantitatively rigorous.
3. **Seat 3 (Structural Dynamics / OMA):** *Satisfied.* Tri-method damping verification (`HPB` + `EFDD` + `SSI-COV`), close-mode splitting (`Mode 1a`/`1b`), and statistical coherence bounds resolve all methodological objections.
4. **Seat 4 (Instrumentation Forensics):** *Satisfied.* Sensor scaling (`65,536x` `TE3/TEP`), `1 Hz/4.5 Hz` DataCube theoretical response + coherence drop, and unified Mitutoyo strong-motion deconvolution are internally consistent.
5. **Seat 5 (Devil's Advocate):** *Satisfied.* No unsubstantiated claims remain; missing GPS/structural drawings, sequential deployments, low coherence, and 1D model limitations are prominently bounded.
