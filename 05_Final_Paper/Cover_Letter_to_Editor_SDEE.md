# Cover Letter to the Editor-in-Chief — *Soil Dynamics and Earthquake Engineering*

**Date:** December 23, 2026  
**To:** Editor-in-Chief, *Soil Dynamics and Earthquake Engineering* (Elsevier)  
**Subject:** Submission of Full-Length Research Article  

**Manuscript Title:**  
*Operational Modal Analysis, Sensor Bandwidth Characterization, 1D Equivalent-Linear Site Response, and Soil–Structure Resonance Compatibility of Instrumented Kathmandu Valley Buildings*

Dear Editor-in-Chief,

We are pleased to submit our original research manuscript for consideration in *Soil Dynamics and Earthquake Engineering*.

Using strictly deterministic physics-based signal processing and 1D Kelvin–Voigt equivalent-linear (EQL) wave propagation—without machine-learning surrogates or commercial structural finite-element models—this study investigates three instrumented Kathmandu RC buildings (Downtown 14F, TimeCollege 7F, Apeiron 2F), two site-only complexes (MotherHood, Baluwatar), borehole arrays (BH2, RATNA), and **19 Gorkha-sequence earthquakes (108 uniformly deconvolved 3C records across 8 stations: KTP, PTN, THM, TVU, BKT, KPN, PPR, and RNB)**.

Key contributions aligned with the journal scope include:

1. **Multi-Sensor Bandwidth and Calibration Audit (163 entries):** Verified 16-bit (TEP-0201, TRZ-0188) vs. 32-bit (TE3-0133) Tromino velocity scaling (65,536x divisor; `GRILLA31` fit $\gamma^2 \ge 0.9992$; vertical Z-SSR parity 0.785–1.110), flagged the anomalous `DTPalace` $\rho_2 = 0.4$ g/cm³ layer density, and quantified via co-located 2018 DataCube overlaps that 1 Hz vs. 4.5 Hz geophone roll-off (33.5–126.5x at 0.30–0.50 Hz) and vertical noise-floor loss ($\gamma^2_Z = 0.016 < 0.024$ at 0.25 Hz) govern deep-basin HVSR comparisons.
2. **Damping Resolution and Mode Coupling:** Joint FDD, EFDD ($\mathrm{MAC} \ge 0.80$), and SSI-COV ($i = 30$, $|\Delta f/f| < 1\%$, $|\Delta \zeta/\zeta| < 5\%$, $\mathrm{MAC} > 0.95$) isolate closely spaced coupled Downtown 14F modes (Mode 1a: 0.98 Hz, $\zeta_{\mathrm{EFDD}} = 0.79\text{–}1.26\%$, $\zeta_{\mathrm{SSI}} = 1.66\text{–}2.23\%$; Mode 1b: 1.09–1.10 Hz EFDD / 1.03–1.05 Hz SSI-COV, $\zeta_{\mathrm{EFDD}} = 0.98\text{–}1.97\%$, $\zeta_{\mathrm{SSI}} = 3.26\text{–}4.23\%$; $f_2/f_1 = 3.43$), showing 60 s Hann ENBW floors (1.26–1.29%) bound periodogram HPB near 1 Hz.
3. **19-Event Validation, Station-Specific 1D EQL vs. Linear Bedrock Resonance, and Compact Cross-Basin Law (`OpenAmp`, 1,742 Sites → Blind Kathmandu Test):** Primary-windowed analysis of the $M_w$ 7.8 mainshock plus 18 aftershocks ($M$ 5.0–7.3, Shigefuji et al. 2022; 10 multi-event traces trimmed) confirms real soil nonlinearity at TVU, PTN, and THM and **1.40–1.85x** median per-event $D_{5\text{–}95}$ ratios. Using vector-digitized **station-specific Bijukchhen et al. (2017) 1D profiles** (`TVU 325 m, PTN 350 m, THM 460 m` over `3.2 km/s` bedrock; 114 EQL runs with `pyStrata` Vucetic–Dobry curves), we show **1D linear** resonance ($Q = 0.1 V_s$) matches $M_w$ 7.8 THM/PTN long-period PSA (`1.07x / 1.15x` at 4.0 s; TVU `1.67–1.80x`), while **1D EQL** over-softens (`1.78–1.88x`) and over-damps (`20–21%`), leaving 19-event median $B_{\mathrm{bij}}(3.0\ \mathrm{s})=2.15\text{–}4.61$. Calibrated on **1,742 Japanese sites (`OpenAmp`, Figshare `29649008` v1 updated `2026-02-04`)** under leak-free **canonical 47-region LOPO CV** (46 prefectures + offshore Izu–Oshima, collapsing 67 raw labels), our 5-parameter $c_{\mathrm{M1}}(f,f_0)$ (`R²` 0.297 $\to$ **0.523**; `M3` w/ `hv_std, κ₀`: **0.561**) transfers blindly (5% Tukey taper, zero Nepal tuning) to reduce weak-event RMSE **35.2–52.6%** (paired 7-site mean **44.0% [38.6–47.8%]**, capturing 86% of a 198-parameter OpenAmp `c-HVSR`-style `K=6` lookup at **50.9% [45.1–53.6%]**), while canonical conformal 95% PIs (`±0.497 dex`) achieve **95.0% mean blind Kathmandu coverage**.

This manuscript is original, unpublished, and not under review elsewhere. Underlying datasets are openly archived (OGS handle https://hdl.handle.net/20.500.14083/29864; Shigefuji et al. 2022 Figshare `doi:10.6084/m9.figshare.19809052.v2`; OpenAmp CC BY 4.0 `doi:10.25398/rd.northumbria.29649008`; SAFER/GEO-591 `doi:10.5523/bris.3gjcvx51lnpuv269xsa1yrb0rw`), and all reproducible Python scripts (01–09) are included in the repository. The authors declare no competing interests or external funding.

Sincerely,  
**[Author One]**  
Corresponding Author, on behalf of all co-authors
