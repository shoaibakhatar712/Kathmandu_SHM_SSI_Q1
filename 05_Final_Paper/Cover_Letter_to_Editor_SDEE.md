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
3. **19-Event Validation, Station-Specific 1D EQL vs. Linear Bedrock Resonance, and Compact Cross-Basin Law (`OpenAmp`, 1,742 Sites → Blind Kathmandu Test):** Combining the $M_w$ 7.8 mainshock with 18 aftershocks ($M$ 5.0–7.3, Shigefuji et al. 2022) confirms real soil nonlinearity at TVU, PTN, and THM (2.32 $\to$ 3.20 s, 3.02 $\to$ 3.86 s, 3.30 $\to$ 4.00 s) and 1.49–2.00x median per-event $D_{5\text{–}95}$ ratios. Using vector-digitized **station-specific Bijukchhen et al. (2017) 1D profiles** (`TVU 325 m, PTN 350 m, THM 460 m` over `3.2 km/s` bedrock; 114 EQL runs with `pyStrata` Vucetic–Dobry curves), we show **1D linear** resonance ($Q = 0.1 V_s$) matches $M_w$ 7.8 THM/PTN long-period PSA (`1.07x / 1.15x` at 4.0 s; TVU `1.67–1.80x`), while **1D EQL** over-softens (`1.78–1.88x`) and over-damps (`20–21%`), leaving 19-event median $B_{\mathrm{bij}}(3.0\ \mathrm{s})=2.15\text{–}4.61$. As a compact closed-form alternative to `c-HVSR` (Zhu, Pilz & Cotton 2020, *SDEE* 139:106301), $c_{\mathrm{M1}}(f,f_0)$ calibrated on **1,742 Japanese strong-motion sites (OpenAmp, 67-prefecture LOPO spatial CV, $R^2$ 0.297 $\to$ 0.532)** transfers blindly with a 5% Tukey taper and **zero Nepal tuning** to reduce weak-event RMSE by **34.0–52.3%** (mean **45.1% [42.1–46.1%]**, vs. **12.2%** constant and **23.2%** frequency-wise Japan mean) and **35.7–54.4%** across all 19/8 events.

This manuscript is original, unpublished, and not under review elsewhere. Underlying datasets are openly archived (OGS handle https://hdl.handle.net/20.500.14083/29864; Shigefuji et al. 2022 Figshare `doi:10.6084/m9.figshare.19809052.v2`; OpenAmp v1.0 CC BY 4.0 `doi:10.25398/rd.northumbria.29649008`; SAFER/GEO-591 `doi:10.5523/bris.3gjcvx51lnpuv269xsa1yrb0rw`), and all reproducible Python scripts (01–08) are included in the repository. The authors declare no competing interests or external funding.

Sincerely,  
**[Author One]**  
Corresponding Author, on behalf of all co-authors
