# Cover Letter to the Editor-in-Chief — *Soil Dynamics and Earthquake Engineering*

**Date:** December 23, 2026  
**To:** Editor-in-Chief, *Soil Dynamics and Earthquake Engineering* (Elsevier)  
**Subject:** Submission of Full-Length Research Article  

**Manuscript Title:**  
*Operational Modal Analysis, Sensor Bandwidth Characterization, 1D Equivalent-Linear Site Response, and Soil–Structure Resonance Compatibility of Instrumented Kathmandu Valley Buildings*

Dear Editor-in-Chief,

We are pleased to submit our original research manuscript for consideration in *Soil Dynamics and Earthquake Engineering*.

Using strictly deterministic physics-based signal processing and 1D Kelvin–Voigt equivalent-linear (EQL) wave propagation—without machine-learning surrogates or commercial structural finite-element models—this study investigates three instrumented Kathmandu RC buildings (Downtown 14F, TimeCollege 7F, Apeiron 2F), two site-only complexes (MotherHood, Baluwatar), borehole arrays (BH2, RATNA), and four 2015 $M_w$ 7.8 Gorkha strong-motion records (KTP, PTN, THM, TVU).

Key contributions aligned with the journal scope include:

1. **Multi-Sensor Bandwidth and Calibration Audit (163 entries):** Verified 16-bit (TEP-0201, TRZ-0188) vs. 32-bit (TE3-0133) Tromino velocity scaling (65,536x divisor; `GRILLA31` fit $\gamma^2 \ge 0.9992$; vertical Z-SSR parity 0.785–1.110), flagged the anomalous `DTPalace` $\rho_2 = 0.4$ g/cm³ layer density, and quantified via co-located 2018 DataCube overlaps that 1 Hz vs. 4.5 Hz geophone roll-off (33.5–126.5x at 0.30–0.50 Hz) and vertical noise-floor loss ($\gamma^2_Z = 0.016 < 0.024$ at 0.25 Hz) govern deep-basin HVSR comparisons.
2. **Damping Resolution and Mode Coupling:** Joint FDD, EFDD ($\mathrm{MAC} \ge 0.80$), and SSI-COV ($i = 30$, $|\Delta f/f| < 1\%$, $|\Delta \zeta/\zeta| < 5\%$, $\mathrm{MAC} > 0.95$) isolate closely spaced coupled Downtown 14F modes (Mode 1a: 0.98 Hz, $\zeta_{\mathrm{EFDD}} = 0.79\text{–}1.26\%$, $\zeta_{\mathrm{SSI}} = 1.66\text{–}2.23\%$; Mode 1b: 1.09–1.10 Hz EFDD / 1.03–1.05 Hz SSI-COV, $\zeta_{\mathrm{EFDD}} = 0.98\text{–}1.97\%$, $\zeta_{\mathrm{SSI}} = 3.26\text{–}4.23\%$; $f_2/f_1 = 3.43$), showing 60 s Hann ENBW floors (1.26–1.29%) bound periodogram HPB near 1 Hz.
3. **1D EQL vs. 2D/3D Basin Spectral-Shape Mismatch:** Uniformly Mitutoyo-deconvolved ($f_0 = 3.0$ Hz, $h = 26.0$) 100 s Gorkha spectra lie below NBC 105:2020 and Eurocode 8 Soil D at $T \le 2.0$ s, then exceed them at 3.0–4.0 s at THM (541.6 cm/s² at 4.0 s) and TVU (495.7 cm/s² at 3.0 s) by 1.62–4.68x (normalized shape mismatch up to 8.5x at 4.0 s), while KTP-driven 1D EQL yields station/period-specific model-discrepancy factors $B(T)$ up to 3.23 (TVU, 3.0 s) and 2.76 (THM, 4.0 s). Audited 2–14F frames remain decoupled from deep-basin $f_0$ ($R_T \le 0.265$), while Downtown 14F enters moderate proximity ($R_T = 0.722$) to a 1.41 s shallow peak.

This manuscript is original, unpublished, and not under review elsewhere. Underlying datasets are openly archived (OGS handle https://hdl.handle.net/20.500.14083/29864; SAFER/GEO-591 `doi:10.5523/bris.3gjcvx51lnpuv269xsa1yrb0rw`), and all reproducible Python scripts (01–05) will be archived upon acceptance. The authors declare no competing interests or external funding.

Sincerely,  
**[Author One]**  
Corresponding Author, on behalf of all co-authors
