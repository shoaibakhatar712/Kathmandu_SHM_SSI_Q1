# Supplementary Information

**Manuscript:** *Operational Modal Analysis, Sensor Bandwidth Characterization, 1D Equivalent-Linear Site Response, and Soil–Structure Resonance Compatibility of Instrumented Kathmandu Valley Buildings*  
**Target Journal:** *Soil Dynamics and Earthquake Engineering*  

---

## Supplementary Note S1: Multi-Sensor Calibration & Parameter Verification Details

1. **Tromino (TEP-0201 / TRZ-0188 16-bit vs. TE3-0133 32-bit) Gain Calibration:** Least-squares fitting of raw counts (`GRILLA31.trc`, 16-bit TEP-0201) against factory-calibrated `Tracemm_s` ASCII exports (`NS.dat`, `EW.dat`, `Z.dat`) yields mean sensitivity $K = 3.089 \times 10^{-5}$ mm/s/count (NS: $3.073 \times 10^{-5}$, EW: $3.080 \times 10^{-5}$, Z: $3.112 \times 10^{-5}$), corner frequency $f_0 = 3.192$ Hz, and damping $h = 1.067$, with median Welch coherence $\gamma^2(1\text{–}30\ \mathrm{Hz}) = 0.9992$ (NS), 0.9993 (EW), and 0.9998 (Z).
2. **TE3/TEP 65,536x Bit-Scaling Confirmation:** Vertical Floor-to-Basement2 (`DT_floor4..14` / `DT_basement2`) SSR at the fundamental structural mode ($f_1 \approx 0.98$ Hz) yields 0.785 (4F), 0.795 (8F), 0.901 (12F), and 1.110 (14F). Only the three TE3-0133 files (`DT_Basement`, `DT_basement2`, `TC_Basement`) are 32-bit velocity (+ 16-bit accelerometer); TRZ-0188 and TEP-0201 are 16-bit.
3. **TimeCollege Baseline Timestamp Audit:** Field UTC acquisition on 4 December 2015 places `GRILLA03` (`TC_Basement`, misplaced in `MotherHood/`, 05:39:49–06:39:49 UTC) ~25 min before `TC_1p` (07:04:36–07:22:36 UTC), `TC_3p` (07:26:45–07:44:45 UTC), `TC_5p` (07:46:12–08:02:12 UTC), and `TC_7p` (08:03:28–08:19:28 UTC). The 9 December 14:38–14:43 folder timestamps denote later Grilla software export times. Only `BH2_2015` (`GRILLA07`, 07:59:13–08:39:13 UTC) overlaps TimeCollege (`TC_5p`: 179.0 s; `TC_7p`: 960.0 s).
4. **Mitutoyo JEP-6A3-2 Accelerometer Deconvolution (Report2015):** All four 100.0 s Gorkha records (KTP, PTN, THM, TVU; 10,000 samples at 100 Hz) are deconvolved using the overdamped moving-coil transfer function ($f_0 = 3.0$ Hz, $h = 26.0$) regularized with a cosine high-pass taper over 0.03–0.06 Hz prior to exact Nigam–Jennings 5%-damped PSA evaluation ($T = 0.0\text{–}4.0$ s). Uncorrected PSA matches `spettriNepal_copy.xlsx` within $\mathrm{MAE} = 0.75\text{–}2.19$ cm/s².

---

## Table S1: Welch Finite-Sample Coherence Audit ($K_{\mathrm{eff}}$ and 95% Null Thresholds)

| Sensor Pair | Status | Overlap [s] | `nperseg` ($L_{\mathrm{seg}}$ [s]) | $K$ ($K_{\mathrm{eff}}$) | $\gamma^2_{95\%}(K_{\mathrm{eff}})$ | $\gamma^2_{\mathrm{NS}}$ (Exceeds 95%?) | $\gamma^2_{\mathrm{EW}}$ (Exceeds 95%?) | Interpretation |
|---|---|---|---|---|---|---|---|---|
| BH2_2015 <-> TC_1p | NON_SIMULTANEOUS | 0.0 | 8192 / 2048 | 0 | — | — | — | Sequential (2,197 s gap) |
| BH2_2015 <-> TC_3p | NON_SIMULTANEOUS | 0.0 | 8192 / 2048 | 0 | — | — | — | Sequential (868 s gap) |
| BH2_2015 <-> TC_5p | SIMULTANEOUS | 179.0 | 8192 (64.0) | 4 (3.84) | 0.6518 | 0.6465 (False) | 0.5498 (False) | Small-$K$ upward bias ($K = 4$) |
| BH2_2015 <-> TC_5p | SIMULTANEOUS | 179.0 | 2048 (16.0) | 21 (19.94) | 0.1463 | 0.1488 (True, marginal) | 0.0009 (False) | Resolves at higher $K_{\mathrm{eff}}$ |
| BH2_2015 <-> TC_7p | SIMULTANEOUS | 960.0 | 8192 (64.0) | 29 (27.52) | 0.1068 | 0.0735 (False) | 0.0275 (False) | Incoherent ambient input |
| BH2_2015 <-> TC_7p | SIMULTANEOUS | 960.0 | 2048 (16.0) | 119 (112.79) | 0.0264 | 0.0020 (False) | 0.0091 (False) | Incoherent ambient input |
| DT_Point4_FF <-> DT_4F | SIMULTANEOUS | 1080.0 | 8192 / 2048 | 32 (30.4) / 134 (127.0) | 0.0970 / 0.0235 | 0.0046 / 0.0137 (False) | 0.0109 / 0.0056 (False) | Free-field incoherent |
| DT_basement2 <-> DT_8F | SIMULTANEOUS | 690.0 | 8192 / 2048 | 20 (19.0) / 85 (80.6) | 0.1533 / 0.0369 | 0.0099 / 0.0162 (False) | 0.0005 / 0.0107 (False) | Phase indeterminate |
| DT_basement2 <-> DT_14F | SIMULTANEOUS | 616.0 | 8192 / 2048 | 18 (17.1) / 76 (72.1) | 0.1698 / 0.0413 | 0.0494 / 0.0276 (False) | 0.0909 / 0.0107 (False) | Phase indeterminate |

*Note:* Values above are reproduced verbatim from `coherence_bias_audit.csv`. Fixed-bin evaluation frequencies in `coherence_bias_audit.csv` differ slightly (by 1–2 FFT bins) from peak-SSR evaluation frequencies reported in Table 2 (`downtown_mode_shapes.csv`).

---

## Table S2: Full Per-Station EFDD & SSI-COV Damping Results (`oma_ssi_efdd_damping.csv`)

| Station | Mode Label | 60 s HPB NS / EW [%] | ENBW Floor [%] | EFDD $f$ [Hz] | EFDD $\zeta$ [%] ($\tau_{\max}$, $R^2$) | $\sigma_1/\sigma_2$ | SSI-COV $f$ [Hz] | SSI-COV $\zeta$ Med [%] (IQR; Poles) |
|---|---|---|---|---|---|---|---|---|
| DT_floor4 | Mode_1a_NS_dom (30.2°) | 1.495 / 1.541 | 1.273 | 0.9773 | 1.015 (20.9 s, 0.985) | 4.51 | 0.9712 | 2.226 (2.20–2.25; 4) |
| DT_floor4 | Mode_1b_EW_dom (47.5°) | 1.495 / 1.541 | 1.273 | 1.1004 | 0.982 (19.5 s, 0.984) | 25.32 | 1.0456 | 4.225 (2.54–4.26; 5) |
| DT_floor8 | Mode_1a_NS_dom (32.7°) | 1.348 / 1.498 | 1.286 | 0.9785 | 1.255 (18.9 s, 0.971) | 16.52 | 0.9724 | 1.657 (1.64–1.67; 5) |
| DT_floor8 | Mode_1b_EW_dom (54.5°) | 1.348 / 1.498 | 1.286 | 1.0934 | 1.510 (17.8 s, 0.991) | 26.81 | 1.0499 | 3.258 (2.76–3.60; 6) |
| DT_floor12 | Mode_1a_NS_dom (28.9°) | 1.443 / 1.397 | 1.263 | 0.9888 | 0.785 (23.3 s, 0.994) | 7.23 | 0.9784 | 2.163 (2.16–2.27; 7) |
| DT_floor12 | Mode_1b_EW_dom (56.2°) | 1.443 / 1.397 | 1.263 | 1.0987 | 1.443 (17.8 s, 0.978) | 16.88 | 1.0434 | 3.773 (3.48–3.85; 7) |
| DT_floor14 | Mode_1a_NS_dom (22.4°) | 1.242 / 1.401 | 1.267 | 0.9861 | 0.837 (23.3 s, 0.988) | 7.55 | 0.9747 | 1.934 (1.90–1.98; 9) |
| DT_floor14 | Mode_1b_EW_dom (53.0°) | 1.242 / 1.401 | 1.267 | 1.0895 | 1.965 (14.7 s, 0.973) | 8.64 | 1.0287 | 3.466 (3.40–3.54; 7) |
| TC_1p | Mode_1_EW / Mode_1_NS | 0.977 EW / 0.747 NS | 0.860 / 0.667 | 1.4646 / 1.8991 | 1.953 / 1.790 | 90.2 / 94.3 | 1.4573 / 1.8852 | 2.101 / 2.652 (10 / 10) |
| TC_3p | Mode_1_EW / Mode_1_NS | 1.335 EW / 0.816 NS | 0.860 / 0.656 | 1.4547 / 1.9037 | 2.204 / 3.082 | 155.2 / 148.1 | 1.4669 / 1.9047 | 2.011 / 2.968 (8 / 9) |
| TC_5p | Mode_1_EW / Mode_1_NS | 0.963 EW / 0.808 NS | 0.860 / 0.661 | 1.4522 / 1.9228 | 1.538 / 4.317 | 222.1 / 74.7 | 1.4576 / 1.9072 | 1.910 / 3.406 (8 / 10) |
| TC_7p | Mode_1_EW / Mode_1_NS | 0.977 EW / 0.824 NS | 0.860 / 0.667 | 1.4560 / 1.9062 | 2.154 / 3.040 | 242.6 / 71.9 | 1.4610 / 1.9032 | 1.927 / 2.955 (9 / 10) |
| AP15_2p | Mode_1_coupled (79.6°) | 0.352 NS / 0.332 EW | 0.299 | 4.2052 | 0.983 (3.48% @ 4096; 0.872) | 2.05 | 4.1440 | 7.090 (6.93–8.12; 3) |

---

## Table S3: Complete 1D EQL Depth × $V_{s,\mathrm{rock}}$ Sensitivity Matrix (`eql_depth_vsrock_sensitivity.csv`, `pyStrata` Vucetic–Dobry Curves)

| Depth [m] | $V_{s,\mathrm{rock}}$ [m/s] | Comp | $T_{\mathrm{fund},0}$ [s] | $T_{\mathrm{fund},\mathrm{eq}}$ [s] | Elongation | Surface PGA [cm/s²] | $\gamma_{\max}$ [%] | $\min(G/G_{\max})$ | $\mathrm{PSA}_{\max}$ [cm/s²] | $\mathrm{PSA}(1\ \mathrm{s})$ [cm/s²] | $\mathrm{PSA}(3\ \mathrm{s})$ [cm/s²] |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 120 | 760 | N / E | 1.343 | 1.725 / 1.800 | 1.284 / 1.341 | 168.55 / 247.08 | 0.217 / 0.385 | 0.432 / 0.384 | 542.62 / 654.32 | 257.37 / 310.82 | 156.95 / 112.73 |
| 120 | 1000 | N / E | 1.365 | 1.762 / 1.820 | 1.290 / 1.333 | 177.96 / 256.32 | 0.238 / 0.406 | 0.403 / 0.366 | 548.70 / 683.20 | 265.72 / 330.46 | 168.89 / 117.61 |
| 120 | 1500 | N / E | 1.377 | 1.820 / 1.841 | 1.322 / 1.337 | 188.71 / 265.11 | 0.263 / 0.426 | 0.370 / 0.349 | 547.75 / 716.92 | 274.80 / 351.04 | 182.44 / 122.65 |
| 240 | 760 | N / E | 1.862 | 3.413 / 3.213 | 1.833 / 1.725 | 112.42 / 186.98 | 0.174 / 0.301 | 0.255 / 0.319 | 269.97 / 360.71 | 212.86 / 240.10 | 157.67 / 124.34 |
| 240 | 1000 | N / E | 1.974 | 3.562 / 3.277 | 1.804 / 1.660 | 114.89 / 193.60 | 0.191 / 0.325 | 0.232 / 0.297 | 273.58 / 367.74 | 215.22 / 250.22 | 168.28 / 141.79 |
| 240 | 1500 | N / E | 2.023 | 3.641 / 3.344 | 1.800 / 1.653 | 117.31 / 199.74 | 0.227 / 0.351 | 0.210 / 0.272 | 282.16 / 371.67 | 220.51 / 258.76 | 187.73 / 161.15 |
| 340 | 760 | N / E | 1.928 | 3.724 / 3.486 | 1.932 / 1.809 | 103.68 / 177.32 | 0.164 / 0.295 | 0.256 / 0.331 | 275.59 / 363.77 | 213.70 / 237.18 | 154.60 / 121.46 |
| 340 | 1000 | N / E | 2.185 | 3.901 / 3.724 | 1.786 / 1.705 | 107.28 / 186.73 | 0.195 / 0.329 | 0.229 / 0.302 | 301.66 / 392.39 | 233.66 / 255.55 | 165.41 / 139.03 |
| 340 | 1500 | N / E | 2.308 | 4.096 / 3.810 | 1.775 / 1.651 | 111.14 / 196.06 | 0.239 / 0.367 | 0.203 / 0.271 | 333.85 / 425.10 | 260.32 / 274.40 | 175.81 / 157.58 |

---

## Table S4: Literature Gap Positioning Against Prior Kathmandu and Methodological Studies

| Study | Scope / Method | Key Reported Result | Gap Relative to This Study | What This Study Adds |
|---|---|---|---|---|
| Nakamura (1989) [14] | Single-station microtremor HVSR | H/V approximates surface transfer peak $f_0$ | Assumes undistorted vertical component; not Kathmandu | Tests 1 vs. 4.5 Hz roll-off (33.5–126.5x spread at 0.30–0.50 Hz; $\gamma^2_Z = 0.016$ at 0.25 Hz) |
| Brincker et al. (2001) [19, 25] | Output-only FDD and EFDD damping | SVD separates close modes beyond raw DFT | Does not bound ENBW HPB floor or compare SSI-COV on low-coherence floors | Joint FDD/EFDD/SSI-COV with 1.26–1.29% ENBW floor and $\gamma^2$ phase limits |
| Paudyal et al. (2012–2013) [11–13] | 172 microtremor HVSR sites | Valley periods 0.11–2.05 s; basement map | Soil-only, pre-Gorkha, short-period sensors | Separates shallow $R_T = 0.722$ from deep-basin $R_T \le 0.265$ with bandwidth limits |
| Galetzka et al. (2015) [2] | 5 Hz GPS + InSAR slip inversion | Whole-basin 4–5 s resonance during Gorkha | Geodetic/basin scale; no building OMA or code benchmark | Connects 3–4 s spectra to building $R_T$, 1D EQL $B(T)$, and NBC/EC8 shape mismatch |
| Takai et al. (2016) [1] | 4 strong-motion stations (KTP, PTN, THM, TVU) | Long-period amplification (~10) in basin | No ambient-archive audit or 1D EQL/code shape matrix | Uniform Mitutoyo deconvolution, 18-run EQL matrix, $B(T)$ up to 3.23, and $S(T)$ comparison |
| Yu et al. (2017) [9] | Post-Gorkha ambient + lidar + FE (18F RC) | Close modes near 0.6 Hz; apparent damping 5.1% (Setup 1), 7.5% (Setup 2) | Single FE-centered building; no soil $R_T$ or ENBW/sensor audit | Multi-building (2F/7F/14F) non-FE OMA, ENBW floor, separate NS/EW bootstrap CIs |
| Gautam (2018) [10] | Ambient vibration in Kathmandu RC frames | Representative post-Gorkha building periods | Building-only; not linked to sensor audit, EQL, or code shape | Integrates building modes into audited shallow/deep $R_T$ and code-benchmarking chain |
| Sandron et al. (2019) [7] | NSET–OGS 2015 Lalitpur HVSR + ReMi | Lower basin $f_0$ than prior surveys | Ground-focused source archive; mixed-epoch scaling/OMA unaudited | Audits 163 entries; verifies 65,536x bit scaling ($\gamma^2 \ge 0.9992$) and building modes |
| Gilder et al. (2020) [16] | SAFER/GEO-591 geotechnical database | Harmonized borehole/$V_s$ data; sparse deep $V_s$ | No vibration audit, OMA, or site-response benchmark | Uses stratigraphy in 1D EQL sensitivity matrix and flags $\rho_2 = 0.4$ g/cm³ archive error |
| Pettenati et al. (2023) [8] | NSET–OGS 2015+2018 basin HVSR/arrays | Preliminary basin structure and period map | Qualitative soil scope; no building OMA, $R_T$, or code ratios | Adds engineering layer: OMA, damping reconciliation, $R_T$, $B(T)$, and 1.62–4.68x shape audit |

*Note on Uncertainty & Rounding:* Independent component window bootstrapping (Downtown 12F `GRILLA31`, 18 × 60 s Hann windows, 2,000 resamples, seed `20261224`, NS and EW resampled separately without pooling correlated channels) yields NS $f = 0.986$ Hz (95% CI: 0.980–0.999 Hz; HPB 2.37% [1.52–3.59%]) and EW $f = 1.001$ Hz (95% CI: 0.989–1.015 Hz; HPB 3.16% [2.31–4.09%]). Exact processed TVU/NBC-D ratio at 3.0 s is `1.625` (`495.71 / 305.10 = 1.6247`), reported consistently as `1.62x` across the revised manuscript.

---

## Table S5: 19-Event Strong-Motion Catalog (Mainshock + Shigefuji et al. 2022 Aftershocks)

| Event ID (UTC) | Magnitude | Region | Stations ($n$) | KTP $\mathrm{PGA}_{\mathrm{GM}}$ [cm/s²] | KTP $D_{5\text{–}95}$ [s] | Intensity Bin |
|---|---|---|---|---|---|---|
| 201504250611 | Mw 7.8 | Gorkha (mainshock) | 4 (KTP, TVU, PTN, THM) | 193.89 | 38.41 | Mw 7.8 Gorkha |
| 201504250645 | Mw 6.6 | Gorkha | 4 | 31.56 | 25.37 | Moderate (10–55) |
| 201504250653 | mb 5.0 | Kathmandu (local) | 4 | 55.24 | 2.71 | Moderate (10–55) |
| 201504250656 | mb 5.5 | Sindhupalchowk | 4 | 8.57 | 123.85 | Weak (< 10) |
| 201504250747 | mb 5.0 | Sindhupalchowk | 4 | 4.52 | 24.41 | Weak (< 10) |
| 201504250855 | mb 5.3 | Kavrepalanchok | 4 | 30.79 | 68.08 | Moderate (10–55) |
| 201504251244 | mb 5.2 | Gorkha | 4 | 2.07 | 40.10 | Weak (< 10) |
| 201504251742 | Mw 5.1 | Tibet | 4 | 3.66 | 28.32 | Weak (< 10) |
| 201504252316 | Mw 5.1 | Dhading | 4 | 17.79 | 9.91 | Moderate (10–55) |
| 201504260709 | Mw 6.7 | Sindhupalchowk | 4 | 46.04 | 24.85 | Moderate (10–55) |
| 201504261626 | Mw 5.0 | Sindhupalchowk | 4 | 4.51 | 28.97 | Weak (< 10) |
| 201505120705 | Mw 7.3 | Dolakha | 8 (+BKT, KPN, PPR, RNB) | 65.11 | 28.96 | Mw 7.3 Dolakha |
| 201505120734 | mb 5.4 | Dolakha | 8 | 2.03 | 40.08 | Weak (< 10) |
| 201505120736 | Mw 6.3 | Dolakha | 8 | 10.75 | 36.29 | Moderate (10–55) |
| 201505120806 | mb 5.0 | Dolakha | 8 | 2.10 | 62.23 | Weak (< 10) |
| 201505120813 | mb 5.1 | Sindhupalchowk | 8 | 7.04 | 17.67 | Weak (< 10) |
| 201505122125 | mb 5.2 | Dhading | 8 | 5.41 | 24.44 | Weak (< 10) |
| 201505132138 | mb 5.0 | Dolakha | 8 | 0.58 | 43.48 | Weak (< 10) |
| 201505161134 | Mw 5.5 | Dolakha | 8 | 4.63 | 35.01 | Weak (< 10) |

*Source:* Aftershock records from Shigefuji et al. (2022), *Scientific Data* 9:513 (`doi:10.1038/s41597-022-01634-6`, Figshare `doi:10.6084/m9.figshare.19809052.v2`). Full 108-row waveform metrics, 77-row SSR/shape distributions, and nonlinearity tables are archived in `tables/multievent_19eq_records.csv`, `tables/multievent_19eq_ssr_stats.csv`, and `tables/multievent_nonlinearity_summary.csv`.

---

## Table S6: $V_s \pm 20\%$ 1D EQL Sensitivity ($M_w$ 7.8 KTP N/E, `pyStrata` Vucetic–Dobry Curves) and True Multi-Damping PSA

| Profile | $V_s$ Scale | $V_{s,30}$ [m/s] | $T_{\mathrm{fund},0}$ [s] | $T_{\mathrm{fund,eq}}$ N / E [s] | Elongation N / E | $\gamma_{\max}$ N / E [%] | $\mathrm{PSA}(3.0\ \mathrm{s})$ N / E [cm/s²] | $\mathrm{PSA}(4.0\ \mathrm{s})$ N / E [cm/s²] |
|---|---|---|---|---|---|---|---|---|
| RATNA_BH2_120m | 0.80 | 133.5 | 1.689 | 2.445 / 2.445 | 1.448 / 1.448 | 0.441 / 0.548 | 193.12 / 140.89 | 145.59 / 127.81 |
| RATNA_BH2_120m | 1.00 | 166.9 | 1.343 | 1.725 / 1.800 | 1.284 / 1.341 | 0.217 / 0.385 | 156.95 / 112.73 | 109.75 / 99.05 |
| RATNA_BH2_120m | 1.20 | 200.3 | 1.092 | 1.300 / 1.400 | 1.190 / 1.282 | 0.137 / 0.240 | 128.39 / 102.36 | 99.46 / 91.43 |
| RATNA_BH2_Basin_340m | 0.80 | 133.5 | 2.926 | 6.068 / 5.461 | 2.074 / 1.867 | 0.627 / 0.446 | 144.94 / 128.45 | 151.80 / 173.90 |
| RATNA_BH2_Basin_340m | 1.00 | 166.9 | 2.308 | 4.096 / 3.810 | 1.775 / 1.651 | 0.239 / 0.367 | 175.81 / 157.58 | 224.86 / 209.24 |
| RATNA_BH2_Basin_340m | 1.20 | 200.3 | 1.883 | 3.034 / 2.979 | 1.611 / 1.582 | 0.163 / 0.266 | 193.56 / 150.98 | 171.08 / 151.19 |
| DTPalace_326m | 0.80 | 224.0 | 3.641 | 7.123 / 6.554 | 1.957 / 1.800 | 0.351 / 0.256 | 135.12 / 107.39 | 130.46 / 130.87 |
| DTPalace_326m | 1.00 | 280.0 | 2.874 | 5.285 / 4.681 | 1.839 / 1.629 | 0.227 / 0.181 | 155.06 / 129.87 | 167.01 / 173.43 |
| DTPalace_326m | 1.20 | 336.0 | 2.341 | 3.901 / 3.641 | 1.667 / 1.556 | 0.156 / 0.129 | 164.55 / 133.37 | 178.03 / 160.85 |

**True Recomputed Multi-Damping PSA ($M_w$ 7.8 Gorkha, Nigam–Jennings geometric mean; full CSV: `tables/true_multidamping_psa_ratios.csv`):**
- **THM ($T = 4.0$ s):** $\zeta = 2\%$: 797.49 cm/s² (4.860x NBC-D 5%, 6.884x EC8-D 5%); $\zeta = 5\%$: 541.62 cm/s² (3.300x, 4.676x); $\zeta = 10\%$: 348.48 cm/s² (2.123x, 3.008x).
- **TVU ($T = 3.0$ s):** $\zeta = 2\%$: 614.56 cm/s² (2.014x NBC-D 5%, 2.984x EC8-D 5%); $\zeta = 5\%$: 495.71 cm/s² (1.625x, 2.407x); $\zeta = 10\%$: 374.55 cm/s² (1.228x, 1.819x).

---

## Table S7: OpenAmp (1,742 Sites) Closed-Form Law, `c-HVSR`-Style `K=6` Benchmark & Canonical-Region LOPO CV (`openamp_law_coefficients_and_cv.csv`)

| Model (Params) | Predictors / Grouping | Pairs / Sites / Canonical Regions (Raw Labels) | $R^2(\log_{10} A)$ Raw → LOPO CV | RMSE Raw → CV | Deep Basin ($f_0 \le 0.5$ Hz) RMSE Raw → CV | Deep Bias Raw → CV |
|---|---|---|---|---|---|---|
| `M1` (5) | $[1, x, x^2, x^3, \log_{10} f_0]$, **canonical** | 47,520 / 1,440 / **47** (67) | 0.2966 → **0.5226** | 0.3057 → **0.2518** (−17.6%) | 0.4227 → **0.2731** (−35.4%) | −0.2699 → **−0.0415** |
| `M1` legacy (5) | Same, raw `prefecture` strings | 47,520 / 1,440 / 67 (67) | 0.2966 → 0.5322 | 0.3057 → 0.2493 (−18.5%) | 0.4227 → 0.2715 (−35.8%) | −0.2699 → −0.0435 |
| `c-HVSR` `K=6` (198) | 1D *k*-means $\log_{10} f_0$ cluster medians, **canonical** | 47,520 / 1,440 / **47** (67) | 0.2966 → **0.5552** | 0.3057 → **0.2431** (−20.5%) | 0.4227 → **0.2479** (−41.4%) | −0.2699 → **−0.0132** |
| `M2` (8) | `M1` + $[I_{\mathrm{1D3D}}, \log_{10} c_s, x \cdot I_{\mathrm{1D3D}}]$, **canonical** | 44,748 / 1,356 / **46** (63) | 0.2895 → **0.5394** | 0.3033 → **0.2442** (−19.5%) | 0.4244 → **0.2754** (−35.1%) | −0.2607 → **−0.0390** |
| `M3` (10) | `M2` + $[hv_{\mathrm{std}}, \kappa_{0,\mathrm{ave}}]$, **canonical** | 39,171 / 1,187 / **46** (61) | 0.3017 → **0.5607** | 0.2933 → **0.2327** (−20.7%) | 0.4161 → **0.2582** (−38.0%) | −0.2752 → **−0.0409** |
| `M4` (12) | `M3` + $[\log_{10}(\mathrm{slope}_{30}), \mathrm{Bouguer}]$, **canonical** | 39,171 / 1,187 / **46** (61) | 0.3017 → **0.5616** | 0.2933 → **0.2324** (−20.8%) | 0.4161 → **0.2580** (−38.0%) | −0.2752 → **−0.0382** |

*Canonical Grouping Note:* Raw OpenAmp `prefecture` strings (`67` in `M1`) split `HOKKAIDO` into 15 subprefectures + typo `HOKKAIDOH OSHIMA`, `TOKYOTO` into islands (`HACHIJOH`, `OHSIMA`), `SHIZUOKA KEN` vs. `SHIZUOKAKEN`, and offshore Izu–Oshima into 3 azimuths. Collapsing these yields **47 canonical regions** in `M1` (**46 of Japan's 47 prefectures**—Okinawa lacks GIT $A(f)$—plus `OFFSHORE_IZU_OSHIMA`) and **46 prefectures** in `M2–M4`.

*Lookup, Paired Bootstrap & Conformal 95% PIs:* Figshare `29649008` API (`version = 1`, updated `2026-02-04`) serves byte-identical `OpenAmp_v1.0_MachineReadable.csv` (`4,319,202` bytes, MD5 `7e5dd0a898a0ea712d714e936242a87c`). `cHVSR_style_kmeans_K6_openamp` re-implements Zhu et al. (2020) [36] clustering on OpenAmp (`f0` centers `[0.394, 1.013, 2.080, 4.097, 7.443, 12.524]` Hz); original 90-KiK-net Excel lookup on `chuanbinzhu.com` was inaccessible (expired TLS cert) and Mendeley `10.17632/vkp7m3p2wb.1` contains 181 PNG plots only. Paired event-block + site-cluster refit 95% CIs (`tables/openamp_uncertainty_summary.csv`): 7 shared sites `M1` **44.0% [38.6–47.8%]**, `K=6` **50.9% [45.1–53.6%]**, constant **[11.2–12.5%]**, freq-mean **[20.7–24.7%]**; 3 core sites (`n=11`) `M1` **46.4% [43.7–49.0%]**, `K=6` **51.0% [48.8–52.6%]**. Conformal 95% PIs (`tables/openamp_conformal_pi_coverage.csv`): `±0.4970 dex` all-site mean **95.0%** blind Kathmandu coverage; `±0.5329 dex` deep-basin mean **97.3%**. Multi-event windowing sensitivity: `tables/event_window_d595_sensitivity.csv` (10/108 traces trimmed).

---

## Table S8: Exact Vector-Digitized Bijukchhen et al. (2017) 1D Station Models (`bijukchhen2017_station_profiles.csv`)

*Source:* Extracted from vector coordinates of Figure 8 in Bijukchhen et al. (2017), *Earth, Planets and Space*, 69, Article 97 (`doi:10.1186/s40623-017-0685-4`, CC BY 4.0 HUSCAP archive `2115/66867`). Bedrock halfspace: $V_s = 3{,}200$ m/s ($\rho = 2{,}600$ kg/m³ assumed). All depths/velocities snapped to plotted 5 m / 50 m/s grid (max residual < 1.5 m/s). Densities & PI values are assumed consistent with SAFER/GEO-591 [16].

| Station | Layer | Depth Range [m] | Thickness $h$ [m] | $V_s$ [m/s] | Assumed $\rho$ [kg/m³] | Assumed PI |
|---|---|---|---|---|---|---|
| TVU (325 m) | 1 | 0–20 | 20 | 200 | 1,800 | 30 |
| TVU | 2 | 20–80 | 60 | 300 | 1,900 | 30 |
| TVU | 3 | 80–155 | 75 | 350 | 1,950 | 30 |
| TVU | 4 | 155–185 | 30 | 400 | 2,000 | 0 |
| TVU | 5 | 185–305 | 120 | 500 | 2,100 | 0 |
| TVU | 6 | 305–325 | 20 | 700 | 2,200 | 0 |
| PTN (350 m) | 1 | 0–20 | 20 | 200 | 1,800 | 30 |
| PTN | 2 | 20–150 | 130 | 300 | 1,900 | 30 |
| PTN | 3 | 150–180 | 30 | 400 | 2,000 | 0 |
| PTN | 4 | 180–330 | 150 | 500 | 2,100 | 0 |
| PTN | 5 | 330–350 | 20 | 700 | 2,200 | 0 |
| THM (460 m) | 1 | 0–20 | 20 | 200 | 1,800 | 30 |
| THM | 2 | 20–230 | 210 | 300 | 1,900 | 30 |
| THM | 3 | 230–260 | 30 | 400 | 2,000 | 0 |
| THM | 4 | 260–440 | 180 | 500 | 2,100 | 0 |
| THM | 5 | 440–460 | 20 | 700 | 2,200 | 0 |

*Note:* All 114 EQL runs and 19-event comparison against `RATNA_BH2_Basin_340m` are archived in `tables/bijukchhen2017_eql_runs.csv` and `tables/bijukchhen2017_19eq_basin_factor_stats.csv`.
