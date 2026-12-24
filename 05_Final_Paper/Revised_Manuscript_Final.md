# Operational Modal Analysis, Sensor Bandwidth Characterization, 1D Equivalent-Linear Site Response, and Soil–Structure Resonance Compatibility of Instrumented Kathmandu Valley Buildings

**Target Journal:** *Soil Dynamics and Earthquake Engineering* (Elsevier)  
**Article Type:** Full-Length Research Article  
**Authors:** [Author One]*, [Author Two]  
**Affiliation:** Department of Civil and Earthquake Engineering, Kathmandu, Nepal  
**Corresponding Author:** corresponding.author@example.edu  

---

## Highlights

- Audited 163 Kathmandu records; verified 16/32-bit Tromino and 1/4.5 Hz DataCube
- EFDD and SSI-COV resolve coupled Downtown 14F modes (0.98 and 1.03–1.10 Hz)
- Hann ENBW (1.26–1.29%) bounds HPB damping; low coherence limits mode phase
- Windowed 19-event analysis trims 10 multi-event records; PTN ratio 1.85x
- OpenAmp M1 law cuts blind error 35–53%; conformal 95% PI hits 95.0% coverage

---

## Abstract

Multi-epoch ambient and strong-motion records constrain basin–structure interaction once sensor bandwidths, scaling, and estimators are harmonized. Using deterministic signal processing and 1D viscoelastic/equivalent-linear (EQL) modeling (`pyStrata` Vucetic–Dobry curves), we analyze three Kathmandu buildings (Downtown 14F, TimeCollege 7F, Apeiron 2F), borehole arrays, 19 Gorkha-sequence earthquakes ($M$ 5.0–7.8, 108 3C records), and 1,742 Japanese sites (`OpenAmp v1.0`, CC BY 4.0). Co-located 2018 DataCube overlaps reveal 33.5–126.5x divergence (0.30–0.50 Hz) between 1 and 4.5 Hz geophones and vertical coherence loss at RATNA ($\gamma^2_Z = 0.016$). Joint FDD, EFDD, and SSI-COV resolve coupled Downtown 14F modes (0.98, 1.03–1.10 Hz); Hann half-power damping hits an ENBW floor (1.26–1.29%), and low coherence ($\gamma^2 \le 0.124$) limits mode shapes to unsigned amplitudes. Audited 2–14F frames stay decoupled from deep-basin modes ($R_T \le 0.265$); Downtown 14F nears a 1.41 s shallow peak ($R_T = 0.722$). Primary-windowed 19-event records (10 multi-event traces trimmed) yield median per-event $D_{5\text{–}95}$ ratios of 1.40–1.85x at TVU/PTN/THM. Station-specific Bijukchhen et al. (2017) 1D linear models (`Vs_rock = 3.2 km/s`) match $M_w$ 7.8 THM/PTN long-period PSA (0.69–1.15x; TVU 1.67–1.80x), while 1D EQL over-softens (1.78–1.88x) and over-damps (`20–21%`), leaving $B_{\mathrm{bij}}(3.0\ \mathrm{s}) = 2.15\text{–}4.61$. A closed-form OpenAmp alternative to c-HVSR cuts blind weak-event RMSE 35.2–52.6% (paired 7-site mean 44.0% [38.6–47.8%] with refit propagation vs. 11.2–24.7% baselines), and Japanese conformal 95% intervals ($\pm 0.492$ dex) achieve 95.0% mean blind Kathmandu coverage.

**Keywords:** Operational Modal Analysis; Soil–Structure Resonance Compatibility; Equivalent-Linear Site Response; Sensor Bandwidth Characterization; Kathmandu Basin; Seismic Design Code Exceedance.

---

## 1. Introduction

Earthquake hazard in deep lacustrine sedimentary basins is governed by two interacting resonant systems: the frequency-dependent amplification of soft basin sediments and the natural vibration modes of multi-story structures founded on them. When structural fundamental periods ($T_{\mathrm{bldg}}$) approach predominant site periods ($T_{\mathrm{site}}$) or basin surface-wave passbands—commonly quantified via the period-compatibility ratio $R_T = T_{\mathrm{bldg}}/T_{\mathrm{site}}$—double resonance can amplify interstory drift and ductility demands during major earthquakes [1–3, 21, 22]. This coupling is particularly pronounced in the Kathmandu Valley, Nepal, a Pliocene–Quaternary fluvio-lacustrine basin up to 300–600 m thick underlain by Precambrian–Paleozoic metamorphic bedrock [11–13, 16]. During the 25 April 2015 $M_w$ 7.8 Gorkha mainshock, basin strong-motion stations (PTN, THM, TVU) recorded sustained 3–5 s basin resonance (~0.20–0.33 Hz) driven by trapped surface waves and slip-pulse amplification exceeding bedrock motions at KTP by factors of 3–6x [1–4, 17].

Extensive microtremor horizontal-to-vertical spectral ratio (HVSR) campaigns have mapped the spatial distribution of site periods across Kathmandu [11–14, 18]. Paudyal et al. [11–13] characterized predominant periods at 172 locations (0.11–2.05 s) using short-period instruments, while post-2015 collaborative surveys by the National Society for Earthquake Technology–Nepal (NSET) and the Istituto Nazionale di Oceanografia e di Geofisica Sperimentale (OGS) collected both 2015 Tromino ambient building/free-field measurements and 2018 DataCube 1 Hz and 4.5 Hz arrays (Lalitpur: Sandron et al. [7]; valley-wide shear-wave velocity structure: Pettenati et al. [8]). Separately, ambient vibration studies quantified dynamic characteristics of individual reinforced concrete (RC) buildings in Kathmandu—including an 18-story apartment tower where closely spaced modes near 0.6 Hz produced modal beating and elevated apparent damping (5.1–7.5%, Yu et al. [9]), as well as low- and mid-rise RC frames (Gautam [10]; Michel et al. [20]).

Despite this body of work, four connected engineering and methodological gaps remain across the integrated Kathmandu building, borehole, and strong-motion archives:

1. **Multi-Epoch Sensor Transfer Calibration and Low-Frequency Basin Limits:** Combining 16-bit (TEP-0201, TRZ-0188) and 32-bit (TE3-0133) Tromino velocimeters with 1 Hz (c0aas) and 4.5 Hz (c0844/c0845) DataCube geophones requires direct verification of hardware scaling and transducer roll-off below 0.5 Hz before interpreting 2015-versus-2018 deep-basin (~0.25–0.35 Hz) HVSR amplitudes or floor-to-basement spectral ratios (SSR).
2. **Damping Resolution Bias and Closely Spaced Mode Separation:** Windowed-periodogram half-power bandwidth (HPB) damping estimators conflate low-amplitude structural damping (~0.8–2.2%) with finite-window Equivalent Noise Bandwidth (ENBW) broadening (~1.26–1.29% at 1 Hz with 60 s Hann windows) and beating between coupled modes. Cross-validation using Enhanced Frequency Domain Decomposition (EFDD, Brincker et al. [19, 25]) and Covariance-driven Stochastic Subspace Identification (SSI-COV, Peeters and De Roeck [26]), paired with finite-sample coherence significance bounds (Carter et al. [27]; Bendat and Piersol [28]), has not been reported across these multi-story Kathmandu recordings.
3. **Unified Soil–Structure Resonance Compatibility ($R_T$):** Prior studies evaluated either soil columns [7, 8, 11–13] or isolated structures [9, 10], leaving a unified $R_T$ matrix linking 2–14F building modes, shallow clay peaks (0.86–1.53 s), deep-basin HVSR (2.8–4.0 s), and nonlinearly elongated strong-shaking site periods unquantified.
4. **1D Equivalent-Linear Sensitivity Versus 2D/3D Basin Code Exceedance:** Benchmarking uniformly instrument-deconvolved Gorkha basin spectra (KTP, PTN, THM, TVU) against borehole-constrained 1D Kelvin–Voigt equivalent-linear (EQL) site response [15, 29], NBC 105:2020 (*Very Soft Soil* and Soil Type D) [5], and EN 1998-1:2004 (Eurocode 8) Type 1 [6] across controlled basin depth and bedrock velocity bounds clarifies where 1D wave propagation succeeds and where 2D/3D basin waves control long-period design demands.

This study addresses all four objectives through strictly reproducible, deterministic signal processing and 1D wave-propagation modeling of the NSET–OGS 2015–2018 archive and the 2015 Gorkha strong-motion records, without machine-learning surrogates or structural finite-element assumptions (e.g., ETABS). Rather than claiming a new method or new field campaign, the contribution is cross-epoch bias quantification, integration, and uncertainty-aware benchmarking against prior literature (summarized across 10 key studies in Supplementary Table S4).

---

## 2. Study Sites, Datasets, and Multi-Sensor Harmonization

### 2.1 Multi-Campaign Datasets and Geographic Context

Three open geophysical and structural vibration archives support this investigation:

1. **Survey2015 Tromino Ambient Vibration Campaign (70 entries: 28 binary `.trc` waveforms + 21 `.txt` summaries + 21 `.bin` spectral curves):** Triaxial ambient velocity records (128 Hz sampling rate for 3-channel units; 256–512 Hz for four 8-channel surface-array files) acquired between 27 November and 4 December 2015 across Downtown 14F (raw Tromino text headers record `floor4`, `floor8`, `floor12`, and `floor14`, consistent with the 14-story two-tower *Downtown Apartments* complex in Dhapakhel, Lalitpur; the archival directory label `Downtown-building42floors` is an apparent mislabel—possibly reflecting ~42 m nominal height or a typo; Basement, Basement 2, 4F, 8F, 12F, 14F, and nearby free-field DTPalace/Point4), TimeCollege 7F (1F, 3F, 5F, 7F, and the same-day ground reference TC_Basement misplaced inside the MotherHood archive folder), Apeiron 2F (Outside, Basement, 2F), MotherHood (MotherCare1–4 ground/basement records), and valley free-field reference stations (BH2, Dillibazar, RatnaPark, NSET), accompanied by 159 WGS84 microtremor grid points.
2. **Survey2018 Long-Period (1 Hz) and Short-Period (4.5 Hz) DataCube Campaign (88 entries):** Ambient ground measurements sampled at 200 Hz between 13 and 20 November 2018 using 1 Hz (c0aas) and 4.5 Hz (c0844, c0845) geophones at Apeiron, Baluwatal, BH1, NSET, PS03, RATNA, and TRIBUVAN. The 88 files comprise 74 valid single-channel MiniSEED files (25 `pri0`, 25 `pri1`, 24 `pri2`), 4 raw packed DataCube files (3 `.AAS`, 1 `.844`), 9 converted ASCII (`cube2ascii`) exports duplicating the NSET MiniSEED streams, and 1 corrupt non-MiniSEED file (`TRIBUVAN c0aas181113105241.pri2`). Six duplicate MiniSEED files inside `BH1-borehole/test/` were also identified and excluded from unique station analysis. Co-located continuous overlaps between 1 Hz and 4.5 Hz geophones occur at RATNA (2,754.8 s) and NSET (237.8 s and 240.8 s).
3. **Report2015 Gorkha Mainshock Strong-Motion Records (5 entries):** Three-component 100 Hz acceleration histories (cm/s², 100.0 s duration, 10,000 samples, 06:11:25.95–06:13:05.95 UTC on 25 April 2015; Mitutoyo JEP-6A3-2 accelerometers) from the Department of Mines and Geology (DMG) / N-SHAKE network at bedrock reference station KTP (Kirtipur, 27.68216°N, 85.27259°E) and three basin stations: PTN (Patan, 27.68150°N, 85.31896°E), THM (Thimi, 27.68130°N, 85.37705°E), and TVU (Tribhuvan University, 27.68179°N, 85.28825°E), together with reference 5%-damped pseudo-spectral acceleration (PSA) curves in `spettriNepal_copy.xlsx` ($T = 0.0\text{–}4.0$ s, $\Delta T = 0.02$ s). Subsurface shear-wave velocity and stratigraphic profiles come from `mod-curvaBH2.txt` (RATNA/BH2, 120 m logged $V_s$ column), `SubsoilModel.dat` inversions at DTPalace, MotherHood, BH2, and NSET, and the SAFER/GEO-591 Kathmandu geotechnical database [16].

4. **2015 Gorkha-Sequence Aftershock Archive (Shigefuji et al. [31], 104 3C records / 18 events):** Eighteen aftershocks ($5.0 \le M \le 7.3$, including the 12 May 2015 $M_w$ 7.3 Dolakha and $M_w$ 6.3 events; 180.0 s duration at 100 Hz, identical Mitutoyo JEP-6A3-2 accelerometers, `data/external/shigefuji_2022/`) recorded at `KTP`, `PTN`, `THM`, and `TVU` (events 1–10) plus four additional valley stations `BKT`, `KPN`, `PPR`, and `RNB` (events 11–18). Combined with the $M_w$ 7.8 mainshock, this yields **19 earthquakes and 108 uniformly deconvolved 3C records (324 channels)** spanning weak linear rock motions (`KTP PGA_GM < 10 cm/s²`, $n = 11$) through moderate (`10–55 cm/s²`, $n = 6$), $M_w$ 7.3 Dolakha (`65.1 cm/s²`), and $M_w$ 7.8 Gorkha (`193.9 cm/s²`).

Figure 1(a) maps the geographically referenced strong-motion, borehole, free-field, and building stations over the Esri World Topographic basemap alongside the 159 Survey2015 microtremor grid points. TimeCollege 7F is plotted at its paired BH2 free-field coordinate, whereas Downtown 14F is noted in the caption because its binary headers omit embedded GPS coordinates.

### 2.2 Multi-Instrument Calibration and Signal Quality Control

All 163 archived entries were audited for sample-frame continuity, bit depth, duplicate exports, and UTC acquisition timestamps before spectral analysis (Table 1):

1. **Waveform Quality Screening and Timestamp Alignment:** Automated frame auditing retained 117 `OK` waveform entries plus 1 misplaced intact 3,600.0 s Tromino file (`GRILLA03`, labeled `TimeCollageBasement` inside the MotherHood folder), while flagging 1 truncated duplicate export of `GRILLA46` (1,037.33 s, 4-byte remainder; superseded by the intact 1,080.0 s `GRILLA46.trc` copy) and 1 corrupt non-MiniSEED stream (`TRIBUVAN pri2`). UTC acquisition headers on 4 December 2015 place `GRILLA03` (`TC_Basement`, 05:39:49–06:39:49 UTC, deep-basin $f_0 = 0.2607$ Hz) immediately prior to the sequential TimeCollege 7F floor recordings (`1p`: 07:04:36–07:22:36 UTC, `3p`: 07:26:45–07:44:45 UTC, `5p`: 07:46:12–08:02:12 UTC, `7p`: 08:03:28–08:19:28 UTC; the 9 December 14:38–14:43 timestamps in folder names reflect later Grilla software export times rather than field acquisition). Thus, TimeCollege floor-to-basement SSR uses a same-morning sequential reference, whereas `BH2_2015` (`GRILLA07`, 07:59:13–08:39:13 UTC) genuinely overlaps `TC_5p` (179.0 s) and `TC_7p` (960.0 s).
2. **16-Bit vs. 32-Bit Tromino Gain Harmonization:** In Survey2015, 21 three-channel velocity files (TEP-0201 and TRZ-0188) and 4 eight-channel array files are 16-bit, whereas 3 files (`DT_Basement`, `DT_basement2`, `TC_Basement`, instrument TE3-0133) store 32-bit velocity plus 16-bit accelerometer channels. Direct least-squares fitting of raw counts (`GRILLA31.trc`, 16-bit TEP-0201) against factory-exported velocity traces (`Tracemm_s`, NS/EW/Z.dat) yielded mean sensitivity $K = 3.089 \times 10^{-5}$ mm/s/count (3.073, 3.080, and $3.112 \times 10^{-5}$ for NS, EW, Z), natural frequency $f_0 = 3.192$ Hz, and damping $h = 1.067$, reproducing physical velocities at median Welch coherence $\gamma^2(1\text{–}30\ \mathrm{Hz}) = 0.9992$ (NS), 0.9993 (EW), and 0.9998 (Z) (Fig. 1b inset). Accounting for the $2^{16} = 65{,}536\times$ count divisor between 32-bit TE3-0133 (`DT_basement2`) and 16-bit TEP-0201 (Downtown 4F–14F), vertical floor-to-basement2 (Z-SSR) ratios at the structural fundamental ($f_1 \approx 0.98$ Hz) evaluate to 0.785 (4F), 0.795 (8F), 0.901 (12F), and 1.110 (14F)—confirming consistent physical velocity scaling across hardware generations.
3. **Subsurface Parameter Verification (`DTPalace` Density Sensitivity):** The archival `DTPalace/SubsoilModel.dat` inversion assigns Layer 2 (156–326 m, $V_s = 500$ m/s) an anomalously low bulk density of $\rho_2 = 0.4$ g/cm³ (400 kg/m³) and includes a zero-velocity bottom entry (Layer 4). Sections 3.4 and 4.3 evaluate both this raw archive density ($\rho_2 = 0.4$ g/cm³) and a geotechnically representative saturated alluvial density ($\rho_2 = 2.0$ g/cm³ [16]) to quantify the impedance-contrast effect on predicted surface motions.

**Table 1.** Instrumentation summary, hardware specifications, and audit outcomes across all 163 archived entries.

| Dataset / Campaign | Hardware & Units | Sampling ($f_s$) | Entries Audited | Calibration & Quality-Control Outcome |
|---|---|---|---|---|
| Survey2015 Buildings & Free-Field (Tromino) | TEP-0201 & TRZ-0188 (16-bit, 21 3C + 4 8C array); TE3-0133 (32-bit vel + 16-bit acc, 3 files); mm/s | 128 Hz (3C); 256–512 Hz (array) | 70 entries (28 `.trc`, 21 `.txt`, 21 `.bin`) | 26 `.trc` OK, 1 misplaced intact (`GRILLA03` = `TC_Basement`, 3,600 s), 1 truncated duplicate (`GRILLA46`, 1,037.3 s) excluded. 65,536x scaling verified (`GRILLA31` fit $\gamma^2 \ge 0.9992$; Z-SSR 0.785–1.110). |
| Survey2018 1 Hz & 4.5 Hz Geophones (DataCube) | c0aas (1 Hz geophone) & c0844/c0845 (4.5 Hz geophone); counts | 200 Hz | 88 entries (74 MiniSEED, 4 raw, 9 ASCII, 1 corrupt) | 87 OK (1 corrupt `TRIBUVAN pri2` and 6 `BH1/test` duplicates excluded). Co-located RATNA (2,754.8 s) and NSET (237.8–240.8 s) overlaps quantify 33.5–126.5x LF divergence (0.30–0.50 Hz). |
| Report2015 Gorkha Mainshock (DMG / N-SHAKE) | Mitutoyo JEP-6A3-2 ($f_0 = 3.0$ Hz, $h = 26.0$); cm/s² | 100 Hz | 5 entries (4 3C `.dat`, 100.0 s each + 1 `.xlsx`) | Raw PSA matches `spettriNepal_copy.xlsx` ($\mathrm{MAE} = 0.75\text{–}2.19$ cm/s²). Uniform Mitutoyo deconvolution applied to all 4 stations (e.g., KTP E PGA: $254.8 \to 246.8$ cm/s²). |

### 2.3 1 Hz vs. Short-Period (4.5 Hz) Sensor Bandwidth Characterization

Co-located 2018 DataCube deployments pairing 1 Hz (c0aas) and 4.5 Hz (c0844/c0845) geophones at RATNA (2,754.8 s) and NSET (240.8 s and 237.8 s) enable direct empirical verification of the second-order single-degree-of-freedom (SDOF) velocity transducer transfer function:

$$
H_{\mathrm{vel}}(f) = \frac{(f/f_n)^2}{(f/f_n)^2 - 1 - i \, 2 h_n (f/f_n)}
$$

Using the nominal manufacturer passband gain ratio (4x sensitivity scaling; $f_n = 1.0$ Hz, $h_n = 0.707$ for c0aas; $f_n = 4.5$ Hz, $h_n \in [0.56, 0.70]$ for c0844), the theoretical transfer magnitude $4|H_{1\,\mathrm{Hz}}(f)| / |H_{4.5\,\mathrm{Hz}}(f)|$ rises smoothly from ~3.8–4.1x at 10 Hz across the 5–20 Hz flat passband to 55.6–56.6x at 1.0 Hz and 80.3–80.4x at 0.35 Hz (Fig. 1b, shaded band). Empirical curves follow this theoretical roll-off: across all three co-located pairs (six horizontal/vertical curves, 108 frequency–component–pair samples; median 67x, IQR 50–100x—reported as a frequency/site spread, not a confidence interval), 0.30–0.50 Hz amplitude ratios span 33.5–126.5x (RATNA H: 99.8–104.1x, 104.0x at 0.35 Hz; RATNA Z: 33.5–50.1x; NSET 06:24 H/Z: 50.8–71.8x / 36.8–71.1x; NSET 06:02 H/Z: 42.7–71.9x / 67.1–126.5x). Across the 5–20 Hz passband, the four curves plotted in Fig. 1b yield medians of 4.23x (RATNA H), 5.51x (RATNA Z), 5.55x (NSET 06:24 H), and 5.52x (NSET 06:02 Z), while the unplotted NSET 06:02 H median reaches 7.24x.

Welch squared coherence on the long 2,754.8 s RATNA overlap (`nperseg = 8192`, 50% overlap, $K = 133$ segments, 95% null bound $\gamma^2_{95\%} = 0.0237$) defines the vertical detection limit across deep-basin frequencies (0.20–0.32 Hz). Horizontal ambient motion remains strongly coherent ($\gamma^2_H = 0.479$ at 0.25 Hz; 0.541 at 0.35 Hz), whereas vertical coherence falls to $\gamma^2_Z(0.25\ \mathrm{Hz}) = 0.0161$ (median 0.0818 over 0.20–0.32 Hz)—below the 95% significance threshold—where weak vertical ambient energy on the 4.5 Hz geophone enters the digitizer self-noise floor. Consequently, amplitude differences in 0.30–0.35 Hz HVSR peaks between 2015 (4.5 Hz) and 2018 (1 Hz) surveys (Section 4.2) stem from transducer roll-off rather than subsurface stiffness change.

[[FIGURE:Fig1]]

---

## 3. Methodology

### 3.1 Directional HVSR, Floor-to-Basement SSR, and Structural FDD

Three-component velocity time series ($x_{\mathrm{NS}}, x_{\mathrm{EW}}, x_{\mathrm{Z}}$) were detrended, segmented into 40 s Hanning windows (50% overlap), Fourier-transformed, and smoothed with the Konno–Ohmachi operator ($b = 40$) [18, 34]. Directional HVSR polarization at azimuth $\theta \in [0^\circ, 170^\circ]$ ($10^\circ$ steps) was evaluated on rotated projections $x_\theta(t) = x_{\mathrm{NS}}(t)\cos\theta + x_{\mathrm{EW}}(t)\sin\theta$ to compute polarization ratios (maximum divided by minimum directional HVSR). Structural floor-to-reference spectral ratios (SSR) and Frequency Domain Decomposition (FDD, Brincker et al. [19]) applied singular value decomposition (SVD) to the $2 \times 2$ horizontal Welch cross-spectral density matrix (`nperseg = 8192` at 128 Hz, $\Delta f = 0.0156$ Hz):

$$
\mathrm{SSR}(f) = \sqrt{\frac{P_{\mathrm{floor}}(f)}{P_{\mathrm{ref}}(f)}}, \qquad \mathbf{G}_{yy}(f) = \mathbf{U}(f)\,\mathbf{\Sigma}(f)\,\mathbf{U}^H(f)
$$

Reference records were `DT_basement2` for Downtown 14F, `TC_Basement` (`GRILLA03`) for TimeCollege 7F, and `AP15_Basement` for Apeiron 2F. Principal modal azimuths were extracted from the first left singular vector $\mathbf{u}_1(f_k)$, and close-mode coupling was diagnosed via the singular-value ratio $\sigma_1(f)/\sigma_2(f)$.

### 3.2 Damping Estimation: Periodogram HPB, ENBW Floor, EFDD, and SSI-COV

Because ambient damping estimates $\zeta_m$ are sensitive to finite-window leakage and mode coupling, three independent estimators were run in parallel:

1. **Windowed Periodogram Half-Power Bandwidth (HPB) and ENBW Floor:** Across stationary 40 s and 60 s Hann sub-windows ($n = 16\text{–}60$ per record), HPB computes $\zeta_{\mathrm{HPB}} = (f_U - f_L)/(2 f_m)$ summarized by median, interquartile range (IQR), and bootstrap 95% confidence intervals. Hann windowing imposes an equivalent noise bandwidth ($\mathrm{ENBW}_{\mathrm{Hann}} = 1.5 / L_w$), setting a theoretical minimum resolvable apparent damping floor:

$$
\zeta_{\mathrm{floor}}(f_m, L_w) = \frac{1.5}{2 f_m L_w}
$$

At $f_m \approx 0.98$ Hz (Downtown 14F), $L_w = 40$ s gives $\zeta_{\mathrm{floor}} = 1.91\%$ and $L_w = 60$ s gives $\zeta_{\mathrm{floor}} = 1.27\%$, imposing a hard lower bound on periodogram HPB damping resolution.

2. **Enhanced Frequency Domain Decomposition (EFDD, Brincker et al. [25]):** Around each structural peak on the first singular-value spectrum, an SDOF spectral bell is isolated via modal assurance similarity ($\mathrm{MAC} \ge 0.80$, search half-bandwidth 0.25 Hz) and inverse-Fourier transformed to its free-decay autocorrelation function $R(\tau)$. Linear regression of logarithmic extrema amplitudes versus lag $\tau$ yields modal frequency $f_{\mathrm{EFDD}}$ and damping $\zeta_{\mathrm{EFDD}}$ avoiding Hann-window broadening (fit quality tracked via $R^2$ over 17–56 extrema).
3. **Covariance-Driven Stochastic Subspace Identification (SSI-COV, Peeters and De Roeck [26]):** On zero-phase bandpass-filtered records (0.4–8.0 Hz, decimated by factor 4 to 32 Hz for Downtown 14F and TimeCollege 7F; 0.5–12.0 Hz, decimated by factor 3 to 42.7 Hz for Apeiron 2F), block-Hankel lagged covariance matrices ($i = 30$ lags) were decomposed across model orders $n = 4, 6, \dots, 24$. Physical poles were retained using strict stabilization criteria ($|\Delta f/f| < 1\%$, $|\Delta \zeta/\zeta| < 5\%$, $\mathrm{MAC} > 0.95$) and clustered within 2.5% frequency separation.

### 3.3 Coherence Significance Testing and Amplitude-Only Mode Shapes

For overlapping sensor pairs (`DT_Point4_FF`–`DT_floor4`, 1,080 s; `DT_basement2`–`DT_floor8`, 690 s; `DT_basement2`–`DT_floor14`, 616 s; `BH2_2015`–`TC_7p`, 960 s; `BH2_2015`–`TC_5p`, 179 s), magnitude-squared coherence $\gamma^2_{xy}(f)$ was tested against the Carter et al. [27] and Bendat and Piersol [28] 95% null-coherence bound:

$$
\gamma^2_{xy}(f) = \frac{|G_{xy}(f)|^2}{G_{xx}(f)\,G_{yy}(f)}, \qquad \gamma^2_{95\%} = 1 - 0.05^{1 / (K_{\mathrm{eff}} - 1)}
$$

where $K_{\mathrm{eff}} = K / [1 + 2(1 - 1/K) c_2^2]$ accounts for the 50% Hann-window overlap correlation ($c_2 \approx 0.167$ for Hann windows). Comparing `nperseg = 8192` (64 s segment, smaller $K$) with `nperseg = 2048` (16 s segment, larger $K$) exposes small-sample coherence inflation. Unsigned normalized mode-shape amplitudes $|\phi_m(z)| / |\phi_m(14\mathrm{F})|$ were computed from basement-referenced SSR peaks, while signed modal phases were withheld wherever $\gamma^2 \le \gamma^2_{95\%}$ or recordings were sequential.

### 3.4 1D Kelvin–Voigt Equivalent-Linear Site Response and Sensitivity Matrix

Vertical SH-wave propagation through horizontally layered damped viscoelastic soil over an elastic halfspace was solved iteratively in the frequency domain (`nfft = 16384`, $\Delta f = 0.0061$ Hz) using the complex shear modulus $G^*_m = G_m(1 + i 2 \xi_m)$ [29]. Strain-compatible modulus reduction ($G/G_{\max}$) and damping ($\xi$) followed the published Vucetic and Dobry (1991) [15] curves as digitized in the open-source `pyStrata` library ($\mathrm{PI} = 30$ for lacustrine clay: $G/G_{\max} = 0.53$, $\xi = 8.8\%$ at 0.1% strain; $\mathrm{PI} = 0$ for cohesionless sand layers: $G/G_{\max} = 0.26$, $\xi = 15.0\%$ at 0.1% strain), evaluated at effective strain $\gamma_{\mathrm{eff}} = 0.65\,\gamma_{\max}$ up to 20 iterations with convergence tolerance 0.5%.

All four Gorkha mainshock accelerograms (KTP, PTN, THM, TVU) were uniformly deconvolved for the overdamped moving-coil Mitutoyo JEP-6A3-2 accelerometer ($f_0 = 3.0$ Hz, $h = 26.0$, regularized with a cosine high-pass taper over 0.03–0.06 Hz) prior to exact piecewise-linear Nigam–Jennings [35] 5%-damped PSA computation ($T = 0.0\text{–}4.0$ s). Six primary soil profiles (`RATNA_BH2_120m`, `RATNA_BH2_Basin_340m`, `DTPalace_326m` with $\rho_2 = 2.0$ g/cm³, `DTPalace_1116m`, `MotherHood_49m`, `MotherHood_250m`, and `BH2_GRILLA07_82m`, plus `PI = 0` sand and raw `DTPalace` $\rho_2 = 0.4$ g/cm³ anomaly tests) and a controlled $3 \times 3$ **Basin Depth (120, 240, 340 m) × Bedrock $V_{s,\mathrm{rock}}$ (760, 1000, 1500 m/s)** sensitivity matrix were executed using corrected KTP N and E rock inputs. To prevent harmonic mode switching between shallow modes (~1.6 Hz) and deep fundamentals (0.2–0.5 Hz), the fundamental site period $T_{\mathrm{fund}}$ was tracked within $[0.50\,f_{\mathrm{qw,eq}},\,\min(1.50\,f_{\mathrm{qw,eq}},\,1.05\,f_{\mathrm{fund},0})]$ centered on the quarter-wavelength frequency $f_{\mathrm{qw}}$, separately from the global transfer-function peak $T_{\mathrm{dom}}$:

$$
f_{\mathrm{qw}} = \frac{1}{4 \sum_{i} h_i / V_{s,i}}, \qquad R_T = \frac{T_{\mathrm{bldg}}}{T_{\mathrm{site}}}
$$

### 3.5 Design Code Benchmarking and Resonance Compatibility Matrix

Unified Mitutoyo-corrected Gorkha PSA and 1D EQL surface spectra were compared against two elastic 5%-damped design spectra scaled to $Z = a_g = 0.35g$ (importance factor $I = 1.0$, $g = 980.665$ cm/s²):

- **NBC 105:2020 [5] (Soil Type D):** Corner periods $T_a = 0.50$ s, $T_c = 2.0$ s, $T_d = 5.0$ s, plateau factor $\alpha = 2.25$, and long-period shape factor $K = 0.8$, yielding an elastic plateau of 772.3 cm/s² ($0.50 \le T \le 2.0$ s) decaying as $\alpha [K + (1-K)(T_c/T)^2](T_c/T)^2$ to 305.1 cm/s² (3.0 s), 218.2 cm/s² (3.5 s), and 164.1 cm/s² (4.0 s). NBC 105:2020 classifies Soil Type D (*Very Soft Soil*) using soil strength/SPT criteria together with its **Table 4-4** list of designated Kathmandu Valley municipalities (Kathmandu, Lalitpur, Bhaktapur, Madhyapur Thimi, Kageshwori Manohara, and Tokha)—requiring site-specific analysis—whereas **Kirtipur (`TVU`, `KTP`) is not listed on Table 4-4**. For reference, the logged `RATNA_BH2` column in central Kathmandu also has $V_{s,30} = 166.9$ m/s.
- **EN 1998-1:2004 (Eurocode 8) Type 1 [6] (Soil Type D):** $S = 1.35$, $T_B = 0.20$ s, $T_C = 0.80$ s, $T_D = 2.0$ s, giving an elastic plateau of 1,158.4 cm/s² ($0.20 \le T \le 0.80$ s), decaying as $1/T$ for $0.80 \le T \le 2.0$ s and as $1/T^2$ beyond 2.0 s to 205.9 cm/s² (3.0 s), 151.3 cm/s² (3.5 s), and 115.8 cm/s² (4.0 s). Soil Type C and $a_g = 0.26g$ bounds are also tracked in the processed dataset.

The period-compatibility ratio $R_T = T_{\mathrm{bldg}}/T_{\mathrm{site}}$ was classified following Gallipoli et al. [21] and Mucciarelli et al. [22] as screening bands (not validated damage thresholds): $0.75 \le R_T \le 1.33$ as **Critical Resonance**, $0.60 \le R_T < 0.75$ (or $1.33 < R_T \le 1.50$) as **Moderate Proximity**, and values outside $[0.60, 1.50]$ as **Decoupled**. Because a single $M_w$ 7.8 record and a probabilistic design spectrum represent different hazard levels, code benchmarking also evaluates normalized spectral shape $S(T) = \mathrm{PSA}(T)/\mathrm{PSA}(1.0\ \mathrm{s})$ (removing overall amplitude at $T = 1.0$ s) and the model-discrepancy factor $B(T) = \mathrm{PSA}_{\mathrm{rec}}(T)/\mathrm{PSA}_{\mathrm{1D\,EQL}}(T)$ at exact 0.02 s grid points without interpolation. To quantify within-record variability separately by component (without pooling correlated orthogonal channels), 2,000 window-bootstrap resamples (seed `20261224`, 18 × 60 s Hann windows) were computed on the calibrated Downtown 12F `GRILLA31` NS and EW traces, and propagated into $R_T$ using both fixed $T_{\mathrm{site}}$ and an explicitly assumed 10% lognormal site-period spread ($\mathrm{CV} = 0.10$) under $+10/+15/+20\%$ shaking period-lengthening scenarios.

---

## 4. Results

### 4.1 Free-Field Basin Site Periods and Downtown 14F Modal Analysis

Across valley-wide free-field recordings (`site_hvsr_peaks.csv`), deep lacustrine basin fundamental peaks span 0.180–0.393 Hz (2.55–5.55 s): NSET 2018 c0aas at 0.1803 Hz (H/V = 9.85), RATNA 2018 at 0.245–0.255 Hz (H/V = 5.17–6.96), Downtown Basement/Basement 2 and TC_Basement at 0.250–0.261 Hz (H/V = 5.73–5.85), Dillibazar 2015 at 0.283 Hz (H/V = 2.83), Baluwatar 2018 at 0.277–0.320 Hz (H/V = 6.06–6.41), Apeiron 2018 c0aas at 0.313 Hz (H/V = 6.31), Apeiron 2015 Outside at 0.354 Hz (H/V = 2.95), and RatnaPark 2015 at 0.393 Hz (H/V = 2.75). Shallower alluvial impedance contrasts appear at BH2 2015 (0.655 Hz, H/V = 4.85), DT_Point4_FF (0.711 Hz, H/V = 2.40), MotherHood MH_4 (0.261 Hz basin peak; 1.162 Hz local peak), and NSET 2015 (0.502 Hz, H/V = 2.52).

Figure 2 presents stacked HVSR, floor-to-basement2 SSR, directional polarization roses, and unsigned mode-shape profiles for Downtown 14F. Upper floors (4F–14F) amplify a sharp structural peak at 0.947–0.966 Hz (HVSR = 9.99 at 4F to 18.10 at 14F), accompanied by a second harmonic in floor/B2 SSR at 3.375–3.406 Hz (FDD). At `DT_basement2`, blind single-peak picking in [0.6, 2.0] Hz selects a broad ambient plateau at 1.984 Hz, whereas FDD and narrowband local inspection isolate the true basement structural signature at 0.984 Hz (NS) and 1.016 Hz (EW).

Directional HVSR (Fig. 2b) and EFDD/SSI-COV (Table 3) resolve **closely spaced 2D coupled translational modes** at Downtown 14F:

- **Mode 1a (NS-dominant):** Azimuth 22.4–32.7° (FDD; 31.5–41.7° SSI-COV), peaking at 0.969–0.984 Hz (FDD), 0.977–0.989 Hz (EFDD), and 0.971–0.978 Hz (SSI-COV). Independent window bootstrapping on Downtown 12F `GRILLA31` (18 × 60 s Hann windows, 2,000 resamples) constrains the NS peak tightly at 0.986 Hz (95% CI: 0.980–0.999 Hz; $T_{\mathrm{bldg}} = 1.014$ s, 1.001–1.020 s), while the EW channel shifts slightly higher to 1.001 Hz (95% CI: 0.989–1.015 Hz) owing to coupling with Mode 1b.
- **Mode 1b (EW-dominant):** Appears as a distinct higher-frequency shoulder in floor/B2 SSR (1.078–1.109 Hz, Fig. 2a dotted `14F EW/B2`), resolving in EFDD at 1.090–1.100 Hz (azimuth 47.5–56.2°, $R^2 = 0.973\text{–}0.991$) and in SSI-COV at 1.029–1.050 Hz (azimuth 53.4–60.5°, 5–7 stable poles). Between these peaks, the singular-value separation ratio $\sigma_1/\sigma_2$ drops sharply at 1.00 Hz to 1.342 (4F), 1.195 (8F), 1.438 (12F), and 1.888 (14F), confirming modal beating across 0.90–1.15 Hz.

Empirical unsigned mode-shape amplitudes $|\phi_1(z)|$ (Fig. 2c, Table 2) increase monotonically with elevation (NS: 0.362, 0.737, 0.967, 1.000; EW: 0.480, 0.891, 0.927, 1.000), while Mode 2 ($f_2/f_1 = 3.375/0.9844 = 3.43$) exhibits a mid-height bulge (NS: 1.291 at 4F, 1.095 at 8F, 0.838 at 12F, normalized to 14F). Synchronous floor–reference coherence tests (`nperseg = 8192`, Table S1) remain below the 95% null threshold across all Downtown pairs: 0.004 (NS) / 0.124 (EW) at 4F (vs. `DT_Point4_FF`, 1,080 s), 0.009 / 0.084 at 8F (vs. B2, 690 s), and 0.048 / 0.075 at 14F (vs. B2, 616 s; collapsing to $\le 0.028$ at `nperseg = 2048` vs. $\gamma^2_{95\%} = 0.024\text{–}0.041$). Coherence drops to 0.004–0.009 on NS because the structural floors respond resonantly to distributed wind and internal ambient excitation while the ground/free-field references are dominated by uncorrelated local traffic and surface microtremors across spatial separation (reducing the shared-input cross-spectrum relative to incoherent noise). Signed modal phases are therefore withheld.

[[FIGURE:Fig2]]

**Table 2.** Structural modal frequencies, directional azimuths, floor/basement SSR amplitudes, and simultaneous coherence for Downtown 14F, TimeCollege 7F, and Apeiron 2F.

| Building | Floor | Mode 1 FDD $f_1$ [Hz] | $T_1$ [s] | Azimuth [deg] | NS / EW $f_1$ [Hz] | SSR vs. Ref (NS / EW) | Mode 2 $f_2$ [Hz] | $\lvert\phi_1(z)\rvert$ (NS / EW) | Overlap $\gamma^2$ (NS / EW)\* |
|---|---|---|---|---|---|---|---|---|---|
| Downtown 14F | 4F | 0.9844 | 1.0159 | 30.2 | 0.9844 / 1.0156 | 4.05 / 7.27 (vs B2) | 3.3750 | 0.362 / 0.480 | 0.004 / 0.124 (Point4) |
| Downtown 14F | 8F | 0.9688 | 1.0323 | 32.7 | 0.9688 / 0.9844 | 8.25 / 13.50 (vs B2) | 3.3750 | 0.737 / 0.891 | 0.009 / 0.084 (B2) |
| Downtown 14F | 12F | 0.9844 | 1.0159 | 28.9 | 0.9844 / 1.0000 | 10.83 / 14.04 (vs B2) | 3.4062 | 0.967 / 0.927 | Non-simultaneous |
| Downtown 14F | 14F | 0.9844 | 1.0159 | 22.4 | 0.9844 / 1.0156 | 11.20 / 15.16 (vs B2) | 3.3750 | 1.000 / 1.000 | 0.048 / 0.075 (B2) |
| TimeCollege 7F | 1p–7p | 1.4531 (EW) / 1.8750 (NS) | 0.6882 / 0.5333 | 85.6–86.9 (EW), 3.6 (NS) | 1.875–1.906 / 1.453 | 17.3–39.3 / 19.4–63.5 | 5.72–5.95 | Monotonic (1p–7p) | 0.074 / 0.028 (7p vs BH2)† |
| Apeiron 2F | 2F | 4.1719 | 0.2397 | 79.6 | 4.2500 / 4.1719 | 3.95 / 4.12 (vs Bsm) | 6.2812 | Upper 2F only | Non-simultaneous |

\*Evaluated at `nperseg = 8192` at the modal transfer peak frequencies (`downtown_mode_shapes.csv`); fixed-bin `coherence_bias_audit.csv` checks at both `8192` and `2048` appear in Table S1. †`TC_5p` vs. `BH2_2015` (179 s overlap) yields 0.6465 / 0.5498 at `nperseg = 8192` ($K = 4$, $K_{\mathrm{eff}} = 3.84 < \gamma^2_{95\%} = 0.6518$), collapsing to 0.1488 / 0.0009 at `nperseg = 2048` ($K_{\mathrm{eff}} = 19.94$). Note: TimeCollege `1p` FDD selects NS (1.8750 Hz); `3p–7p` select EW (1.4531 Hz).

### 4.2 TimeCollege 7F, Apeiron 2015–2018 Comparison, and Multi-Estimator Damping

In Fig. 3(a), TimeCollege 7F (1p–7p referenced to the same-morning `TC_Basement` record) shows cleanly separated orthogonal translational modes: a flexible **EW mode (azimuth 85.6–86.9°) at 1.453 Hz (0.688 s, 7p SSR = 63.5x)** and a stiffer **NS mode (azimuth 2.9–3.9°) at 1.875–1.922 Hz (0.520–0.533 s, 7p SSR = 39.3x)**, reflecting directional lateral stiffness asymmetry. At Apeiron 2F (Fig. 3b), upper-floor `AP15_2p` captures a structural mode at 4.172 Hz FDD (0.240 s; HVSR = 3.81 at 3.97 Hz vs. 1.1–1.7 at Basement). Meanwhile, free-field Outside measurements shift apparently from 0.354 Hz (H/V = 2.95, 2015 Tromino; fitted corner $f_0 = 3.192$ Hz, $h = 1.067$ on `TEP-0201` in Section 2.2) to 0.313 Hz (H/V = 6.31, 2018, 1 Hz c0aas DataCube). Because the empirical roll-off test in Section 2.3 used co-located DataCube 1 Hz and 4.5 Hz geophones rather than a co-located Tromino–c0aas pair, this 2015–2018 discrepancy is qualitatively consistent with higher-corner-frequency attenuation and cannot be attributed exclusively to the DataCube ratio without a direct Tromino test.

Figure 3(c) and Table 3 compare windowed HPB damping against the Hann ENBW resolution floor, EFDD, and SSI-COV:

1. **Downtown 14F (ENBW Floor vs. Coupled Modes):** At 40 s Hann windows, apparent HPB damping climbs to 1.97–2.22%; at 60 s, HPB medians (1.24–1.54%) rest directly on the theoretical ENBW floor (1.26–1.29%), while single-record `GRILLA31` bootstrap HPB spreads to 2.37% (95% CI: 1.52–3.59%) on NS and 3.16% (2.31–4.09%) on EW due to coupled-mode peak broadening—confirming HPB reflects estimator bias rather than modal damping. EFDD avoids Hann-window broadening to resolve low-amplitude Mode 1a damping of **0.785–1.255%** ($R^2 = 0.971\text{–}0.994$) and Mode 1b damping of **0.982–1.965%** ($R^2 = 0.973\text{–}0.991$), while SSI-COV separates Mode 1a (1.657–2.226%, 4–9 stable poles) from the more heavily damped Mode 1b cluster (3.258–4.225%, 5–7 poles).
2. **TimeCollege 7F and Apeiron 2F:** At TimeCollege 7F, 60 s HPB (0.747–1.335%) underestimates damping relative to both EFDD (1.538–2.204% EW; 1.790–4.317% NS) and SSI-COV (1.910–2.101% EW, 8–10 poles; 2.652–3.406% NS, 9–10 poles), which fall squarely within the 2–3% elastic RC range [19, 25, 26]. At Apeiron 2F, finite-segment discretization drives 60 s HPB down to 0.332%, whereas EFDD (0.983% at `nperseg = 8192`; 3.48% at `4096`) and SSI-COV (7.090%, 3 poles) reflect a broad 3.85–4.35 Hz soil-coupled dome ($\sigma_1/\sigma_2 = 2.05$).

[[FIGURE:Fig3]]

**Table 3.** Multi-estimator ambient structural damping comparison (40 s and 60 s HPB vs. Hann ENBW floor vs. EFDD and SSI-COV). Full per-floor metrics appear in Table S2.

| Building & Mode | 40 s HPB $\zeta$ [%] | 60 s HPB $\zeta$ [%] (IQR) | 60 s ENBW Floor [%] | EFDD $f$ [Hz] | EFDD $\zeta$ [%] ($R^2$) | SSI-COV $f$ [Hz] | SSI-COV $\zeta$ Med [%] (IQR; Poles) |
|---|---|---|---|---|---|---|---|
| Downtown 14F Mode 1a (NS-dom, 4F–14F) | 2.055–2.140 | 1.242–1.495 (1.18–1.78) | 1.263–1.286 | 0.977–0.989 | 0.785–1.255 (0.971–0.994) | 0.971–0.978 | 1.657–2.226 (1.64–2.27; 4–9) |
| Downtown 14F Mode 1b (EW-dom, 4F–14F) | 1.974–2.222 | 1.397–1.541 (1.25–1.94) | 1.263–1.286 | 1.090–1.100 | 0.982–1.965 (0.973–0.991) | 1.029–1.050 | 3.258–4.225 (2.54–4.26; 5–7) |
| TimeCollege 7F Mode 1 EW (1p–7p) | 1.348–1.637 | 0.963–1.335 (0.86–1.49) | 0.860 | 1.452–1.465 | 1.538–2.204 (0.964–0.996) | 1.457–1.467 | 1.910–2.101 (1.86–2.11; 8–10) |
| TimeCollege 7F Mode 1 NS (1p–7p) | 1.084–1.266 | 0.747–0.824 (0.66–1.12) | 0.656–0.667 | 1.899–1.923 | 1.790–4.317 (0.938–0.994) | 1.885–1.907 | 2.652–3.406 (2.56–3.43; 9–10) |
| Apeiron 2F Mode 1 (EW-dom, 2p) | 0.568 | 0.332 (0.29–0.41) | 0.299 | 4.205 | 0.983 (3.48% @ 4096; 0.872) | 4.144 | 7.090 (6.93–8.12; 3) |

### 4.3 1D Equivalent-Linear Site Response, Sensitivity Matrix, and Gorkha Code Exceedance

Table 4 documents the 1D soil column definitions, distinguishing measured borehole/`SubsoilModel.dat` layers from parametric deep-basin extensions. Under Mitutoyo-corrected KTP bedrock input (PGA = 152.3 N / 246.8 E cm/s², peak PSA at 0.26 s), nonlinear 1D EQL using published `pyStrata` Vucetic and Dobry (1991) curves ($\mathrm{PI} = 30$ clay) yields surface PGA of 78.8–196.1 cm/s² on 250–1,116 m columns and 221.1–274.2 cm/s² on shallow 49 m MotherHood. Peak shear strain in the soft upper clay (`0–23.8 m`, $V_{s0} = 147.5$ m/s) reaches $\gamma_{\max} = 0.385\%$ (120 m) and 0.367% (340 m, Fig. 4b1), reducing $G/G_{\max}$ to 0.271–0.384 (0.203 under N) and mobilizing 10.7–17.0% material damping. Fundamental site periods elongate consistently under Gorkha shaking:

- **MotherHood 49 m** ($V_{s,30} = 201.6$ m/s): 0.799 s $\to$ 0.993 s (N) / 1.122 s (E) (1.24–1.40x).
- **BH2 GRILLA07 82 m** ($V_{s,30} = 221.1$ m/s): 1.425 s $\to$ 1.998 s (N) / 2.023 s (E) (1.40–1.42x).
- **RATNA BH2 120 m** ($V_{s,30} = 166.9$ m/s): 1.343 s $\to$ 1.725 s (N) / 1.800 s (E) (1.28–1.34x).
- **RATNA BH2 Basin 340 m:** 2.308 s $\to$ 4.096 s (N) / 3.810 s (E) (1.65–1.78x).
- **DTPalace 326 m** ($\rho_2 = 2.0$ g/cm³): 2.874 s $\to$ 5.285 s (N) / 4.681 s (E) (1.63–1.84x). Assigning $\mathrm{PI} = 0$ sands throughout the 340 m column pushes strains to $\gamma_{\max} = 2.60\text{–}3.29\%$—exceeding the 1.0% curve limit (clamped at $G/G_{\max} = 0.03$, $\xi = 24.0\%$, reaching the 20-iteration cap without convergence) and shifting $T_{\mathrm{fund,eq}}$ to 4.312 s—yet even this extreme end-member (GM PSA 270.2 cm/s² at 3.0 s, 342.4 cm/s² at 4.0 s; +62.3% / +57.9% above $\mathrm{PI}=30$) remains 1.83x below observed TVU (3.0 s) and 1.58x below THM (4.0 s). Retaining the anomalous raw `DTPalace` archive density ($\rho_2 = 0.4$ g/cm³) concentrates 0.474% (E) – 0.546% (N) strain within 156–326 m (Fig. 4b1–b2), elongates $T_{\mathrm{fund,eq}}$ to 9.638 s, suppresses surface PGA to 24.3–26.5 cm/s², and collapses 1,116 m geometric-mean PSA by 4.40x at 3.0 s (150.6 $\to$ 34.2 cm/s²) and 4.25x at 4.0 s (180.3 $\to$ 42.4 cm/s²).

Across the controlled $3 \times 3$ `RATNA_BH2` sensitivity matrix (Table 5; full 18-run breakdown in Table S3), $\gamma_{\max}$ spans 0.164–0.426% (with $\mathrm{PI}=30$ clay), and 1D EQL PSA spans 212.9–351.0 cm/s² at 1.0 s and 112.7–187.7 cm/s² at 3.0 s—remaining well below observed 3.0 s TVU demand (Fig. 4a; note `PSA(4.0 s)` is evaluated on primary profiles rather than in Table 5). Uniformly Mitutoyo-corrected geometric-mean observed PSA (Table 6) reaches **541.6 cm/s² at 4.0 s at THM** (N = 553.7, E = 529.8; N peaks at 564.7 cm/s² at 3.92 s, while E is still rising at the 4.0 s grid edge), exceeding NBC 105:2020 Soil D (164.1 cm/s²) by **3.30x** and Eurocode 8 Type 1 Soil D (115.8 cm/s²) by **4.68x**. Similarly, TVU (495.7 cm/s² at 3.0 s; 438.8 cm/s² at 3.5 s) exceeds both codes by **1.62–2.90x** (exact TVU/NBC-D at 3.0 s = 1.625, rounded to 1.62x; TVU/EC8-D at 3.0 s = 2.41x), and PTN (284.5 cm/s² at 4.0 s) exceeds both codes by **1.73–2.46x**.

Separating spectral shape from event amplitude (Table 7, exact 0.02 s grid points with no interpolation), all three basin recordings lie **below** both codes at $T \le 2.0$ s (e.g., at 1.0 s: THM 0.39x, TVU 0.53x, PTN 0.38x of NBC-D), crossing NBC-D at 2.46 s (TVU), 3.18 s (THM), and 3.28 s (PTN), and EC8-D at 2.04 s, 2.90 s, and 2.94 s. Normalized to $T = 1.0$ s, $S(4.0\ \mathrm{s}) = \mathrm{PSA}(4.0)/\mathrm{PSA}(1.0)$ reaches **1.80** at THM versus **0.21** (NBC-D) and **0.125** (EC8-D)—an **8.5x** shape-only divergence relative to NBC-D (and **3.1x** at TVU at 3.0 s). Likewise, the $M_w$ 7.8 model-discrepancy factor $B(T) = \mathrm{PSA}_{\mathrm{rec}}/\mathrm{PSA}_{\mathrm{1D\,EQL}}$ (against `RATNA_BH2_Basin_340m` GM) is station- and period-specific: peaking at **2.98** (TVU, 3.0 s) and **2.50** (THM, 4.0 s), but only **1.42** at THM (3.0 s) and **1.31–1.39** at PTN (3.0–4.0 s). Importantly, because `RATNA_BH2` is a non-co-located column extended over 1,500 m/s bedrock—whereas Bijukchhen et al. [37] estimate ~325 m of sediment at TVU and ~440 m at THM over 3.2 km/s seismic bedrock—the $B(T)$ discrepancy combines **site-specific velocity-column mismatch**, KTP rock-input differences, and 2D/3D basin waves, and cannot be attributed solely to 2D/3D effects until station-specific velocity models are simulated.

[[FIGURE:Fig4]]

**Table 4.** Parameterized 1D soil column definitions and stratigraphic provenance (`soil_column_definitions.csv`).

| Profile | Layer Thicknesses $h_i$ [m] | $V_{s0}$ [m/s] | Density $\rho$ [kg/m³] | PI | Halfspace ($V_{s,r}, \rho_r$) | Stratigraphic Basis |
|---|---|---|---|---|---|---|
| RATNA_BH2_120m | 23.8, 87.2, 9.0 | 147.5, 337.2, 501.0 | 1750, 1900, 2050 | 30, 30, 0 | 760, 2300 | Logged (`mod-curvaBH2.txt`, 120 m) |
| RATNA_BH2_Basin_340m | 23.8, 87.2, 129.0, 100.0 | 147.5, 337.2, 501.0, 720.0 | 1750, 1900, 2050, 2150 | 30, 30, 0, 0 | 1500, 2500 | Logged 0–111 m + parametric extension |
| DTPalace_326m | 156.0, 170.0 | 280.0, 500.0 | 1800, 2000 | 30, 0 | 950, 2200 | `GRILLA92 SubsoilModel.dat` ($\rho_2 = 2.0$ g/cm³) |
| DTPalace_1116m | 156.0, 170.0, 790.0 | 280.0, 500.0, 950.0 | 1800, 2000 (400 nom.), 2100 (2000 nom.) | 30, 0, 0 | 1500, 2500 | `GRILLA92` full column + $\rho_2$ sensitivity |
| MotherHood_49m | 8.0, 41.0 | 140.0, 240.0 | 1800, 1900 | 30, 30 | 400, 2100 | `GRILLA05 SubsoilModel.dat` (49 m) |
| MotherHood_250m | 8.0, 41.0, 101.0, 100.0 | 140.0, 240.0, 400.0, 600.0 | 1800, 1900, 2100, 2150 | 30, 30, 0, 0 | 1200, 2400 | `GRILLA05` 0–49 m + parametric extension |
| BH2_GRILLA07_82m | 2.5, 79.5 | 155.0, 230.0 | 1600, 1900 | 30, 30 | 465, 2200 | `GRILLA07 SubsoilModel.dat` (82 m) |

**Table 5.** Controlled `RATNA_BH2` Depth × $V_{s,\mathrm{rock}}$ 1D EQL sensitivity matrix (KTP N/E inputs, $V_{s,\mathrm{rock}} \in \{760, 1000, 1500\}$ m/s; full matrix in Table S3).

| Basin Depth | $T_{\mathrm{fund},0}$ [s] | $T_{\mathrm{fund},\mathrm{eq}}$ [s] | Elongation ($T_{\mathrm{eq}}/T_0$) | Surface PGA [cm/s²] | $\gamma_{\max}$ [%] | $\mathrm{PSA}(1.0\ \mathrm{s})$ [cm/s²] | $\mathrm{PSA}(3.0\ \mathrm{s})$ [cm/s²] |
|---|---|---|---|---|---|---|---|
| 120 m | 1.343–1.377 | 1.725–1.841 | 1.284–1.341 | 168.6–265.1 | 0.217–0.426 | 257.4–351.0 | 112.7–182.4 |
| 240 m | 1.862–2.023 | 3.213–3.641 | 1.653–1.833 | 112.4–199.7 | 0.174–0.351 | 212.9–258.8 | 124.3–187.7 |
| 340 m | 1.928–2.308 | 3.486–4.096 | 1.651–1.932 | 103.7–196.1 | 0.164–0.367 | 213.7–274.4 | 121.5–175.8 |

**Table 6.** Uniformly Mitutoyo-corrected Gorkha observed 5%-damped geometric-mean PSA [cm/s²] and elastic code exceedance ratios ($Z = a_g = 0.35g$, Soil D).

| Station | $T = 1.0$ s | $T = 3.0$ s | $T = 3.5$ s | $T = 4.0$ s | Ratio vs. NBC-D (3 / 3.5 / 4 s) | Ratio vs. EC8-D (3.5 / 4 s) | PGA N / E [cm/s²] | Site / Wavefield |
|---|---|---|---|---|---|---|---|---|
| THM (Thimi) | 301.2 | 237.0 | 380.2 | **541.6** | 0.78 / 1.74 / **3.30x** | 2.51 / **4.68x** | 150.3 / 124.2 | Deep basin (2D/3D waves) |
| TVU (Tribhuvan Univ.) | 407.5 | **495.7** | **438.8** | 330.0 | **1.62\* / 2.01 / 2.01x** | **2.90 / 2.85x** | 193.1 / 242.2 | Deep basin surface waves |
| PTN (Patan) | 294.6 | 222.6 | 278.5 | 284.5 | 0.73 / 1.28 / **1.73x** | 1.84 / **2.46x** | 153.0 / 135.8 | Central basin terrace |
| KTP (Kirtipur) | 130.0 | 87.7 | 84.6 | 81.6 | 0.29 / 0.39 / 0.50x | 0.56 / 0.70x | 152.3 / 246.8 | Bedrock reference (peak 0.26 s) |

\*Exact processed TVU/NBC-D ratio at 3.0 s is `1.625` (`495.71 / 305.10 = 1.6247`, reported as `1.62x`); TVU/EC8-D at 3.0 s is `2.41x`.

**Table 7.** Exact-grid anchor comparison of recorded/code ratios, normalized spectral shape $S(T) = \mathrm{PSA}(T)/\mathrm{PSA}(1.0\ \mathrm{s})$, and model-discrepancy factor $B(T) = \mathrm{PSA}_{\mathrm{rec}}/\mathrm{PSA}_{\mathrm{1D\,EQL}}$ (geometric-mean horizontal, 5% damping, `RATNA_BH2_Basin_340m` reference; no interpolation).

| $T$ [s] | THM / NBC-D | TVU / NBC-D | PTN / NBC-D | THM / EC8-D | TVU / EC8-D | $S_{\mathrm{THM}}$ / $S_{\mathrm{TVU}}$ | $S_{\mathrm{NBC\text{-}D}}$ / $S_{\mathrm{EC8\text{-}D}}$ | $B_{\mathrm{THM}}$ | $B_{\mathrm{TVU}}$ | $B_{\mathrm{PTN}}$ |
|---|---|---|---|---|---|---|---|---|---|---|
| 1.0 | 0.39 | 0.53 | 0.38 | 0.33 | 0.44 | 1.00 / 1.00 | 1.00 / 1.00 | 1.13 | 1.52 | 1.10 |
| 1.5 | 0.38 | 0.70 | 0.42 | 0.48 | 0.88 | 0.98 / 1.33 | 1.00 / 0.67 | 1.25 | 2.30 | 1.36 |
| 2.0 | 0.34 | 0.57 | 0.27 | 0.57 | 0.96 | 0.88 / 1.09 | 1.00 / 0.50 | 1.59 | 2.67 | 1.27 |
| 2.5 | 0.41 | 1.04 | 0.45 | 0.63 | 1.61 | 0.62 / 1.17 | 0.59 / 0.32 | 1.15 | 2.92 | 1.26 |
| 3.0 | 0.78 | 1.62 | 0.73 | 1.15 | 2.41 | 0.79 / 1.22 | 0.40 / 0.22 | 1.42 | **2.98** | 1.34 |
| 3.5 | 1.74 | 2.01 | 1.28 | 2.51 | 2.90 | 1.26 / 1.08 | 0.28 / 0.16 | 1.90 | 2.19 | 1.39 |
| 4.0 | **3.30** | 2.01 | 1.73 | **4.68** | 2.85 | **1.80** / 0.81 | 0.21 / 0.125 | **2.50** | 1.52 | 1.31 |

### 4.4 Soil–Structure Resonance Compatibility Matrix ($R_T$)

Figure 5 and Table 8 synthesize all 17 period pairings (13 building–site ratios plus 4 site-only baselines). All audited 2–14F structures possess fundamental periods $T_{\mathrm{bldg}} \in [0.240, 1.016]$ s and remain **decoupled from the deep Kathmandu basin fundamental (2.82–4.00 s ambient; 3.95–4.98 s EQL-softened)**, with $R_T \in [0.075, 0.265]$. Under Monte Carlo propagation of the NS `GRILLA31` bootstrap ($T_{\mathrm{bldg}} = 1.014$ s, 95% CI 1.001–1.020 s), Downtown 14F vs. deep `DT_basement2` ($T_{\mathrm{site}} = 3.836$ s) stays decoupled even under an assumed 10% lognormal site-period spread ($R_T = 0.264$, 95% range 0.218–0.325; $P[0.75 \le R_T \le 1.33] = 0.0\%$). By contrast, Downtown 14F Mode 1 ($T_1 = 1.016$ s FDD) enters **Moderate Proximity ($R_T = 0.722$)** with the adjacent shallow free-field `DT_Point4_FF` peak (1.407 s): with $T_{\mathrm{site}}$ fixed, bootstrap $R_T = 0.721$ (95% CI 0.712–0.725; $P = 0.0\%$); under the assumed $\mathrm{CV} = 0.10$ site-period spread, $R_T = 0.720$ (0.587–0.877) with $P(0.75\text{–}1.33) = 34.7\%$, rising to **71.5% / 83.9% / 91.0%** if shaking lengthens $T_{\mathrm{bldg}}$ by +10% / +15% / +20%. TimeCollege 7F EW (0.688 s) aligns closely with the TVU E spectral peak (0.70 s), and Apeiron 2F (0.240 s) sits inside the bedrock constant-acceleration band (KTP peak 0.26 s). MotherHood (0.861 s local; 1.058 s 49 m EQL) and Baluwatar (3.126–3.191 s on both 4.5 Hz and 1 Hz geophones) reflect strictly free-field soil resonances.

[[FIGURE:Fig5]]

**Table 8.** Soil–structure resonance compatibility matrix ($R_T = T_{\mathrm{bldg}} / T_{\mathrm{site}}$).

| Building / Complex | Mode ($f_{\mathrm{bldg}}$, $T_{\mathrm{bldg}}$) | Paired Site Reference | $T_{\mathrm{site}}$ [s] | $R_T$ | Classification |
|---|---|---|---|---|---|
| Downtown 14F (Mode 1) | 0.9844 Hz (1.0158 s) | DT_Point4_FF (shallow HVSR) | 1.4067 | **0.722** | **Moderate Proximity** |
| Downtown 14F (Mode 1) | 0.9844 Hz (1.0158 s) | DT_Basement / DT_basement2 ($f_0$) | 3.9968 / 3.8358 | 0.254 / 0.265 | Decoupled |
| Downtown 14F (Mode 1) | 0.9844 Hz (1.0158 s) | DTPalace 326 m EQL | 4.9830 | 0.204 | Decoupled |
| Downtown 14F (Mode 2) | 3.3750 Hz (0.2963 s) | DT_Point4_FF (shallow HVSR) | 1.4067 | 0.211 | Decoupled |
| TimeCollege 7F (EW) | 1.4531 Hz (0.6882 s) | BH2_GRILLA07 / TC_Basement / EQL 340 m | 1.5267 / 3.8358 / 3.9530 | 0.451 / 0.179 / 0.174 | Decoupled |
| TimeCollege 7F (NS) | 1.8750 Hz (0.5333 s) | BH2_GRILLA07 / TC_Basement | 1.5267 / 3.8358 | 0.349 / 0.139 | Decoupled |
| Apeiron 2F (FDD) | 4.1719 Hz (0.2397 s) | AP15_Bsm / AP15_Out / AP18_c0aas | 1.1942 / 2.8217 / 3.1908 | 0.201 / 0.085 / 0.075 | Decoupled |
| MotherHood / Baluwatar | Site-only (no building mode) | MH_4 / MH_49m EQL / BALU c0aas / c0844 | 0.8607 / 1.0575 / 3.1908 / 3.1260 | — | Site-only |

### 4.5 Multi-Event Strong-Motion Validation: 19 Earthquakes, Field Nonlinearity, and Duration Stretching

Extending the mainshock benchmark with 18 uniformly deconvolved Gorkha-sequence aftershocks (Shigefuji et al. [31]; 108 3C records across 8 stations, Table 9, Fig. 6, and Supplementary Table S5) replaces single-event inference with direct empirical distributions of basin amplification (`SSR(T) = PSA_basin / PSA_KTP`), normalized spectral shape, soil nonlinearity, and significant duration ($D_{5\text{–}95}$):

1. **Field-Measured Soil Nonlinearity and Period Elongation:** Across weak-to-strong shaking (`KTP PGA_GM` from `< 10` to `193.9 cm/s²`), all three 19-event central/east basin stations (**TVU, PTN, and THM**) exhibit pronounced short-period deamplification and long-period peak shifting between weak/median and $M_w$ 7.8 shaking—directly confirming nonlinear soil softening in real earthquakes (Fig. 6a, c). Peak `SSR` at **TVU** ($n = 19$) shifts from **20.9x at 2.32 s** (19-event median) to **13.7x at 2.42 s** ($M_w$ 7.3) and **5.76x at 3.20 s** ($M_w$ 7.8; 1.38x elongation, −72% peak drop). At **PTN** ($n = 19$), peak `SSR` shifts from **14.3x at 3.02 s** to **7.80x at 3.00 s** (nearly flat at $M_w$ 7.3) and **3.52x at 3.86 s** (1.28x elongation, −75% drop). At **THM** ($n = 19$), peak `SSR` shifts from **13.0x at 3.30 s** to **11.3x at 3.58 s** and **6.64x at 4.00 s** (still rising at the 4.0 s grid edge; $\ge 1.21$x elongation, −49% drop). Across the 8-event stations, **BKT** elongates from 1.86 s (`14.4x`) to 2.92 s (`5.91x`, 1.57x) and **PPR** from 2.70 s (`12.5x`) to 3.28 s (`7.95x`, 1.21x), whereas eastern-azimuth weak records elevate 0.2 s ratios to **1.08–1.51** across BKT/PPR/RNB/KPN and peak `SSR` periods shift slightly shorter at **RNB** (3.20 → 2.90 s) and **KPN** (1.42 → 1.18 s). At $T = 0.2$ s, strong-to-weak `SSR` ratios (`Mw 7.8 / weak`, $n_{\mathrm{weak}} = 11$) fall to **0.288** at TVU (−71%), **0.379** at PTN (−62%), and **0.167** at THM (−83%), with $M_w$ 7.3 Dolakha falling cleanly in between (0.647–0.734).
2. **Magnitude Control on Code-Shape Exceedance:** Comparing 19-event median normalized shapes $S(T) = \mathrm{PSA}(T)/\mathrm{PSA}(1.0\ \mathrm{s})$ against NBC 105:2020 Soil D (Fig. 6b) reveals an important physical distinction: basin resonance is present in every event (`SSR` medians of **9.6–14.3x** at 3.0 s), yet small aftershocks ($M$ 5.0–6.7) lack sufficient long-period source energy to push $S(3\text{–}4\ \mathrm{s})$ above NBC-D at TVU (median 0.120 vs. 0.395) or THM (0.230 vs. 0.395). Only **PTN** exceeds NBC-D in median shape across all 19 events (**0.624**, 1.58x NBC-D / 2.81x EC8-D at 3.0 s). Thus, the 3–4 s code-shape exceedance observed in $M_w$ 7.8 Gorkha arises from the **coincidence of persistent basin amplification, nonlinear period shifting, and large-magnitude long-period source waves**.
3. **Trapped-Wave Duration Stretching ($D_{5\text{–}95}$, Primary Event Windows):** All 108 records were baseline-detrended, checked for pre-event SNR (all $\ge 10$; trailing-10 s noise $\le 10\%$ of peak), and windowed via 3C STA/LTA onset detection (capped at 100 s post-onset). Ten records exhibiting trailing secondary-aftershock bursts (> 4× quiet trough and > 10% of peak 5 s RMS) were automatically trimmed (e.g., `201504250656 mb 5.5` KTP dropped from 123.9 s to **23.3 s**; PTN from 100.5 s to **42.5 s**; `201504250855` KTP from 68.1 s to **12.8 s**). Reported multipliers are **medians of per-event ratios** $D_{5\text{–}95,\mathrm{station}}/D_{5\text{–}95,\mathrm{KTP}}$ with **paired event-block bootstrap 95% CIs** (10,000 shared-event draws across stations): **PTN** 54.0 s (**1.85x**, 1.47–2.20), **BKT** 44.4 s (**1.53x**, 1.06–1.71), **TVU** 41.2 s (**1.53x**, 1.31–1.68), and **THM** 39.2 s (**1.40x**, 1.26–1.54) exceed 1.0, whereas 8-event **PPR** 38.9 s (**1.17x**, 0.95–1.37), **RNB** 33.7 s (**1.12x**, 0.87–1.26), and margin **KPN** 33.1 s (**1.02x**, 0.89–1.10) include 1.0 (Fig. 6d). Window-length sensitivity (60/80/100/120 s vs. full 180 s; `event_window_d595_sensitivity.csv`) confirms monotonic stability (PTN: 1.44/1.67/1.85/1.99/2.01x; TVU: 1.25/1.40/1.53/1.55/1.57x; THM: 1.20/1.30/1.40/1.45/1.49x). One extreme 6.3x outlier originates from the local `201504250653` $m_b$ 5.0 event (trimmed KTP burst 2.47 s).

[[FIGURE:Fig6]]

**Table 9.** Multi-event (19 earthquakes, 108 3C records) basin amplification `SSR(T) = PSA/PSA_KTP`, empirical nonlinearity (`Mw 7.8 / weak` at 0.2 s), peak-period shift, and significant duration $D_{5\text{–}95}$ (`multievent_19eq_ssr_stats.csv`, `multievent_nonlinearity_summary.csv`).

| Station ($n$) | Median `SSR` 1.0 / 3.0 / 4.0 s ($\sigma_{\ln}$ @ 3 s) | Peak `SSR` (Med → $M_w$ 7.3 → $M_w$ 7.8) | Median $S(3.0\ \mathrm{s})$ vs. NBC-D | `SSR` Ratio 0.2 s ($M_w$ 7.3 / $M_w$ 7.8 vs. weak) | Median $D_{5\text{–}95}$ [s] (Per-Event Ratio; 95% CI)† |
|---|---|---|---|---|---|
| KTP (19, rock) | 1.00 / 1.00 / 1.00 (ref) | — | — | — | 28.2 (1.00x) |
| TVU (19) | 10.67 / 9.57 / 7.05 (0.288) | 20.9x @ 2.32 s → 13.7x @ 2.42 s → 5.76x @ 3.20 s | 0.120 (0.30x) | 0.734 / 0.288 | 41.2 (1.53x; 1.31–1.68) |
| PTN (19) | 3.14 / 14.25 / 7.77 (0.741) | 14.3x @ 3.02 s → 7.80x @ 3.00 s → 3.52x @ 3.86 s | **0.624 (1.58x)** | 0.660 / 0.379 | 54.0 (**1.85x**; 1.47–2.20) |
| THM (19) | 6.88 / 11.29 / 10.31 (0.768) | 13.0x @ 3.30 s → 11.3x @ 3.58 s → 6.64x @ 4.00 s | 0.230 (0.58x) | 0.647 / 0.167 | 39.2 (1.40x; 1.26–1.54) |
| BKT (8) | 8.66 / 9.48 / 5.77 (0.320) | 14.4x @ 1.86 s → 5.91x @ 2.92 s → — | 0.172 (0.44x) | 1.506\* (0.512 @ 3 s) / — | 44.4 (1.53x; 1.06–1.71) |
| PPR (8) | 5.40 / 11.05 / 6.89 (0.355) | 12.5x @ 2.70 s → 7.95x @ 3.28 s → — | 0.334 (0.84x) | 1.075\* (0.700 @ 3 s) / — | 38.9 (1.17x; 0.95–1.37) |
| RNB (8) | 5.74 / 8.37 / 8.50 (0.293) | 9.30x @ 3.20 s → 6.68x @ 2.90 s → — | 0.181 (0.46x) | 1.181\* (0.770 @ 3 s) / — | 33.7 (1.12x; 0.87–1.26) |
| KPN (8, margin) | 5.67 / 3.16 / 3.10 (0.182) | 6.70x @ 1.42 s → 5.90x @ 1.18 s → — | 0.090 (0.23x) | 1.407\* (0.675 @ 3 s) / — | 33.1 (1.02x; 0.89–1.10) |

\*BKT/PPR/RNB/KPN began recording on 12 May 2015 ($n = 8$, including $M_w$ 7.3 Dolakha; $n_{\mathrm{weak}} = 6$ eastern-azimuth aftershocks). †Primary-window (STA/LTA, 10 multi-event traces trimmed) medians of per-event $D_{5\text{–}95,\mathrm{station}}/D_{5\text{–}95,\mathrm{KTP}}$ ratios with **paired event-block bootstrap 95% CIs** (10,000 shared-event draws); `PPR`, `RNB`, and `KPN` include 1.0.

### 4.6 Field-vs-1D-EQL Validation (19 Events), $V_s \pm 20\%$ Sensitivity, and True Multi-Damping Spectra

To test 1D equivalent-linear modeling against field observations across the full shaking range and evaluate $V_s$ uncertainty alongside structural damping, we perform: (i) $V_s \times \{0.80, 1.00, 1.20\}$ scaling across `RATNA_BH2_120m`, `RATNA_BH2_Basin_340m`, and `DTPalace_326m` ($M_w$ 7.8 KTP N/E, 18 runs); (ii) 1D EQL on `RATNA_BH2_Basin_340m` driven by all **19 KTP rock earthquakes** (`nfft = 32768` so 180 s aftershocks do not wrap, 38 runs); and (iii) exact recomputed Nigam–Jennings [35] PSA at $\zeta = 2\%$, $5\%$, and $10\%$ for $M_w$ 7.8 and $M_w$ 7.3 (Fig. 7, Table 10, Table S6):

1. **$V_s \pm 20\%$ Fails to Close the Long-Period Gap:** Across all 18 scaled-$V_s$ runs using published Vucetic–Dobry curves (Fig. 7a, Table S6), fundamental period elongation spans 1.19–2.07x, while `PSA(3.0 s)` remains bounded within **102.4–193.6 cm/s²** (vs. observed TVU 495.7 cm/s², **2.6–4.8x** short) and `PSA(4.0 s)` within **91.4–224.9 cm/s²** (vs. observed THM 541.6 cm/s², **2.4–5.9x** short).
2. **1D EQL Over-Predicts Period Softening and Short-Period Damping:** Comparing predicted `RATNA_BH2_Basin_340m` nonlinearity directly against field observations (Fig. 7b–c) exposes a systematic equivalent-linear bias at high strain even with corrected curves. During $M_w$ 7.3 Dolakha (`KTP PGA = 65.1 cm/s²`), 1D EQL predicts **1.16x** elongation (`2.29 → 2.66 s`, $\gamma_{\max} = 0.088\%$, $\xi = 7.4\%$), versus observed peak shifts of 1.04x (TVU), 0.99x (PTN), and 1.08x (THM). During $M_w$ 7.8 Gorkha (`193.9 cm/s²`), 1D EQL predicts **1.71x** elongation (`2.31 → 3.95 s`, $\xi = 17.0\%$) versus observed **1.21–1.38x**, and suppresses `SSR(0.2 s)` to **0.097x** (−90%)—below observed **0.167–0.379x** (−62% to −83%). Uniform effective-strain damping (`0.65 γmax`) thus over-damps short periods and over-softens fundamental periods relative to real basin response.
3. **19-Event Model-Discrepancy Factor $B(T)$:** Across all 19 earthquakes (Fig. 7d, Table 10), median $B(T) = \mathrm{PSA}_{\mathrm{obs}}/\mathrm{PSA}_{\mathrm{1D\,EQL}}$ falls below unity at `0.2 s` (`0.50–0.59`) and climbs sharply to **3.33–4.11 at 3.0 s** (TVU: **3.33**, 95% bootstrap CI `3.02–3.58`, $\sigma_{\ln} = 0.225$; PTN: **4.11**, CI `2.66–6.81`, $\sigma_{\ln} = 0.703$; THM: **4.08**, CI `2.57–4.91`, $\sigma_{\ln} = 0.722$) and **2.75–3.90 at 4.0 s**. Because events come from one sequence and share stations, true epistemic uncertainty is likely wider than these bootstrap CIs. Notably, the single $M_w$ 7.8 mainshock gave *lower* $B(3.0\ \mathrm{s})$ at PTN (1.34) and THM (1.42) than the 19-event median (4.08–4.11), demonstrating why multi-event validation is required—though station-specific velocity models (Bijukchhen et al. [37]) remain needed to separate column error from 2D/3D wave effects.
4. **True Multi-Damping Exceedance ($\zeta = 2\% / 5\% / 10\%$):** Recomputing exact Nigam–Jennings spectra for $M_w$ 7.8 yields **THM (4.0 s)** = 797.5 cm/s² (**4.86x** NBC-D 5%) at 2%, 541.6 (**3.30x**) at 5%, and 348.5 (**2.12x**) at 10%—wider than the simplified Eurocode 8 $\eta$-factor approximation—and **TVU (3.0 s)** = 614.6 (**2.01x**) at 2%, 495.7 (**1.62x**) at 5%, and 374.6 (**1.23x**) at 10%. Even at 10% damping, both deep-basin stations exceed the 5%-damped NBC 105:2020 Soil D spectrum.

[[FIGURE:Fig7]]

**Table 10.** 19-event empirical model-discrepancy factor $B(T) = \mathrm{PSA}_{\mathrm{obs}} / \mathrm{PSA}_{\mathrm{1D\,EQL}}$ (`RATNA_BH2_Basin_340m`, `pyStrata` Vucetic–Dobry curves, `nfft = 32768`; 10,000-resample 95% bootstrap CIs on medians).

| Station ($n = 19$) | $T = 0.2$ s Med (16–84%) | $T = 1.0$ s Med (16–84%) | $T = 2.0$ s Med (16–84%) | $T = 3.0$ s Med [95% CI] ($\sigma_{\ln}$; $M_w$ 7.8) | $T = 3.5$ s Med (16–84%) | $T = 4.0$ s Med [95% CI] ($\sigma_{\ln}$; $M_w$ 7.8) |
|---|---|---|---|---|---|---|
| TVU | 0.59 (0.44–0.82) | 2.70 (1.80–2.95) | 4.71 (3.57–5.73) | **3.33** [3.02–3.58] (0.225; 2.98) | 2.74 (2.39–3.22) | **2.75** [2.37–2.98] (0.268; 1.52) |
| PTN | 0.50 (0.35–0.77) | 0.83 (0.67–1.01) | 2.27 (1.25–3.17) | **4.11** [2.66–6.81] (0.703; 1.34) | 3.32 (1.91–6.04) | **2.91** [2.26–3.84] (0.568; 1.31) |
| THM | 0.50 (0.27–0.75) | 1.64 (1.06–2.47) | 2.20 (1.55–2.75) | **4.08** [2.57–4.91] (0.722; 1.42) | **4.40** (2.43–8.33) | **3.90** [3.05–5.98] (0.621; 2.50) |

### 4.7 Compact Closed-Form HVSR-to-Amplification Correction Law (1,742 OpenAmp Sites) and Blind Kathmandu Transfer

Zhu, Pilz, and Cotton (2020) [36] previously introduced earthquake HVSR correction (`c-HVSR`) for site-specific amplification estimation using Japanese KiK-net vertical amplification clusters categorized by $f_{0v}$. Building directly on that concept, we calibrate a **compact, five-parameter closed-form alternative** for $c(f) = A_{\mathrm{GIT}}(f)/\mathrm{HVSR}(f)$ across the open **OpenAmp v1.0** strong-motion database (`1,742` K-NET/KiK-net stations, 33 log-spaced frequencies `0.16–19.06 Hz`, CC BY 4.0; Zhu et al. [32, 33])—requiring only $f_0$ rather than $k$-means vertical-amplification lookup tables (Fig. 8, Table 11, Supplementary Table S7). We evaluate both models with strict **Leave-One-Prefecture-Out (LOPO) spatial cross-validation**:

$$
\log_{10} c_{\mathrm{M1}}(f, f_0) = 0.2734 - 0.1633 x - 0.0721 x^2 - 0.0547 x^3 - 0.4231 \log_{10} f_0, \qquad \hat{A}(f) = c_{\mathrm{M1}}(f, f_0)\,\mathrm{HVSR}(f)
$$

where $x = \mathrm{clip}[\log_{10}(f/f_0), -1.5, 1.8]$ (`M1`: 47,520 site–frequency pairs, 1,440 sites, 67 prefectures; Figshare `29649008` currently serves `v1.0`, modified 2026-02-04, which already contains `hv_std` and `kappa_0_ave`). Adding $I_{\mathrm{1D3D}}$ and $c_s$ (**`M2`**, 44,748 pairs, 1,356 sites, 63 prefectures) gives $\log_{10} c_{\mathrm{M2}} = 0.1469 - 0.0837x - 0.0625x^2 - 0.0571x^3 - 0.3675\log_{10} f_0 + 0.3028 I_{\mathrm{1D3D}} - 0.0722\log_{10} c_s - 0.1705 x I_{\mathrm{1D3D}}$; further adding `hv_std` and `kappa_0_ave` (**`M3`**, 39,171 pairs, 1,187 sites, 61 prefectures) raises LOPO $R^2(\log_{10} A)$ to **0.5694** (deep-basin RMSE −38.6%). Key transferable findings:

1. **Quantified Breakdown of "HVSR ≈ Amplification" (Fig. 8a–b):** Globally, `c(f)` stays near 1.0–1.3 only at stiff sites ($f_0 > 2.0$ Hz, $n = 996$) or 1D-like sites ($I_{\mathrm{1D3D}} \le 0.30$), but rises to **2.0–3.7x** at deep-basin sites ($f_0 \le 0.50$ Hz, $n = 96$) and **2.0–2.3x** at 2D/3D-like sites ($I_{\mathrm{1D3D}} \ge 0.50$). Under 67-prefecture LOPO spatial CV, **`M1`** raises $\log_{10} A$ $R^2$ from **0.2966** (raw HVSR) to **0.5322** (**0.5537** `M2`; **0.5694** `M3`), cuts deep-basin RMSE by **35.8%** (`0.4227 → 0.2715`; **38.6%** `M3`), and collapses deep-basin log₁₀ bias from **`-0.270`** to **`-0.044`**. Full-site-cluster bootstrap (`B = 400` complete 33-frequency site resamples) confirms tight `M1` coefficients (`b0 = 0.2734 [0.2615–0.2860]`, `b4 = -0.4231 [-0.4396 to -0.4046]`).
2. **Blind Zero-Tuning Transfer, Paired Bootstrap & Conformal 95% PIs (Fig. 8c–d, Table 11):** Evaluating Kathmandu's Konno–Ohmachi (`b = 40`) [34] smoothed `FAS_basin / FAS_KTP` and earthquake `HVSR` on **clean primary event windows** (STA/LTA, secondary-event cut, linear detrend, **5% Tukey cosine taper**), **`M1`—zero Nepal tuning—improves all 7 Kathmandu stations**. Across `0.2–10 Hz`, RMSE drops **35.2–52.6%** on weak linear events ($n = 6\text{–}11$) and **35.7–54.7%** across all 19/8 events. Using a **paired event-block bootstrap** (5,000 shared-event draws across all stations simultaneously) **with simultaneous OpenAmp site-cluster coefficient refit propagation**, `M1` achieves **44.0% [95% CI: 38.6–47.8%]** across the 7 stations (6 shared Dolakha weak events) and **46.4% [43.7–49.0%]** across the 3 core stations (11 shared weak events)—dramatically beating a single Japan-wide constant (**11.2–12.5%**) and frequency-wise Japan mean (**20.7–24.7%**). **Split-prefecture conformal 95% prediction intervals** calibrated purely on held-out Japanese LOPO residuals (`±0.492 dex` all sites; `±0.530 dex` deep basin) attain **95.0% mean pointwise coverage** (`88.5–100%` across the 7 sites; **97.3%** using the deep-basin quantile) blindly in Kathmandu without seeing any Nepal data. Direct benchmarking against `c-HVSR` (Zhu et al. [36]) and New Zealand GIT remains future work.

[[FIGURE:Fig8]]

**Table 11.** Blind zero-tuning transfer of Japan-calibrated `M1` law (`OpenAmp v1.0`, primary event window + 5% Tukey taper) versus simple Japan baselines and conformal 95% PI coverage (`0.2–10.0 Hz`).

| Station | Regime ($n$) | $f_{0,\mathrm{eq}}$ [Hz] | $c_{\mathrm{obs}}$ / $c_{\mathrm{M1}}$ @ 0.33 Hz | RMSE Raw → `M1` | RMSE Red. (`M1` / Const. / Freq-Mean) | Bias Raw → `M1` [log₁₀] | Conformal 95% Cov. (All / Deep) |
|---|---|---|---|---|---|---|---|
| TVU | Weak linear (11) | 0.39 | 1.08 / 2.87 | 0.530 → 0.344 | **−35.2%** / −10.1% / −20.2% | −0.386 → −0.099 | 88.5% / 100.0% |
| PTN | Weak linear (11) | 0.39 | 9.19 / 2.87 | 0.520 → 0.247 | **−52.6%** / −11.1% / −24.6% | −0.405 → −0.118 | 92.3% / 96.2% |
| THM | Weak linear (11) | 0.25 | 7.40 / 3.22 | 0.559 → 0.267 | **−52.1%** / −10.7% / −23.2% | −0.449 → −0.151 | 96.2% / 96.2% |
| BKT | Weak linear (6) | 0.33 | 2.47 / 3.00 | 0.542 → 0.320 | **−41.0%** / −11.3% / −20.2% | −0.443 → −0.150 | 88.5% / 88.5% |
| PPR | Weak linear (6) | 0.33 | 4.92 / 3.00 | 0.484 → 0.248 | **−48.7%** / −12.9% / −23.6% | −0.403 → −0.110 | 100.0% / 100.0% |
| RNB | Weak linear (6) | 0.33 | 2.64 / 3.00 | 0.509 → 0.249 | **−51.0%** / −12.4% / −25.3% | −0.429 → −0.136 | 100.0% / 100.0% |
| KPN | Weak linear (6) | 0.70 | 1.03 / 2.44 | 0.355 → 0.222 | **−37.6%** / −17.5% / −27.1% | −0.300 → −0.046 | 100.0% / 100.0% |
| **All 19/8 events** | Range (7 sites) | 0.25–0.70 | 1.00–7.08 / 2.44–3.22 | 0.348–0.525 → 0.223–0.320 | **−35.7% to −54.7%** | −0.288…−0.427 → −0.034…−0.134 | Mean **95.0% / 97.3%** |

*Note:* Paired event-block + OpenAmp site-cluster refit 95% CIs (shared weak events): 7 stations (`n = 6` common) **`M1` 44.0% [38.6–47.8%]** vs. single Japan constant `c = 1.195` **[11.2–12.5%]** and frequency-wise Japan mean **[20.7–24.7%]**; 3 core stations (`n = 11` common) **`M1` 46.4% [43.7–49.0%]**. Long-period-only (`0.21–0.52 Hz`) RMSE improves at PTN (`0.695 → 0.314`), THM (`0.691 → 0.324`), BKT (`0.469 → 0.285`), PPR (`0.517 → 0.226`), and RNB (`0.476 → 0.217`), rises slightly at TVU (`0.382 → 0.402`), and rises at basin-margin KPN (`0.171 → 0.274`).

### 4.8 Station-Specific 1D Verification (`Bijukchhen et al., 2017`): Bedrock Impedance vs. EQL Over-Damping

To test whether the 3–4x long-period gap in Sections 4.3 and 4.6 stems from using the non-co-located `RATNA_BH2_Basin_340m` proxy ($V_{s,r} = 1{,}500$ m/s), we extracted the exact vector-plotted 1D velocity models from Figure 8 of Bijukchhen et al. (2017) [37] (CC BY 4.0 HUSCAP archive) for **TVU** (325 m: 20/60/75/30/120/20 m at $V_s = 200/300/350/400/500/700$ m/s), **PTN** (350 m: 20/130/30/150/20 m at $200/300/400/500/700$ m/s), and **THM** (460 m: 20/210/30/180/20 m at $200/300/400/500/700$ m/s) over **3,200 m/s seismic bedrock** (standard Kathmandu densities `1800–2600 kg/m³`; full layer table in Table S8). All 19 events (N and E components; 114 EQL runs, `nfft = 32768`, `pyStrata` Vucetic–Dobry curves) were simulated alongside Bijukchhen et al.'s linear viscoelastic baseline ($Q = 0.1 V_s$, i.e., $\xi = 5/V_s$; Fig. 9, Table 12):

1. **1D Linear Bedrock Resonance Matches $M_w$ 7.8 THM & PTN, Not TVU:** With the true 3.2 km/s bedrock contrast, 1D **linear** modeling reproduces $M_w$ 7.8 Gorkha **THM** (`4.0 s`: **507.9** vs. observed **541.6 cm/s²**, `Obs/Lin = 1.07x`; `3.5 s`: 0.90x; `3.0 s`: 0.87x) and **PTN** (`4.0 s`: **247.4** vs. **284.5**, `1.15x`; `3.5 s`: 0.92x; `3.0 s`: 0.69x) remarkably closely (Fig. 9b). At **TVU**, however, observed 3.0–4.0 s PSA (**495.7 / 438.8 / 330.0 cm/s²**) still exceeds 1D linear prediction (**290.7 / 243.3 / 197.4**) by **1.67–1.80x**, pointing to basin-edge or trapped surface-wave amplification beyond 1D vertical SH propagation.
2. **Station-Specific 1D EQL Strongly Over-Softens and Over-Damps:** On the exact same station profiles, standard equivalent-linear modeling ($0.65 \gamma_{\max}$) drives $T_{\mathrm{fund}}$ from `2.78 → 5.21 s` (TVU, **1.88x**), `3.03 → 5.66 s` (PTN, **1.86x**), and `4.20 → 7.46 s` (THM, **1.78x**)—far exceeding observed $M_w$ 7.8 peak shifts (**1.21–1.38x**, Fig. 9d)—and mobilizes **19.8–21.1% damping** ($G/G_{\max} = 0.093\text{–}0.125$). Consequently, 1D EQL collapses $M_w$ 7.8 THM `4.0 s` PSA from `507.9` (linear) to **`130.9 cm/s²`** (`Obs/EQL = 4.14x`), and TVU `3.0 s` from `290.7` to **`141.0 cm/s²`** (`3.52x`).
3. **Updated 19-Event Model Discrepancy ($B_{\mathrm{bij}}$ vs. $B_{\mathrm{RATNA}}$):** Replacing `RATNA_340m` with station-specific columns reduces median $B(3.0\ \mathrm{s})$ at **TVU** (`3.33 → 2.15`) and **PTN** (`4.11 → 3.17`, cutting $\sigma_{\ln}$ from `0.703 → 0.518`) and $B(4.0\ \mathrm{s})$ at **THM** (`3.90 → 2.55`, $\sigma_{\ln}$ `0.621 → 0.437`), confirming that ~23–35% of the `RATNA`-referenced discrepancy came from column mismatch. Yet across all 19 events, **$B_{\mathrm{bij}}(3.0\ \mathrm{s})$ remains 2.15–4.61** (and `2.65–5.56` at 2.0 s; Fig. 9c, Table 12). Thus, the gap against 1D EQL reflects a **combined failure of uniform equivalent-linear over-damping at strong shaking and unmodeled 2D/3D basin waves (especially at TVU)**, rather than column mismatch alone.

[[FIGURE:Fig9]]

**Table 12.** Station-specific 1D verification using Bijukchhen et al. (2017) [37] profiles (`Vs_rock = 3,200 m/s`, `pyStrata` Vucetic–Dobry curves; 19 events = 114 EQL runs).

| Station | Depth [m] | $M_w$ 7.8 $T_0 \to T_{\mathrm{eq}}$ (Elong.) | $M_w$ 7.8 Obs / Linear ($Q = 0.1 V_s$) / EQL [cm/s²] | 19-Event $B_{\mathrm{bij}}(3.0\ \mathrm{s})$ [95% CI] (vs. `RATNA`) | 19-Event $B_{\mathrm{bij}}(4.0\ \mathrm{s})$ [95% CI] (vs. `RATNA`) |
|---|---|---|---|---|---|
| TVU | 325 | 2.78 → 5.21 s (1.88x) | 3.0 s: **495.7** / 290.7 (1.71x) / 141.0 (3.52x) | **2.15** [1.99–2.57] (3.33) | **2.12** [1.75–2.43] (2.75) |
| PTN | 350 | 3.03 → 5.66 s (1.86x) | 4.0 s: **284.5** / 247.4 (1.15x) / 180.3 (1.58x) | **3.17** [2.44–3.72] (4.11) | **2.30** [1.94–2.68] (2.91) |
| THM | 460 | 4.20 → 7.46 s (1.78x) | 4.0 s: **541.6** / 507.9 (1.07x) / 130.9 (4.14x) | **4.61** [3.53–5.46] (4.08) | **2.55** [2.44–3.03] (3.90) |

---

## 5. Discussion

### 5.1 Mode Coupling, Frequency Ratios, and Damping Estimator Bias

Cross-validating FDD, EFDD, and SSI-COV exposes two key dynamic behaviors in Kathmandu RC frames. First, Downtown 14F displays tightly coupled translational splitting between Mode 1a (0.98 Hz, 22–33° NS-dominant) and Mode 1b (1.09–1.10 Hz EFDD, 1.03–1.05 Hz SSI-COV, 47–60° EW-dominant), causing singular-value beating ($\sigma_1/\sigma_2 = 1.20\text{–}1.89$ at 1.00 Hz) comparable to the 18-story Kathmandu tower reported by Yu et al. [9]. The ~25–30° angular separation—rather than an exact 90° orthogonal pair—reflects directional plan asymmetry, eccentric lateral stiffness, or possible translational–torsional coupling between the primary axes of the building, which cannot be uniquely separated without structural drawings and synchronous corner sensors. Its harmonic ratio $f_2/f_1 = 3.43$ sits just above an ideal uniform shear beam ($f_2/f_1 = 3.0$) and well below a flexural cantilever (6.27, Chopra [30]), indicating shear-dominated frame response stiffened by masonry infill panels with modest flexural/rocking compliance (consistent with Gautam [10]).

Second, estimator choice strongly shifts apparent damping across frequency bands. Near 1 Hz, 60 s Hann periodogram HPB hits its theoretical ENBW floor (1.26–1.29%), whereas EFDD isolates true low-amplitude Mode 1a damping (0.79–1.26%) and SSI-COV cleanly separates the two coupled modes (1.66–2.23% vs. 3.26–4.23%). At TimeCollege 7F (1.45–1.92 Hz), finite-segment peak discretization causes 60 s HPB (0.75–1.34%) to systematically underpredict damping relative to EFDD (1.54–4.32%) and SSI-COV (1.91–3.41%). Operational modal monitoring campaigns should therefore report $\zeta_{\mathrm{floor}}(f_m, L_w)$ and verify HPB estimates against correlation-decay or subspace methods before attributing damping shifts to structural damage.

### 5.2 Seismic Design Implications: Shallow Contrasts vs. Deep 2D/3D Basin Waves

Figure 5(a) reveals a clear hazard bifurcation for Kathmandu engineering practice. Low- to mid-rise RC frames (2–14 stories, 0.24–1.02 s) are governed by shallow soft-clay contrasts (0–50 m, $V_{s,30} = 167\text{–}221$ m/s) and short-to-intermediate strong-motion demand (0.26–1.41 s) rather than the ~0.25 Hz deep basin mode. For Downtown 14F, Moderate Proximity ($R_T = 0.722$) could shift toward $R_T \to 1.0$ during strong shaking through combined flexural cracking and foundation-impedance period lengthening ($\tilde{T}/T$, Gazetas [23]).

For tall or long-period structures ($T > 2.0$ s; 25+ stories, long-span bridges, base-isolated facilities), the hazard shifts sharply. Mitutoyo-corrected THM (541.6 cm/s² at 4.0 s) and TVU (495.7 cm/s² at 3.0 s) lie below NBC 105:2020 and EN 1998-1 Type 1 Soil D at $T \le 2.0$ s but exceed them at 3.0–4.0 s by 1.62–4.68x (Table 6). Because a single $M_w$ 7.8 event cannot establish design-level return-period exceedance, the defensible finding is a **long-period spectral-shape mismatch** ($S_{\mathrm{THM}}(4.0\ \mathrm{s}) = 1.80$ vs. $0.21$ NBC-D and $0.125$ EC8-D; Table 7), consistent with trapped basin surface waves absent from 1D decay branches [2, 3]. Under NBC 105:2020 Table 4-4, central/east valley municipalities (Kathmandu, Lalitpur, Bhaktapur, Madhyapur Thimi) fall under Soil Type D (*Very Soft Soil*), whereas Kirtipur (`TVU`, `KTP`) is not listed. Because our `RATNA_BH2` 1D model is non-co-located—and published 1D profiles at TVU (~325 m) and THM (~440 m) over 3.2 km/s bedrock exist in Bijukchhen et al. [37]—long-period discrepancy factors $B(T)$ up to 2.50 (THM, 4.0 s) and 2.98 (TVU, 3.0 s) for $M_w$ 7.8 (19-event medians 3.33–4.11 at 3.0 s) motivate station-specific 1D and 2D/3D basin-wave simulations before attributing the full gap to 2D/3D effects.

---

## 6. Limitations and Future Work

1. **Sequential Floor Deployments and Low Ambient Coherence:** Only three Downtown floor–reference pairs overlapped synchronously (all yielding $\gamma^2 \le 0.124$), whereas Downtown 12F, TimeCollege vs. `TC_Basement` (25 min gap), and Apeiron 2F vs. Basement were recorded sequentially. Resolving signed 3D translational/torsional mode shapes requires $\ge 45\text{–}60$ min GPS-synchronized multi-floor arrays with a stationary upper-floor reference.
2. **Structural and Foundation Drawings:** Without architectural/structural drawings or foundation embedment depths, analytical SSI period lengthening ($\tilde{T}/T$, Gazetas [23]) and calibrated finite-element updating were omitted rather than assuming unverified dimensions.
3. **1D Vertical SH-Wave Idealization:** Although the 120 m `RATNA_BH2`, 82 m `BH2_GRILLA07`, and 49 m `MotherHood` profiles reflect logged/inverted models, the 250 m and 340 m extensions are parametric sensitivity bounds. Fully nonlinear effective-stress time-domain analyses (Phillips and Hashash [24]) and 2D/3D wavefield simulations remain necessary to reproduce 3–4 s basin surface waves.
4. **Metadata, Building Height, and Multi-Epoch Repeatability:** Downtown 14F and TimeCollege 7F binary headers omit embedded GPS coordinates (TimeCollege paired to BH2). Downtown Tromino headers list `floor4`, `floor8`, `floor12`, and `floor14`—matching the 14-story *Downtown Apartments* complex in Dhapakhel, Lalitpur—while the archival directory reads `Downtown-building42floors` (an apparent mislabel, possibly ~42 m nominal height or typo). Apeiron 2015–2018 repeatability compares a Tromino (fitted $f_0 = 3.192$ Hz) against a 1 Hz DataCube geophone without a co-located cross-check.
5. **Residual Model and Data Limits:** Station-specific 1D verification using Bijukchhen et al. [37] velocity profiles is now completed (Section 4.8), though layer densities (`1800–2600 kg/m³`) and PI assignments (`30` for $V_s \le 350$ m/s; `0` deeper) are assumed because Bijukchhen et al. do not tabulate density. Scaling `RATNA_BH2` $V_{s,30}$ (166.9 m/s) by $+20\%$ yields 200.3 m/s. Events share a single earthquake sequence, so true uncertainty exceeds the reported bootstrap CIs; THM E spectra remain truncated while rising at 4.0 s; independent testing at CESMD station `KATNP` and against the `c-HVSR` benchmark dataset of Zhu et al. [36] remains future work.

---

## 7. Conclusions

Using deterministic physics-based signal processing and 1D equivalent-linear site-response modeling on 2015–2018 NSET–OGS and 2015 Gorkha accelerometric records, this study concludes:

1. **Sensor Bandwidth and Calibration Control Long-Period Interpretation:** Auditing 163 entries separated 16-bit (TEP-0201, TRZ-0188) and 32-bit (TE3-0133) Tromino records (65,536x scaling verified via `GRILLA31` $\gamma^2 \ge 0.9992$ and Z-SSR 0.785–1.110), exposed the anomalous `DTPalace` $\rho_2 = 0.4$ g/cm³ layer density, and demonstrated via co-located 2018 DataCube overlaps (33.5–126.5x LF ratio at 0.30–0.50 Hz; RATNA $\gamma^2_Z = 0.016 < 0.024$ at 0.25 Hz) that 1 Hz geophones are essential to resolve deep Kathmandu basin $f_0$ peaks without vertical self-noise attenuation.
2. **Multi-Estimator OMA and Damping Reconciliation:** Joint FDD, EFDD, and SSI-COV separated coupled Downtown 14F modes (Mode 1a: 0.98 Hz, $\zeta_{\mathrm{EFDD}} = 0.79\text{–}1.26\%$, $\zeta_{\mathrm{SSI}} = 1.66\text{–}2.23\%$; Mode 1b: 1.09–1.10 Hz EFDD / 1.03–1.05 Hz SSI-COV, $\zeta_{\mathrm{EFDD}} = 0.98\text{–}1.97\%$, $\zeta_{\mathrm{SSI}} = 3.26\text{–}4.23\%$; $f_2/f_1 = 3.43$), TimeCollege 7F orthogonal modes (1.45 Hz EW, 1.88–1.92 Hz NS; $\zeta_{\mathrm{EFDD/SSI}} = 1.54\text{–}3.41\%$), and Apeiron 2F (4.17 Hz). Sixty-second Hann ENBW floors (1.26–1.29%) bound periodogram HPB near 1 Hz, while low cross-floor coherence ($\gamma^2 \le 0.124$) limits mode shapes to unsigned amplitudes.
3. **Shallow Proximity vs. Long-Period Spectral-Shape Mismatch:** Audited 2–14F structures (0.240–1.016 s) are decoupled from deep-basin $f_0$ ($R_T \le 0.265$; $P = 0\%$ under assumed $\mathrm{CV} = 0.10$ site spread), though Downtown 14F enters Moderate Proximity ($R_T = 0.722$; $P(0.75\text{–}1.33) = 34.7\%$, rising to 83.9% at +15% period lengthening) with a 1.41 s shallow peak. KTP-driven 1D EQL using published `pyStrata` Vucetic–Dobry curves reproduces shallow softening ($\gamma_{\max} = 0.164\text{–}0.426\%$ across the $\mathrm{PI}=30$ matrix; elongation 1.28–1.93x) yet underpredicts Mitutoyo-corrected THM (541.6 cm/s² at 4.0 s) and TVU (495.7 cm/s² at 3.0 s) by $M_w$ 7.8 $B(T)$ up to 2.50 (THM, 4.0 s) and 2.98 (TVU, 3.0 s).
4. **Multi-Event Validation & 1D EQL Bias (19 Earthquakes, 108 3C Records, $V_s \pm 20\%$):** Adding 18 aftershocks ($M$ 5.0–7.3, Shigefuji et al. [31]) with primary event windowing (10 multi-event traces trimmed) confirms field soil nonlinearity at TVU, PTN, and THM (2.32 $\to$ 3.20 s, 3.02 $\to$ 3.86 s, 3.30 $\to$ 4.00 s; −62% to −83% at 0.2 s) and **1.40–1.85x** median per-event $D_{5\text{–}95}$ ratios (paired event-block 95% CIs exclude 1.0 at TVU, PTN, THM, BKT; include 1.0 at PPR, RNB, KPN). Driving 1D EQL across all 19 events shows it over-predicts softening (1.71x vs. 1.21–1.38x observed at $M_w$ 7.8; 1.16x vs. 0.99–1.08x at $M_w$ 7.3) and over-damps short periods (0.097x vs. 0.167–0.379x at 0.2 s), yet underpredicts 3.0 s PSA by median $B(3.0\ \mathrm{s}) = 3.33\text{–}4.11$ (remaining 2.4–5.9x low across all $V_s \pm 20\%$ runs). True recomputed $M_w$ 7.8 spectra exceed NBC 105:2020 Soil D even at 10% damping (THM 4.0 s: 2.12–4.86x across 10–2%; TVU 3.0 s: 1.23–2.01x).
5. **Compact Closed-Form Cross-Basin Law (`OpenAmp v1.0`, 1,742 Sites → Kathmandu Blind Test):** As a compact closed-form alternative to `c-HVSR` (Zhu et al. [36]), $c_{\mathrm{M1}}(f,f_0)$ improves 67-prefecture spatial CV $R^2(\log_{10} A)$ from 0.297 to 0.532 (`M2`: 0.554; `M3` with `hv_std, κ₀`: **0.569**, deep-basin RMSE −38.6%) and—applied blindly on clean primary event windows with a 5% Tukey taper and zero Nepal tuning—reduces RMSE across **all 7 Kathmandu stations** by **35.2–52.6%** (weak; paired event-block + refit 95% CI: **44.0% [38.6–47.8%]** across 7 shared sites, **46.4% [43.7–49.0%]** across 3 core sites) and **35.7–54.7%** (all 19/8 events), while Japanese conformal 95% PIs (`±0.492 dex`) achieve **95.0% mean blind Kathmandu coverage**.
6. **Station-Specific 1D Verification (`Bijukchhen et al., 2017` [37], 114 EQL Runs):** Replacing the `RATNA_340m` proxy with vector-digitized TVU (325 m), PTN (350 m), and THM (460 m) profiles over 3,200 m/s bedrock separates the long-period gap cleanly: **1D linear** viscoelastic resonance ($Q = 0.1 V_s$) reproduces $M_w$ 7.8 **THM** (`4.0 s`: 507.9 vs. 541.6 cm/s², `1.07x`) and **PTN** (`1.15x`), while **TVU** retains a `1.67–1.80x` excess attributable to basin-edge/surface waves. By contrast, **1D EQL** over-softens (`1.78–1.88x` vs. `1.21–1.38x`) and over-damps (`19.8–21.1%`), leaving 19-event median $B_{\mathrm{bij}}(3.0\ \mathrm{s}) = 2.15\text{–}4.61$ (23–35% smaller than `RATNA` at TVU/PTN/THM 4.0 s, confirming column mismatch contributed alongside EQL over-damping and 2D/3D waves).

---

## Declarations

### CRediT Authorship Contribution Statement
- **Conceptualization, Signal Calibration, OMA, 1D EQL Modeling, Visualization & Writing:** [Author One].
- **Geotechnical Stratigraphy Curation, Code Benchmarking & Technical Review:** [Author Two].

### Declaration of Competing Interest
The authors declare no competing financial interests or personal relationships that could have appeared to influence this work.

### Funding
This research received no specific grant from public, commercial, or not-for-profit funding agencies.

### Ethics Statement
Not applicable; this study analyzes archival geophysical and ambient building vibration records without human or animal subjects.

### Data Availability
Raw 2015 and 2018 NSET–OGS ambient vibration surveys are archived under the OGS handle https://hdl.handle.net/20.500.14083/29864. The 2015 Gorkha mainshock records originate from the DMG / N-SHAKE network (Takai et al. [1]; Bhattarai et al. [17]), the 18 aftershock waveforms (104 3C records) are openly archived on Figshare (`doi:10.6084/m9.figshare.19809052.v2`, Shigefuji et al. [31]), and borehole stratigraphy is available through the SAFER/GEO-591 geodatabase (`doi:10.5523/bris.3gjcvx51lnpuv269xsa1yrb0rw`) [16]. All deterministic Python scripts (01–08), CSV tables, and JSON outputs are included in this repository (`OpenAmp v1.0` CC BY 4.0, `doi:10.25398/rd.northumbria.29649008`, Zhu et al. [32, 33]). **[AUTHOR TO CONFIRM redistribution license for raw NSET–OGS and DMG/Shigefuji files before public repository release, or restrict raw data folders to private/cite-only links.]**

### AI-Use Disclosure
[AUTHOR TO CONFIRM prior to submission: truthfully disclose every generative-AI tool used and its exact role across analysis, code, figures, and prose editing per Elsevier policy. No artificial intelligence or machine-learning algorithms were used as analytical estimators, predictive surrogates, or classification models inside the deterministic signal-processing, OMA, or 1D EQL computations.]

---

## References

1. Takai, N., Shigefuji, M., Rajaure, S., Bijukchhen, S., Ichiyanagi, M., Dhital, M. R., & Sasatani, T. (2016). Strong ground motion in the Kathmandu Valley during the 2015 Gorkha, Nepal, earthquake. *Earth, Planets and Space*, 68, Article 10. https://doi.org/10.1186/s40623-016-0383-7
2. Galetzka, J., Melgar, D., Genrich, J. F., Geng, J., Owen, S., Lindsey, E. O., Xu, X., Bock, Y., Avouac, J.-P., Adhikari, L. B., et al. (2015). Slip pulse and resonance of the Kathmandu basin during the 2015 Gorkha earthquake, Nepal. *Science*, 349(6252), 1091–1095. https://doi.org/10.1126/science.aac6383
3. Dixit, A. M., Ringler, A. T., Sumy, D. F., Cochran, E. S., Hough, S. E., Martin, S. S., Gibbons, S., Luetgert, J. H., Galetzka, J., Shrestha, S. N., Rajaure, S., & McNamara, D. E. (2015). Strong-Motion Observations of the M 7.8 Gorkha, Nepal, Earthquake Sequence and Development of the N-SHAKE Strong-Motion Network. *Seismological Research Letters*, 86(6), 1533–1539. https://doi.org/10.1785/0220150146
4. Bhattarai, M., Adhikari, L. B., Gautam, U. P., Bollinger, L., Hernandez, B., Yokoi, T., & Hayashida, T. (2016). Establishing a reference rock site for the site effect study in and around the Kathmandu valley, Nepal. *Earth, Planets and Space*, 68, Article 81. https://doi.org/10.1186/s40623-016-0454-9
5. Department of Urban Development and Building Construction (DUDBC). (2020). *Nepal National Building Code NBC 105:2020 – Seismic Design of Buildings in Nepal*. Ministry of Urban Development, Government of Nepal, Kathmandu.
6. European Committee for Standardization (CEN). (2004). *EN 1998-1:2004 — Eurocode 8: Design of structures for earthquake resistance – Part 1: General rules, seismic actions and rules for buildings*. CEN, Brussels.
7. Sandron, D., Maskey, S., Giorgi, M., Maharjan, D. K., Shrestha, S. N., Cravos, C., & Pettenati, F. (2019). Environmental noise measurements in Lalitpur area (Kathmandu) after the M7.8 Gorkha 2015 earthquake. *Bollettino di Geofisica Teorica ed Applicata*, 60(1), 17–38. https://doi.org/10.4430/bgta0259
8. Pettenati, F., Maharjan, D. K., Paudyal, S., Sandron, D., Wagle, S., Cravos, C., Giorgi, M., & Shrestha, S. N. (2023). Structure of the Kathmandu basin inferred from microtremor measurements: a preliminary study. *Geophysical Journal International*, 233(1), 420–435. https://doi.org/10.1093/gji/ggac465
9. Yu, H., Mohammed, M. A., Mohammadi, M. E., Moaveni, B., Barbosa, A. R., Stavridis, A., & Wood, R. L. (2017). Structural Identification of an 18-Story RC Building in Nepal Using Post-Earthquake Ambient Vibration and Lidar Data. *Frontiers in Built Environment*, 3, Article 11. https://doi.org/10.3389/fbuil.2017.00011
10. Gautam, D. (2018). Ambient Vibration Measurements in Representative Buildings in Kathmandu Valley Following the Gorkha Earthquake. *Journal of Performance of Constructed Facilities* (ASCE), 32(3), 04018028. https://doi.org/10.1061/(ASCE)CF.1943-5509.0001175
11. Paudyal, Y. R., Bhandary, N. P., & Yatabe, R. (2012a). Seismic Microzonation of Densely Populated Area of Kathmandu Valley of Nepal using Microtremor Observations. *Journal of Earthquake Engineering*, 16(8), 1208–1229. https://doi.org/10.1080/13632469.2012.693242
12. Paudyal, Y. R., Yatabe, R., Bhandary, N. P., & Dahal, R. K. (2012b). A study of local amplification effect of soil layers on ground motion in the Kathmandu Valley using microtremor analysis. *Earthquake Engineering and Engineering Vibration*, 11(2), 257–268. https://doi.org/10.1007/s11803-012-0115-3
13. Paudyal, Y. R., Yatabe, R., Bhandary, N. P., & Dahal, R. K. (2013). Basement topography of the Kathmandu Basin using microtremor observation. *Journal of Asian Earth Sciences*, 62, 627–637. https://doi.org/10.1016/j.jseaes.2012.11.011
14. Nakamura, Y. (1989). A Method for Dynamic Characteristics Estimation of Subsurface Using Microtremor on the Ground Surface. *Quarterly Report of RTRI*, 30(1), 25–33.
15. Vucetic, M., & Dobry, R. (1991). Effect of Soil Plasticity on Cyclic Response. *Journal of Geotechnical Engineering* (ASCE), 117(1), 89–107. https://doi.org/10.1061/(ASCE)0733-9410(1991)117:1(89)
16. Gilder, C. E. L., Pokhrel, R. M., Vardanega, P. J., De Luca, F., De Risi, R., Werner, M. J., et al. (2020). The SAFER Geodatabase for the Kathmandu Valley: Geotechnical and geological variability. *Earthquake Spectra*, 36(3), 1549–1569. https://doi.org/10.1177/8755293019899952
17. Bhattarai, M., Adhikari, L. B., Gautam, U. P., Laurendeau, A., Labonne, C., Hoste-Colomer, R., Sèbe, O., & Hernandez, B. (2015). Overview of the Large 25 April 2015 Gorkha, Nepal, Earthquake from Accelerometric Perspectives. *Seismological Research Letters*, 86(6), 1540–1548. https://doi.org/10.1785/0220150140
18. SESAME European Research Project. (2004). *Guidelines for the Implementation of the H/V Spectral Ratio Technique on Ambient Vibrations: Measurements, Processing, and Interpretation*. European Commission Deliverable D23.12.
19. Brincker, R., Zhang, L., & Andersen, P. (2001). Modal identification of output-only systems using frequency domain decomposition. *Smart Materials and Structures*, 10(3), 441–445. https://doi.org/10.1088/0964-1726/10/3/303
20. Michel, C., Guéguen, P., & Bard, P.-Y. (2008). Dynamic parameters of structures extracted from ambient vibration measurements: An aid for the seismic vulnerability assessment of existing buildings in moderate seismic hazard regions. *Soil Dynamics and Earthquake Engineering*, 28(8), 593–604. https://doi.org/10.1016/j.soildyn.2007.10.002
21. Gallipoli, M. R., Mucciarelli, M., Castro, R. R., Monachesi, G., & Contri, P. (2004). Structure, soil–structure response and effects of damage based on observations of horizontal-to-vertical spectral ratios of microtremors. *Soil Dynamics and Earthquake Engineering*, 24(6), 487–495. https://doi.org/10.1016/j.soildyn.2003.11.009
22. Mucciarelli, M., Masi, A., Gallipoli, M. R., Harabaglia, P., Vona, M., Ponzo, F., & Dolce, M. (2004). Analysis of RC Building Dynamic Response and Soil-Building Resonance Based on Data Recorded during a Damaging Earthquake (Molise, Italy, 2002). *Bulletin of the Seismological Society of America*, 94(5), 1943–1953. https://doi.org/10.1785/012003186
23. Gazetas, G. (1991). Formulas and charts for impedances of surface and embedded foundations. *Journal of Geotechnical Engineering* (ASCE), 117(9), 1363–1381. https://doi.org/10.1061/(ASCE)0733-9410(1991)117:9(1363)
24. Phillips, C., & Hashash, Y. M. A. (2009). Damping formulation for nonlinear 1D site response analyses. *Soil Dynamics and Earthquake Engineering*, 29(7), 1143–1158. https://doi.org/10.1016/j.soildyn.2009.01.004
25. Brincker, R., Ventura, C. E., & Andersen, P. (2001). Damping estimation by frequency domain decomposition. *Proceedings of the 19th International Modal Analysis Conference (IMAC)*, Kissimmee, Florida, pp. 698–703.
26. Peeters, B., & De Roeck, G. (1999). Reference-based stochastic subspace identification for output-only modal analysis. *Mechanical Systems and Signal Processing*, 13(6), 855–878. https://doi.org/10.1006/mssp.1999.1249
27. Carter, G. C., Knapp, C. H., & Nuttall, A. H. (1973). Estimation of the magnitude-squared coherence function via overlapped fast Fourier transform processing. *IEEE Transactions on Audio and Electroacoustics*, 21(4), 337–344. https://doi.org/10.1109/TAU.1973.1162496
28. Bendat, J. S., & Piersol, A. G. (2010). *Random Data: Analysis and Measurement Procedures* (4th ed.). John Wiley & Sons. https://doi.org/10.1002/9781118032428
29. Kramer, S. L. (1996). *Geotechnical Earthquake Engineering*. Prentice Hall, Upper Saddle River, NJ (ISBN 978-0133749434).
30. Chopra, A. K. (2017). *Dynamics of Structures: Theory and Applications to Earthquake Engineering* (5th ed.). Pearson, Hoboken, NJ (ISBN 978-0134555126).
31. Shigefuji, M., Takai, N., Bijukchhen, S., Ichiyanagi, M., Rajaure, S., Dhital, M. R., Paudel, L. P., & Sasatani, T. (2022). Strong ground motion data of the 2015 Gorkha Nepal earthquake sequence in the Kathmandu Valley. *Scientific Data*, 9, Article 513. https://doi.org/10.1038/s41597-022-01634-6 (Dataset: https://doi.org/10.6084/m9.figshare.19809052.v2).
32. Zhu, C., Weatherill, G., Cotton, F., Pilz, M., Kwak, D. Y., & Kawase, H. (2021). An open-source site database of strong-motion stations in Japan: K-NET and KiK-net (v1.0.0). *Earthquake Spectra*, 37(3), 2126–2149. https://doi.org/10.1177/8755293020988028
33. Zhu, C., Kwak, D. Y., Pilz, M., Haendel, A., Xie, J., Kawase, H., & Cotton, F. (2025). *OpenAmp: An Open-Source Site Amplification Database to Unlock the Potential of Machine Learning* (v1.0, CC BY 4.0). Northumbria University Research Data Repository. https://doi.org/10.25398/rd.northumbria.29649008
34. Konno, K., & Ohmachi, T. (1998). Ground-motion characteristics estimated from spectral ratio between horizontal and vertical components of microtremor. *Bulletin of the Seismological Society of America*, 88(1), 228–241. https://doi.org/10.1785/BSSA0880010228
35. Nigam, N. C., & Jennings, P. C. (1969). Calculation of response spectra from strong-motion earthquake records. *Bulletin of the Seismological Society of America*, 59(2), 909–922. https://doi.org/10.1785/BSSA0590020909
36. Zhu, C., Pilz, M., & Cotton, F. (2020). Evaluation of a novel application of earthquake HVSR in site-specific amplification estimation. *Soil Dynamics and Earthquake Engineering*, 139, Article 106301. https://doi.org/10.1016/j.soildyn.2020.106301
37. Bijukchhen, S. M., Takai, N., Shigefuji, M., Ichiyanagi, M., Sasatani, T., & Sugimura, Y. (2017). Estimation of 1-D velocity models beneath strong-motion observation sites in the Kathmandu Valley using strong-motion records from moderate-sized earthquakes. *Earth, Planets and Space*, 69, Article 97. https://doi.org/10.1186/s40623-017-0685-4
