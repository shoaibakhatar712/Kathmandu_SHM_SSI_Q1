# Stage 2.5 Pre-Review Integrity Verification Report (Round 2 Re-Verification)

**Target Manuscript:** [Draft_R1_Full.md](file:///C:/Users/shoai/Downloads/Project/Research_thesis/Kathmandu_SHM_SSI_Q1/02_Drafts/Draft_R1_Full.md)  
**Benchmark Sources:** [Stage1_Research_Brief_and_Verified_Literature.md](file:///C:/Users/shoai/Downloads/Project/Research_thesis/Kathmandu_SHM_SSI_Q1/01_Deep_Research/Stage1_Research_Brief_and_Verified_Literature.md), `tables/*.csv` (5 files), `data/processed/*.json` (3 files), [signal_audit_inventory.csv](file:///C:/Users/shoai/Downloads/Project/Research_thesis/Kathmandu_SHM_SSI_Q1/data/processed/signal_audit_inventory.csv), and `scripts/01`–`04_*.py`  
**Verdict:** **PASS** *(Round 2 Re-Verification: **0 serious**, **0 moderate**, **0 minor** issues remaining. All Round 1 findings have been resolved and verified against ground-truth CSV/JSON/script outputs; manuscript is cleared for Stage 3 Peer Review.)*

---

## Summary Scorecard & Exact Counts (Round 2)

| Audit Dimension | Exact Count / Metric | Result |
| :--- | :--- | :--- |
| Registered References in `## References` | **24** (`[1]`–`[24]`, 21 DOIs + 3 standard/report entries) | **PASS** (100% matched to Stage 1 Section 5) |
| Unique In-Text Citations in Body | **24** (`[1]`–`[24]`, **38** bracketed occurrences) | **PASS** (100% coverage) |
| Orphan References (in list, uncited) | **0** | **PASS** |
| Dangling Citations (cited, not in list) | **0** | **PASS** |
| Fabricated / Wrong DOIs (Body & References) | **0** (`doi:10.5281/zenodo.8211915` removed; OGS handle `20.500.14083/29864` & SAFER DOI verified) | **PASS** |
| Citation-Context / Implementation Alignment | **0** mismatches (`Phillips & Hashash` [24] moved to Sec. 6; `Vucetic & Dobry` [15] & `Gazetas` [23] aligned) | **PASS** |
| Table / CSV / JSON / Figure Caption Fidelity | Table 1 (6 rows), Table 2 (19 rows), Table 3 (9 sim + 3 obs rows), Table 4 (17 rows), Figs. 1–5 captions | **PASS** (100% verified) |
| AI/ML / ETABS Overclaims | **0** | **PASS** |
| Unexpanded / Late-Defined Acronyms | **0** (`EC8`, `MAE`, `SESAME`, `GIPP`, and `SE_ln` defined on first use) | **PASS** |
| Sequential Reference Numbering | Strict first-appearance order `[1, 2, ..., 24]` | **PASS** |

---

## Round 1 → Round 2 Resolution Log

1. **[Serious — RESOLVED] Data Availability Persistent Identifiers (L301):**
   - Removed the misattributed biochemistry Zenodo DOI (`doi:10.5281/zenodo.8211915`).
   - Replaced with the verified OGS persistent archive handle `https://hdl.handle.net/20.500.14083/29864` for NSET–OGS `Survey2015`/`Survey2018`, DMG/N-SHAKE attribution (Takai et al. [1]; Bhattarai et al. [17]) for `Report2015`, and the verified SAFER/GEO-591 geodatabase DOI `10.5523/bris.3gjcvx51lnpuv269xsa1yrb0rw` [16].
2. **[Moderate — RESOLVED] `Phillips & Hashash (2009)` [24] Methodological Scope (L119, L275):**
   - Removed any claim that the implemented 1D EQL solver follows Phillips & Hashash MRDF nonlinear damping in Section 3.4 (L119); Section 3.4 now describes strictly the frequency-domain Kelvin–Voigt EQL loop with `Vucetic & Dobry (1991)` [15] (`PI = 30` with $\xi_0 = 1.20\%$; `PI = 0` with $\xi_0 = 0.80\%$) coded in `scripts/03_site_response_and_ssi.py`.
   - Moved `Phillips & Hashash (2009)` [24] exclusively to Section 6 (Limitation #3, L275) as contrasting time-domain pressure-dependent nonlinear damping context not implemented in the present study.
3. **[Moderate — RESOLVED] `DT_Basin_EQL_326m` Label Consistency (Table 4 L236):**
   - Updated Table 4 Row 3 (`Site Reference`) from `DT_Basin_Deep_1116m` to `DT_Basin_EQL_326m`, matching [soil_structure_resonance_matrix.csv](file:///C:/Users/shoai/Downloads/Project/Research_thesis/Kathmandu_SHM_SSI_Q1/tables/soil_structure_resonance_matrix.csv) Row 4, `scripts/03_site_response_and_ssi.py` (L674), and `Fig. 5(b)`.
4. **[Moderate — RESOLVED] Table 2 Band Scope, ENBW Footnote & `MH` 40 s Range (L151–173):**
   - Updated `Azimuth (°) / Pol. Ratio` for all `[Basin]`/`[Local]` rows and `MH_1`–`MH_4` to `az_max_all_deg / pol_ratio_all` at the reported $f_{\text{HVSR}}$ peak (`DT_Basement` `140.0 / 1.31`, `DT_basement2` `150.0 / 1.31`, `DT_Point4_FF` `140.0 / 1.16`, `TC_Basement` `160.0 / 1.22`, `AP15_Outside` `160.0 / 1.18`, `AP15_Basement` `0.0 / 1.35`, `AP18_c0aas` `130.0 / 1.25`, `MH_1`–`MH_4` `10–110 / 1.05–1.58`, `BALU18` `40–140 / 1.13–1.67`), with an explicit Table 2 footnote documenting the `< 0.85 Hz` vs. $\ge 0.85\text{ Hz}$ evaluation bands.
   - Clarified the final Table 2 column as `$60\text{ s}$ NS ENBW Floor (%)` (`res_floor_60s_pct` evaluated at the NS-channel $60\text{ s}$ window-median frequency $f_{n,\text{med}}$) and noted in the footnote the `0.86%` EW ENBW floor for `TimeCollege` (`TC_3p`–`TC_7p`) and `2.05%` at `0.609 Hz` for `DT_Point4_FF`.
   - Updated `MH_1`–`MH_4` $\zeta_{\text{NS/EW}, 40\text{s}}$ range from `0.97–3.12%` to `0.94–3.12%` (capturing `MH_3` EW `0.942%`).
5. **[Minor — RESOLVED] Numeric Sync, Context Nuance, Acronyms & Reference Ordering:**
   - Synchronized DataCube `0.30–0.50 Hz` sensitivity divergence to **`33.9–159.8x`** and flat-band (`5–20 Hz`) medians to **`4.26–5.76x`** across `Highlights` (L12), `Fig. 1(b)` caption (L55), `Section 2.3` (L72), and `Conclusions` (L285).
   - Fixed `THM` $4.0\text{ s}$ N-component PSA in Section 4.4 prose (L195) to `543.42 cm/s²` (`GM = 529.11 cm/s²` with `E = 515.18 cm/s²`), explicitly distinguishing `THM_N`'s overall `551.80 cm/s²` peak at $T = 3.92\text{ s}$.
   - Softened `Gazetas (1991)` [23] on L266 from `"will shift"` to `"would tend to shift"`, updated Section 5.2 (L267) $R_T$ critical band to `0.75–1.33`, and clarified L35 (`using plasticity-based soil curves [15]`).
   - Expanded `Eurocode 8 (EC8)` (L27), `Geophysical Instrument Pool Potsdam [GIPP]` (L49), `Mean Absolute Error [MAE]` (L83, Table 1), `Site EffectS assessment using AMbient Excitations (SESAME)` (L93), and `SE_ln` (standard error of the log-mean, L95) on first use.
   - Reordered References `[14]`–`[24]` to strictly sequential first-appearance order (`[1]`–`[24]`, verified `[1, 2, ..., 24]` with 0 orphans and 0 dangling citations).

---

## Round 2 Verification Evidence (Phases A–D)

### Phase A & Phase B: Bibliography & Context Audit
- **Reference completeness:** `24` entries in `## References` match all `24` entries in Stage 1 Section 5 (`21` exact DOIs + `3` standard/deliverable entries).
- **Citation coverage & sequence:** `38` bracketed citation occurrences in the main text expand to `{1..24}` with first-appearance order strictly `[1, 2, 3, ..., 24]`; `0` orphans, `0` dangling citations, `0` wrong DOIs.
- **Implementation alignment:** `Vucetic & Dobry (1991)` [15] reflects the coded Kelvin–Voigt EQL loop; `Phillips & Hashash (2009)` [24] appears strictly in Section 6 future work; `Gazetas (1991)` [23] is framed qualitatively and conditionally (`"would tend to shift"`).

### Phase C: Quantitative & Table/Figure Grounding
- **Signal Inventory & Calibration:** `163` inventory records (`118 OK`, `21 METADATA_ONLY`, `21 SPECTRA_ONLY`, `1 WARN_MISPLACED_FILE`, `1 WARN_TRUNCATED(rem=4B)`, `1 CORRUPT_NON_MINISEED`); `GRILLA31` coherences (`0.9992`, `0.9993`, `0.9998`); DataCube Welch+Konno–Ohmachi ratios (`33.9–159.8x` over `0.30–0.50 Hz`, flat-band medians `4.26–5.76x`).
- **Table 2 (19 rows):** 100% verified against `site_hvsr_peaks.csv` and `oma_building_modal_summary.csv` (band-matched azimuth/polarization, `MH` `0.94–3.12%` 40 s range, and NS ENBW floor column with footnote).
- **Table 3 (9 simulated + 3 observed rows):** 100% verified against `site_response_1d_summary.csv` (`input_mode == "corr"`) and `site_response_detailed.json` (`THM` `543.42` N / `515.18` E at `4.0 s`, `GM = 529.11`).
- **Table 4 (17 rows):** 100% verified cell-by-cell against `soil_structure_resonance_matrix.csv` (`DT_Basin_EQL_326m`, `R_T = 0.079–0.722`, critical band `0.75–1.33`).

### Phase D: Scope & Style Compliance
- **Zero AI/ML & Zero ETABS:** Confirmed `0` analytical AI/ML or commercial structural FE claims throughout.
- **Acronym Hygiene:** All technical acronyms (`OMA`, `1D`, `EQL`, `FDD`, `HVSR`, `SSR`, `HPB`, `RC`, `ENBW`, `PSA`, `NBC 105:2020`, `EC8`, `GIPP`, `MAE`, `SESAME`, `SE_ln`, `SSI`, `SHM`, `WGS84`, `GPS`, `SPT-N`, `PI`, `MAD`, `RMS`, `FFT`, `CSD`, `SVD`, `IQR`, `CI`, `SDOF`, `PGA`) are defined on first use.
