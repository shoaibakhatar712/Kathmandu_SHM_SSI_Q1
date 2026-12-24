> **Synced Snapshot (`2026-12-24`, post-review):** Reflects full pipeline `01–04 → 06–09 → 05 LAST`, **12 tables**, **9 figures (`Fig1–Fig9`)**, **Tables S1–S8**, **27 CSVs**, **37 references**, primary-windowed multi-event analysis (10/108 traces trimmed), `pyStrata` VD91 curves, 5% Tukey taper, canonical **47-region LOPO CV** (fixing 67 raw-label leakage), `c-HVSR`-style `K=6` benchmark (`R² = 0.555`, KTM `50.9% [45.1–53.6%]`), `M1–M4` (`R² = 0.523 / 0.539 / 0.561 / 0.562`), paired event-block + site-cluster bootstrap (`M1: 44.0% [38.6–47.8%]`), conformal 95% PI (`±0.497 dex`, **95.0%** blind Kathmandu coverage), and `Bijukchhen et al. (2017)` station 1D verification (`Fig9`, `Table 12`).

# Graph Report - Kathmandu_SHM_SSI_Q1  (2026-12-24)

## Corpus Check
- 186 files · ~11,741 words
- Verdict: corpus is large enough that graph structure adds value.

## Summary
- 211 nodes · 404 edges · 7 communities
- Extraction: 99% EXTRACTED · 1% INFERRED · 0% AMBIGUOUS · INFERRED: 6 edges (avg confidence: 0.75)
- Token cost: 0 input · 0 output

## Community Hubs (Navigation)
- Structural OMA & Damping
- 19-Event Aftershock Analysis
- Manuscript & Compilation Pipeline
- 19-Event Aftershock Analysis
- Manuscript & Compilation Pipeline
- Sensor Calibration & Audit
- OpenAmp Cross-Basin Law

## God Nodes (most connected - your core abstractions)
1. `build_docx_from_md()` - 14 edges
2. `main()` - 12 edges
3. `main()` - 11 edges
4. `main()` - 10 edges
5. `Revised_Manuscript_Final.md (11,741 words, 11 tables, 37 refs)` - 10 edges
6. `Full_Q1_Publishable_Manuscript.{pdf,docx,tex}` - 9 edges
7. `compute_hvsr_with_azimuth()` - 7 edges
8. `run_equivalent_linear_1d()` - 7 edges
9. `main()` - 7 edges
10. `add_equation_block()` - 7 edges

## Surprising Connections (you probably didn't know these)
- `Fig2: Downtown 14F OMA, Polarization & Unsigned Mode Shapes` --illustrates--> `Finding: Coupled Downtown 14F (0.98/1.03-1.10 Hz); ENBW floor 1.26-1.29%; gamma2<=0.124 unsigned shapes`  [EXTRACTED]
  figures/Fig2_Downtown_14F_OMA_and_ModeShapes.png → 05_Final_Paper/Revised_Manuscript_Final.md
- `Fig3: TimeCollege 7F, Apeiron 2F & Multi-Estimator Damping` --illustrates--> `Finding: Coupled Downtown 14F (0.98/1.03-1.10 Hz); ENBW floor 1.26-1.29%; gamma2<=0.124 unsigned shapes`  [EXTRACTED]
  figures/Fig3_TimeCollege_Apeiron_and_Damping.png → 05_Final_Paper/Revised_Manuscript_Final.md
- `Fig6: 19-Event Basin SSR, Shape S(T), Nonlinearity & D5-95 Duration` --embedded_in--> `Full_Q1_Publishable_Manuscript.{pdf,docx,tex}`  [EXTRACTED]
  figures/Fig6_19Event_Basin_SSR_Nonlinearity_Duration.png → 05_Final_Paper/Full_Q1_Publishable_Manuscript.pdf
- `Fig7: Field-vs-1D-EQL Validation (19 eq), Vs +/-20% & B(T)` --embedded_in--> `Full_Q1_Publishable_Manuscript.{pdf,docx,tex}`  [EXTRACTED]
  figures/Fig7_19Event_EQL_Validation_and_Vs_Sensitivity.png → 05_Final_Paper/Full_Q1_Publishable_Manuscript.pdf
- `Fig8: OpenAmp 1,742-Site HVSR Law & Blind Kathmandu Transfer` --embedded_in--> `Full_Q1_Publishable_Manuscript.{pdf,docx,tex}`  [EXTRACTED]
  figures/Fig8_Global_OpenAmp_HVSR_Law_and_Kathmandu_Transfer.png → 05_Final_Paper/Full_Q1_Publishable_Manuscript.pdf

## Import Cycles
- None detected.

## Communities (7 total, 0 thin omitted)

### Community 0 - "Structural OMA & Damping"
Cohesion: 0.08
Nodes (48): Survey2015 Tromino Archive (70 entries, 16/32-bit, 128 Hz), Survey2018 DataCube Archive (88 entries, 1 Hz & 4.5 Hz, 200 Hz), datetime, Finding: Coupled Downtown 14F (0.98/1.03-1.10 Hz); ENBW floor 1.26-1.29%; gamma2<=0.124 unsigned shapes, bcd_to_int(), calibrate_tromino_to_mms(), compute_efdd_mode(), compute_fdd_single_station() (+40 more)

### Community 1 - "19-Event Aftershock Analysis"
Cohesion: 0.10
Nodes (33): 01_Deep_Research..04_Peer_Review & 06_Process_Record, Revised_Manuscript_Final.md (11,741 words, 11 tables, 37 refs), Full_Q1_Publishable_Manuscript.{pdf,docx,tex}, README.md & llms.txt (Full Repo Guide & AI-Agent Index), Supplementary_Information.{md,docx,pdf} (Tables S1-S8), Fig1: Study Context & Sensor Calibration (1 vs 4.5 Hz, GRILLA31 fit), Fig2: Downtown 14F OMA, Polarization & Unsigned Mode Shapes, Fig3: TimeCollege 7F, Apeiron 2F & Multi-Estimator Damping (+25 more)

### Community 2 - "Manuscript & Compilation Pipeline"
Cohesion: 0.14
Nodes (29): Cover_Letter_to_Editor_SDEE.{md,docx,pdf}, Document, RGBColor, add_equation_block(), add_formatted_runs(), add_inline_figure(), add_xml_field(), build_docx_from_md() (+21 more)

### Community 3 - "19-Event Aftershock Analysis"
Cohesion: 0.11
Nodes (27): Shigefuji et al. 2022: 18 Aftershocks (M 5.0-7.3, 104 3C, 8 stations), Fig6: 19-Event Basin SSR, Shape S(T), Nonlinearity & D5-95 Duration, Fig7: Field-vs-1D-EQL Validation (19 eq), Vs +/-20% & B(T), Finding: 19-event real nonlinearity (TVU 2.32->3.20s, PTN 3.02->3.86s, THM 3.30->4.00s) & D5-95 1.49-2.00x, Finding: 1D EQL over-predicts softening (2.00x vs 1.21-1.38x) & damping (0.073x @ 0.2s); median B(3s)=3.31-4.04, arias_and_d595(), load_shigefuji_txt(), main() (+19 more)

### Community 4 - "Manuscript & Compilation Pipeline"
Cohesion: 0.12
Nodes (27): Report2015 Gorkha Mw 7.8 Mainshock (KTP, PTN, THM, TVU, 100 Hz), Subsoil profiles & SAFER/GEO-591 stratigraphy (RATNA/BH2, DTPalace, MotherHood), calc_psa_nigam_jennings(), compute_vs30(), correct_mitutoyo_jep6a3(), decode_subsoil_dat(), eurocode8_type1_sa_cm_s2(), load_gorkha_dat() (+19 more)

### Community 5 - "Sensor Calibration & Audit"
Cohesion: 0.17
Nodes (23): audit_report2015(), bcd_to_int(), compute_overlaps(), decode_datacube_raw(), decode_miniseed(), decode_subsoil_model(), decode_tromino_trc(), inspect_grilla_bin() (+15 more)

### Community 6 - "OpenAmp Cross-Basin Law"
Cohesion: 0.20
Nodes (15): OpenAmp (Zhu et al. 2026, Figshare v1 MD5 7e5dd0a8, 1,742 K-NET/KiK-net sites, CC BY 4.0), Fig8: OpenAmp 1,742-Site HVSR Law & Blind Kathmandu Transfer, Finding: Canonical 47-region LOPO M1 R2=0.523 (M3=0.561, M4=0.562) vs c-HVSR-style K=6 R2=0.555; blind KTM weak RMSE M1 35.2-52.6% (44.0% [38.6-47.8%]) vs K=6 50.9% [45.1-53.6%]; conformal 95% PI ±0.497 dex (95.0% cov), compute_fas_33(), design_matrix(), fit_ols(), ko_eval_at_freqs(), main() (+7 more)

## Knowledge Gaps
- **5 isolated node(s):** `OpenAmp v1.0 (Zhu et al. 2025, 1,742 K-NET/KiK-net sites, CC BY 4.0)`, `Subsoil profiles & SAFER/GEO-591 stratigraphy (RATNA/BH2, DTPalace, MotherHood)`, `site_hvsr_peaks.csv (valley-wide f0 peaks)`, `Cover_Letter_to_Editor_SDEE.{md,docx,pdf}`, `01_Deep_Research..04_Peer_Review & 06_Process_Record`
  These have ≤1 connection - possible missing edges or undocumented components.

## Suggested Questions
_Questions this graph is uniquely positioned to answer:_

- **Why does `Revised_Manuscript_Final.md (11,741 words, 11 tables, 37 refs)` connect `19-Event Aftershock Analysis` to `Structural OMA & Damping`, `Manuscript & Compilation Pipeline`, `19-Event Aftershock Analysis`, `OpenAmp Cross-Basin Law`?**
  _High betweenness centrality (0.396) - this node is a cross-community bridge._
- **Why does `Finding: Coupled Downtown 14F (0.98/1.03-1.10 Hz); ENBW floor 1.26-1.29%; gamma2<=0.124 unsigned shapes` connect `Structural OMA & Damping` to `19-Event Aftershock Analysis`?**
  _High betweenness centrality (0.299) - this node is a cross-community bridge._
- **Why does `Full_Q1_Publishable_Manuscript.{pdf,docx,tex}` connect `19-Event Aftershock Analysis` to `Manuscript & Compilation Pipeline`, `19-Event Aftershock Analysis`, `OpenAmp Cross-Basin Law`?**
  _High betweenness centrality (0.199) - this node is a cross-community bridge._
- **What connects `OpenAmp v1.0 (Zhu et al. 2025, 1,742 K-NET/KiK-net sites, CC BY 4.0)`, `Subsoil profiles & SAFER/GEO-591 stratigraphy (RATNA/BH2, DTPalace, MotherHood)`, `site_hvsr_peaks.csv (valley-wide f0 peaks)` to the rest of the system?**
  _5 weakly-connected nodes found - possible documentation gaps or missing edges._
- **Should `Structural OMA & Damping` be split into smaller, more focused modules?**
  _Cohesion score 0.07653061224489796 - nodes in this community are weakly interconnected._
- **Should `19-Event Aftershock Analysis` be split into smaller, more focused modules?**
  _Cohesion score 0.09915966386554621 - nodes in this community are weakly interconnected._
- **Should `Manuscript & Compilation Pipeline` be split into smaller, more focused modules?**
  _Cohesion score 0.14482758620689656 - nodes in this community are weakly interconnected._