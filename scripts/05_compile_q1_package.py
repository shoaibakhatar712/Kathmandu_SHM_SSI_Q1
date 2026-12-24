"""
Step 5 (RUN LAST — after scripts 01–04 and 06–09): Compile Publication-Grade
Elsevier Q1 Deliverables for Kathmandu_SHM_SSI_Q1.

Reads verified:
  - 05_Final_Paper/Revised_Manuscript_Final.md (with inline [[FIGURE:FigX]] markers)
  - 05_Final_Paper/Supplementary_Information.md
  - 05_Final_Paper/Cover_Letter_to_Editor_SDEE.md
  - figures/Fig1..Fig9.png (300 dpi)

Generates:
  - 05_Final_Paper/Full_Q1_Publishable_Manuscript.docx & .pdf (Word COM)
  - 05_Final_Paper/Supplementary_Information.docx & .pdf
  - 05_Final_Paper/Cover_Letter_to_Editor_SDEE.docx & .pdf
  - 05_Final_Paper/Full_Q1_Publishable_Manuscript.tex (Elsevier elsarticle, inline figures)
"""

from __future__ import annotations

import hashlib
import re
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from PIL import Image

from docx import Document
from docx.enum.table import WD_ALIGN_VERTICAL, WD_TABLE_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement, parse_xml
from docx.oxml.ns import nsdecls, qn
from docx.shared import Inches, Pt, RGBColor

BASE_DIR = Path(__file__).resolve().parent.parent
FINAL_DIR = BASE_DIR / "05_Final_Paper"
FIG_DIR = BASE_DIR / "figures"
EQ_DIR = BASE_DIR / "data" / "processed" / "eq_imgs"
EQ_DIR.mkdir(parents=True, exist_ok=True)

NAVY = RGBColor(27, 54, 93)
ACCENT = RGBColor(30, 64, 175)
SLATE = RGBColor(15, 23, 42)
MUTED = RGBColor(100, 116, 139)

FIG_SPECS: dict[str, tuple[Path, str, str]] = {
    "Fig1": (
        FIG_DIR / "Fig1_Study_Context_and_Sensor_Calibration.png",
        "Figure 1.",
        "*(a)* Kathmandu Valley Esri World Topographic basemap showing WGS84 coordinates of the Survey2015 microtremor grid ($n = 159$), Report2015 Gorkha strong-motion stations (KTP, PTN, THM, TVU), borehole/free-field arrays (BH1, BH2 with paired TimeCollege 7F reference, RATNA, Dillibazar, NSET, Baluwatal), and building sites Apeiron 2F and MotherHood (Downtown 14F omitted due to absent GPS metadata). *(b)* 1 Hz vs. short-period (4.5 Hz) DataCube sensitivity ratios (c0aas / c0844) across co-located RATNA (2,754.8 s) and NSET (237.8–240.8 s) overlaps overlaid on the theoretical 2nd-order SDOF curve ($4|H_{1\\,\\mathrm{Hz}}|/|H_{4.5\\,\\mathrm{Hz}}|$, $h_{1} = 0.707$, $h_{4.5} = 0.56\\text{–}0.70$), highlighting RATNA vertical coherence roll-off ($\\gamma^2_Z = 0.016 < 0.024$) at 0.25 Hz and inset GRILLA31 `.trc` vs. `.dat` calibration coherence ($\\ge 0.9992$).",
    ),
    "Fig2": (
        FIG_DIR / "Fig2_Downtown_14F_OMA_and_ModeShapes.png",
        "Figure 2.",
        "Downtown 14F operational modal analysis. *(a)* Stacked HVSR (top, shifting from basin 0.25–0.26 Hz at basement to 0.95–0.97 Hz on upper floors) and Floor/Basement2 SSR (bottom, resolving Mode 1a NS at 0.98 Hz, Mode 1b EW shoulder dotted at 1.03–1.10 Hz, and Mode 2 at 3.38–3.41 Hz). *(b)* Directional HVSR polarization at $f_1$, illustrating the 30–50° coupled sector alignment. *(c)* Unsigned normalized mode-shape amplitudes $|\\phi(z)| / |\\phi(14\\mathrm{F})|$ with simultaneous cross-floor coherence limits ($\\gamma^2 = 0.004\\text{–}0.124$).",
    ),
    "Fig3": (
        FIG_DIR / "Fig3_TimeCollege_Apeiron_and_Damping.png",
        "Figure 3.",
        "*(a)* TimeCollege 7F Floor/Basement (`TC_Basement`) SSR separating orthogonal EW (1.45 Hz, 63.5x) and NS (1.88–1.92 Hz, 39.3x) translational modes. *(b)* Apeiron 2015 vs. 2018 ground comparison showing the apparent low-frequency peak shift (0.354 → 0.313 Hz; Tromino vs. 1 Hz DataCube c0aas). *(c)* Multi-estimator damping comparison (40 s and 60 s HPB ± IQR, 60 s Hann ENBW resolution floor, EFDD, and SSI-COV medians).",
    ),
    "Fig4": (
        FIG_DIR / "Fig4_1D_EQL_SiteResponse_vs_Gorkha_and_Codes.png",
        "Figure 4.",
        "*(a)* Uniformly Mitutoyo-corrected 5%-damped geometric-mean PSA at Gorkha strong-motion stations (KTP, PTN, THM, TVU) versus KTP-driven 1D EQL surface predictions (RATNA_BH2_120m, RATNA_BH2_Basin_340m, MotherHood_49m) and NBC 105:2020 / Eurocode 8 Type 1 Soil D ($Z = a_g = 0.35g$) elastic spectra, showing the unclipped EC8 peak (1,158.4 cm/s²) and 1.62–4.68x exceedance at 3–4 s. *(b1–b2)* Depth profiles of peak shear strain $\\gamma_{\\max}(z)$ and modulus reduction $G/G_{\\max}(z)$, contrasting realistic DTPalace density ($\\rho_2 = 2.0$ g/cm³) against the raw archive density sensitivity ($\\rho_2 = 0.4$ g/cm³, 156–326 m).",
    ),
    "Fig5": (
        FIG_DIR / "Fig5_Soil_Structure_Resonance_Matrix.png",
        "Figure 5.",
        "*(a)* Multi-site period compatibility map linking building modes ($T_{\\mathrm{bldg}}$), shallow local soil peaks, deep-basin ambient $f_0$, and 1D EQL-softened periods across Gorkha demand bands (KTP 0.26 s, TVU E 0.70 s, PTN E / TVU N 1.36–1.45 s, and THM/basin 3.0–5.0 s). *(b)* Quantified resonance ratio $R_T = T_{\\mathrm{bldg}}/T_{\\mathrm{site}}$ bar matrix isolating Downtown 14F Mode 1 / DT_Point4_FF ($R_T = 0.722$) as the sole Moderate Proximity pairing.",
    ),
    "Fig6": (
        FIG_DIR / "Fig6_19Event_Basin_SSR_Nonlinearity_Duration.png",
        "Figure 6.",
        "Multi-event validation across 19 Gorkha-sequence earthquakes (1 mainshock + 18 aftershocks, Shigefuji et al. [31]; 108 baseline-detrended primary-window 3C records, 10 multi-event traces trimmed). *(a)* Basin-to-rock `SSR(T) = PSA/PSA_KTP` median and 16–84% band at TVU, PTN, and THM (dashed = $M_w$ 7.8 Gorkha). *(b)* Normalized spectral shape $S(T) = \\mathrm{PSA}(T)/\\mathrm{PSA}(1.0\\ \\mathrm{s})$ medians and 16–84% bands versus NBC 105:2020 and EC8 Type 1 Soil D. *(c)* Empirical soil nonlinearity `SSR_strong / SSR_weak` for $M_w$ 7.3 Dolakha and $M_w$ 7.8 Gorkha relative to weak aftershocks (`KTP PGA_GM < 10 cm/s²`, $n = 11$). *(d)* Primary-window significant duration $D_{5\\text{–}95}$ per-event ratios relative to KTP (outlier = local `201504250653` $m_b$ 5.0 burst).",
    ),
    "Fig7": (
        FIG_DIR / "Fig7_19Event_EQL_Validation_and_Vs_Sensitivity.png",
        "Figure 7.",
        "Field-vs-1D-EQL validation and $V_s \\pm 20\\%$ sensitivity (published `pyStrata` Vucetic–Dobry curves). *(a)* Mean 1D EQL `PSA(3.0 s)` under $V_s \\times \\{0.80, 1.00, 1.20\\}$ across three profiles versus observed TVU `495.7 cm/s²` (all remain 2.6–4.8x low). *(b)* Period elongation $T_{\\mathrm{eq}}/T_0$ predicted by 1D EQL (`RATNA_BH2_Basin_340m`, all 19 KTP events) versus observed peak-period shifts at $M_w$ 7.3 and $M_w$ 7.8. *(c)* Observed versus 1D-EQL predicted `SSR_Mw7.8 / SSR_weak` showing over-damping at short periods (`0.097x` vs. `0.167–0.379x` at 0.2 s). *(d)* 19-event model-discrepancy factor $B(T) = \\mathrm{PSA}_{\\mathrm{obs}}/\\mathrm{PSA}_{\\mathrm{1D\\,EQL}}$ median and 16–84% band at TVU, PTN, and THM.",
    ),
    "Fig8": (
        FIG_DIR / "Fig8_Global_OpenAmp_HVSR_Law_and_Kathmandu_Transfer.png",
        "Figure 8.",
        "Cross-basin HVSR-to-amplification benchmark (`OpenAmp`, 1,742 K-NET/KiK-net sites, CC BY 4.0; Zhu et al. [32, 33]) and blind zero-tuning transfer to Kathmandu Valley (primary event windows + 5% Tukey cosine taper). *(a)* Global ratio $c(f) = A_{\\mathrm{GIT}}(f)/\\mathrm{HVSR}(f)$ stratified by $f_0$, rising to 2.0–3.7x at deep-basin sites ($f_0 \\le 0.50$ Hz, $n = 96$). *(b)* 1D-like ($I_{\\mathrm{1D3D}} \\le 0.30$) versus 2D/3D-like ($I_{\\mathrm{1D3D}} \\ge 0.50$) envelopes overlaid with Kathmandu weak-event $c_{\\mathrm{obs}}$. *(c)* Blind zero-tuning prediction $c_{\\mathrm{M1}}(f, f_0)\\cdot\\mathrm{HVSR}(f)$ vs. observed Fourier `FAS/KTP` at TVU and THM. *(d)* Out-of-country RMSE comparison (0.2–10 Hz) across all seven Kathmandu basin stations: raw HVSR, OpenAmp `c-HVSR`-style `K=6` cluster-median lookup (198 params; paired mean **50.9% [45.1–53.6%]**), and 5-parameter closed-form `M1` (**35.2–52.6%**; paired mean **44.0% [38.6–47.8%]**).",
    ),
    "Fig9": (
        FIG_DIR / "Fig9_Bijukchhen2017_Station_EQL_vs_Observed.png",
        "Figure 9.",
        "Station-specific 1D validation using vector-digitized Bijukchhen et al. (2017) [37] profiles (`Vs_rock = 3,200 m/s`, `pyStrata` Vucetic–Dobry curves). *(a)* Station-specific 1D $V_s(z)$ profiles for TVU (325 m), PTN (350 m), and THM (460 m) versus `RATNA_BH2_340m` (1,500 m/s rock). *(b)* $M_w$ 7.8 Gorkha observed 5%-damped GM PSA at TVU and THM versus 1D linear viscoelastic ($Q = 0.1 V_s$, matching THM 4.0 s at 507.9 vs. 541.6 cm/s²) and 1D EQL (crushed to 130.9–141.0 cm/s² by 20–21% damping). *(c)* 19-event model-discrepancy factor $B_{\\mathrm{bij}}(T)$ (solid, 16–84% band) versus `RATNA_340m` (dashed). *(d)* Station-specific 1D EQL period elongation versus observed $M_w$ 7.8 peak shifts (stars, 1.21–1.38x).",
    ),
}

GREEK_AND_SYMBOLS = {
    "gamma": "γ",
    "zeta": "ζ",
    "xi": "ξ",
    "sigma": "σ",
    "phi": "φ",
    "theta": "θ",
    "rho": "ρ",
    "alpha": "α",
    "tau": "τ",
    "mu": "μ",
    "Delta": "Δ",
    "Sigma": "Σ",
    "Omega": "Ω",
    "approx": "≈",
    "times": "×",
    "cdot": "·",
    "dots": "…",
    "le": "≤",
    "ge": "≥",
    "in": "∈",
    "to": "→",
    "angle": "∠",
    "circ": "°",
    "lvert": "|",
    "rvert": "|",
    "sum": "Σ",
    "cos": "cos",
    "sin": "sin",
    "min": "min",
    "max": "max",
}

UPRIGHT_WORDS = {"cos", "sin", "min", "max", "Hz", "deg", "mm", "cm", "kg", "NS", "EW", "PI", "MAC", "ENBW", "SSR"}
STAR_SENTINEL = "\ue000"


def set_cell_shading(cell, fill_hex: str) -> None:
    tcPr = cell._tc.get_or_add_tcPr()
    shd = parse_xml(f'<w:shd {nsdecls("w")} w:fill="{fill_hex}"/>')
    tcPr.append(shd)


def set_cell_margins(cell, top: int = 45, bottom: int = 45, left: int = 70, right: int = 70) -> None:
    tcPr = cell._tc.get_or_add_tcPr()
    tcMar = OxmlElement("w:tcMar")
    for side, val in (("top", top), ("bottom", bottom), ("left", left), ("right", right)):
        node = OxmlElement(f"w:{side}")
        node.set(qn("w:w"), str(val))
        node.set(qn("w:type"), "dxa")
        tcMar.append(node)
    tcPr.append(tcMar)


def set_table_borders(table) -> None:
    tblPr = table._tbl.tblPr
    borders = parse_xml(
        f'<w:tblBorders {nsdecls("w")}>'
        '<w:top w:val="single" w:sz="10" w:space="0" w:color="1B365D"/>'
        '<w:bottom w:val="single" w:sz="10" w:space="0" w:color="1B365D"/>'
        '<w:insideH w:val="single" w:sz="4" w:space="0" w:color="CBD5E1"/>'
        '<w:left w:val="none"/><w:right w:val="none"/><w:insideV w:val="none"/>'
        "</w:tblBorders>"
    )
    tblPr.append(borders)


def set_borderless_table(table) -> None:
    tblPr = table._tbl.tblPr
    borders = parse_xml(
        f'<w:tblBorders {nsdecls("w")}>'
        '<w:top w:val="none"/><w:bottom w:val="none"/>'
        '<w:left w:val="none"/><w:right w:val="none"/>'
        '<w:insideH w:val="none"/><w:insideV w:val="none"/>'
        "</w:tblBorders>"
    )
    tblPr.append(borders)


def set_table_fixed_layout(table, total_width_inches: float, col_weights: list[float]) -> None:
    table.autofit = False
    tblPr = table._tbl.tblPr
    total_dxa = int(round(total_width_inches * 1440))
    tblW = OxmlElement("w:tblW")
    tblW.set(qn("w:w"), str(total_dxa))
    tblW.set(qn("w:type"), "dxa")
    tblPr.append(tblW)
    layout = OxmlElement("w:tblLayout")
    layout.set(qn("w:type"), "fixed")
    tblPr.append(layout)

    w_sum = sum(col_weights)
    col_dxa = [int(round(total_dxa * w / w_sum)) for w in col_weights]
    col_dxa[-1] += total_dxa - sum(col_dxa)

    tblGrid = table._tbl.tblGrid
    if tblGrid is not None:
        for child in list(tblGrid):
            tblGrid.remove(child)
        for d in col_dxa:
            gc = OxmlElement("w:gridCol")
            gc.set(qn("w:w"), str(d))
            tblGrid.append(gc)

    for row in table.rows:
        for ci, d in enumerate(col_dxa):
            tcPr = row.cells[ci]._tc.get_or_add_tcPr()
            for old in tcPr.findall(qn("w:tcW")):
                tcPr.remove(old)
            tcW = OxmlElement("w:tcW")
            tcW.set(qn("w:w"), str(d))
            tcW.set(qn("w:type"), "dxa")
            tcPr.append(tcW)


def add_xml_field(paragraph, instr: str, font_pt: float = 8.2, color: RGBColor = MUTED) -> None:
    r_begin = paragraph.add_run()
    r_begin.font.size = Pt(font_pt)
    r_begin.font.color.rgb = color
    fc1 = OxmlElement("w:fldChar")
    fc1.set(qn("w:fldCharType"), "begin")
    r_begin._r.append(fc1)

    r_instr = paragraph.add_run()
    r_instr.font.size = Pt(font_pt)
    itxt = OxmlElement("w:instrText")
    itxt.set(qn("xml:space"), "preserve")
    itxt.text = f" {instr} "
    r_instr._r.append(itxt)

    r_sep = paragraph.add_run()
    r_sep.font.size = Pt(font_pt)
    fc2 = OxmlElement("w:fldChar")
    fc2.set(qn("w:fldCharType"), "separate")
    r_sep._r.append(fc2)

    r_val = paragraph.add_run("1")
    r_val.font.size = Pt(font_pt)
    r_val.font.color.rgb = color

    r_end = paragraph.add_run()
    r_end.font.size = Pt(font_pt)
    fc3 = OxmlElement("w:fldChar")
    fc3.set(qn("w:fldCharType"), "end")
    r_end._r.append(fc3)


def configure_headers_footers(section, header_text: str, footer_left: str) -> None:
    section.different_first_page_header_footer = True

    # Running header on pages 2+
    hp = section.header.paragraphs[0]
    hp.alignment = WD_ALIGN_PARAGRAPH.RIGHT
    hp.paragraph_format.space_after = Pt(2)
    hr = hp.add_run(header_text)
    hr.font.size = Pt(8.0)
    hr.font.italic = True
    hr.font.color.rgb = MUTED
    pBdr = parse_xml(f'<w:pBdr {nsdecls("w")}><w:bottom w:val="single" w:sz="4" w:space="2" w:color="CBD5E1"/></w:pBdr>')
    hp._p.get_or_add_pPr().append(pBdr)

    # First page footer & subsequent page footer
    for ftr in (section.first_page_footer, section.footer):
        fp = ftr.paragraphs[0]
        fp.alignment = WD_ALIGN_PARAGRAPH.RIGHT
        fp.paragraph_format.space_before = Pt(2)
        pBdrF = parse_xml(f'<w:pBdr {nsdecls("w")}><w:top w:val="single" w:sz="4" w:space="2" w:color="CBD5E1"/></w:pBdr>')
        fp._p.get_or_add_pPr().append(pBdrF)
        r1 = fp.add_run(f"{footer_left}   |   Page ")
        r1.font.size = Pt(8.0)
        r1.font.color.rgb = MUTED
        add_xml_field(fp, "PAGE", 8.0, MUTED)
        r2 = fp.add_run(" of ")
        r2.font.size = Pt(8.0)
        r2.font.color.rgb = MUTED
        add_xml_field(fp, "NUMPAGES", 8.0, MUTED)


def render_display_eq_png(tex_eq: str, eq_num: int) -> tuple[Path, float]:
    clean_tex = re.sub(r"\\text\{([^}]*)\}", r"\\mathrm{\1}", tex_eq.strip())
    h = hashlib.md5(clean_tex.encode("utf-8")).hexdigest()[:10]
    out_png = EQ_DIR / f"eq_{eq_num:02d}_{h}.png"

    plt.rcParams["mathtext.fontset"] = "stix"
    fig = plt.figure(figsize=(8.2, 1.15), dpi=300)
    fig.patch.set_facecolor("white")
    ax = fig.add_axes([0, 0, 1, 1])
    ax.axis("off")
    ax.text(0.5, 0.5, f"${clean_tex}$", ha="center", va="center", fontsize=15.0, color="#0F172A")
    fig.savefig(out_png, dpi=300, bbox_inches="tight", pad_inches=0.04, facecolor="white")
    plt.close(fig)

    with Image.open(out_png) as im:
        w_px, h_px = im.size
    # Keep natural proportional size at ~300 dpi, capped neatly
    w_in = min(5.9, (w_px / 300.0) * 0.92)
    return out_png, w_in


def add_equation_block(doc: Document, tex_eq: str, eq_num: int) -> None:
    eq_png, w_in = render_display_eq_png(tex_eq, eq_num)
    tbl = doc.add_table(rows=1, cols=2)
    tbl.alignment = WD_TABLE_ALIGNMENT.CENTER
    set_borderless_table(tbl)
    set_table_fixed_layout(tbl, 7.0, [6.25, 0.75])

    trPr = tbl.rows[0]._tr.get_or_add_trPr()
    trPr.append(parse_xml(f'<w:cantSplit {nsdecls("w")}/>'))

    c0, c1 = tbl.cell(0, 0), tbl.cell(0, 1)
    set_cell_margins(c0, 35, 35, 30, 30)
    set_cell_margins(c1, 35, 35, 20, 20)
    c0.vertical_alignment = WD_ALIGN_VERTICAL.CENTER
    c1.vertical_alignment = WD_ALIGN_VERTICAL.CENTER

    p0 = c0.paragraphs[0]
    p0.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p0.paragraph_format.space_before = Pt(3)
    p0.paragraph_format.space_after = Pt(3)
    p0.add_run().add_picture(str(eq_png), width=Inches(w_in))

    p1 = c1.paragraphs[0]
    p1.alignment = WD_ALIGN_PARAGRAPH.RIGHT
    p1.paragraph_format.space_before = Pt(3)
    p1.paragraph_format.space_after = Pt(3)
    rn = p1.add_run(f"({eq_num})")
    rn.font.size = Pt(10.0)
    rn.font.color.rgb = SLATE


def _read_braced(s: str, idx: int) -> tuple[str, int]:
    depth = 0
    start = idx + 1
    i = idx
    while i < len(s):
        if s[i] == "{":
            depth += 1
        elif s[i] == "}":
            depth -= 1
            if depth == 0:
                return s[start:i], i + 1
        i += 1
    return s[start:], len(s)


def _read_atom(s: str, idx: int) -> tuple[str, int]:
    if idx >= len(s):
        return "", idx
    if s[idx] == "{":
        return _read_braced(s, idx)
    if s[idx] == "\\":
        m = re.match(r"\\([A-Za-z]+|.)", s[idx:])
        if m:
            cmd_tok = m.group(0)
            nxt = idx + len(cmd_tok)
            if nxt < len(s) and s[nxt] == "{" and m.group(1) in {"mathrm", "text", "mathbf", "tilde", "sqrt"}:
                inner, nxt2 = _read_braced(s, nxt)
                return f"{cmd_tok}{{{inner}}}", nxt2
            return cmd_tok, nxt
    return s[idx], idx + 1


def _emit_styled_run(
    p,
    txt: str,
    base_pt: float,
    base_color: RGBColor | None,
    bold: bool = False,
    italic: bool = False,
    script: str | None = None,
) -> None:
    if not txt:
        return
    r = p.add_run(txt.replace(STAR_SENTINEL, "*"))
    r.font.size = Pt(base_pt)
    if bold:
        r.bold = True
    if italic:
        r.italic = True
    if script == "sup":
        r.font.superscript = True
    elif script == "sub":
        r.font.subscript = True
    if base_color is not None:
        r.font.color.rgb = base_color


def _consume_scripts(p, expr, idx, base_pt, base_color, bold=False, upright=False) -> int:
    while idx < len(expr) and expr[idx] in {"_", "^"}:
        kind = "sub" if expr[idx] == "_" else "sup"
        arg, idx = _read_atom(expr, idx + 1)
        _emit_math_chunk(p, arg, base_pt, base_color, bold=bold, upright=upright, script=kind)
    return idx


def _emit_math_chunk(p, expr, base_pt, base_color, bold=False, upright=False, script=None) -> None:
    i = 0
    n = len(expr)
    while i < n:
        ch = expr[i]
        if ch == "{":
            inner, i = _read_braced(expr, i)
            _emit_math_chunk(p, inner, base_pt, base_color, bold=bold, upright=upright, script=script)
            continue
        if ch == "\\":
            if i + 1 < n and expr[i + 1] in {",", " ", ";", ":"}:
                _emit_styled_run(p, " ", base_pt, base_color, bold=bold, italic=False, script=script)
                i += 2
                continue
            if i + 1 < n and expr[i + 1] in {"%", "{", "}"}:
                out = expr[i + 1]
                _emit_styled_run(p, out, base_pt, base_color, bold=bold, italic=False, script=script)
                i += 2
                continue
            m = re.match(r"\\([A-Za-z]+)", expr[i:])
            if m:
                cmd = m.group(1)
                i += len(m.group(0))
                if cmd in {"mathrm", "text"} and i < n and expr[i] == "{":
                    inner, i = _read_braced(expr, i)
                    _emit_math_chunk(p, inner, base_pt, base_color, bold=bold, upright=True, script=script)
                elif cmd == "mathbf" and i < n and expr[i] == "{":
                    inner, i = _read_braced(expr, i)
                    _emit_math_chunk(p, inner, base_pt, base_color, bold=True, upright=True, script=script)
                elif cmd == "tilde" and i < n and expr[i] == "{":
                    inner, i = _read_braced(expr, i)
                    _emit_styled_run(p, inner + "\u0303", base_pt, base_color, bold=bold, italic=True, script=script)
                elif cmd == "sqrt" and i < n and expr[i] == "{":
                    inner, i = _read_braced(expr, i)
                    _emit_styled_run(p, "√(", base_pt, base_color, bold=bold, italic=False, script=script)
                    _emit_math_chunk(p, inner, base_pt, base_color, bold=bold, upright=upright, script=script)
                    _emit_styled_run(p, ")", base_pt, base_color, bold=bold, italic=False, script=script)
                elif cmd == "frac" and i < n and expr[i] == "{":
                    num, i = _read_braced(expr, i)
                    den, i = _read_braced(expr, i) if i < n and expr[i] == "{" else ("", i)
                    _emit_math_chunk(p, num, base_pt, base_color, bold=bold, upright=upright, script=script)
                    _emit_styled_run(p, "/", base_pt, base_color, bold=bold, italic=False, script=script)
                    _emit_math_chunk(p, den, base_pt, base_color, bold=bold, upright=upright, script=script)
                else:
                    sym = GREEK_AND_SYMBOLS.get(cmd, cmd)
                    _emit_styled_run(p, sym, base_pt, base_color, bold=bold, italic=False, script=script)
                i = _consume_scripts(p, expr, i, base_pt, base_color, bold=bold, upright=upright)
                continue
        if ch in {"_", "^"}:
            i = _consume_scripts(p, expr, i, base_pt, base_color, bold=bold, upright=upright)
            continue
        if ch == "~":
            _emit_styled_run(p, " ", base_pt, base_color, bold=bold, italic=False, script=script)
            i += 1
            continue
        if ch.isalpha() and not upright:
            j = i
            while j < n and expr[j].isalpha():
                j += 1
            word = expr[i:j]
            if word in UPRIGHT_WORDS:
                _emit_styled_run(p, word, base_pt, base_color, bold=bold, italic=False, script=script)
            elif len(word) == 1:
                _emit_styled_run(p, word, base_pt, base_color, bold=bold, italic=True, script=script)
            else:
                _emit_styled_run(p, word, base_pt, base_color, bold=bold, italic=not word.isupper(), script=script)
            i = j
        else:
            j = i + 1
            while j < n and expr[j] not in {"_", "^", "\\", "{", "}", "~"} and not (expr[j].isalpha() and not upright):
                j += 1
            chunk = expr[i:j].replace("-", "−") if not upright else expr[i:j]
            _emit_styled_run(p, chunk, base_pt, base_color, bold=bold, italic=False, script=script)
            i = j
        i = _consume_scripts(p, expr, i, base_pt, base_color, bold=bold, upright=upright)


def add_formatted_runs(
    p,
    text: str,
    base_pt: float = 10.0,
    base_color: RGBColor | None = SLATE,
    bold: bool = False,
    italic: bool = False,
) -> None:
    text = text.replace(r"\*", STAR_SENTINEL)
    tokens = re.split(r"(\*\*[^*]+\*\*|\$[^$\n]+\$|\*[^*]+\*|`[^`\n]+`)", text)
    for tok in tokens:
        if not tok:
            continue
        if tok.startswith("**") and tok.endswith("**"):
            add_formatted_runs(p, tok[2:-2], base_pt=base_pt, base_color=base_color, bold=True, italic=italic)
        elif tok.startswith("$") and tok.endswith("$"):
            _emit_math_chunk(p, tok[1:-1], base_pt, base_color, bold=bold, upright=False, script=None)
        elif tok.startswith("*") and tok.endswith("*"):
            add_formatted_runs(p, tok[1:-1], base_pt=base_pt, base_color=base_color, bold=bold, italic=True)
        elif tok.startswith("`") and tok.endswith("`"):
            r = p.add_run(tok[1:-1].replace(STAR_SENTINEL, "*"))
            r.font.name = "Consolas"
            r.font.size = Pt(max(7.0, base_pt - 1.0))
            if bold:
                r.bold = True
            if base_color is not None:
                r.font.color.rgb = base_color
        else:
            r = p.add_run(tok.replace(STAR_SENTINEL, "*"))
            r.font.size = Pt(base_pt)
            if bold:
                r.bold = True
            if italic:
                r.italic = True
            if base_color is not None:
                r.font.color.rgb = base_color


def _infer_col_weights(rows_raw: list[list[str]]) -> list[float]:
    ncols = len(rows_raw[0])
    weights = []
    for ci in range(ncols):
        max_len = 0
        for r in rows_raw:
            val = r[ci] if ci < len(r) else ""
            # Strip markdown/math commands for visual length estimate
            plain = re.sub(r"\\[A-Za-z]+", "", val)
            plain = re.sub(r"[*`${}]", "", plain)
            max_len = max(max_len, len(plain))
        weights.append(max(5.5, min(32.0, float(max_len) ** 0.72)))
    return weights


def add_inline_figure(doc: Document, fig_key: str, width_in: float = 6.75) -> None:
    fpath, label, caption = FIG_SPECS[fig_key]
    fp = doc.add_paragraph()
    fp.alignment = WD_ALIGN_PARAGRAPH.CENTER
    fp.paragraph_format.space_before = Pt(7)
    fp.paragraph_format.space_after = Pt(2)
    fp.paragraph_format.keep_with_next = True
    fp.add_run().add_picture(str(fpath), width=Inches(width_in))

    cp = doc.add_paragraph()
    cp.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
    cp.paragraph_format.space_before = Pt(1)
    cp.paragraph_format.space_after = Pt(8)
    cp.paragraph_format.line_spacing = 1.08
    add_formatted_runs(cp, f"**{label}** {caption}", base_pt=8.7, base_color=SLATE)


def build_docx_from_md(
    md_path: Path,
    out_docx: Path,
    header_text: str,
    footer_left: str,
    table_font_pt: float = 7.4,
) -> None:
    doc = Document()
    for sec in doc.sections:
        sec.top_margin = Inches(0.75)
        sec.bottom_margin = Inches(0.72)
        sec.left_margin = Inches(0.75)
        sec.right_margin = Inches(0.75)
        sec.header_distance = Inches(0.35)
        sec.footer_distance = Inches(0.35)
        configure_headers_footers(sec, header_text, footer_left)

    normal = doc.styles["Normal"]
    normal.font.name = "Calibri"
    normal.font.size = Pt(10.0)
    normal.font.color.rgb = SLATE
    normal.paragraph_format.space_after = Pt(4.5)
    normal.paragraph_format.line_spacing = 1.13

    lines = md_path.read_text(encoding="utf-8").splitlines()
    i = 0
    eq_num = 0
    while i < len(lines):
        ln = lines[i].rstrip()
        stripped = ln.strip()
        if not stripped or stripped == "---":
            i += 1
            continue

        # Inline figure marker [[FIGURE:FigX]]
        mfig = re.match(r"^\[\[FIGURE:(Fig\d+)\]\]$", stripped)
        if mfig:
            add_inline_figure(doc, mfig.group(1), width_in=6.85)
            i += 1
            continue

        # Display equation
        if stripped == "$$":
            mlines = []
            i += 1
            while i < len(lines) and lines[i].strip() != "$$":
                mlines.append(lines[i].strip())
                i += 1
            i += 1
            eq_num += 1
            add_equation_block(doc, " ".join(mlines), eq_num)
            continue

        # Headings (keep_with_next so no orphaned headings!)
        if ln.startswith("# "):
            p = doc.add_paragraph()
            p.paragraph_format.space_before = Pt(2)
            p.paragraph_format.space_after = Pt(6)
            p.paragraph_format.keep_with_next = True
            p.paragraph_format.line_spacing = 1.15
            add_formatted_runs(p, ln[2:].strip(), base_pt=15.0, base_color=NAVY, bold=True)
            i += 1
            continue
        if ln.startswith("## "):
            p = doc.add_paragraph()
            p.paragraph_format.space_before = Pt(10)
            p.paragraph_format.space_after = Pt(3.5)
            p.paragraph_format.keep_with_next = True
            pBdr = parse_xml(f'<w:pBdr {nsdecls("w")}><w:bottom w:val="single" w:sz="4" w:space="1" w:color="CBD5E1"/></w:pBdr>')
            p._p.get_or_add_pPr().append(pBdr)
            add_formatted_runs(p, ln[3:].strip(), base_pt=12.0, base_color=NAVY, bold=True)
            i += 1
            continue
        if ln.startswith("### "):
            p = doc.add_paragraph()
            p.paragraph_format.space_before = Pt(7.5)
            p.paragraph_format.space_after = Pt(2.5)
            p.paragraph_format.keep_with_next = True
            add_formatted_runs(p, ln[4:].strip(), base_pt=10.5, base_color=ACCENT, bold=True)
            i += 1
            continue

        # Markdown Tables
        if stripped.startswith("|") and i + 1 < len(lines) and lines[i + 1].strip().startswith("|---"):
            tbl_lines = []
            while i < len(lines) and lines[i].strip().startswith("|"):
                tbl_lines.append(lines[i].strip())
                i += 1
            rows_raw = [
                [c.strip() for c in row.strip("|").split("|")]
                for idx_r, row in enumerate(tbl_lines)
                if idx_r != 1
            ]
            if rows_raw:
                ncols = len(rows_raw[0])
                t = doc.add_table(rows=len(rows_raw), cols=ncols)
                t.alignment = WD_TABLE_ALIGNMENT.CENTER
                set_table_borders(t)
                col_w = _infer_col_weights(rows_raw)
                set_table_fixed_layout(t, 7.0, col_w)
                keep_whole = len(rows_raw) <= 12
                for r_i, row_vals in enumerate(rows_raw):
                    trPr = t.rows[r_i]._tr.get_or_add_trPr()
                    trPr.append(parse_xml(f'<w:cantSplit {nsdecls("w")}/>'))
                    if r_i == 0:
                        trPr.append(parse_xml(f'<w:tblHeader {nsdecls("w")}/>'))
                    for c_i in range(ncols):
                        val = row_vals[c_i] if c_i < len(row_vals) else ""
                        cell = t.cell(r_i, c_i)
                        cell.vertical_alignment = WD_ALIGN_VERTICAL.CENTER
                        set_cell_margins(cell, top=42, bottom=42, left=60, right=60)
                        if r_i == 0:
                            set_cell_shading(cell, "1B365D")
                        elif r_i % 2 == 0:
                            set_cell_shading(cell, "F8FAFC")
                        cp = cell.paragraphs[0]
                        cp.paragraph_format.space_before = Pt(0.5)
                        cp.paragraph_format.space_after = Pt(0.5)
                        cp.paragraph_format.line_spacing = 1.05
                        if keep_whole and r_i < len(rows_raw) - 1:
                            cp.paragraph_format.keep_with_next = True
                        elif r_i == 0:
                            cp.paragraph_format.keep_with_next = True
                        add_formatted_runs(
                            cp,
                            val,
                            base_pt=table_font_pt,
                            base_color=RGBColor(255, 255, 255) if r_i == 0 else SLATE,
                            bold=(r_i == 0),
                        )
                sp = doc.add_paragraph()
                sp.paragraph_format.space_before = Pt(0)
                sp.paragraph_format.space_after = Pt(3)
            continue

        # Table captions -> keep with table!
        if re.match(r"^\*\*Table\s+(S?\d+)\.\*\*", stripped):
            p = doc.add_paragraph()
            p.alignment = WD_ALIGN_PARAGRAPH.LEFT
            p.paragraph_format.space_before = Pt(7)
            p.paragraph_format.space_after = Pt(3)
            p.paragraph_format.keep_with_next = True
            p.paragraph_format.line_spacing = 1.08
            add_formatted_runs(p, stripped, base_pt=9.1, base_color=NAVY)
            i += 1
            continue

        # Footnote line starting with \*
        if stripped.startswith(r"\*"):
            p = doc.add_paragraph()
            p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
            p.paragraph_format.space_before = Pt(0)
            p.paragraph_format.space_after = Pt(5)
            p.paragraph_format.line_spacing = 1.06
            add_formatted_runs(p, stripped, base_pt=8.2, base_color=MUTED)
            i += 1
            continue

        # Bullet / Numbered lists
        if ln.startswith("- ") or re.match(r"^\d+\.\s", ln):
            if ln.startswith("- "):
                content = ln[2:].strip()
                p = doc.add_paragraph(style="List Bullet")
            else:
                content = ln.strip()
                p = doc.add_paragraph()
                p.paragraph_format.left_indent = Inches(0.22)
                p.paragraph_format.first_line_indent = Inches(-0.14)
            p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
            p.paragraph_format.space_after = Pt(2.6)
            p.paragraph_format.line_spacing = 1.11
            add_formatted_runs(p, content, base_pt=9.6)
            i += 1
            continue

        # Normal paragraph (keep compact metadata lines left-aligned)
        p = doc.add_paragraph()
        is_meta = bool(re.match(r"^\*\*(Target Journal|Article Type|Authors|Affiliation|Corresponding Author|Date|To|Subject|Manuscript Title):", stripped))
        p.alignment = WD_ALIGN_PARAGRAPH.LEFT if is_meta else WD_ALIGN_PARAGRAPH.JUSTIFY
        p.paragraph_format.space_after = Pt(1.8 if is_meta else 4.5)
        add_formatted_runs(p, stripped, base_pt=9.5 if is_meta else 10.0)
        i += 1

    doc.save(str(out_docx))
    print(f"Wrote DOCX: {out_docx.name}")


def export_pdf_via_word(docx_path: Path, pdf_path: Path) -> None:
    import win32com.client as wc

    word = wc.DispatchEx("Word.Application")
    word.Visible = False
    word.DisplayAlerts = 0
    try:
        doc = word.Documents.Open(str(docx_path.resolve()), ReadOnly=True)
        doc.Fields.Update()
        doc.ExportAsFixedFormat(
            OutputFileName=str(pdf_path.resolve()),
            ExportFormat=17,
            OpenAfterExport=False,
            OptimizeFor=0,
        )
        doc.Close(False)
        print(f"Wrote PDF:  {pdf_path.name}")
    finally:
        word.Quit()


TEX_UNICODE_MAP = {
    "²": r"$^2$",
    "³": r"$^3$",
    "°": r"$^\circ$",
    "×": r"$\times$",
    "→": r"$\rightarrow$",
    "±": r"$\pm$",
    "–": "--",
    "—": "---",
    "≤": r"$\le$",
    "≥": r"$\ge$",
    "γ": r"$\gamma$",
    "ζ": r"$\zeta$",
    "ξ": r"$\xi$",
    "σ": r"$\sigma$",
    "ρ": r"$\rho$",
    "φ": r"$\phi$",
    "θ": r"$\theta$",
    "Δ": r"$\Delta$",
    "μ": r"$\mu$",
    "α": r"$\alpha$",
    "τ": r"$\tau$",
    "†": r"$\dagger$",
}


def _escape_plain_tex(text: str) -> str:
    text = text.replace(STAR_SENTINEL, "*")
    text = text.replace("\\", r"\textbackslash{}")
    for ch, rep in [("%", r"\%"), ("&", r"\&"), ("_", r"\_"), ("#", r"\#")]:
        text = text.replace(ch, rep)
    for uc, rep in TEX_UNICODE_MAP.items():
        text = text.replace(uc, rep)
    return text


def md_to_tex_inline(s: str) -> str:
    """Recursively convert Markdown inline bold/italic/code + $math$ cleanly to LaTeX."""
    s = s.replace(r"\*", STAR_SENTINEL)
    tokens = re.split(r"(\*\*[^*]+\*\*|\$[^$\n]+\$|\*[^*]+\*|`[^`\n]+`)", s)
    out = []
    for tok in tokens:
        if not tok:
            continue
        if tok.startswith("**") and tok.endswith("**"):
            out.append(r"\textbf{" + md_to_tex_inline(tok[2:-2]) + "}")
        elif tok.startswith("$") and tok.endswith("$"):
            out.append(tok)
        elif tok.startswith("*") and tok.endswith("*"):
            out.append(r"\textit{" + md_to_tex_inline(tok[1:-1]) + "}")
        elif tok.startswith("`") and tok.endswith("`"):
            out.append(r"\texttt{" + _escape_plain_tex(tok[1:-1]) + "}")
        else:
            out.append(_escape_plain_tex(tok))
    return "".join(out)


def build_elsarticle_tex(md_path: Path, tex_path: Path) -> None:
    raw = md_path.read_text(encoding="utf-8")
    title = raw.splitlines()[0].lstrip("# ").strip()
    hl = [l[2:].strip() for l in raw.split("## Highlights")[1].split("---")[0].splitlines() if l.startswith("- ")]
    ab = raw.split("## Abstract")[1].split("**Keywords:**")[0].strip()
    kw_raw = raw.split("**Keywords:**")[1].split("---")[0].strip().rstrip(".")
    kw_tex = r" \sep ".join(md_to_tex_inline(k.strip()) for k in kw_raw.split(";") if k.strip())

    body_part = raw.split("## 1. Introduction", 1)[1]
    body_main, refs_part = body_part.split("## References", 1)

    body_tex: list[str] = [r"\section{Introduction}"]
    md_lines = body_main.splitlines()
    idx = 0
    pending_table_caption: tuple[str, str] | None = None
    while idx < len(md_lines):
        ln = md_lines[idx].strip()
        if not ln or ln == "---":
            idx += 1
            continue

        # Inline Figure right inside its section!
        mfig = re.match(r"^\[\[FIGURE:(Fig\d+)\]\]$", ln)
        if mfig:
            fkey = mfig.group(1)
            fpath, _, cap_txt = FIG_SPECS[fkey]
            rel_path = f"../figures/{fpath.name}"
            fnum = fkey.replace("Fig", "")
            body_tex += [
                r"\begin{figure}[htbp]",
                r"\centering",
                rf"\includegraphics[width=0.98\linewidth]{{{rel_path}}}",
                rf"\caption{{{md_to_tex_inline(cap_txt)}}}",
                rf"\label{{fig:{fnum}}}",
                r"\end{figure}",
                "",
            ]
            idx += 1
            continue

        if ln == "$$":
            mlines = []
            idx += 1
            while idx < len(md_lines) and md_lines[idx].strip() != "$$":
                mlines.append(md_lines[idx].strip())
                idx += 1
            idx += 1
            body_tex += [r"\begin{equation}", " ".join(mlines), r"\end{equation}", ""]
            continue

        if ln.startswith("## "):
            title_s = re.sub(r"^\d+\.\s*", "", ln[3:].strip())
            body_tex.append(rf"\section{{{md_to_tex_inline(title_s)}}}")
            idx += 1
            continue
        if ln.startswith("### "):
            title_s = re.sub(r"^\d+\.\d+\s*", "", ln[4:].strip())
            body_tex.append(rf"\subsection{{{md_to_tex_inline(title_s)}}}")
            idx += 1
            continue

        # Capture Table caption to attach directly inside \begin{table}
        mtab = re.match(r"^\*\*Table\s+(\d+)\.\*\*\s*(.*)$", ln)
        if mtab:
            pending_table_caption = (mtab.group(1), mtab.group(2).strip())
            idx += 1
            continue

        if ln.startswith("|") and idx + 1 < len(md_lines) and md_lines[idx + 1].strip().startswith("|---"):
            tlines = []
            while idx < len(md_lines) and md_lines[idx].strip().startswith("|"):
                tlines.append(md_lines[idx].strip())
                idx += 1
            rows = [[c.strip() for c in r.strip("|").split("|")] for j, r in enumerate(tlines) if j != 1]
            ncols = len(rows[0])
            col_spec = "l" * ncols
            body_tex.append(r"\begin{table}[htbp]")
            body_tex.append(r"\centering")
            if pending_table_caption is not None:
                tnum, tcap = pending_table_caption
                body_tex.append(rf"\caption{{{md_to_tex_inline(tcap)}}}")
                body_tex.append(rf"\label{{tab:{tnum}}}")
                pending_table_caption = None
            body_tex.append(r"\resizebox{\linewidth}{!}{%")
            body_tex.append(rf"\begin{{tabular}}{{{col_spec}}}")
            body_tex.append(r"\toprule")
            for ri, rv in enumerate(rows):
                cells = [md_to_tex_inline(c) for c in rv]
                body_tex.append(" & ".join(cells) + r" \\")
                if ri == 0:
                    body_tex.append(r"\midrule")
            body_tex += [r"\bottomrule", r"\end{tabular}%", r"}", r"\end{table}", ""]
            continue

        if ln.startswith(r"\*"):
            body_tex.append(r"{\footnotesize " + md_to_tex_inline(ln) + r"}\par\smallskip")
            idx += 1
            continue

        if ln.startswith("- ") or re.match(r"^\d+\.\s", ln):
            item_t = re.sub(r"^(-\s+|\d+\.\s+)", "", ln)
            body_tex.append(r"\noindent $\bullet$ " + md_to_tex_inline(item_t) + r"\par")
            idx += 1
            continue

        body_tex.append(md_to_tex_inline(ln) + "\n")
        idx += 1

    # Parse authors, affiliation, and email directly from Revised_Manuscript_Final.md header (no hardcoded placeholders!)
    m_auth = re.search(r"\*\*Authors:\*\*\s*(.+)", raw)
    m_aff = re.search(r"\*\*Affiliation:\*\*\s*(.+)", raw)
    m_mail = re.search(r"\*\*Corresponding Author:\*\*\s*(.+)", raw)
    auth_raw = m_auth.group(1).strip() if m_auth else "[AUTHOR_LIST]"
    aff_raw = m_aff.group(1).strip() if m_aff else "[AFFILIATION]"
    mail_raw = m_mail.group(1).strip() if m_mail else "[EMAIL]"
    tex_authors = []
    for a_i, a_name in enumerate(x.strip() for x in auth_raw.split(",") if x.strip()):
        is_cor = a_name.endswith("*")
        clean = a_name.rstrip("*").strip()
        if is_cor:
            tex_authors.append(rf"\author[inst1]{{{md_to_tex_inline(clean)}\corref{{cor1}}}}")
            tex_authors.append(rf"\ead{{{mail_raw}}}")
        else:
            tex_authors.append(rf"\author[inst1]{{{md_to_tex_inline(clean)}}}")
    if not tex_authors:
        tex_authors = [r"\author[inst1]{[AUTHOR_LIST]}"]

    tex = [
        r"\documentclass[preprint,12pt,number]{elsarticle}",
        r"\usepackage[utf8]{inputenc}",
        r"\usepackage{amsmath,amssymb,graphicx,booktabs,hyperref,lineno}",
        r"\journal{Soil Dynamics and Earthquake Engineering}",
        r"",
        r"\begin{document}",
        r"\begin{frontmatter}",
        rf"\title{{{md_to_tex_inline(title)}}}",
    ] + tex_authors + [
        r"\cortext[cor1]{Corresponding author.}",
        rf"\affiliation[inst1]{{organization={{{md_to_tex_inline(aff_raw)}}}}}",
        r"",
        r"\begin{highlights}",
    ]
    for h in hl:
        tex.append(rf"\item {md_to_tex_inline(h)}")
    tex += [
        r"\end{highlights}",
        r"",
        r"\begin{abstract}",
        md_to_tex_inline(ab),
        r"\end{abstract}",
        r"",
        r"\begin{keyword}",
        kw_tex,
        r"\end{keyword}",
        r"\end{frontmatter}",
        r"\linenumbers",
        r"",
    ] + body_tex
    ref_lines = [
        rline.strip()
        for rline in refs_part.splitlines()
        if re.match(r"^(\d+)\.\s+(.*)$", rline.strip())
    ]
    bib_width = "99" if len(ref_lines) >= 10 else "9"
    tex += [
        rf"\begin{{thebibliography}}{{{bib_width}}}",
    ]
    for rline in ref_lines:
        m = re.match(r"^(\d+)\.\s+(.*)$", rline)
        if m:
            tex.append(rf"\bibitem{{ref{m.group(1)}}} {md_to_tex_inline(m.group(2))}")
    tex += [r"\end{thebibliography}", r"\end{document}"]
    tex_path.write_text("\n".join(tex), encoding="utf-8")
    print(f"Wrote TeX:  {tex_path.name}")


def main() -> None:
    ms_md = FINAL_DIR / "Revised_Manuscript_Final.md"
    si_md = FINAL_DIR / "Supplementary_Information.md"
    cl_md = FINAL_DIR / "Cover_Letter_to_Editor_SDEE.md"

    ms_docx = FINAL_DIR / "Full_Q1_Publishable_Manuscript.docx"
    ms_pdf = FINAL_DIR / "Full_Q1_Publishable_Manuscript.pdf"
    si_docx = FINAL_DIR / "Supplementary_Information.docx"
    si_pdf = FINAL_DIR / "Supplementary_Information.pdf"
    cl_docx = FINAL_DIR / "Cover_Letter_to_Editor_SDEE.docx"
    cl_pdf = FINAL_DIR / "Cover_Letter_to_Editor_SDEE.pdf"
    ms_tex = FINAL_DIR / "Full_Q1_Publishable_Manuscript.tex"

    build_docx_from_md(
        ms_md, ms_docx,
        header_text="Kathmandu Valley SHM–SSI Study  |  Soil Dynamics and Earthquake Engineering",
        footer_left="Manuscript Draft",
        table_font_pt=7.3,
    )
    export_pdf_via_word(ms_docx, ms_pdf)

    build_docx_from_md(
        si_md, si_docx,
        header_text="Supplementary Information  |  Kathmandu Valley SHM–SSI Study",
        footer_left="Supplementary Information",
        table_font_pt=7.2,
    )
    export_pdf_via_word(si_docx, si_pdf)

    build_docx_from_md(
        cl_md, cl_docx,
        header_text="Cover Letter  |  Soil Dynamics and Earthquake Engineering",
        footer_left="Cover Letter",
        table_font_pt=8.5,
    )
    export_pdf_via_word(cl_docx, cl_pdf)

    build_elsarticle_tex(ms_md, ms_tex)


if __name__ == "__main__":
    main()
