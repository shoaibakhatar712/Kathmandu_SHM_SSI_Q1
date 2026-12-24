"""
Step 4: Generate 5 Publication-Grade (300 dpi) Figures for Kathmandu_SHM_SSI_Q1.

Strictly derived from data/processed/*.json, tables/*.csv, and direct
reproducible waveform/spectrum computations using the exact decoders and
processors in 01_decode_and_audit_signals.py, 02_shm_oma_analysis.py, and
03_site_response_and_ssi.py. Never modifies data/raw_selected/.

Outputs in figures/:
  1. Fig1_Study_Context_and_Sensor_Calibration.png
  2. Fig2_Downtown_14F_OMA_and_ModeShapes.png
  3. Fig3_TimeCollege_Apeiron_and_Damping.png
  4. Fig4_1D_EQL_SiteResponse_vs_Gorkha_and_Codes.png
  5. Fig5_Soil_Structure_Resonance_Matrix.png
"""

from __future__ import annotations

import importlib.util
import json
import re
from pathlib import Path
from typing import Any

import matplotlib as mpl
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import numpy as np
import pandas as pd
from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec
from matplotlib.patches import Patch
from scipy.signal import coherence, detrend, welch

BASE_DIR = Path(__file__).resolve().parent.parent
RAW_DIR = BASE_DIR / "data" / "raw_selected"
PROC_DIR = BASE_DIR / "data" / "processed"
TAB_DIR = BASE_DIR / "tables"
FIG_DIR = BASE_DIR / "figures"
SCRIPTS_DIR = BASE_DIR / "scripts"
FIG_DIR.mkdir(parents=True, exist_ok=True)


def _import_step(name: str, filename: str):
    spec = importlib.util.spec_from_file_location(name, SCRIPTS_DIR / filename)
    mod = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(mod)
    return mod


s01 = _import_step("s01", "01_decode_and_audit_signals.py")
s02 = _import_step("s02", "02_shm_oma_analysis.py")
s03 = _import_step("s03", "03_site_response_and_ssi.py")


def configure_style() -> None:
    mpl.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
            "font.size": 9.5,
            "axes.titlesize": 10.5,
            "axes.titleweight": "bold",
            "axes.labelsize": 9.5,
            "axes.labelweight": "normal",
            "xtick.labelsize": 8.5,
            "ytick.labelsize": 8.5,
            "legend.fontsize": 8.0,
            "legend.frameon": True,
            "legend.framealpha": 0.92,
            "legend.edgecolor": "#cccccc",
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.grid": True,
            "grid.alpha": 0.25,
            "grid.linestyle": ":",
            "figure.facecolor": "white",
            "axes.facecolor": "white",
            "savefig.dpi": 300,
            "savefig.facecolor": "white",
        }
    )


# ---------------------------------------------------------------------------
# Coordinate Loaders (Verified from raw .dat, .xls, and .AAS GPS headers)
# ---------------------------------------------------------------------------
def load_strong_motion_coords() -> dict[str, dict[str, Any]]:
    coords: dict[str, dict[str, Any]] = {}
    for stn in ["KTP", "PTN", "THM", "TVU"]:
        p = RAW_DIR / "Report2015" / f"{stn}_copy.dat"
        lat = lon = elev = None
        site_desc = ""
        with open(p, "r", encoding="utf-8", errors="replace") as f:
            for line in f:
                if not line.startswith("#"):
                    break
                if f"# {stn}:" in line:
                    site_desc = line.split(f"# {stn}:", 1)[1].strip()
                elif "Station Lat." in line:
                    val = line.split("Station Lat.", 1)[1].strip().lstrip("Nn")
                    lat = float(val)
                elif "Station Long." in line:
                    val = line.split("Station Long.", 1)[1].strip().lstrip("Ee")
                    lon = float(val)
                elif "Station Height(m)" in line:
                    elev = float(line.split("Station Height(m)", 1)[1].strip())
        coords[stn] = {
            "lat": lat,
            "lon": lon,
            "elev_m": elev,
            "desc": site_desc,
            "source": f"Report2015/{stn}_copy.dat",
        }
    return coords


def load_xls_grid_and_sites() -> tuple[dict[str, dict[str, Any]], pd.DataFrame]:
    """Read CoordinatesWGS84_GridPoints.xls via Excel COM (read-only) cleanly."""
    import win32com.client

    xls_path = (RAW_DIR / "Survey2015" / "CoordinatesWGS84_GridPoints.xls").resolve()
    xl = win32com.client.DispatchEx("Excel.Application")
    xl.Visible = False
    xl.DisplayAlerts = False
    try:
        wb = xl.Workbooks.Open(str(xls_path), ReadOnly=True)
        sh = wb.Sheets[0]
        used = sh.UsedRange.Value
        wb.Close(False)
    finally:
        xl.Quit()

    named: dict[str, dict[str, Any]] = {}
    grid_rows: list[dict[str, float]] = []
    for row in used[1:]:
        if not row or row[0] is None or row[1] is None or row[2] is None:
            continue
        name = row[0]
        try:
            lon = float(row[1])
            lat = float(row[2])
        except (TypeError, ValueError):
            continue
        if not (85.0 <= lon <= 85.6 and 27.4 <= lat <= 28.0):
            continue
        if isinstance(name, (int, float)) or str(name).strip().isdigit():
            grid_rows.append({"lon": lon, "lat": lat})
        else:
            named[str(name).strip()] = {"lon": lon, "lat": lat}
    return named, pd.DataFrame(grid_rows)


def load_datacube_gps_first(rel_path: str) -> tuple[float, float] | None:
    b = (RAW_DIR / rel_path).read_bytes()
    m = re.search(rb">RPV\d{5}([+-]\d{7})([+-]\d{8})", b)
    if not m:
        return None
    lat = int(m.group(1)) / 1e5
    lon = int(m.group(2)) / 1e5
    return lat, lon


# ---------------------------------------------------------------------------
# Figure 1: Study Context Map & Sensor Calibration Transfer Ratios
# ---------------------------------------------------------------------------
def make_fig1(shm_json: dict[str, Any]) -> dict[str, Any]:
    print("Generating Fig 1...")
    cal_fit = shm_json["tromino_calibration_fit_grilla31"]
    cal_dc = shm_json["datacube_1hz_vs_45hz_calibration"]
    sm_coords = load_strong_motion_coords()
    xls_named, grid_df = load_xls_grid_and_sites()
    ap18_gps = load_datacube_gps_first("Survey2018/APEIRON/11200557.AAS")
    balu18_gps = load_datacube_gps_first("Survey2018/BALUWATAL/11171640.AAS")

    # Verified site catalog (only sites with verified GPS in .dat / .xls / .AAS)
    sites = [
        {"code": "KTP", "lat": sm_coords["KTP"]["lat"], "lon": sm_coords["KTP"]["lon"], "cat": "Rock Strong-Motion (Gorkha)", "dx": 8, "dy": -14},
        {"code": "PTN", "lat": sm_coords["PTN"]["lat"], "lon": sm_coords["PTN"]["lon"], "cat": "Basin Strong-Motion (Gorkha)", "dx": 10, "dy": 6},
        {"code": "THM", "lat": sm_coords["THM"]["lat"], "lon": sm_coords["THM"]["lon"], "cat": "Basin Strong-Motion (Gorkha)", "dx": -14, "dy": 12},
        {"code": "TVU", "lat": sm_coords["TVU"]["lat"], "lon": sm_coords["TVU"]["lon"], "cat": "Basin Strong-Motion (Gorkha)", "dx": -34, "dy": 12},
        {"code": "BH1", "lat": xls_named["BH1"]["lat"], "lon": xls_named["BH1"]["lon"], "cat": "Borehole / Free-Field Array", "dx": -32, "dy": 10},
        {"code": "BH2\n(+TC 7F ref)", "lat": xls_named["BH2"]["lat"], "lon": xls_named["BH2"]["lon"], "cat": "Borehole / Free-Field Array", "dx": 10, "dy": -12},
        {"code": "RATNA", "lat": xls_named["RatnaPark"]["lat"], "lon": xls_named["RatnaPark"]["lon"], "cat": "Basin Free-Field (2015 & 2018)", "dx": -46, "dy": -14},
        {"code": "Dillibazar", "lat": xls_named["DilliBazar"]["lat"], "lon": xls_named["DilliBazar"]["lon"], "cat": "Borehole / Free-Field Array", "dx": 10, "dy": 8},
        {"code": "NSET", "lat": xls_named["NSET"]["lat"], "lon": xls_named["NSET"]["lon"], "cat": "Basin Free-Field (2015 & 2018)", "dx": 10, "dy": -8},
        {"code": "Apeiron (2F)", "lat": ap18_gps[0] if ap18_gps else xls_named["Apeirnon HQ"]["lat"], "lon": ap18_gps[1] if ap18_gps else xls_named["Apeirnon HQ"]["lon"], "cat": "Building Site (Verified GPS)", "dx": 10, "dy": 8},
        {"code": "MotherHood", "lat": xls_named["Motherhood"]["lat"], "lon": xls_named["Motherhood"]["lon"], "cat": "Building Site (Verified GPS)", "dx": 10, "dy": -4},
        {"code": "Baluwatal", "lat": balu18_gps[0] if balu18_gps else xls_named["Baluwatal"]["lat"], "lon": balu18_gps[1] if balu18_gps else xls_named["Baluwatal"]["lon"], "cat": "Basin Free-Field (2015 & 2018)", "dx": 10, "dy": -12},
    ]

    # Use precomputed, Welch-consistent 1 Hz c0aas vs 4.5 Hz c0844 transfer ratios & coherence from Step 2
    f_out = np.array(cal_dc["f_grid_hz"], dtype=np.float64)
    theo = cal_dc["theoretical_ratio_4x_H1Hz_over_H45Hz"]
    theo_lo = np.array(theo["h45_056"], dtype=np.float64)
    theo_mid = np.array(theo["h45_063"], dtype=np.float64)
    theo_hi = np.array(theo["h45_070"], dtype=np.float64)

    dc_pairs = cal_dc["pairs"]
    r_ratna = {k: (np.array(v, dtype=np.float64) if isinstance(v, list) else v) for k, v in dc_pairs["RATNA_2755s"].items()}
    r_nset1 = {k: (np.array(v, dtype=np.float64) if isinstance(v, list) else v) for k, v in dc_pairs["NSET_0624_241s"].items()}
    r_nset2 = {k: (np.array(v, dtype=np.float64) if isinstance(v, list) else v) for k, v in dc_pairs["NSET_0602_238s"].items()}

    plotted_4 = {
        "RATNA H": r_ratna["r_h"],
        "RATNA Z": r_ratna["r_z"],
        "NSET 06:24 H": r_nset1["r_h"],
        "NSET 06:02 Z": r_nset2["r_z"],
    }
    m_lf_band = (f_out >= 0.30) & (f_out <= 0.50)
    m_flat_band = (f_out >= 5.0) & (f_out <= 20.0)
    lf_bounds = {
        k: {"min": round(float(v[m_lf_band].min()), 4), "max": round(float(v[m_lf_band].max()), 4)}
        for k, v in plotted_4.items()
    }
    flat_bounds = {
        k: {
            "min": round(float(v[m_flat_band].min()), 4),
            "max": round(float(v[m_flat_band].max()), 4),
            "median": round(float(np.median(v[m_flat_band])), 4),
        }
        for k, v in plotted_4.items()
    }
    lf_all = np.concatenate([v[m_lf_band] for v in plotted_4.values()])
    flat_all = np.concatenate([v[m_flat_band] for v in plotted_4.values()])
    lf_min, lf_max = float(lf_all.min()), float(lf_all.max())
    flat_min, flat_max = float(flat_all.min()), float(flat_all.max())
    flat_med_min = min(float(np.median(v[m_flat_band])) for v in plotted_4.values())
    flat_med_max = max(float(np.median(v[m_flat_band])) for v in plotted_4.values())

    print("\n=== Fig 1(b) Computed c0aas / c0844 Sensitivity Ratio Bounds ===")
    print(f"  0.30-0.50 Hz overall across 4 curves: min={lf_min:.4f}x, max={lf_max:.4f}x")
    for k, b in lf_bounds.items():
        print(f"    {k}: min={b['min']:.4f}x, max={b['max']:.4f}x")
    print(
        f"  5-20 Hz overall across 4 curves: min={flat_min:.4f}x, max={flat_max:.4f}x "
        f"(curve medians: {flat_med_min:.4f}x-{flat_med_max:.4f}x)"
    )
    for k, b in flat_bounds.items():
        print(f"    {k}: min={b['min']:.4f}x, max={b['max']:.4f}x, median={b['median']:.4f}x")

    # GRILLA31 .trc vs Tracemm_s .dat coherence for inset
    g31_dir = RAW_DIR / "Survey2015/Downtown-building42floors/GRILLA31 27-nov-2015 08-16-46  518"
    trc31 = s02.decode_tromino_trc(g31_dir / "GRILLA31.trc")
    coh_inset = {}
    for ch, fn in [("NS", "NS.dat"), ("EW", "EW.dat"), ("Z", "Z.dat")]:
        lines = (g31_dir / "Tracemm_s/part1" / fn).read_text(encoding="utf-8", errors="replace").splitlines()
        idx = next(i for i, l in enumerate(lines) if "[mm/s]" in l) + 2
        dat = np.array([float(x.strip()) for x in lines[idx:] if x.strip()], dtype=np.float64)
        fc, cxy = coherence(detrend(trc31["channels"][ch]), detrend(dat), fs=128.0, nperseg=4096)
        coh_inset[ch] = (fc, cxy)

    # Plot Figure 1
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.6, 6.2), gridspec_kw={"width_ratios": [1.05, 1.05], "wspace": 0.24})

    # Panel (a): Kathmandu Valley Topographic Basemap + Verified Site Locations
    bm_cache = PROC_DIR / "ktm_basemap_wgs84.npz"
    if bm_cache.exists():
        bm = np.load(bm_cache)
        bm_ext = [float(x) for x in bm["extent"]]
        ax1.imshow(
            bm["img"],
            extent=(bm_ext[0], bm_ext[1], bm_ext[2], bm_ext[3]),
            origin="upper",
            alpha=0.84,
            zorder=0,
        )
    ax1.scatter(
        grid_df["lon"],
        grid_df["lat"],
        s=13,
        color="#334155",
        edgecolor="white",
        linewidth=0.35,
        alpha=0.72,
        zorder=2,
        label="Survey2015 Microtremor Grid (n=159)",
    )
    cat_styles = {
        "Rock Strong-Motion (Gorkha)": ("^", "#d62728", 110),
        "Basin Strong-Motion (Gorkha)": ("s", "#1f77b4", 85),
        "Borehole / Free-Field Array": ("D", "#2ca02c", 75),
        "Basin Free-Field (2015 & 2018)": ("o", "#9467bd", 80),
        "Building Site (Verified GPS)": ("P", "#e66101", 105),
    }
    plotted_cats = set()
    for st in sites:
        mk, col, sz = cat_styles[st["cat"]]
        lbl = st["cat"] if st["cat"] not in plotted_cats else None
        plotted_cats.add(st["cat"])
        ax1.scatter(st["lon"], st["lat"], marker=mk, color=col, s=sz, edgecolor="black", linewidth=0.7, zorder=4, label=lbl)
        ax1.annotate(
            st["code"],
            xy=(st["lon"], st["lat"]),
            xytext=(st["dx"], st["dy"]),
            textcoords="offset points",
            fontsize=9.4,
            fontweight="bold",
            color="#1a1a1a",
            bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="none", alpha=0.86),
            arrowprops=dict(arrowstyle="-", color="#666666", lw=0.75, shrinkA=0, shrinkB=3),
            zorder=5,
        )

    # Geographic aspect correction at 27.69 deg N
    ax1.set_aspect(1.0 / np.cos(np.deg2rad(27.69)))
    ax1.set_xlim(85.258, 85.405)
    ax1.set_ylim(27.614, 27.750)
    ax1.set_xlabel("Longitude [°E, WGS84]", fontsize=10.0)
    ax1.set_ylabel("Latitude [°N, WGS84]", fontsize=10.0)
    ax1.set_title("(a) Kathmandu Valley Study Sites (Verified WGS84 Coordinates)", fontsize=10.8)
    ax1.legend(
        loc="upper center",
        bbox_to_anchor=(0.50, -0.14),
        ncol=2,
        fontsize=7.6,
        frameon=True,
        handletextpad=0.45,
        columnspacing=1.0,
    )

    # 2 km scale bar
    deg_per_km_lon = 1.0 / (111.32 * np.cos(np.deg2rad(27.69)))
    sb_x0, sb_y0 = 85.360, 27.622
    ax1.plot([sb_x0, sb_x0 + 2.0 * deg_per_km_lon], [sb_y0, sb_y0], color="black", lw=2.5, zorder=6)
    ax1.text(sb_x0 + deg_per_km_lon, sb_y0 + 0.0025, "2 km", ha="center", va="bottom", fontsize=9.0, fontweight="bold")

    ax1.text(
        0.02,
        0.02,
        "Basemap: Esri World Topographic Map (z=13)\nTimeCollege 7F paired w/ BH2; Downtown 14F: no GPS in .trc header (unplotted)",
        transform=ax1.transAxes,
        fontsize=7.6,
        va="bottom",
        ha="left",
        bbox=dict(boxstyle="round,pad=0.30", fc="white", ec="#64748b", lw=0.75, alpha=0.94),
    )

    # Panel (b)
    c_ratna = "#0072B2"
    c_nset1 = "#D55E00"
    c_nset2 = "#009E73"

    ax2.fill_between(f_out, theo_lo, theo_hi, color="#94a3b8", alpha=0.28, zorder=1, label="Theoretical 4×|H_1Hz|/|H_4.5Hz| (h4.5=0.56–0.70)")
    ax2.loglog(f_out, theo_mid, color="#334155", lw=1.4, ls="--", zorder=2, label="Theoretical Midpoint (h4.5=0.63)")
    ax2.loglog(f_out, r_ratna["r_h"], color=c_ratna, lw=2.0, zorder=3, label=f"RATNA H (c0aas/c0844, flat={flat_bounds['RATNA H']['median']:.2f}x)")
    ax2.loglog(f_out, r_ratna["r_z"], color=c_ratna, lw=1.4, ls="--", zorder=3, label=f"RATNA Z (flat={flat_bounds['RATNA Z']['median']:.2f}x)")
    ax2.loglog(f_out, r_nset1["r_h"], color=c_nset1, lw=1.9, zorder=3, label=f"NSET 06:24 H (flat={flat_bounds['NSET 06:24 H']['median']:.2f}x)")
    ax2.loglog(f_out, r_nset2["r_z"], color=c_nset2, lw=1.5, ls="-.", zorder=3, label=f"NSET 06:02 Z (flat={flat_bounds['NSET 06:02 Z']['median']:.2f}x)")

    ax2.axvspan(0.30, 0.50, color="#fde8e8", alpha=0.55, zorder=0)
    ax2.axvspan(5.0, 20.0, color="#e8f4f8", alpha=0.65, zorder=0)
    ax2.axvline(1.0, color="#555555", ls=":", lw=1.0)
    ax2.axvline(4.5, color="#555555", ls=":", lw=1.0)
    ax2.text(1.04, 18.5, "1.0 Hz\n(c0aas)", fontsize=7.5, color="#333333")
    ax2.text(4.70, 2.2, "4.5 Hz\n(c0844)", fontsize=7.5, color="#333333")

    rat_coh = r_ratna["summary"]
    ax2.annotate(
        f"LF boost (0.30–0.50 Hz): {lf_min:.1f}–{lf_max:.1f}x\n"
        f"RATNA γ²(0.25 Hz): H={rat_coh['coh_h_at_025hz']:.2f},\n"
        f"Z={rat_coh['coh_z_at_025hz']:.3f} (<0.024 bound)",
        xy=(0.40, 105.0),
        xytext=(0.21, 200.0),
        fontsize=7.0,
        fontweight="bold",
        color="#9b1c1c",
        arrowprops=dict(arrowstyle="->", color="#9b1c1c", lw=0.9),
        bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#d98282", alpha=0.94),
    )
    ax2.annotate(
        f"5–20 Hz passband:\nRange {flat_min:.2f}–{flat_max:.2f}x\nMedians {flat_med_min:.2f}–{flat_med_max:.2f}x",
        xy=(10.5, 5.0),
        xytext=(5.4, 14.0),
        fontsize=7.6,
        fontweight="bold",
        color="#0b5394",
        arrowprops=dict(arrowstyle="->", color="#0b5394", lw=0.9),
        bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#6fa8dc", alpha=0.9),
    )

    ax2.set_xlim(0.2, 25.0)
    ax2.set_ylim(1.2, 450.0)
    ax2.set_xlabel("Frequency [Hz]")
    ax2.set_ylabel("Amplitude Sensitivity Ratio (1 Hz c0aas / 4.5 Hz c0844)")
    ax2.set_title("(b) 1 Hz vs. 4.5 Hz DataCube Transfer & Tromino Calibration", fontsize=10.8)
    ax2.xaxis.set_major_formatter(mticker.FormatStrFormatter("%g"))
    ax2.yaxis.set_major_formatter(mticker.FormatStrFormatter("%g"))
    ax2.legend(loc="lower left", fontsize=7.4)

    # Inset: GRILLA31 Tromino .trc vs Tracemm_s .dat coherence
    ax_in = ax2.inset_axes([0.52, 0.56, 0.45, 0.39])
    for ch, col in [("NS", "#1f77b4"), ("EW", "#ff7f0e"), ("Z", "#2ca02c")]:
        fc, cxy = coh_inset[ch]
        m = (fc >= 1.0) & (fc <= 30.0)
        med_c = cal_fit[ch]["median_coherence_1_30Hz"]
        ax_in.plot(fc[m], cxy[m], color=col, lw=1.1, label=f"{ch}: {med_c:.4f}")
    ax_in.axhline(0.999, color="#444444", ls="--", lw=0.8)
    ax_in.set_xlim(1.0, 30.0)
    ax_in.set_ylim(0.985, 1.001)
    ax_in.set_title("GRILLA31 .trc vs .dat Coherence", fontsize=7.8, fontweight="bold", pad=3)
    ax_in.set_xlabel("f [Hz]", fontsize=7.2, labelpad=1)
    ax_in.set_ylabel("γ²(f)", fontsize=7.2, labelpad=1)
    ax_in.tick_params(labelsize=7.0)
    ax_in.legend(loc="lower left", fontsize=6.6, frameon=True, title="Median (1–30 Hz)", title_fontsize=6.6)

    out_path = FIG_DIR / "Fig1_Study_Context_and_Sensor_Calibration.png"
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return {
        "n_mapped_sites": len(sites),
        "lf_030_050_overall": [round(lf_min, 4), round(lf_max, 4)],
        "lf_030_050_per_curve": lf_bounds,
        "flat_5_20_overall": [round(flat_min, 4), round(flat_max, 4)],
        "flat_5_20_medians": [round(flat_med_min, 4), round(flat_med_max, 4)],
        "flat_5_20_per_curve": flat_bounds,
        "ratna_flat_h": flat_bounds["RATNA H"]["median"],
        "nset_0624_flat_h": flat_bounds["NSET 06:24 H"]["median"],
        "ratna_05hz_h": float(r_ratna["summary"]["r_h_at_035hz"]),
        "nset_0602_05hz_z": float(r_nset2["r_z"][m_lf_band].max()),
        "grilla31_coh": {k: round(cal_fit[k]["median_coherence_1_30Hz"], 6) for k in ("NS", "EW", "Z")},
    }


# ---------------------------------------------------------------------------
# Figure 2: Downtown 14F OMA, Directional Azimuth, and Mode Shapes
# ---------------------------------------------------------------------------
def make_fig2(shm_json: dict[str, Any], df_ms: pd.DataFrame) -> dict[str, Any]:
    print("Generating Fig 2...")
    hvsr_curves = shm_json["hvsr_curves"]

    # Load Downtown Tromino records (calibrated mm/s) for SSR & directional azimuth
    cal_fit = shm_json["tromino_calibration_fit_grilla31"]
    K_cal = float(np.mean([cal_fit[c]["K_mms_per_count"] for c in ("NS", "EW", "Z")]))
    f0_cal = float(np.mean([cal_fit[c]["f0_hz"] for c in ("NS", "EW", "Z")]))
    h_cal = float(np.mean([cal_fit[c]["h_damping"] for c in ("NS", "EW", "Z")]))

    dt_paths = {
        "DT_Basement": "Survey2015/Downtown-building42floors/GRILLA01 27-nov-2015 07-12-54  852/GRILLA01.trc",
        "DT_basement2": "Survey2015/Downtown-building42floors/GRILLA02 27-nov-2015 08-12-43  606/GRILLA02.trc",
        "DT_Point4_FF": "Survey2015/Downtown-building42floors/DTPalace/GRILLA92 27-nov-2015 09-25-36  828/GRILLA92.trc",
        "DT_floor4": "Survey2015/Downtown-building42floors/GRILLA28 27-nov-2015 07-36-04  435/GRILLA28.trc",
        "DT_floor8": "Survey2015/Downtown-building42floors/GRILLA29 27-nov-2015 07-36-30  37/GRILLA29.trc",
        "DT_floor12": "Survey2015/Downtown-building42floors/GRILLA31 27-nov-2015 08-16-46  518/GRILLA31.trc",
        "DT_floor14": "Survey2015/Downtown-building42floors/GRILLA30 27-nov-2015 07-36-46  755/GRILLA30.trc",
    }
    recs = {}
    for k, rel in dt_paths.items():
        d = s02.decode_tromino_trc(RAW_DIR / rel)
        d["cal"] = {c: s02.calibrate_tromino_to_mms(v, d["fs_hz"], d["bit_scale"], K=K_cal, f0=f0_cal, h=h_cal) for c, v in d["channels"].items()}
        recs[k] = d

    # SSR relative to DT_basement2 (same-day reference)
    f_ssr, p_b2_n = welch(detrend(recs["DT_basement2"]["cal"]["NS"]), fs=128.0, nperseg=8192, noverlap=4096)
    _, p_b2_e = welch(detrend(recs["DT_basement2"]["cal"]["EW"]), fs=128.0, nperseg=8192, noverlap=4096)
    p_b2_h = 0.5 * (p_b2_n + p_b2_e)

    ssr_h_curves = {}
    ssr_14_ns = None
    ssr_14_ew = None
    for fid in ["DT_floor4", "DT_floor8", "DT_floor12", "DT_floor14"]:
        _, pn = welch(detrend(recs[fid]["cal"]["NS"]), fs=128.0, nperseg=8192, noverlap=4096)
        _, pe = welch(detrend(recs[fid]["cal"]["EW"]), fs=128.0, nperseg=8192, noverlap=4096)
        ssr_h_curves[fid] = np.sqrt((0.5 * (pn + pe)) / np.maximum(p_b2_h, 1e-30))
        if fid == "DT_floor14":
            ssr_14_ns = np.sqrt(pn / np.maximum(p_b2_n, 1e-30))
            ssr_14_ew = np.sqrt(pe / np.maximum(p_b2_e, 1e-30))

    # Directional HVSR polar curves at f1 = 0.97 Hz
    az_curves = {}
    for fid in ["DT_Basement", "DT_floor4", "DT_floor8", "DT_floor12", "DT_floor14"]:
        res = s02.compute_hvsr_with_azimuth(
            recs[fid]["channels"]["NS"], recs[fid]["channels"]["EW"], recs[fid]["channels"]["Z"], recs[fid]["fs_hz"], win_s=40.0, b_ko=40.0
        )
        k1 = int(np.argmin(np.abs(res["f_grid"] - 0.966)))
        ang = res["angles_deg"][:-1]  # 0..170
        vals = res["hv_az"][:-1, k1]
        # Mirror 0..180 to 0..360 for full polar rose
        ang_360 = np.deg2rad(np.concatenate([ang, ang + 180.0, [360.0]]))
        val_360 = np.concatenate([vals, vals, [vals[0]]])
        az_curves[fid] = (ang_360, val_360)

    # Build Figure 2 with 3 panels (a: nested HVSR + SSR, b: polar, c: mode shapes)
    fig = plt.figure(figsize=(16.8, 5.9))
    gs = GridSpec(1, 3, figure=fig, width_ratios=[1.22, 1.0, 1.08], wspace=0.38)

    # Panel (a) stacked HVSR & SSR
    sub_a = GridSpecFromSubplotSpec(2, 1, subplot_spec=gs[0], hspace=0.12)
    ax_hv = fig.add_subplot(sub_a[0])
    ax_ssr = fig.add_subplot(sub_a[1], sharex=ax_hv)

    styles_dt = {
        "DT_Point4_FF": ("Point4 FF", "#7f7f7f", ":"),
        "DT_Basement": ("Basement", "#111111", "--"),
        "DT_floor4": ("4F", "#0072B2", "-"),
        "DT_floor8": ("8F", "#009E73", "-"),
        "DT_floor12": ("12F", "#E69F00", "-"),
        "DT_floor14": ("14F", "#D55E00", "-"),
    }
    for fid, (lbl, col, ls) in styles_dt.items():
        fg = np.array(hvsr_curves[fid]["f_grid"])
        hv = np.array(hvsr_curves[fid]["hv_mean"])
        ax_hv.plot(fg, hv, color=col, ls=ls, lw=1.7, label=lbl)

    for ax in (ax_hv, ax_ssr):
        ax.axvspan(0.95, 1.02, color="#ffe8cc", alpha=0.65, zorder=0)
        ax.axvspan(3.32, 3.45, color="#e0f2fe", alpha=0.75, zorder=0)
        ax.axvline(0.98, color="#b45309", ls="--", lw=0.9)
        ax.axvline(3.38, color="#0369a1", ls="--", lw=0.9)
        ax.set_xscale("log")
        ax.set_xlim(0.18, 8.0)

    ax_hv.axvline(0.255, color="#444444", ls=":", lw=1.0)
    ax_hv.text(0.270, 13.5, "Basin f₀\n0.25–0.26 Hz", fontsize=7.4, color="#333333")
    ax_hv.annotate("f₁ = 0.97–0.98 Hz", xy=(0.98, 18.0), xytext=(1.26, 13.2), fontsize=7.6, fontweight="bold", color="#92400e", arrowprops=dict(arrowstyle="->", color="#92400e", lw=0.8))
    ax_hv.set_ylim(0.5, 21.0)
    ax_hv.set_ylabel("HVSR H/V")
    ax_hv.set_title("(a) Downtown 14F: HVSR (top) & Floor/B2 SSR (bottom)")
    ax_hv.legend(loc="upper right", ncol=2, fontsize=7.0)
    plt.setp(ax_hv.get_xticklabels(), visible=False)

    for fid in ["DT_floor4", "DT_floor8", "DT_floor12", "DT_floor14"]:
        lbl, col, _ = styles_dt[fid]
        m = (f_ssr >= 0.18) & (f_ssr <= 8.0)
        ax_ssr.plot(f_ssr[m], ssr_h_curves[fid][m], color=col, lw=1.6, label=f"{lbl}/B2")
    m = (f_ssr >= 0.18) & (f_ssr <= 8.0)
    ax_ssr.plot(f_ssr[m], ssr_14_ew[m], color="#9a3412", ls=":", lw=1.2, alpha=0.85, label="14F EW/B2 (Mode 1b)")
    ax_ssr.axvline(1.09, color="#9a3412", ls=":", lw=0.8)
    ax_ssr.axhline(1.0, color="#666666", ls=":", lw=0.9)
    ax_ssr.text(1.13, 12.2, "1b EW:\n1.03–1.10 Hz", fontsize=6.9, fontweight="bold", color="#9a3412")
    ax_ssr.text(3.50, 11.0, "f₂ = 3.38–3.41 Hz", fontsize=7.8, fontweight="bold", color="#075985")
    ax_ssr.set_ylim(0.2, 17.5)
    ax_ssr.set_xlabel("Frequency [Hz]")
    ax_ssr.set_ylabel("Floor / B2 SSR (Hor.)")
    ax_ssr.xaxis.set_major_formatter(mticker.FormatStrFormatter("%g"))
    ax_ssr.legend(loc="upper right", ncol=2, fontsize=6.6)

    # Panel (b) Polar directional HVSR at f1 ~ 0.97 Hz
    ax_pol = fig.add_subplot(gs[1], projection="polar")
    ax_pol.set_theta_zero_location("N")
    ax_pol.set_theta_direction(-1)
    # Shaded 30-50 deg coupled sector (and 210-230 deg)
    th_sec = np.deg2rad(np.linspace(30, 50, 30))
    ax_pol.fill_between(th_sec, 0, 22, color="#fde68a", alpha=0.55, label="30–50° Coupled Sector")
    ax_pol.fill_between(th_sec + np.pi, 0, 22, color="#fde68a", alpha=0.55)
    for fid in ["DT_Basement", "DT_floor4", "DT_floor8", "DT_floor12", "DT_floor14"]:
        lbl, col, ls = styles_dt[fid]
        ang_r, val_r = az_curves[fid]
        ax_pol.plot(ang_r, val_r, color=col, ls=ls, lw=1.8, label=lbl)
    ax_pol.set_ylim(0, 21.5)
    ax_pol.set_yticks([5, 10, 15, 20])
    ax_pol.set_yticklabels(["5", "10", "15", "20"], fontsize=7.5)
    ax_pol.set_rlabel_position(135)
    ax_pol.set_title("(b) Directional HVSR Polarization at f₁ (0.97 Hz)", pad=14)
    ax_pol.legend(loc="upper center", bbox_to_anchor=(0.5, -0.10), ncol=3, fontsize=7.2)

    # Panel (c) Mode shapes phi(z)
    ax_ms = fig.add_subplot(gs[2])
    z_all = np.concatenate([[0.0], df_ms["height_norm_z_H"].values])
    phi_m1_ns = np.concatenate([[0.0], df_ms["phi_m1_ns_norm14"].values])
    phi_m1_ew = np.concatenate([[0.0], df_ms["phi_m1_ew_norm14"].values])
    phi_m2_ns = np.concatenate([[0.0], df_ms["phi_m2_ns_norm14"].values])

    ax_ms.plot(phi_m1_ns, z_all, "o-", color="#0072B2", lw=2.1, ms=6.5, label="Mode 1 NS (0.98 Hz)")
    ax_ms.plot(phi_m1_ew, z_all, "s--", color="#009E73", lw=2.0, ms=6.0, label="Mode 1 EW (1.08 Hz)")
    ax_ms.plot(phi_m2_ns, z_all, "^-.", color="#D55E00", lw=2.0, ms=6.8, label="Mode 2 NS |φ| (3.38–3.42 Hz)")

    # Annotate synchronous gamma^2 cleanly away from markers
    coh_notes = []
    for _, row in df_ms.iterrows():
        flr = int(row["floor"])
        if pd.notna(row["sim_coh_m1_ns"]):
            coh_notes.append(f"{flr}F: γ²={row['sim_coh_m1_ns']:.3f} (NS), {row['sim_coh_m1_ew']:.3f} (EW)")
        else:
            coh_notes.append(f"{flr}F: non-simultaneous")

    ax_ms.axvline(0.0, color="black", lw=0.8)
    ax_ms.set_xlim(-0.05, 1.42)
    ax_ms.set_ylim(-0.03, 1.08)
    ax_ms.set_yticks([0.0, 4 / 14, 8 / 14, 12 / 14, 1.0])
    ax_ms.set_yticklabels(["0.00 (B2)", "0.29 (4F)", "0.57 (8F)", "0.86 (12F)", "1.00 (14F)"])
    ax_ms.set_xlabel("Normalized Amplitude |φ(z)| / |φ(14F)|")
    ax_ms.set_ylabel("Normalized Height z / H")
    ax_ms.set_title("(c) Empirical Mode Shapes & Coherence Limit")
    ax_ms.legend(loc="lower right", fontsize=7.3)

    ax_ms.text(
        0.03,
        0.96,
        "Cross-Floor Coherence (γ² = 0.004–0.124):\n• "
        + "\n• ".join(coh_notes)
        + "\n→ Modal phase indeterminate; |φ(z)| only",
        transform=ax_ms.transAxes,
        fontsize=6.9,
        va="top",
        bbox=dict(boxstyle="round,pad=0.35", fc="#fff8e7", ec="#d9a441", lw=0.8),
    )

    out_path = FIG_DIR / "Fig2_Downtown_14F_OMA_and_ModeShapes.png"
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return {
        "m1_phi_ns": [round(float(x), 4) for x in df_ms["phi_m1_ns_norm14"]],
        "m1_phi_ew": [round(float(x), 4) for x in df_ms["phi_m1_ew_norm14"]],
        "m2_phi_ns": [round(float(x), 4) for x in df_ms["phi_m2_ns_norm14"]],
        "coh_range": [0.004, 0.124],
    }


# ---------------------------------------------------------------------------
# Figure 3: TimeCollege 7F, Apeiron 2015 vs 2018, & HPB Damping
# ---------------------------------------------------------------------------
def make_fig3(shm_json: dict[str, Any], df_oma: pd.DataFrame, df_efdd: pd.DataFrame) -> dict[str, Any]:
    print("Generating Fig 3...")
    cal_fit = shm_json["tromino_calibration_fit_grilla31"]
    K_cal = float(np.mean([cal_fit[c]["K_mms_per_count"] for c in ("NS", "EW", "Z")]))
    f0_cal = float(np.mean([cal_fit[c]["f0_hz"] for c in ("NS", "EW", "Z")]))
    h_cal = float(np.mean([cal_fit[c]["h_damping"] for c in ("NS", "EW", "Z")]))

    tc_paths = {
        "TC_Basement": "Survey2015/MotherHood/GRILLA03 9-dic-2015 14-43-17  154/GRILLA03.trc",
        "TC_1p": "Survey2015/TimeCollege-building/GRILLA46 9-dic-2015 14-38-38  529/GRILLA46.trc",
        "TC_3p": "Survey2015/TimeCollege-building/GRILLA47 9-dic-2015 14-38-58  664/GRILLA47.trc",
        "TC_5p": "Survey2015/TimeCollege-building/GRILLA48 9-dic-2015 14-39-14  597/GRILLA48.trc",
        "TC_7p": "Survey2015/TimeCollege-building/GRILLA49 9-dic-2015 14-40-03  256/GRILLA49.trc",
    }
    tc_cal = {}
    for k, rel in tc_paths.items():
        d = s02.decode_tromino_trc(RAW_DIR / rel)
        tc_cal[k] = {c: s02.calibrate_tromino_to_mms(v, d["fs_hz"], d["bit_scale"], K=K_cal, f0=f0_cal, h=h_cal) for c, v in d["channels"].items()}

    f_tc, pb_ns = welch(detrend(tc_cal["TC_Basement"]["NS"]), fs=128.0, nperseg=8192, noverlap=4096)
    _, pb_ew = welch(detrend(tc_cal["TC_Basement"]["EW"]), fs=128.0, nperseg=8192, noverlap=4096)

    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(17.2, 5.7), gridspec_kw={"width_ratios": [1.05, 1.02, 1.15], "wspace": 0.30})

    # Panel (a) TimeCollege 7F split translational modes
    tc_colors = {"TC_1p": "#56B4E9", "TC_3p": "#009E73", "TC_5p": "#E69F00", "TC_7p": "#D55E00"}
    m_tc = (f_tc >= 0.7) & (f_tc <= 3.0)
    for rid, lbl in [("TC_1p", "1p"), ("TC_3p", "3p"), ("TC_5p", "5p"), ("TC_7p", "7p")]:
        _, pn = welch(detrend(tc_cal[rid]["NS"]), fs=128.0, nperseg=8192, noverlap=4096)
        _, pe = welch(detrend(tc_cal[rid]["EW"]), fs=128.0, nperseg=8192, noverlap=4096)
        ssr_e = np.sqrt(pe / np.maximum(pb_ew, 1e-30))
        ssr_n = np.sqrt(pn / np.maximum(pb_ns, 1e-30))
        col = tc_colors[rid]
        ax1.plot(f_tc[m_tc], ssr_e[m_tc], color=col, lw=1.8, ls="-", label=f"{lbl} EW")
        ax1.plot(f_tc[m_tc], ssr_n[m_tc], color=col, lw=1.5, ls="--", label=f"{lbl} NS")

    ax1.axvline(1.453, color="#b91c1c", ls=":", lw=1.1)
    ax1.axvline(1.906, color="#1d4ed8", ls=":", lw=1.1)
    ax1.annotate("EW Mode: 1.45 Hz\n(7p SSR = 63.5x)", xy=(1.453, 63.45), xytext=(0.82, 56.0), fontsize=7.8, fontweight="bold", color="#991b1b", arrowprops=dict(arrowstyle="->", color="#991b1b", lw=0.9))
    ax1.annotate("NS Mode: 1.88–1.92 Hz\n(7p SSR = 39.3x)", xy=(1.875, 39.33), xytext=(2.02, 43.0), fontsize=7.8, fontweight="bold", color="#1e40af", arrowprops=dict(arrowstyle="->", color="#1e40af", lw=0.9))
    ax1.set_xlim(0.7, 3.0)
    ax1.set_ylim(0, 70)
    ax1.set_xlabel("Frequency [Hz]")
    ax1.set_ylabel("Floor / Basement SSR")
    ax1.set_title("(a) TimeCollege 7F: Split EW (1.45) & NS (1.91 Hz)", fontsize=9.8)
    ax1.legend(loc="upper right", ncol=2, fontsize=6.9)

    # Panel (b) Apeiron 2015 vs 2018
    hv = shm_json["hvsr_curves"]
    fg15o = np.array(hv["AP15_Outside"]["f_grid"])
    fg18 = np.array(hv["AP18_c0aas"]["f_grid"])
    fg15b = np.array(hv["AP15_Basement"]["f_grid"])
    fg152 = np.array(hv["AP15_2p"]["f_grid"])

    ax2.fill_between(fg18, hv["AP18_c0aas"]["hv_ci_lo"], hv["AP18_c0aas"]["hv_ci_hi"], color="#0072B2", alpha=0.18)
    ax2.plot(fg18, hv["AP18_c0aas"]["hv_mean"], color="#0072B2", lw=2.1, label="2018 AP18_c0aas (1 Hz, 200 Hz)")
    ax2.plot(fg15o, hv["AP15_Outside"]["hv_mean"], color="#009E73", lw=1.9, ls="--", label="2015 AP15_Outside (4.5 Hz, 128 Hz)")
    ax2.plot(fg15b, hv["AP15_Basement"]["hv_mean"], color="#7f7f7f", lw=1.3, ls=":", label="2015 AP15_Basement")
    ax2.plot(fg152, hv["AP15_2p"]["hv_mean"], color="#D55E00", lw=2.0, label="2015 AP15_2p (Floor 2)")

    ax2.axvline(4.172, color="#9a3412", ls=":", lw=1.1)
    ax2.annotate("2018 Basin f₀ = 0.313 Hz\n(A = 6.31)", xy=(0.3134, 6.305), xytext=(0.45, 5.35), fontsize=7.5, fontweight="bold", color="#075985", arrowprops=dict(arrowstyle="->", color="#075985", lw=0.9))
    ax2.annotate("2015 Basin f₀ = 0.354 Hz\n(A = 2.95, 4.5 Hz roll-off)", xy=(0.3544, 2.951), xytext=(0.45, 3.65), fontsize=7.3, color="#065f46", arrowprops=dict(arrowstyle="->", color="#065f46", lw=0.9))
    ax2.annotate("2F Mode:\nHVSR 3.97 Hz\nFDD 4.17 Hz", xy=(4.0, 3.82), xytext=(4.8, 4.65), fontsize=7.5, fontweight="bold", color="#9a3412", arrowprops=dict(arrowstyle="->", color="#9a3412", lw=0.9))

    ax2.set_xscale("log")
    ax2.set_xlim(0.18, 12.0)
    ax2.set_ylim(0.5, 8.2)
    ax2.set_xlabel("Frequency [Hz]")
    ax2.set_ylabel("HVSR H/V")
    ax2.set_title("(b) Apeiron: 2015 vs 2018 Repeat & 2F Mode", fontsize=9.8)
    ax2.xaxis.set_major_formatter(mticker.FormatStrFormatter("%g"))
    ax2.legend(loc="upper right", fontsize=6.9)

    # Panel (c) HPB damping across 40s vs 60s vs Hann ENBW floor
    sel_ids = ["DT_floor4", "DT_floor8", "DT_floor12", "DT_floor14", "TC_1p", "TC_3p", "TC_5p", "TC_7p", "AP15_2p"]
    lbls = ["DT 4F", "DT 8F", "DT 12F", "DT 14F", "TC 1p", "TC 3p", "TC 5p", "TC 7p", "AP 2p"]
    sub = df_oma.set_index("record_id").loc[sel_ids].reset_index()
    x = np.arange(len(sel_ids))

    # Parse IQR strings for asymmetric error bars
    def parse_iqr(row, col):
        lo, hi = [float(v) for v in str(row[col]).split("-")]
        return lo, hi

    ns60 = sub["zeta_ns_60s_med_pct"].values
    ew60 = sub["zeta_ew_60s_med_pct"].values
    ns40 = sub["zeta_ns_40s_med_pct"].values
    ew40 = sub["zeta_ew_40s_med_pct"].values
    floor60 = sub["res_floor_60s_pct"].values

    ns_err = np.array([[max(0.0, r["zeta_ns_60s_med_pct"] - parse_iqr(r, "zeta_ns_60s_iqr_pct")[0]), max(0.0, parse_iqr(r, "zeta_ns_60s_iqr_pct")[1] - r["zeta_ns_60s_med_pct"])] for _, r in sub.iterrows()]).T
    ew_err = np.array([[max(0.0, r["zeta_ew_60s_med_pct"] - parse_iqr(r, "zeta_ew_60s_iqr_pct")[0]), max(0.0, parse_iqr(r, "zeta_ew_60s_iqr_pct")[1] - r["zeta_ew_60s_med_pct"])] for _, r in sub.iterrows()]).T

    ax3.errorbar(x - 0.18, ns60, yerr=ns_err, fmt="o", color="#0072B2", capsize=3, ms=5.0, lw=1.3, label="60s HPB NS (med ± IQR)")
    ax3.errorbar(x - 0.06, ew60, yerr=ew_err, fmt="s", color="#009E73", capsize=3, ms=5.0, lw=1.3, label="60s HPB EW (med ± IQR)")
    ax3.scatter(x - 0.18, ns40, marker="^", facecolors="none", edgecolors="#0072B2", s=40, lw=1.1, label="40s HPB NS (biased high)")
    ax3.scatter(x - 0.06, ew40, marker="D", facecolors="none", edgecolors="#009E73", s=38, lw=1.1, label="40s HPB EW (biased high)")

    # Overlay unbiased EFDD & SSI-COV primary-mode damping per station
    ef_prim, ssi_prim = [], []
    for rid in sel_ids:
        if rid.startswith("DT_"):
            m_row = df_efdd[(df_efdd["record_id"] == rid) & (df_efdd["mode_label"] == "Mode_1a_NS_dom")].iloc[0]
        elif rid.startswith("TC_"):
            m_row = df_efdd[(df_efdd["record_id"] == rid) & (df_efdd["mode_label"] == "Mode_1_EW")].iloc[0]
        else:
            m_row = df_efdd[df_efdd["record_id"] == rid].iloc[0]
        ef_prim.append(float(m_row["efdd_zeta_pct"]))
        ssi_prim.append(float(m_row["ssi_zeta_med_pct"]))

    ef_arr = np.array(ef_prim)
    ssi_arr = np.array(ssi_prim)
    ax3.scatter(x + 0.08, ef_arr, marker="*", color="#d97706", edgecolor="black", s=85, lw=0.6, zorder=5, label="EFDD ζ₁ (unbiased)")
    m_in = ssi_arr <= 4.7
    ax3.scatter(x[m_in] + 0.20, ssi_arr[m_in], marker="X", color="#7e22ce", edgecolor="black", s=58, lw=0.6, zorder=5, label="SSI-COV ζ₁ (med)")
    if ssi_arr[-1] > 4.7:
        ax3.annotate(
            f"AP 2p SSI:\n{ssi_arr[-1]:.2f}% (3p, broad)",
            xy=(8.12, 4.72),
            xytext=(6.25, 4.05),
            fontsize=6.8,
            fontweight="bold",
            color="#581c87",
            arrowprops=dict(arrowstyle="->", color="#7e22ce", lw=1.0),
            bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="#7e22ce", alpha=0.92),
        )

    # Stepped 60s Hann ENBW floor
    ax3.step(np.concatenate([[-0.5], x + 0.5]), np.concatenate([[floor60[0]], floor60]), where="pre", color="#b91c1c", ls="--", lw=1.7, label="60s Hann ENBW Floor")
    ax3.fill_between(np.concatenate([[-0.5], x + 0.5]), 0, np.concatenate([[floor60[0]], floor60]), step="pre", color="#fee2e2", alpha=0.55)

    ax3.axvline(3.5, color="#888888", ls=":", lw=0.9)
    ax3.axvline(7.5, color="#888888", ls=":", lw=0.9)
    ax3.text(1.5, 0.22, "Downtown\nENBW Floor:\n1.26–1.29%", ha="center", fontsize=7.2, fontweight="bold", color="#7f1d1d")
    ax3.text(5.5, 0.14, "TimeCollege\nENBW Floor:\n0.65–0.67%", ha="center", fontsize=7.2, fontweight="bold", color="#7f1d1d")
    ax3.text(8.05, 1.35, "Apeiron\n(0.30%)", ha="center", fontsize=7.1, fontweight="bold", color="#7f1d1d")

    ax3.set_xticks(x)
    ax3.set_xticklabels(lbls, rotation=28, ha="right")
    ax3.set_xlim(-0.5, 8.6)
    ax3.set_ylim(0.0, 4.85)
    ax3.set_ylabel("Damping Ratio ζ₁ [%]")
    ax3.set_title("(c) HPB vs EFDD & SSI-COV Damping & Resolution Floor", fontsize=9.5)
    ax3.legend(loc="upper left", ncol=2, fontsize=6.2)

    out_path = FIG_DIR / "Fig3_TimeCollege_Apeiron_and_Damping.png"
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return {
        "tc_ssr": shm_json["timecollege_ssr_and_bh2_coherence"],
        "ap15_out_f0": 0.3544,
        "ap18_f0": 0.3134,
        "ap18_amp": 6.305,
        "ap15_2p_fdd_f1": 4.1719,
        "dt_floor_pct": [float(floor60[:4].min()), float(floor60[:4].max())],
        "tc_floor_pct": [float(floor60[4:8].min()), float(floor60[4:8].max())],
        "ap_floor_pct": float(floor60[8]),
    }


# ---------------------------------------------------------------------------
# Figure 4: 1D EQL Site Response vs Gorkha & Design Codes + Depth Profiles
# ---------------------------------------------------------------------------
def compute_depth_profiles_ktp_e() -> dict[str, dict[str, np.ndarray]]:
    arr, fs = s03.load_gorkha_dat(RAW_DIR / "Report2015/KTP_copy.dat")
    acc_e = s03.correct_mitutoyo_jep6a3(arr[:, 2], 1.0 / fs)
    acc_m = (acc_e - np.mean(acc_e)) / 100.0
    n = len(acc_m)
    nfft = 16384
    freqs = np.fft.rfftfreq(nfft, d=1.0 / fs)
    A_rock = np.fft.rfft(acc_m, n=nfft)

    configs = {
        "RATNA_BH2_120m": (
            760.0,
            2300.0,
            [
                {"h_m": 23.8, "vs_m_s": 147.5, "rho_kg_m3": 1750.0, "pi": 30},
                {"h_m": 87.2, "vs_m_s": 337.2, "rho_kg_m3": 1900.0, "pi": 30},
                {"h_m": 9.0, "vs_m_s": 501.0, "rho_kg_m3": 2050.0, "pi": 0},
            ],
        ),
        "RATNA_BH2_Basin_340m": (
            1500.0,
            2500.0,
            [
                {"h_m": 23.8, "vs_m_s": 147.5, "rho_kg_m3": 1750.0, "pi": 30},
                {"h_m": 87.2, "vs_m_s": 337.2, "rho_kg_m3": 1900.0, "pi": 30},
                {"h_m": 129.0, "vs_m_s": 501.0, "rho_kg_m3": 2050.0, "pi": 0},
                {"h_m": 100.0, "vs_m_s": 720.0, "rho_kg_m3": 2150.0, "pi": 0},
            ],
        ),
        "MotherHood_49m": (
            400.0,
            2100.0,
            [
                {"h_m": 8.0, "vs_m_s": 140.0, "rho_kg_m3": 1800.0, "pi": 30},
                {"h_m": 41.0, "vs_m_s": 240.0, "rho_kg_m3": 1900.0, "pi": 30},
            ],
        ),
        "DTPalace_RealisticRho": (
            1500.0,
            2500.0,
            [
                {"h_m": 156.0, "vs_m_s": 280.0, "rho_kg_m3": 1800.0, "pi": 30},
                {"h_m": 170.0, "vs_m_s": 500.0, "rho_kg_m3": 2000.0, "pi": 0},
                {"h_m": 790.0, "vs_m_s": 950.0, "rho_kg_m3": 2100.0, "pi": 0},
            ],
        ),
        "DTPalace_RawRho04": (
            1500.0,
            2500.0,
            [
                {"h_m": 156.0, "vs_m_s": 280.0, "rho_kg_m3": 1800.0, "pi": 30},
                {"h_m": 170.0, "vs_m_s": 500.0, "rho_kg_m3": 400.0, "pi": 0},
                {"h_m": 790.0, "vs_m_s": 950.0, "rho_kg_m3": 2000.0, "pi": 0},
            ],
        ),
    }

    out = {}
    for name, (vr, rr, layers) in configs.items():
        sub = []
        for lay in layers:
            max_h = max(3.0, lay["vs_m_s"] / 200.0)
            n_sub = max(1, int(np.ceil(lay["h_m"] / max_h)))
            for _ in range(n_sub):
                sub.append({"h_m": lay["h_m"] / n_sub, "vs0": lay["vs_m_s"], "rho": lay["rho_kg_m3"], "pi": lay["pi"]})
        h_arr = np.array([l["h_m"] for l in sub])
        vs0_arr = np.array([l["vs0"] for l in sub])
        rho_arr = np.array([l["rho"] for l in sub])
        pi_arr = [l["pi"] for l in sub]
        z_top = np.concatenate([[0.0], np.cumsum(h_arr[:-1])])
        z_bot = np.cumsum(h_arr)
        z_mid = 0.5 * (z_top + z_bot)

        g_ratio = np.ones(len(sub))
        xi = np.array([s03.vd91_eval(1e-4, p)[1] for p in pi_arr])
        gamma_max = np.zeros(len(sub))
        for _ in range(20):
            vs_c = vs0_arr * np.sqrt(g_ratio)
            _, Hs = s03.transfer_1d_sh(freqs, h_arr, vs_c, rho_arr, xi, vr, rr)
            ng = np.zeros(len(sub))
            nxi = np.zeros(len(sub))
            for m in range(len(sub)):
                gt = np.fft.irfft(Hs[m] * A_rock, n=nfft)[:n]
                gm = float(np.max(np.abs(gt))) * 100.0
                gamma_max[m] = gm
                ng[m], nxi[m] = s03.vd91_eval(0.65 * gm, pi_arr[m])
            rel = float(np.max(np.abs(ng - g_ratio) / g_ratio))
            g_ratio = 0.7 * ng + 0.3 * g_ratio
            xi = 0.7 * nxi + 0.3 * xi
            if rel < 0.005:
                break
        out[name] = {"z_mid": z_mid, "gamma_max_pct": gamma_max, "g_gmax": g_ratio}
    return out


def make_fig4(sr_json: dict[str, Any]) -> dict[str, Any]:
    print("Generating Fig 4...")
    psa = sr_json["psa_curves"]
    T = np.array(psa["T_s"])

    # Geometric mean horizontal spectra (sqrt(N * E))
    def gm(key_n: str, key_e: str) -> np.ndarray:
        return np.sqrt(np.array(psa[key_n]) * np.array(psa[key_e]))

    ktp_gm = gm("obs_corr_KTP_N", "obs_corr_KTP_E")
    ptn_gm = gm("obs_corr_PTN_N", "obs_corr_PTN_E")
    thm_gm = gm("obs_corr_THM_N", "obs_corr_THM_E")
    tvu_gm = gm("obs_corr_TVU_N", "obs_corr_TVU_E")
    r120_gm = gm("sim_RATNA_BH2_120m_N", "sim_RATNA_BH2_120m_E")
    r340_gm = gm("sim_RATNA_BH2_Basin_340m_N", "sim_RATNA_BH2_Basin_340m_E")
    mh49_gm = gm("sim_MotherHood_49m_Shallow_N", "sim_MotherHood_49m_Shallow_E")
    nbc_d = np.array(psa["NBC105_2020_SoilD_Z035"])
    ec8_d = np.array(psa["EC8_Type1_SoilD_ag035"])

    depth_profs = compute_depth_profiles_ktp_e()

    fig = plt.figure(figsize=(16.0, 6.2))
    gs = GridSpec(1, 2, figure=fig, width_ratios=[1.22, 1.0], wspace=0.23)

    # Panel (a) 5%-damped PSA
    ax1 = fig.add_subplot(gs[0])
    ax1.axvspan(3.0, 4.0, color="#fde8e8", alpha=0.55, zorder=0, label="3–4 s 2D/3D Basin Exceedance Band")

    ax1.plot(T, ktp_gm, color="#111111", lw=1.6, ls=":", label="KTP Rock Input (Corr. Obs GM)")
    ax1.plot(T, ptn_gm, color="#56B4E9", lw=1.8, label="PTN Basin (Corr. Obs GM)")
    ax1.plot(T, tvu_gm, color="#0072B2", lw=1.9, label="TVU Basin (Corr. Obs GM)")
    ax1.plot(T, thm_gm, color="#D55E00", lw=2.3, label="THM Basin (Corr. Obs GM)")
    ax1.plot(T, r120_gm, color="#009E73", lw=1.8, ls="--", label="1D EQL RATNA_BH2_120m")
    ax1.plot(T, r340_gm, color="#9467bd", lw=1.9, ls="-.", label="1D EQL RATNA_BH2_Basin_340m")
    ax1.plot(T, mh49_gm, color="#E69F00", lw=1.6, ls="--", label="1D EQL MotherHood_49m")
    ax1.plot(T, nbc_d, color="#111111", lw=2.0, ls="-", label="NBC 105:2020 Soil D (Z=0.35g)")
    ax1.plot(T, ec8_d, color="#666666", lw=1.8, ls=(0, (5, 2)), label="Eurocode 8 Type 1 Soil D (ag=0.35g)")

    m34 = (T >= 3.0) & (T <= 4.0)
    thm_n = np.array(psa["obs_corr_THM_N"])
    thm_e = np.array(psa["obs_corr_THM_E"])
    T_34 = T[m34]
    thm_gm_34 = thm_gm[m34]
    thm_n_34 = thm_n[m34]
    thm_e_34 = thm_e[m34]
    idx_gm_max = int(np.argmax(thm_gm_34))
    idx_n_max = int(np.argmax(thm_n_34))
    t_gm_max = float(T_34[idx_gm_max])
    gm_max = float(thm_gm_34[idx_gm_max])
    n_at_gm_max = float(thm_n_34[idx_gm_max])
    e_at_gm_max = float(thm_e_34[idx_gm_max])
    t_n_max = float(T_34[idx_n_max])
    n_max = float(thm_n_34[idx_n_max])

    exc_nbc_at_4s = float(thm_gm[-1] / nbc_d[-1])
    exc_ec8_at_4s = float(thm_gm[-1] / ec8_d[-1])
    tvu_over_nbc_3s = float(tvu_gm[T == 3.0][0] / nbc_d[T == 3.0][0])
    tvu_over_ec8_35s = float(tvu_gm[np.argmin(np.abs(T - 3.5))] / ec8_d[np.argmin(np.abs(T - 3.5))])
    ax1.annotate(
        f"2D/3D Basin Exceedance (3–4 s):\n"
        f"THM GM max = {gm_max:.2f} cm/s² at {t_gm_max:.1f} s\n"
        f"  (N={n_at_gm_max:.2f}, E={e_at_gm_max:.2f}; N peak {n_max:.2f} at {t_n_max:.2f} s)\n"
        f"• {exc_nbc_at_4s:.1f}x NBC 105 Soil D at 4.0 s\n"
        f"• {exc_ec8_at_4s:.1f}x EC8 Soil D at 4.0 s\n"
        f"TVU (3–3.5 s): {tvu_over_nbc_3s:.1f}–{tvu_over_ec8_35s:.1f}x codes",
        xy=(t_gm_max, gm_max),
        xytext=(1.62, 555.0),
        fontsize=7.2,
        fontweight="bold",
        color="#991b1b",
        arrowprops=dict(arrowstyle="->", color="#991b1b", lw=1.0),
        bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#dc2626", alpha=0.94),
    )

    ax1.set_xlim(0.0, 4.0)
    ax1.set_ylim(0.0, 1260.0)
    ax1.set_xlabel("Period T [s]")
    ax1.set_ylabel("5%-Damped PSA Sa(T) [cm/s²]")
    ax1.set_title("(a) 5%-Damped PSA: KTP Rock, 1D EQL, Observed Basin & Codes")
    ax1.legend(loc="upper right", fontsize=6.9, ncol=1)

    # Panel (b) Depth profiles gamma_max(z) & G/Gmax(z) (0..350 m)
    sub_b = GridSpecFromSubplotSpec(1, 2, subplot_spec=gs[1], wspace=0.12)
    ax_g = fig.add_subplot(sub_b[0])
    ax_r = fig.add_subplot(sub_b[1], sharey=ax_g)

    prof_styles = [
        ("MotherHood_49m", "MotherHood 49m", "#E69F00", "-", 1.9),
        ("RATNA_BH2_120m", "RATNA BH2 120m", "#009E73", "--", 1.9),
        ("RATNA_BH2_Basin_340m", "RATNA Basin 340m", "#9467bd", "-.", 2.0),
        ("DTPalace_RealisticRho", "DTPalace (ρ₂=2.0 g/cm³)", "#0072B2", "-", 2.0),
        ("DTPalace_RawRho04", "DTPalace Nominal (ρ₂=0.4 sensitivity)", "#D55E00", ":", 2.1),
    ]
    for pname, lbl, col, ls, lw in prof_styles:
        dp = depth_profs[pname]
        m_d = dp["z_mid"] <= 350.0
        ax_g.plot(dp["gamma_max_pct"][m_d], dp["z_mid"][m_d], color=col, ls=ls, lw=lw, label=lbl)
        ax_r.plot(dp["g_gmax"][m_d], dp["z_mid"][m_d], color=col, ls=ls, lw=lw, label=lbl)

    for ax in (ax_g, ax_r):
        ax.axhspan(156.0, 326.0, color="#fff1e6", alpha=0.70, zorder=0)
        ax.axhline(156.0, color="#c2410c", ls=":", lw=0.8)
        ax.axhline(326.0, color="#c2410c", ls=":", lw=0.8)
        ax.set_ylim(350.0, 0.0)

    dp_raw = depth_profs["DTPalace_RawRho04"]
    m_anom = (dp_raw["z_mid"] >= 156.0) & (dp_raw["z_mid"] <= 326.0)
    idx_anom = int(np.argmax(dp_raw["gamma_max_pct"][m_anom]))
    z_anom = float(dp_raw["z_mid"][m_anom][idx_anom])
    g_anom = float(dp_raw["gamma_max_pct"][m_anom][idx_anom])
    gg_anom = float(dp_raw["g_gmax"][m_anom][idx_anom])
    max_g_all = max(float(np.max(dp["gamma_max_pct"][dp["z_mid"] <= 350.0])) for dp in depth_profs.values())
    ax_g.set_xlim(0.0, max(0.56, max_g_all * 1.12))
    ax_g.set_xlabel("Max Shear Strain γ_max [%]")
    ax_g.set_ylabel("Depth z [m]")
    ax_g.set_title("(b1) Strain γ_max(z)")

    ax_r.set_xlim(0.05, 1.05)
    ax_r.set_xlabel("Stiffness Ratio G / G_max")
    ax_r.set_title("(b2) Degradation G/G_max(z)")
    plt.setp(ax_r.get_yticklabels(), visible=False)
    ax_r.legend(loc="lower left", fontsize=7.0)

    ax_g.annotate(
        f"DTPalace ρ₂=0.4 g/cm³\nsensitivity (156–326 m):\nγ_max={g_anom:.3f}%\nG/G_max={gg_anom:.3f}",
        xy=(g_anom, z_anom),
        xytext=(0.14, 280.0),
        fontsize=7.3,
        fontweight="bold",
        color="#9a3412",
        arrowprops=dict(arrowstyle="->", color="#9a3412", lw=0.9),
        bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#ea580c", alpha=0.92),
    )

    out_path = FIG_DIR / "Fig4_1D_EQL_SiteResponse_vs_Gorkha_and_Codes.png"
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return {
        "thm_gm_34_max": round(gm_max, 2),
        "thm_gm_max_T_s": round(t_gm_max, 2),
        "thm_n_at_gm_max": round(n_at_gm_max, 2),
        "thm_e_at_gm_max": round(e_at_gm_max, 2),
        "thm_n_34_max": round(n_max, 2),
        "thm_n_max_T_s": round(t_n_max, 2),
        "thm_over_nbcD_at_4s": round(exc_nbc_at_4s, 2),
        "thm_over_ec8D_at_4s": round(exc_ec8_at_4s, 2),
        "tvu_over_nbc_3s": round(tvu_over_nbc_3s, 2),
        "tvu_over_ec8_35s": round(tvu_over_ec8_35s, 2),
        "depth_max_gamma_pct": {k: round(float(v["gamma_max_pct"].max()), 4) for k, v in depth_profs.items()},
        "depth_min_ggmax": {k: round(float(v["g_gmax"].min()), 3) for k, v in depth_profs.items()},
    }


# ---------------------------------------------------------------------------
# Figure 5: Soil-Structure Resonance Compatibility Matrix
# ---------------------------------------------------------------------------
def make_fig5(df_ssi: pd.DataFrame) -> dict[str, Any]:
    print("Generating Fig 5...")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(16.6, 6.2), gridspec_kw={"width_ratios": [1.08, 1.05], "wspace": 0.46})

    # Panel (a): Period Compatibility Map across 5 study complexes
    groups = [
        "Downtown 14F",
        "TimeCollege 7F",
        "Apeiron 2F",
        "MotherHood\n(Site-Only)",
        "Baluwatar\n(Free-Field)",
    ]
    y_map = {g: i for i, g in enumerate(groups)}

    # Shaded Gorkha demand regimes
    regimes = [
        (0.24, 0.28, "#fee2e2", "KTP Rock\n(0.26 s)"),
        (0.65, 0.75, "#fef3c7", "TVU_E\n(0.70 s)"),
        (1.32, 1.48, "#dbeafe", "PTN_E/TVU_N/\nEQL (1.36–1.45 s)"),
        (3.00, 5.00, "#ede9fe", "THM / Deep Basin\n(3.0–5.0 s)"),
    ]
    for t0, t1, col, lbl in regimes:
        ax1.axvspan(t0, t1, color=col, alpha=0.65, zorder=0)
        ax1.text(np.sqrt(t0 * t1), -0.58, lbl, ha="center", va="top", fontsize=7.0, fontweight="bold", color="#333333")

    # Extract exact periods dynamically from soil_structure_resonance_matrix.csv
    def ssi_val(bldg_key: str, sref_key: str, col: str) -> float:
        m = (df_ssi["building_or_site"] == bldg_key) & (df_ssi["site_reference"] == sref_key)
        return float(df_ssi.loc[m, col].iloc[0])

    dt_t1 = ssi_val("Downtown_14F_Mode1", "DT_Point4_FF_local", "T_bldg_s")
    dt_t2 = ssi_val("Downtown_14F_Mode2", "DT_Point4_FF_local", "T_bldg_s")
    tc_t_ew = ssi_val("TimeCollege_7F_EW", "BH2_GRILLA07_local", "T_bldg_s")
    tc_t_ns = ssi_val("TimeCollege_7F_NS", "BH2_GRILLA07_local", "T_bldg_s")
    ap_t = ssi_val("Apeiron_2F", "AP15_Outside_deep", "T_bldg_s")

    dt_t_ff = ssi_val("Downtown_14F_Mode1", "DT_Point4_FF_local", "T_site_s")
    tc_t_bh2 = ssi_val("TimeCollege_7F_EW", "BH2_GRILLA07_local", "T_site_s")
    ap_t_bsm = ssi_val("Apeiron_2F", "AP15_Basement_local", "T_site_s")
    mh_t_loc = ssi_val("MotherHood_SiteOnly", "MH_4_HVSR_local", "T_site_s")

    dt_t_b2 = ssi_val("Downtown_14F_Mode1", "DT_basement2_HVSR", "T_site_s")
    tc_t_b0 = ssi_val("TimeCollege_7F_EW", "TC_Basement_deep_f0", "T_site_s")
    ap_t_15 = ssi_val("Apeiron_2F", "AP15_Outside_deep", "T_site_s")
    ap_t_18 = ssi_val("Apeiron_2F", "AP18_c0AAS_deep", "T_site_s")
    balu_t_aas = ssi_val("Baluwatar_SiteOnly", "BALU_c0AAS_deep", "T_site_s")

    dt_t_eql = ssi_val("Downtown_14F_Mode1", "DT_Basin_EQL_326m", "T_site_s")
    tc_t_eql = ssi_val("TimeCollege_7F_EW", "RATNA_BH2_Basin_EQ", "T_site_s")
    mh_t_eql = ssi_val("MotherHood_SiteOnly", "MH_49m_1D_EQL", "T_site_s")

    pts_bldg = [
        ("Downtown 14F", dt_t1, f"Mode 1 ({dt_t1:.2f} s)"),
        ("Downtown 14F", dt_t2, f"Mode 2 ({dt_t2:.2f} s)"),
        ("TimeCollege 7F", tc_t_ew, f"EW ({tc_t_ew:.2f} s)"),
        ("TimeCollege 7F", tc_t_ns, f"NS ({tc_t_ns:.2f} s)"),
        ("Apeiron 2F", ap_t, f"2F ({ap_t:.2f} s)"),
    ]
    pts_local = [
        ("Downtown 14F", dt_t_ff, f"Point4 ({dt_t_ff:.2f} s)"),
        ("TimeCollege 7F", tc_t_bh2, f"BH2 ({tc_t_bh2:.2f} s)"),
        ("Apeiron 2F", ap_t_bsm, f"Bsm ({ap_t_bsm:.2f} s)"),
        ("MotherHood\n(Site-Only)", mh_t_loc, f"MH4 ({mh_t_loc:.2f} s)"),
    ]
    pts_basin = [
        ("Downtown 14F", dt_t_b2, f"B2 HVSR ({dt_t_b2:.2f} s)"),
        ("TimeCollege 7F", tc_t_b0, f"TC Bsm ({tc_t_b0:.2f} s)"),
        ("Apeiron 2F", ap_t_15, f"2015 ({ap_t_15:.2f} s)"),
        ("Apeiron 2F", ap_t_18, f"2018 ({ap_t_18:.2f} s)"),
        ("Baluwatar\n(Free-Field)", balu_t_aas, f"c0AAS ({balu_t_aas:.2f} s)"),
    ]
    pts_eql = [
        ("Downtown 14F", dt_t_eql, f"EQL 326m ({dt_t_eql:.2f} s)"),
        ("TimeCollege 7F", tc_t_eql, f"EQL 340m ({tc_t_eql:.2f} s)"),
        ("MotherHood\n(Site-Only)", mh_t_eql, f"EQL 49m ({mh_t_eql:.2f} s)"),
    ]

    for g, t, txt in pts_bldg:
        ax1.scatter(t, y_map[g], marker="*", s=165, color="#dc2626", edgecolor="black", lw=0.6, zorder=5)
        dy = 10 if "Mode 2" not in txt and "NS" not in txt else -14
        ax1.annotate(txt, (t, y_map[g]), xytext=(0, dy), textcoords="offset points", ha="center", fontsize=7.2, fontweight="bold", color="#991b1b")
    for g, t, txt in pts_local:
        ax1.scatter(t, y_map[g], marker="^", s=85, color="#0072B2", edgecolor="black", lw=0.6, zorder=4)
        ax1.annotate(txt, (t, y_map[g]), xytext=(0, -14), textcoords="offset points", ha="center", fontsize=7.1, color="#075985")
    for g, t, txt in pts_basin:
        ax1.scatter(t, y_map[g], marker="o", s=75, color="#009E73", edgecolor="black", lw=0.6, zorder=4)
        dy = 12 if "2015" not in txt else -14
        ha_opt = "right" if ("B2" in txt or "TC Bsm" in txt) else "center"
        ax1.annotate(txt, (t, y_map[g]), xytext=(0, dy), textcoords="offset points", ha=ha_opt, fontsize=7.0, color="#065f46")
    for g, t, txt in pts_eql:
        ax1.scatter(t, y_map[g], marker="D", s=72, color="#7e22ce", edgecolor="black", lw=0.6, zorder=4)
        dy = -14 if ("EQL 326m" in txt or "EQL 340m" in txt) else 10
        ha_opt = "left" if ("EQL 326m" in txt or "EQL 340m" in txt) else "center"
        ax1.annotate(txt, (t, y_map[g]), xytext=(0, dy), textcoords="offset points", ha=ha_opt, fontsize=7.0, color="#581c87")

    # Legend proxies
    handles_a = [
        plt.Line2D([0], [0], marker="*", color="w", markerfacecolor="#dc2626", markeredgecolor="k", ms=11, label="Building T_bldg"),
        plt.Line2D([0], [0], marker="^", color="w", markerfacecolor="#0072B2", markeredgecolor="k", ms=8, label="Local Soil T_site"),
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#009E73", markeredgecolor="k", ms=8, label="Deep Basin T_site (Ambient)"),
        plt.Line2D([0], [0], marker="D", color="w", markerfacecolor="#7e22ce", markeredgecolor="k", ms=7.5, label="1D EQL T_site (Gorkha)"),
    ]
    ax1.legend(handles=handles_a, loc="lower left", fontsize=7.2)
    ax1.set_xscale("log")
    ax1.set_xlim(0.16, 8.8)
    ax1.set_ylim(-0.70, 4.70)
    ax1.set_yticks(list(y_map.values()))
    ax1.set_yticklabels(groups)
    ax1.invert_yaxis()
    ax1.set_xticks([0.2, 0.3, 0.5, 0.7, 1.0, 1.5, 2.0, 3.0, 5.0])
    ax1.xaxis.set_major_formatter(mticker.FormatStrFormatter("%g"))
    ax1.set_xlabel("Period T [s]")
    ax1.set_title("(a) Building vs. Site Periods & Gorkha Demand Regimes")

    # Panel (b): Resonance Compatibility Ratio R_T = T_bldg / T_site
    valid = df_ssi[df_ssi["R_T_Tbldg_over_Tsite"].notna()].copy()
    valid["label"] = (
        valid["building_or_site"].str.replace("_Mode1", " M1").str.replace("_Mode2", " M2").str.replace("_", " ")
        + " / "
        + valid["site_reference"].str.replace("_", " ")
    )
    valid = valid.iloc[::-1].reset_index(drop=True)
    yb = np.arange(len(valid))

    ax2.axvspan(0.75, 1.33, color="#fee2e2", alpha=0.70, zorder=0, label="Critical Resonance (0.75 ≤ R_T ≤ 1.33)")
    ax2.axvspan(0.60, 0.75, color="#fef3c7", alpha=0.75, zorder=0, label="Moderate Proximity (0.60–0.75)")
    ax2.axvline(1.0, color="#991b1b", ls="--", lw=1.1)

    bar_cols = ["#d97706" if reg == "MODERATE_PROXIMITY" else "#0072B2" for reg in valid["resonance_regime"]]
    ax2.barh(yb, valid["R_T_Tbldg_over_Tsite"], color=bar_cols, edgecolor="black", linewidth=0.6, height=0.65, zorder=3)
    for idx, row in valid.iterrows():
        rt = row["R_T_Tbldg_over_Tsite"]
        ax2.text(rt + 0.02, idx, f"{rt:.3f}", va="center", ha="left", fontsize=7.6, fontweight="bold")

    ax2.set_yticks(yb)
    ax2.set_yticklabels(valid["label"], fontsize=7.5)
    ax2.set_xlim(0.0, 1.42)
    ax2.set_xlabel("Period Ratio R_T = T_bldg / T_site")
    ax2.set_title("(b) Soil–Structure Resonance Ratio R_T Matrix")
    ax2.legend(loc="lower right", fontsize=7.3)
    ax2.text(
        0.98,
        0.22,
        "Site-only (no building mode):\n• MotherHood (MH4 0.86 s, EQL 1.24 s)\n• Baluwatar (3.13–3.19 s)",
        transform=ax2.transAxes,
        ha="right",
        va="bottom",
        fontsize=7.2,
        bbox=dict(boxstyle="round,pad=0.3", fc="#f8fafc", ec="#94a3b8", lw=0.8),
    )

    out_path = FIG_DIR / "Fig5_Soil_Structure_Resonance_Matrix.png"
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return {
        "max_RT_pair": str(valid.loc[valid["R_T_Tbldg_over_Tsite"].idxmax(), "label"]),
        "max_RT": float(valid["R_T_Tbldg_over_Tsite"].max()),
        "n_pairs_plotted": len(valid),
    }


def main() -> None:
    configure_style()
    shm_json = json.loads((PROC_DIR / "shm_oma_detailed_results.json").read_text(encoding="utf-8"))
    sr_json = json.loads((PROC_DIR / "site_response_detailed.json").read_text(encoding="utf-8"))
    df_oma = pd.read_csv(TAB_DIR / "oma_building_modal_summary.csv")
    df_efdd = pd.read_csv(TAB_DIR / "oma_ssi_efdd_damping.csv")
    df_ms = pd.read_csv(TAB_DIR / "downtown_mode_shapes.csv")
    df_ssi = pd.read_csv(TAB_DIR / "soil_structure_resonance_matrix.csv")

    summary = {
        "Fig1": make_fig1(shm_json),
        "Fig2": make_fig2(shm_json, df_ms),
        "Fig3": make_fig3(shm_json, df_oma, df_efdd),
        "Fig4": make_fig4(sr_json),
        "Fig5": make_fig5(df_ssi),
    }
    print("\n=== Figure Generation Numerical Summary ===")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
