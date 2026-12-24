"""
Step 8: Universal HVSR-to-Amplification Correction Law from OpenAmp (1,742 Sites)
        & Blind Zero-Tuning Transfer Test on the 19-Event Kathmandu Basin.

Data:
  - OpenAmp v1.0 (Zhu et al., 2025, doi:10.25398/rd.northumbria.29649008, CC BY 4.0)
    1,742 K-NET / KiK-net stations, 33 log-spaced frequencies (0.16-19.06 Hz),
    nonparametric GIT linear site amplification (amp_f), earthquake HVSR (hv_ave_f),
    f0_hv, I_1D3D (Pilz et al., 2022), Vs30, and impedance contrast cs.
  - Kathmandu Valley: 19 Gorkha-sequence earthquakes (1 mainshock + 18 aftershocks,
    Shigefuji et al., 2022), 7 basin stations + KTP rock reference.
    Exact Fourier-domain Konno-Ohmachi (b=40) smoothed FAS ratios & earthquake HVSR
    evaluated on the exact same 33 OpenAmp frequencies (apples-to-apples Fourier domain).

Strict validation:
  - Leave-One-Prefecture-Out (LOPO) spatial cross-validation across all prefectures.
  - Zero-tuning blind transfer to Kathmandu linear weak events (KTP PGA < 10 cm/s^2, n=11)
    and full 19-event medians.

Outputs:
  - tables/openamp_global_cf_table.csv
  - tables/openamp_law_coefficients_and_cv.csv
  - tables/openamp_kathmandu_blind_transfer.csv
  - data/processed/openamp_law_summary.json
  - figures/Fig8_Global_OpenAmp_HVSR_Law_and_Kathmandu_Transfer.png
"""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.signal.windows import tukey

BASE_DIR = Path(__file__).resolve().parent.parent
OPENAMP_CSV = BASE_DIR / "data" / "external" / "openamp" / "OpenAmp_v1.0_MachineReadable.csv"
RAW_MAIN = BASE_DIR / "data" / "raw_selected" / "Report2015"
EXT_DIR = BASE_DIR / "data" / "external" / "shigefuji_2022" / "extracted" / "datasets"
TAB_DIR = BASE_DIR / "tables"
PROC_DIR = BASE_DIR / "data" / "processed"
FIG_DIR = BASE_DIR / "figures"

# Import verified Step 3 & Step 6 signal-processing routines
_s3_spec = importlib.util.spec_from_file_location("s03", BASE_DIR / "scripts" / "03_site_response_and_ssi.py")
_s03 = importlib.util.module_from_spec(_s3_spec)
assert _s3_spec.loader is not None
_s3_spec.loader.exec_module(_s03)

_s6_spec = importlib.util.spec_from_file_location("s06", BASE_DIR / "scripts" / "06_multievent_19eq_analysis.py")
_s06 = importlib.util.module_from_spec(_s6_spec)
assert _s6_spec.loader is not None
_s6_spec.loader.exec_module(_s06)

correct_mitutoyo = _s03.correct_mitutoyo_jep6a3
load_main_dat = _s03.load_gorkha_dat
load_shigefuji = _s06.load_shigefuji_txt
parse_events = _s06.parse_events

BASIN_STATIONS = ["TVU", "PTN", "THM", "BKT", "PPR", "RNB", "KPN"]


def ko_eval_at_freqs(freqs_fft: np.ndarray, spec: np.ndarray, target_freqs: np.ndarray, b: float = 40.0) -> np.ndarray:
    """Konno-Ohmachi (b=40) smoothing evaluated directly at target frequencies."""
    pos = freqs_fft > 0.01
    f = freqs_fft[pos]
    s = spec[pos]
    out = np.empty(len(target_freqs), dtype=np.float64)
    for i, fc in enumerate(target_freqs):
        x = b * np.log10(f / fc)
        with np.errstate(divide="ignore", invalid="ignore"):
            W = np.where(np.abs(x) < 1e-6, 1.0, (np.sin(x) / x) ** 4)
        # Truncate tiny tails for speed/precision
        keep = np.abs(x) <= 3.0 * np.pi
        ws = float(np.sum(W[keep]))
        out[i] = float(np.sum(W[keep] * s[keep]) / ws) if ws > 0 else np.nan
    return out


def compute_fas_33(acc_n: np.ndarray, acc_e: np.ndarray, acc_z: np.ndarray, dt: float, target_f: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Smoothed horizontal GM FAS and vertical FAS on exact OpenAmp 33-frequency grid (5% Tukey taper)."""
    n = len(acc_n)
    nfft = int(2 ** np.ceil(np.log2(n)))
    taper = tukey(n, alpha=0.05)
    freqs = np.fft.rfftfreq(nfft, d=dt)
    fn = np.abs(np.fft.rfft((acc_n - np.mean(acc_n)) * taper, n=nfft))
    fe = np.abs(np.fft.rfft((acc_e - np.mean(acc_e)) * taper, n=nfft))
    fz = np.abs(np.fft.rfft((acc_z - np.mean(acc_z)) * taper, n=nfft))
    fh = np.sqrt(np.maximum(fn, 1e-20) * np.maximum(fe, 1e-20))
    return ko_eval_at_freqs(freqs, fh, target_f, b=40.0), ko_eval_at_freqs(freqs, fz, target_f, b=40.0)


def fit_ols(X: np.ndarray, y: np.ndarray) -> np.ndarray:
    coef, *_ = np.linalg.lstsq(X, y, rcond=None)
    return coef


def design_matrix(log_ff0: np.ndarray, log_f0: np.ndarray, mode: str, i1d3d: np.ndarray | None = None, log_cs: np.ndarray | None = None) -> np.ndarray:
    # Clip dimensionless frequency shift gently only for extreme polynomial tails
    x = np.clip(log_ff0, -1.5, 1.8)
    ones = np.ones_like(x)
    if mode == "M1_universal_f_f0":
        return np.column_stack([ones, x, x**2, x**3, log_f0])
    if mode == "M2_basin_I1D3D_cs":
        assert i1d3d is not None and log_cs is not None
        return np.column_stack([ones, x, x**2, x**3, log_f0, i1d3d, log_cs, x * i1d3d])
    raise ValueError(mode)


def main() -> None:
    df = pd.read_csv(OPENAMP_CSV, low_memory=False)
    amp_cols = [c for c in df.columns if c.startswith("amp_") and c != "amp400_FM"]
    hv_cols = [c.replace("amp_", "hv_ave_") for c in amp_cols]
    freqs = np.array([float(c.replace("amp_", "").replace("p", ".")) for c in amp_cols], dtype=np.float64)

    # 1. Global empirical c(f) = A_GIT(f) / HVSR(f) table across all valid sites & subsets
    cf_rows = []
    subsets = {
        "ALL_sites": df,
        "Deep_f0_le_0.5Hz": df[df["f0_hv"] <= 0.50],
        "Mid_0.5_to_2.0Hz": df[(df["f0_hv"] > 0.50) & (df["f0_hv"] <= 2.00)],
        "Stiff_f0_gt_2.0Hz": df[df["f0_hv"] > 2.00],
        "Low_1D_I_le_0.30": df[df["I_1D3D"] <= 0.30],
        "High_3D_I_ge_0.50": df[df["I_1D3D"] >= 0.50],
    }
    for sname, sdf in subsets.items():
        for fc, ac, hc in zip(freqs, amp_cols, hv_cols):
            a = pd.to_numeric(sdf[ac], errors="coerce").to_numpy()
            h = pd.to_numeric(sdf[hc], errors="coerce").to_numpy()
            m = np.isfinite(a) & np.isfinite(h) & (a > 0) & (h > 0)
            if m.sum() < 5:
                continue
            r = a[m] / h[m]
            lr = np.log10(r)
            cf_rows.append({
                "subset": sname,
                "n_sites": int(m.sum()),
                "freq_hz": float(fc),
                "T_s": round(float(1.0 / fc), 3),
                "c_median": round(float(np.median(r)), 4),
                "c_geom_mean": round(float(10.0 ** np.mean(lr)), 4),
                "c_sigma_log10": round(float(np.std(lr, ddof=1)), 4),
                "c_p16": round(float(np.percentile(r, 16)), 4),
                "c_p84": round(float(np.percentile(r, 84)), 4),
                "amp_median": round(float(np.median(a[m])), 4),
                "hv_median": round(float(np.median(h[m])), 4),
            })
    df_cf = pd.DataFrame(cf_rows)
    df_cf.to_csv(TAB_DIR / "openamp_global_cf_table.csv", index=False)
    print(f"Saved global c(f) table: {len(df_cf)} rows")

    # 2. Build long-format modelling dataset (sites with valid f0_hv, I_1D3D, cs, prefecture)
    long_recs = []
    for _, r in df.iterrows():
        f0 = r["f0_hv"]
        pref = r["prefecture"]
        if not (pd.notna(f0) and f0 > 0 and pd.notna(pref)):
            continue
        i1d3d = float(r["I_1D3D"]) if pd.notna(r["I_1D3D"]) else np.nan
        cs = float(r["cs"]) if pd.notna(r["cs"]) and r["cs"] > 0 else np.nan
        vs30 = float(r["vs30"]) if pd.notna(r["vs30"]) and r["vs30"] > 0 else np.nan
        for fc, ac, hc in zip(freqs, amp_cols, hv_cols):
            av, hv = r[ac], r[hc]
            if pd.notna(av) and pd.notna(hv) and av > 0 and hv > 0:
                long_recs.append((str(r["site_code"]), str(pref), float(fc), float(f0), float(av), float(hv), i1d3d, cs, vs30))
    dl = pd.DataFrame(long_recs, columns=["site_code", "prefecture", "f", "f0", "amp", "hv", "I_1D3D", "cs", "vs30"])
    dl["log_c"] = np.log10(dl["amp"] / dl["hv"])
    dl["log_ff0"] = np.log10(dl["f"] / dl["f0"])
    dl["log_f0"] = np.log10(dl["f0"])
    dl["log_cs"] = np.log10(dl["cs"])

    dl_m1 = dl.copy().reset_index(drop=True)
    dl_m2 = dl.dropna(subset=["I_1D3D", "log_cs"]).copy().reset_index(drop=True)
    print(f"Long dataset M1: {len(dl_m1)} pairs ({dl_m1['site_code'].nunique()} sites, {dl_m1['prefecture'].nunique()} prefectures)")
    print(f"Long dataset M2: {len(dl_m2)} pairs ({dl_m2['site_code'].nunique()} sites, {dl_m2['prefecture'].nunique()} prefectures)")

    # Fit M1 & M2 + strict Leave-One-Prefecture-Out (LOPO) spatial CV
    def eval_lopo(df_use: pd.DataFrame, mode: str) -> tuple[np.ndarray, dict]:
        y = df_use["log_c"].to_numpy()
        log_ff0 = df_use["log_ff0"].to_numpy()
        log_f0 = df_use["log_f0"].to_numpy()
        i1 = df_use["I_1D3D"].to_numpy() if mode == "M2_basin_I1D3D_cs" else None
        lcs = df_use["log_cs"].to_numpy() if mode == "M2_basin_I1D3D_cs" else None
        X = design_matrix(log_ff0, log_f0, mode, i1, lcs)
        prefs = df_use["prefecture"].to_numpy()
        uniq_p = np.unique(prefs)
        pred_cv = np.zeros_like(y)
        for p in uniq_p:
            te = prefs == p
            tr = ~te
            b = fit_ols(X[tr], y[tr])
            pred_cv[te] = X[te] @ b
        b_full = fit_ols(X, y)
        # Compare baseline raw HVSR (pred_log_c = 0) vs model
        rmse_raw = float(np.sqrt(np.mean(y**2)))
        rmse_cv = float(np.sqrt(np.mean((y - pred_cv) ** 2)))
        ss_tot = float(np.sum((y - y.mean()) ** 2))
        r2_cv = float(1.0 - np.sum((y - pred_cv) ** 2) / ss_tot)
        # Direct log10(A) R^2 (since log10(A_hat) = log10(HV) + pred_log_c)
        la = np.log10(df_use["amp"].to_numpy())
        lh = np.log10(df_use["hv"].to_numpy())
        r2_amp_raw = float(1.0 - np.sum((la - lh) ** 2) / np.sum((la - la.mean()) ** 2))
        r2_amp_cv = float(1.0 - np.sum((la - (lh + pred_cv)) ** 2) / np.sum((la - la.mean()) ** 2))
        # Deep-basin subset performance (f0 <= 0.5 Hz)
        dm = df_use["f0"].to_numpy() <= 0.50
        rmse_deep_raw = float(np.sqrt(np.mean(y[dm] ** 2)))
        rmse_deep_cv = float(np.sqrt(np.mean((y[dm] - pred_cv[dm]) ** 2)))
        metrics = {
            "model": mode,
            "n_pairs": len(df_use),
            "n_sites": int(df_use["site_code"].nunique()),
            "n_prefectures": int(len(uniq_p)),
            "rmse_log10_raw_hvsr": round(rmse_raw, 4),
            "rmse_log10_lopo_cv": round(rmse_cv, 4),
            "rmse_reduction_pct": round((1.0 - rmse_cv / rmse_raw) * 100.0, 2),
            "r2_log_c_lopo_cv": round(r2_cv, 4),
            "r2_log_A_raw_hvsr": round(r2_amp_raw, 4),
            "r2_log_A_lopo_cv": round(r2_amp_cv, 4),
            "deep_rmse_raw": round(rmse_deep_raw, 4),
            "deep_rmse_lopo_cv": round(rmse_deep_cv, 4),
            "deep_rmse_reduction_pct": round((1.0 - rmse_deep_cv / rmse_deep_raw) * 100.0, 2),
            "bias_log10_raw_deep": round(float(np.mean(-y[dm])), 4),
            "bias_log10_cv_deep": round(float(np.mean(pred_cv[dm] - y[dm])), 4),
        }
        return b_full, metrics

    b_m1, met_m1 = eval_lopo(dl_m1, "M1_universal_f_f0")
    b_m2, met_m2 = eval_lopo(dl_m2, "M2_basin_I1D3D_cs")
    pd.DataFrame([met_m1, met_m2]).to_csv(TAB_DIR / "openamp_law_coefficients_and_cv.csv", index=False)

    print("\n=== CLOSED-FORM LAW COEFFICIENTS ===")
    print("M1 [1, x, x^2, x^3, log10(f0)] (x=log10(f/f0)):", np.round(b_m1, 5).tolist())
    print("M2 [1, x, x^2, x^3, log10(f0), I_1D3D, log10(cs), x*I_1D3D]:", np.round(b_m2, 5).tolist())
    print("\n=== 71-PREFECTURE LOPO SPATIAL CV METRICS ===")
    print(json.dumps([met_m1, met_m2], indent=2))

    # 3. Compute exact Fourier-domain A_obs = FAS_basin/FAS_KTP and HVSR_obs across all 19 Kathmandu events
    events = parse_events()
    df_rec = pd.read_csv(TAB_DIR / "multievent_19eq_records.csv", dtype={"event_id": str})
    ktp_pga = df_rec[df_rec["station"] == "KTP"].set_index("event_id")["pga_gm_cm_s2"].to_dict()

    fas_store: dict[str, dict[str, tuple[np.ndarray, np.ndarray]]] = {}
    for ev in events:
        eid = ev["event_id"]
        fas_store[eid] = {}
        if ev["is_mainshock"]:
            files = {st: RAW_MAIN / f"{st}_copy.dat" for st in ["KTP", "TVU", "PTN", "THM"]}
            loader = load_main_dat
        else:
            files = {p.name[:3]: p for p in sorted((EXT_DIR / eid).glob("*.txt"))}
            loader = load_shigefuji
        for st, fp in files.items():
            arr, fs = loader(fp)
            dt = 1.0 / fs
            an = correct_mitutoyo(arr[:, 1], dt)
            ae = correct_mitutoyo(arr[:, 2], dt)
            az = correct_mitutoyo(arr[:, 3], dt)
            fas_store[eid][st] = compute_fas_33(an, ae, az, dt, freqs)

    # Simple Japan-wide baselines for apples-to-apples defence of M1
    jp_const_log_c = float(dl_m1["log_c"].mean())
    jp_freq_log_c = dl_m1.groupby("f")["log_c"].mean().reindex(freqs).to_numpy()
    print(f"Baselines: single Japan constant c={10**jp_const_log_c:.3f} (log10={jp_const_log_c:.4f})")

    # Zero-tuning blind transfer to Kathmandu (both weak linear n=11 and all n=19)
    # Use Kathmandu station deep fundamental f0_hv from weak-event earthquake HVSR peak in [0.16, 0.80] Hz
    rng = np.random.default_rng(20261224)
    n_boot = 5000
    ktm_rows = []
    base_rows = []
    ktm_curves = {}
    weak_ev_ratios: dict[str, tuple[np.ndarray, np.ndarray, float]] = {}
    m_f0_band = (freqs >= 0.16) & (freqs <= 0.80)
    m_eval = (freqs >= 0.20) & (freqs <= 10.0)

    for st in BASIN_STATIONS:
        for reg_name, cond in [("Weak_linear", lambda e: ktp_pga[e] < 10.0), ("All_events", lambda e: True)]:
            eids = [e["event_id"] for e in events if st in fas_store[e["event_id"]] and cond(e["event_id"])]
            if len(eids) < 2:
                continue
            a_list, h_list = [], []
            for e in eids:
                fh_b, fz_b = fas_store[e][st]
                fh_r, _ = fas_store[e]["KTP"]
                a_list.append(fh_b / np.maximum(fh_r, 1e-20))
                h_list.append(fh_b / np.maximum(fz_b, 1e-20))
            a_arr = np.array(a_list)
            h_arr = np.array(h_list)
            a_med = np.median(a_arr, axis=0)
            h_med = np.median(h_arr, axis=0)
            # Determine f0 from median earthquake HVSR peak in basin band [0.16, 0.80] Hz
            idx_pk = int(np.argmax(h_med[m_f0_band]))
            f0_st = float(freqs[m_f0_band][idx_pk])

            # Apply ZERO-TUNING Japan-trained M1 law + two simple Japan baselines!
            log_c_pred = design_matrix(np.log10(freqs / f0_st), np.full_like(freqs, np.log10(f0_st)), "M1_universal_f_f0") @ b_m1
            a_pred = h_med * (10.0 ** log_c_pred)
            a_const = h_med * (10.0 ** jp_const_log_c)
            a_fmean = h_med * (10.0 ** jp_freq_log_c)

            la = np.log10(a_med[m_eval])
            lh = np.log10(h_med[m_eval])
            lp = np.log10(a_pred[m_eval])
            lc = np.log10(a_const[m_eval])
            lf = np.log10(a_fmean[m_eval])
            rmse_raw = float(np.sqrt(np.mean((la - lh) ** 2)))
            rmse_law = float(np.sqrt(np.mean((la - lp) ** 2)))
            rmse_const = float(np.sqrt(np.mean((la - lc) ** 2)))
            rmse_fmean = float(np.sqrt(np.mean((la - lf) ** 2)))
            bias_raw = float(np.mean(lh - la))
            bias_law = float(np.mean(lp - la))

            # Long-period band (0.21-0.52 Hz ~ T=1.9-4.8 s)
            m_lp = (freqs >= 0.21) & (freqs <= 0.52)
            rmse_lp_raw = float(np.sqrt(np.mean((np.log10(a_med[m_lp]) - np.log10(h_med[m_lp])) ** 2)))
            rmse_lp_law = float(np.sqrt(np.mean((np.log10(a_med[m_lp]) - np.log10(a_pred[m_lp])) ** 2)))
            c_obs_033 = float(a_med[np.argmin(np.abs(freqs - 0.33))] / h_med[np.argmin(np.abs(freqs - 0.33))])
            c_pred_033 = float(10.0 ** log_c_pred[np.argmin(np.abs(freqs - 0.33))])

            ktm_rows.append({
                "station": st,
                "regime": reg_name,
                "n_events": len(eids),
                "f0_eq_hvsr_hz": round(f0_st, 3),
                "c_obs_0.33Hz": round(c_obs_033, 3),
                "c_pred_M1_0.33Hz": round(c_pred_033, 3),
                "rmse_raw_hvsr": round(rmse_raw, 4),
                "rmse_M1_law": round(rmse_law, 4),
                "rmse_change_pct": round((1.0 - rmse_law / rmse_raw) * 100.0, 1),
                "bias_raw_log10": round(bias_raw, 4),
                "bias_M1_log10": round(bias_law, 4),
                "rmse_LP_raw": round(rmse_lp_raw, 4),
                "rmse_LP_M1": round(rmse_lp_law, 4),
            })
            if reg_name == "Weak_linear":
                base_rows.append({
                    "station": st,
                    "n_events": len(eids),
                    "rmse_raw_hvsr": round(rmse_raw, 4),
                    "rmse_jp_constant": round(rmse_const, 4),
                    "red_jp_constant_pct": round((1.0 - rmse_const / rmse_raw) * 100.0, 1),
                    "rmse_jp_freq_mean": round(rmse_fmean, 4),
                    "red_jp_freq_mean_pct": round((1.0 - rmse_fmean / rmse_raw) * 100.0, 1),
                    "rmse_M1_law": round(rmse_law, 4),
                    "red_M1_law_pct": round((1.0 - rmse_law / rmse_raw) * 100.0, 1),
                })
                weak_ev_ratios[st] = (a_arr, h_arr, f0_st)
                ktm_curves[st] = {"f0": f0_st, "a_obs": a_med, "h_obs": h_med, "a_pred": a_pred, "c_obs": a_med / h_med, "c_pred": 10.0 ** log_c_pred}

    df_ktm = pd.DataFrame(ktm_rows)
    df_ktm.to_csv(TAB_DIR / "openamp_kathmandu_blind_transfer.csv", index=False)
    df_base = pd.DataFrame(base_rows)
    df_base.to_csv(TAB_DIR / "openamp_baseline_comparison.csv", index=False)

    # Event-level bootstrap 95% CI on mean 7-station weak-event RMSE reduction for M1 vs raw HVSR
    boot_mean_red = np.empty(n_boot, dtype=np.float64)
    boot_const_red = np.empty(n_boot, dtype=np.float64)
    boot_fmean_red = np.empty(n_boot, dtype=np.float64)
    st_log_c = {}
    for st, (a_arr, h_arr, f0_st) in weak_ev_ratios.items():
        st_log_c[st] = design_matrix(np.log10(freqs / f0_st), np.full_like(freqs, np.log10(f0_st)), "M1_universal_f_f0") @ b_m1
    for b_i in range(n_boot):
        rm_m1, rm_co, rm_fm = [], [], []
        for st, (a_arr, h_arr, _) in weak_ev_ratios.items():
            idx = rng.integers(0, len(a_arr), size=len(a_arr))
            la_b = np.log10(np.median(a_arr[idx], axis=0)[m_eval])
            lh_b = np.log10(np.median(h_arr[idx], axis=0)[m_eval])
            rr = float(np.sqrt(np.mean((la_b - lh_b) ** 2)))
            r1 = float(np.sqrt(np.mean((la_b - (lh_b + st_log_c[st][m_eval])) ** 2)))
            rc = float(np.sqrt(np.mean((la_b - (lh_b + jp_const_log_c)) ** 2)))
            rf = float(np.sqrt(np.mean((la_b - (lh_b + jp_freq_log_c[m_eval])) ** 2)))
            rm_m1.append((1.0 - r1 / rr) * 100.0)
            rm_co.append((1.0 - rc / rr) * 100.0)
            rm_fm.append((1.0 - rf / rr) * 100.0)
        boot_mean_red[b_i] = float(np.mean(rm_m1))
        boot_const_red[b_i] = float(np.mean(rm_co))
        boot_fmean_red[b_i] = float(np.mean(rm_fm))

    baseline_summary = {
        "mean_red_jp_constant_pct": round(float(df_base["red_jp_constant_pct"].mean()), 1),
        "jp_constant_ci95": [round(float(x), 1) for x in np.percentile(boot_const_red, [2.5, 97.5])],
        "mean_red_jp_freq_mean_pct": round(float(df_base["red_jp_freq_mean_pct"].mean()), 1),
        "jp_freq_mean_ci95": [round(float(x), 1) for x in np.percentile(boot_fmean_red, [2.5, 97.5])],
        "mean_red_M1_law_pct": round(float(df_base["red_M1_law_pct"].mean()), 1),
        "M1_law_ci95": [round(float(x), 1) for x in np.percentile(boot_mean_red, [2.5, 97.5])],
    }

    print("\n=== BLIND ZERO-TUNING JAPAN -> KATHMANDU TRANSFER TEST (5% TUKEY TAPER) ===")
    print(df_ktm[df_ktm["regime"] == "Weak_linear"].to_string(index=False))
    print("\n=== BASELINE COMPARISON (RAW vs CONST vs FREQ-MEAN vs M1) ===")
    print(df_base.to_string(index=False))
    print("Mean 7-station weak-event RMSE reductions & 95% event-bootstrap CIs:", baseline_summary)
    print("\n(All 19/8 events comparison):")
    print(df_ktm[df_ktm["regime"] == "All_events"][["station", "n_events", "c_obs_0.33Hz", "c_pred_M1_0.33Hz", "rmse_raw_hvsr", "rmse_M1_law", "rmse_change_pct", "bias_raw_log10", "bias_M1_log10"]].to_string(index=False))

    # Save reusable JSON lookup & closed-form coefficients
    summary = {
        "source": "OpenAmp v1.0 (Zhu et al., 2025, doi:10.25398/rd.northumbria.29649008, CC BY 4.0)",
        "taper": "tukey(alpha=0.05)",
        "freqs_hz": freqs.tolist(),
        "M1_formula": "log10(c) = b0 + b1*x + b2*x^2 + b3*x^3 + b4*log10(f0); x = clip(log10(f/f0), -1.5, 1.8); A_pred = HVSR * 10^log10(c)",
        "M1_coefficients": [round(float(v), 6) for v in b_m1],
        "M2_formula": "log10(c) = b0 + b1*x + b2*x^2 + b3*x^3 + b4*log10(f0) + b5*I_1D3D + b6*log10(cs) + b7*x*I_1D3D",
        "M2_coefficients": [round(float(v), 6) for v in b_m2],
        "lopo_spatial_cv": {"M1": met_m1, "M2": met_m2},
        "baseline_comparison_weak_7sites": baseline_summary,
    }
    (PROC_DIR / "openamp_law_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")

    # Generate publication-grade 4-panel Fig8 (300 dpi)
    plt.rcParams.update({"font.size": 8.4, "axes.titlesize": 9.3, "axes.labelsize": 8.4})
    fig, axes = plt.subplots(2, 2, figsize=(11.4, 8.3), dpi=300)

    # (a) Global c(f) = A_GIT / HVSR across 1,723 sites stratified by f0
    ax = axes[0, 0]
    for sname, col, lbl in [
        ("ALL_sites", "#111827", "All sites (n≈1,720)"),
        ("Deep_f0_le_0.5Hz", "#dc2626", "Deep basin f₀ ≤ 0.5 Hz (n=96)"),
        ("Mid_0.5_to_2.0Hz", "#2563eb", "Mid f₀ 0.5–2.0 Hz (n=363)"),
        ("Stiff_f0_gt_2.0Hz", "#059669", "Stiff f₀ > 2.0 Hz (n=996)"),
    ]:
        sb = df_cf[df_cf["subset"] == sname]
        ax.semilogx(sb["freq_hz"], sb["c_median"], color=col, lw=2.0, label=lbl)
        if sname == "Deep_f0_le_0.5Hz":
            ax.fill_between(sb["freq_hz"], sb["c_p16"], sb["c_p84"], color=col, alpha=0.14)
    ax.axhline(1.0, color="#64748b", ls=":", lw=1.0)
    ax.set_xlim(0.16, 19.1)
    ax.set_ylim(0.5, 4.0)
    ax.set_xlabel("Frequency f [Hz]")
    ax.set_ylabel("c(f) = A_GIT(f) / HVSR(f)")
    ax.set_title("(a) Global HVSR Bias Across 1,723 OpenAmp Sites")
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(fontsize=7.0, loc="upper right")

    # (b) 1D vs 3D dimensionality effect (I_1D3D)
    ax = axes[0, 1]
    for sname, col, lbl in [
        ("Low_1D_I_le_0.30", "#059669", "1D-like (I_1D3D ≤ 0.30)"),
        ("High_3D_I_ge_0.50", "#7c3aed", "2D/3D-like (I_1D3D ≥ 0.50)"),
    ]:
        sb = df_cf[df_cf["subset"] == sname]
        ax.fill_between(sb["freq_hz"], sb["c_p16"], sb["c_p84"], color=col, alpha=0.14)
        ax.semilogx(sb["freq_hz"], sb["c_median"], color=col, lw=2.0, label=lbl)
    # Overlay Kathmandu weak-event c_obs for TVU, PTN, THM
    for st, col, mk in [("TVU", "#1d4ed8", "^"), ("PTN", "#0f766e", "s"), ("THM", "#dc2626", "D")]:
        ax.semilogx(freqs, ktm_curves[st]["c_obs"], marker=mk, ms=3.2, lw=1.1, ls="--", color=col, alpha=0.85, label=f"KTM {st} (weak, n=11)")
    ax.axhline(1.0, color="#64748b", ls=":", lw=1.0)
    ax.set_xlim(0.16, 10.0)
    ax.set_ylim(0.5, 6.5)
    ax.set_xlabel("Frequency f [Hz]")
    ax.set_ylabel("c(f) = A_obs(f) / HVSR(f)")
    ax.set_title("(b) Basin Dimensionality & Kathmandu Position vs. Japan")
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(fontsize=6.7, loc="upper right", ncol=1)

    # (c) Blind zero-tuning transfer test at Kathmandu TVU & THM (weak linear)
    ax = axes[1, 0]
    for st, col in [("TVU", "#1d4ed8"), ("THM", "#dc2626")]:
        kc = ktm_curves[st]
        ax.loglog(freqs, kc["a_obs"], color=col, lw=2.2, label=f"{st} true FAS/KTP")
        ax.loglog(freqs, kc["h_obs"], color=col, lw=1.2, ls=":", alpha=0.85, label=f"{st} raw HVSR")
        ax.loglog(freqs, kc["a_pred"], color=col, lw=1.7, ls="--", label=f"{st} c_M1 × HVSR (zero-tuned)")
    ax.set_xlim(0.16, 10.0)
    ax.set_ylim(0.6, 35)
    ax.set_xlabel("Frequency f [Hz]")
    ax.set_ylabel("Fourier Amplification Factor")
    ax.set_title("(c) Blind Zero-Tuning Transfer: Japan Law → Kathmandu")
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(fontsize=6.5, ncol=2, loc="upper right")

    # (d) RMSE improvement (raw HVSR vs Japan M1 law) across all 7 Kathmandu stations
    ax = axes[1, 1]
    wk = df_ktm[df_ktm["regime"] == "Weak_linear"].set_index("station").loc[BASIN_STATIONS]
    x = np.arange(len(BASIN_STATIONS)); w = 0.36
    ax.bar(x - w / 2, wk["rmse_raw_hvsr"], width=w, color="#94a3b8", label="Raw HVSR (no correction)")
    ax.bar(x + w / 2, wk["rmse_M1_law"], width=w, color="#0d9488", label="M1 c(f, f₀) × HVSR (zero-tuned)")
    ax.set_xticks(x)
    ax.set_xticklabels(BASIN_STATIONS)
    ax.set_ylabel("RMSE  [log₁₀(A_pred / A_obs)], 0.2–10 Hz")
    ax.set_title("(d) Out-of-Country Accuracy Gain (7 Kathmandu Basin Sites)")
    ax.grid(axis="y", alpha=0.25)
    ax.legend(fontsize=7.1, loc="upper right")

    plt.tight_layout(pad=1.4)
    fp = FIG_DIR / "Fig8_Global_OpenAmp_HVSR_Law_and_Kathmandu_Transfer.png"
    fig.savefig(fp, dpi=300)
    plt.close(fig)
    print(f"\nSaved figure: {fp.name}")


if __name__ == "__main__":
    main()
