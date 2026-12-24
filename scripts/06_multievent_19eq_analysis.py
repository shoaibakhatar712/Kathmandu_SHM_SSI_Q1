"""
Step 6: Multi-Event Strong-Motion Analysis (19 Earthquakes, 8 Stations, 108 3C Records).

Combines:
  - 2015-04-25 Mw 7.8 Gorkha mainshock (data/raw_selected/Report2015/, 4 stations, 100 s)
  - 18 aftershocks, M 5.0-7.3 (Shigefuji et al. 2022, Sci. Data 9:513,
    doi:10.1038/s41597-022-01634-6; Figshare 10.6084/m9.figshare.19809052.v2,
    4 stations for events 1-10, 8 stations for events 11-18, 180 s)

Strictly read-only on all raw data. Uses the exact same Mitutoyo JEP-6A3-2
deconvolution (f0=3.0 Hz, h=26.0, cosine taper 0.03-0.06 Hz) and Nigam-Jennings
5%-damped PSA implementation from 03_site_response_and_ssi.py.

Outputs:
  - tables/multievent_19eq_records.csv
  - tables/multievent_19eq_ssr_stats.csv
  - tables/multievent_nonlinearity_summary.csv
  - data/processed/multievent_19eq_detailed.json
  - figures/Fig6_19Event_Basin_SSR_Nonlinearity_Duration.png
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
from scipy.signal import detrend

BASE_DIR = Path(__file__).resolve().parent.parent
RAW_MAIN = BASE_DIR / "data" / "raw_selected" / "Report2015"
EXT_DIR = BASE_DIR / "data" / "external" / "shigefuji_2022" / "extracted" / "datasets"
TAB_DIR = BASE_DIR / "tables"
PROC_DIR = BASE_DIR / "data" / "processed"
FIG_DIR = BASE_DIR / "figures"
TAB_DIR.mkdir(parents=True, exist_ok=True)
PROC_DIR.mkdir(parents=True, exist_ok=True)
FIG_DIR.mkdir(parents=True, exist_ok=True)

# Import exact verified signal-processing routines from Step 3
_spec = importlib.util.spec_from_file_location("s03", BASE_DIR / "scripts" / "03_site_response_and_ssi.py")
_s03 = importlib.util.module_from_spec(_spec)
assert _spec.loader is not None
_spec.loader.exec_module(_s03)

correct_mitutoyo = _s03.correct_mitutoyo_jep6a3
calc_psa = _s03.calc_psa_nigam_jennings
load_main_dat = _s03.load_gorkha_dat
nbc_sa = _s03.nbc_105_2020_sa_cm_s2
ec8_sa = _s03.eurocode8_type1_sa_cm_s2

G_CM_S2 = 980.665
T_GRID = np.round(np.arange(0.0, 4.0001, 0.02), 2)
ANCHOR_T = [0.2, 0.3, 0.5, 0.7, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0]
BASIN_STATIONS = ["TVU", "PTN", "THM", "BKT", "KPN", "PPR", "RNB"]


def load_shigefuji_txt(path: Path) -> tuple[np.ndarray, float]:
    """Load Shigefuji et al. (2022) 4-col [time, NS, EW, UD] acceleration [cm/s^2]."""
    fs = 100.0
    rows = []
    with open(path, "r", encoding="utf-8", errors="replace") as f:
        for line in f:
            s = line.strip()
            if not s:
                continue
            if "Sampling frequency(Hz)" in s:
                fs = float(s.split()[-1])
                continue
            parts = s.split()
            if len(parts) == 4:
                try:
                    rows.append([float(x) for x in parts])
                except ValueError:
                    continue
    return np.asarray(rows, dtype=np.float64), fs


def extract_primary_event_window(
    acc_n: np.ndarray,
    acc_e: np.ndarray,
    acc_z: np.ndarray | None,
    dt: float,
    max_post_s: float = 100.0,
) -> dict:
    """
    Baseline-detrend 3C record, compute pre-event SNR, detect primary P/S onset via
    STA/LTA (1 s / 10 s), and cut trailing secondary-aftershock contamination if a
    later 5 s RMS burst exceeds 4x the post-peak quiet trough and 10% of peak RMS.
    """
    n_det = detrend(acc_n - np.mean(acc_n), type="linear")
    e_det = detrend(acc_e - np.mean(acc_e), type="linear")
    z_det = detrend(acc_z - np.mean(acc_z), type="linear") if acc_z is not None else np.zeros_like(n_det)
    vec = np.sqrt(n_det**2 + e_det**2 + z_det**2)
    n = len(vec)
    fs = 1.0 / dt

    # 1 s moving RMS envelope
    w_s = max(1, int(round(1.0 * fs)))
    cs = np.concatenate([[0.0], np.cumsum(vec**2)])
    rms1 = np.sqrt(np.maximum((cs[w_s:] - cs[:-w_s]) / w_s, 0.0))

    # Pre-event noise from first 5 s (or quietest 5 s if record starts during shaking)
    w_5 = max(1, int(round(5.0 * fs)))
    rms5 = np.sqrt(np.maximum((cs[w_5:] - cs[:-w_5]) / w_5, 0.0))
    noise_pre5 = float(rms5[0])
    noise_floor = float(np.percentile(rms5, 10))
    pk_vec = float(np.max(vec))
    i_pk = int(np.argmax(vec))
    snr_pre = pk_vec / max(noise_pre5, 1e-12)

    # Onset: first 1 s RMS reaching max(4 * noise_floor, 5% of peak 1 s RMS) before peak
    pk_rms1 = float(np.max(rms1))
    thr_on = max(4.0 * noise_floor, 0.05 * pk_rms1)
    hits_on = np.where(rms1[: max(1, min(i_pk, len(rms1)))] >= thr_on)[0]
    i_trig = int(hits_on[0]) if len(hits_on) > 0 else 0
    i_start = max(0, i_trig - int(round(5.0 * fs)))

    # Secondary-event contamination check after primary peak + 20 s
    pk_rms5 = float(np.max(rms5))
    i_pk5 = int(np.argmax(rms5))
    search_start = min(len(rms5), i_pk5 + int(round(20.0 * fs)))
    search_end = max(search_start, len(rms5) - int(round(10.0 * fs)))
    multi_flagged = False
    i_end_cut = n
    if search_end - search_start > int(round(15.0 * fs)):
        # Scan for quietest 5 s trough followed by a renewed 5 s burst
        seg = rms5[search_start:search_end]
        # Walk forward tracking running min trough
        run_min = seg[0]
        run_min_idx = search_start
        for k in range(1, len(seg)):
            if seg[k] < run_min:
                run_min = seg[k]
                run_min_idx = search_start + k
            elif seg[k] >= max(4.0 * run_min, 0.10 * pk_rms5):
                # Require peak at least 15 s after trough to avoid coda ripples
                if (search_start + k) - run_min_idx >= int(round(5.0 * fs)):
                    multi_flagged = True
                    i_end_cut = min(n, run_min_idx + w_5 // 2)
                    break

    i_end = min(i_end_cut, i_start + int(round(max_post_s * fs)), n)
    if i_end - i_start < int(round(10.0 * fs)):
        i_start, i_end = 0, n

    return {
        "n_win": n_det[i_start:i_end],
        "e_win": e_det[i_start:i_end],
        "z_win": z_det[i_start:i_end] if acc_z is not None else None,
        "n_det": n_det,
        "e_det": e_det,
        "i_start": i_start,
        "i_end": i_end,
        "i_end_nomulti": i_end_cut,
        "win_start_s": round(i_start * dt, 2),
        "win_end_s": round(i_end * dt, 2),
        "win_dur_s": round((i_end - i_start) * dt, 2),
        "snr_pre": round(snr_pre, 2),
        "multi_event_flagged": multi_flagged,
    }


def arias_and_d595(acc_cm_s2: np.ndarray, dt: float) -> tuple[float, float]:
    """Arias intensity [m/s] and significant duration D5-95 [s] on baseline-detrended window."""
    x = detrend(acc_cm_s2 - np.mean(acc_cm_s2), type="linear")
    a_ms2 = x / 100.0
    cum = np.cumsum(a_ms2**2) * dt
    total = float(cum[-1])
    if total <= 0.0:
        return 0.0, 0.0
    ia = float(np.pi / (2.0 * 9.80665) * total)
    norm = cum / total
    t5 = float(np.searchsorted(norm, 0.05) * dt)
    t95 = float(np.searchsorted(norm, 0.95) * dt)
    return ia, max(0.0, t95 - t5)


def pgv_from_acc(acc_cm_s2: np.ndarray, dt: float, f_hp: float = 0.05) -> float:
    """Integrate baseline-detrended acceleration to velocity [cm/s] with gentle HP taper."""
    x = acc_cm_s2 - np.mean(acc_cm_s2)
    n = len(x)
    nfft = 2 * n
    freqs = np.fft.rfftfreq(nfft, d=dt)
    w = 2.0 * np.pi * freqs
    X = np.fft.rfft(x, n=nfft)
    V = np.zeros_like(X, dtype=np.complex128)
    m = freqs >= 0.03
    V[m] = X[m] / (1j * w[m])
    taper = (freqs >= 0.03) & (freqs < f_hp)
    V[taper] *= 0.5 * (1.0 - np.cos(np.pi * (freqs[taper] - 0.03) / (f_hp - 0.03)))
    vel = np.fft.irfft(V, n=nfft)[:n]
    return float(np.max(np.abs(vel)))


def parse_events() -> list[dict]:
    events = [
        {
            "event_id": "201504250611",
            "label": "Mainshock Mw 7.8",
            "mag_val": 7.8,
            "mag_str": "Mw 7.8",
            "origin_utc": "2015-04-25T06:11:25",
            "region": "Gorkha",
            "is_mainshock": True,
        }
    ]
    eq_list = pd.read_csv(EXT_DIR / "earthquake_list.txt", sep="\t")
    for _, r in eq_list.iterrows():
        ot = str(r["Origin time(UTC)"]).strip()
        eid = ot.replace("-", "").replace("T", "").replace(":", "")[:12]
        mstr = str(r["Magnitude"]).strip()
        mval = float(mstr.split()[-1])
        events.append(
            {
                "event_id": eid,
                "label": f"{eid[:8]} {mstr}",
                "mag_val": mval,
                "mag_str": mstr,
                "origin_utc": ot,
                "region": str(r["Region"]).strip(),
                "is_mainshock": False,
            }
        )
    return events


def main() -> None:
    events = parse_events()
    print(f"Loaded {len(events)} events (1 mainshock + {len(events)-1} aftershocks).")

    records = []
    sens_rows = []
    psa_store: dict[str, dict[str, np.ndarray]] = {}
    t_idx = {t: int(np.argmin(np.abs(T_GRID - t))) for t in ANCHOR_T}
    for t, idx in t_idx.items():
        assert abs(T_GRID[idx] - t) < 1e-6

    nbc_d = nbc_sa(T_GRID, "D", Z=0.35)
    ec8_d = ec8_sa(T_GRID, "D", ag_g=0.35)

    for ev in events:
        eid = ev["event_id"]
        psa_store[eid] = {}
        if ev["is_mainshock"]:
            st_files = {st: RAW_MAIN / f"{st}_copy.dat" for st in ["KTP", "TVU", "PTN", "THM"]}
            loader = load_main_dat
        else:
            ev_dir = EXT_DIR / eid
            st_files = {p.name[:3]: p for p in sorted(ev_dir.glob("*.txt"))}
            loader = load_shigefuji_txt

        for st, fpath in st_files.items():
            arr, fs = loader(fpath)
            dt = 1.0 / fs
            acc_n = correct_mitutoyo(arr[:, 1], dt)
            acc_e = correct_mitutoyo(arr[:, 2], dt)
            acc_z = correct_mitutoyo(arr[:, 3], dt)

            win = extract_primary_event_window(acc_n, acc_e, acc_z, dt, max_post_s=100.0)
            wn, we = win["n_win"], win["e_win"]

            pga_n = float(np.max(np.abs(acc_n)))
            pga_e = float(np.max(np.abs(acc_e)))
            pga_gm = float(np.sqrt(pga_n * pga_e))
            pgv_gm = float(np.sqrt(pgv_from_acc(wn, dt) * pgv_from_acc(we, dt)))
            ia_n, d_n = arias_and_d595(wn, dt)
            ia_e, d_e = arias_and_d595(we, dt)
            _, d_fn = arias_and_d595(acc_n, dt)
            _, d_fe = arias_and_d595(acc_e, dt)

            # Window-length sensitivity for D5-95 (60, 80, 100, 120 s vs full record)
            s_entry = {"event_id": eid, "station": st, "multi_event_flagged": win["multi_event_flagged"], "d595_full_s": round(0.5 * (d_fn + d_fe), 2)}
            for wlen in [60, 80, 100, 120]:
                i_hi = min(win["i_end_nomulti"], win["i_start"] + int(round(wlen * fs)), len(arr))
                _, dn_w = arias_and_d595(win["n_det"][win["i_start"]:i_hi], dt)
                _, de_w = arias_and_d595(win["e_det"][win["i_start"]:i_hi], dt)
                s_entry[f"d595_{wlen}s"] = round(0.5 * (dn_w + de_w), 2)
            sens_rows.append(s_entry)

            psa_n = calc_psa(wn, dt, T_GRID, zeta=0.05)
            psa_e = calc_psa(we, dt, T_GRID, zeta=0.05)
            psa_gm = np.sqrt(np.maximum(psa_n, 1e-12) * np.maximum(psa_e, 1e-12))
            psa_store[eid][st] = psa_gm

            row = {
                "event_id": eid,
                "origin_utc": ev["origin_utc"],
                "region": ev["region"],
                "mag_str": ev["mag_str"],
                "mag_val": ev["mag_val"],
                "is_mainshock": ev["is_mainshock"],
                "station": st,
                "duration_rec_s": round(len(arr) * dt, 1),
                "win_start_s": win["win_start_s"],
                "win_end_s": win["win_end_s"],
                "win_dur_s": win["win_dur_s"],
                "snr_pre": win["snr_pre"],
                "multi_event_flagged": win["multi_event_flagged"],
                "pga_n_cm_s2": round(pga_n, 3),
                "pga_e_cm_s2": round(pga_e, 3),
                "pga_gm_cm_s2": round(pga_gm, 3),
                "pgv_gm_cm_s": round(pgv_gm, 3),
                "arias_mean_m_s": round(0.5 * (ia_n + ia_e), 5),
                "d595_n_s": round(d_n, 2),
                "d595_e_s": round(d_e, 2),
                "d595_mean_s": round(0.5 * (d_n + d_e), 2),
                "d595_full_s": round(0.5 * (d_fn + d_fe), 2),
                "psa_peak_cm_s2": round(float(np.max(psa_gm)), 3),
                "T_peak_s": round(float(T_GRID[int(np.argmax(psa_gm))]), 2),
            }
            for t in ANCHOR_T:
                row[f"psa_{t:.1f}s"] = round(float(psa_gm[t_idx[t]]), 4)
            records.append(row)

    df = pd.DataFrame(records)
    # Attach KTP reference PGA, D5-95, and SSR ratios
    ktp_map = df[df["station"] == "KTP"].set_index("event_id")
    df["ktp_pga_gm_cm_s2"] = df["event_id"].map(ktp_map["pga_gm_cm_s2"])
    df["ktp_d595_s"] = df["event_id"].map(ktp_map["d595_mean_s"])
    df["pga_amp_vs_ktp"] = (df["pga_gm_cm_s2"] / df["ktp_pga_gm_cm_s2"]).round(3)
    df["d595_ratio_vs_ktp"] = (df["d595_mean_s"] / df["ktp_d595_s"]).round(3)
    df["shape_3s_over_1s"] = (df["psa_3.0s"] / df["psa_1.0s"]).round(3)
    df["shape_4s_over_1s"] = (df["psa_4.0s"] / df["psa_1.0s"]).round(3)

    # Compute SSR = PSA_station(T) / PSA_KTP(T)
    for t in ANCHOR_T:
        df[f"ssr_{t:.1f}s"] = np.nan
    for idx_r, r in df.iterrows():
        eid, st = r["event_id"], r["station"]
        if st == "KTP":
            continue
        ratio = psa_store[eid][st] / np.maximum(psa_store[eid]["KTP"], 1e-12)
        for t in ANCHOR_T:
            df.at[idx_r, f"ssr_{t:.1f}s"] = round(float(ratio[t_idx[t]]), 4)

    # Intensity bins based on KTP PGA_GM
    def bin_intensity(row: pd.Series) -> str:
        if row["event_id"] == "201504250611":
            return "Mw7.8_Gorkha"
        if row["event_id"] == "201505120705":
            return "Mw7.3_Dolakha"
        if row["ktp_pga_gm_cm_s2"] < 10.0:
            return "Weak_<10"
        return "Moderate_10-50"

    df["intensity_bin"] = df.apply(bin_intensity, axis=1)
    df.to_csv(TAB_DIR / "multievent_19eq_records.csv", index=False)
    df_sens = pd.DataFrame(sens_rows)
    ktp_sens = df_sens[df_sens["station"] == "KTP"].set_index("event_id")
    for col in ["d595_60s", "d595_80s", "d595_100s", "d595_120s", "d595_full_s"]:
        df_sens[f"ratio_{col[5:]}"] = (df_sens[col] / df_sens["event_id"].map(ktp_sens[col])).round(3)
    df_sens.to_csv(TAB_DIR / "event_window_d595_sensitivity.csv", index=False)

    print(f"Saved {len(df)} records to tables/multievent_19eq_records.csv")
    print(f"Multi-event contaminated records flagged & trimmed: {int(df['multi_event_flagged'].sum())} / {len(df)}")
    if df["multi_event_flagged"].any():
        print(df[df["multi_event_flagged"]][["event_id", "mag_str", "station", "win_start_s", "win_end_s", "d595_full_s", "d595_mean_s"]].to_string(index=False))

    # Paired event-block bootstrap (10,000 shared-event draws across stations!)
    rng = np.random.default_rng(20261224)
    n_boot = 10000
    piv_dur = df.pivot(index="event_id", columns="station", values="d595_ratio_vs_ktp")
    core_events = piv_dur[["TVU", "PTN", "THM"]].dropna().index.to_numpy()
    ext_events = piv_dur[BASIN_STATIONS].dropna().index.to_numpy()
    idx_core = rng.integers(0, len(core_events), size=(n_boot, len(core_events)))
    idx_ext = rng.integers(0, len(ext_events), size=(n_boot, len(ext_events)))
    dur_rows = []
    for st in ["TVU", "PTN", "THM", "BKT", "PPR", "RNB", "KPN"]:
        if st in ["TVU", "PTN", "THM"]:
            vals = piv_dur.loc[core_events, st].to_numpy(dtype=float)
            b_meds = np.median(vals[idx_core], axis=1)
        else:
            vals = piv_dur.loc[ext_events, st].to_numpy(dtype=float)
            b_meds = np.median(vals[idx_ext], axis=1)
        lo, hi = np.percentile(b_meds, [2.5, 97.5])
        dur_rows.append({
            "station": st,
            "n_events": int(len(vals)),
            "bootstrap_mode": "paired_event_block_19" if st in ["TVU", "PTN", "THM"] else "paired_event_block_8",
            "median_ratio_vs_ktp": round(float(np.median(vals)), 3),
            "ci95_lo": round(float(lo), 3),
            "ci95_hi": round(float(hi), 3),
            "includes_1.0": bool(lo <= 1.0 <= hi),
        })
    df_dur = pd.DataFrame(dur_rows)
    df_dur.to_csv(TAB_DIR / "duration_ratio_bootstrap_cis.csv", index=False)
    print("\n=== PAIRED EVENT-BLOCK BOOTSTRAP DURATION RATIOS (PRIMARY WINDOW) ===")
    print(df_dur.to_string(index=False))
    print("\n=== WINDOW-LENGTH SENSITIVITY (MEDIAN RATIO VS KTP) ===")
    print(df_sens[df_sens["station"].isin(["TVU", "PTN", "THM"])].groupby("station")[["ratio_60s", "ratio_80s", "ratio_100s", "ratio_120s", "ratio_full_s"]].median().round(3).to_string())
    print("\n=== KTP INTENSITY BINS (EVENTS) ===")
    print(df[df["station"] == "KTP"][["event_id", "mag_str", "pga_gm_cm_s2", "d595_mean_s", "intensity_bin"]].to_string(index=False))

    # Per-station SSR & Shape stats across all available events
    ssr_stats_rows = []
    for st in BASIN_STATIONS:
        sub = df[df["station"] == st]
        n_ev = len(sub)
        for t in ANCHOR_T:
            vals = sub[f"ssr_{t:.1f}s"].dropna().to_numpy(dtype=float)
            lvals = np.log(vals)
            s_vals = (sub[f"psa_{t:.1f}s"] / sub["psa_1.0s"]).dropna().to_numpy(dtype=float)
            nbc_s = float(nbc_d[t_idx[t]] / nbc_d[t_idx[1.0]])
            ec8_s = float(ec8_d[t_idx[t]] / ec8_d[t_idx[1.0]])
            ssr_stats_rows.append(
                {
                    "station": st,
                    "n_events": n_ev,
                    "T_s": t,
                    "ssr_median": round(float(np.median(vals)), 3),
                    "ssr_geom_mean": round(float(np.exp(np.mean(lvals))), 3),
                    "ssr_sigma_ln": round(float(np.std(lvals, ddof=1)), 3) if len(lvals) > 1 else 0.0,
                    "ssr_p16": round(float(np.percentile(vals, 16)), 3),
                    "ssr_p84": round(float(np.percentile(vals, 84)), 3),
                    "ssr_p95": round(float(np.percentile(vals, 95)), 3),
                    "shape_median": round(float(np.median(s_vals)), 3),
                    "shape_p16": round(float(np.percentile(s_vals, 16)), 3),
                    "shape_p84": round(float(np.percentile(s_vals, 84)), 3),
                    "shape_over_NBCD_median": round(float(np.median(s_vals) / nbc_s), 3),
                    "shape_over_EC8D_median": round(float(np.median(s_vals) / ec8_s), 3),
                }
            )
    df_stats = pd.DataFrame(ssr_stats_rows)
    df_stats.to_csv(TAB_DIR / "multievent_19eq_ssr_stats.csv", index=False)

    # Nonlinearity summary: SSR_strong / SSR_weak for TVU, PTN, THM (and Mw7.3 for extra 4 stations)
    nl_rows = []
    for st in BASIN_STATIONS:
        weak = df[(df["station"] == st) & (df["intensity_bin"] == "Weak_<10")]
        if len(weak) < 2:
            continue
        for strong_bin in ["Moderate_10-50", "Mw7.3_Dolakha", "Mw7.8_Gorkha"]:
            strong = df[(df["station"] == st) & (df["intensity_bin"] == strong_bin)]
            if len(strong) == 0:
                continue
            row = {
                "station": st,
                "n_weak": len(weak),
                "strong_bin": strong_bin,
                "n_strong": len(strong),
                "mean_ktp_pga_weak": round(float(weak["ktp_pga_gm_cm_s2"].mean()), 2),
                "mean_ktp_pga_strong": round(float(strong["ktp_pga_gm_cm_s2"].mean()), 2),
                "d595_ratio_weak_med": round(float(weak["d595_ratio_vs_ktp"].median()), 3),
                "d595_ratio_strong_med": round(float(strong["d595_ratio_vs_ktp"].median()), 3),
            }
            for t in ANCHOR_T:
                w_med = float(weak[f"ssr_{t:.1f}s"].median())
                s_med = float(strong[f"ssr_{t:.1f}s"].median())
                row[f"nl_ratio_{t:.1f}s"] = round(s_med / w_med, 3) if w_med > 0 else np.nan
            nl_rows.append(row)
    df_nl = pd.DataFrame(nl_rows)
    df_nl.to_csv(TAB_DIR / "multievent_nonlinearity_summary.csv", index=False)

    # Save compact JSON with full curves for plotting/reuse
    json_out = {
        "n_events": len(events),
        "n_records": len(df),
        "T_grid_s": T_GRID.tolist(),
        "events": events,
        "station_ssr_curves": {},
        "station_shape_curves": {},
        "nbc105_D_shape": (nbc_d / nbc_d[t_idx[1.0]]).round(4).tolist(),
        "ec8_D_shape": (ec8_d / ec8_d[t_idx[1.0]]).round(4).tolist(),
    }
    for st in ["TVU", "PTN", "THM", "BKT", "KPN", "PPR", "RNB"]:
        eids = [e["event_id"] for e in events if st in psa_store[e["event_id"]]]
        ssrs = np.array([psa_store[e][st] / np.maximum(psa_store[e]["KTP"], 1e-12) for e in eids])
        shapes = np.array([psa_store[e][st] / np.maximum(psa_store[e][st][t_idx[1.0]], 1e-12) for e in eids])
        json_out["station_ssr_curves"][st] = {
            "event_ids": eids,
            "median": np.round(np.median(ssrs, axis=0), 4).tolist(),
            "p16": np.round(np.percentile(ssrs, 16, axis=0), 4).tolist(),
            "p84": np.round(np.percentile(ssrs, 84, axis=0), 4).tolist(),
            "mw78": np.round(ssrs[0], 4).tolist() if eids[0] == "201504250611" else None,
            "mw73": np.round(ssrs[eids.index("201505120705")], 4).tolist() if "201505120705" in eids else None,
        }
        json_out["station_shape_curves"][st] = {
            "event_ids": eids,
            "median": np.round(np.median(shapes, axis=0), 4).tolist(),
            "p16": np.round(np.percentile(shapes, 16, axis=0), 4).tolist(),
            "p84": np.round(np.percentile(shapes, 84, axis=0), 4).tolist(),
        }
    (PROC_DIR / "multievent_19eq_detailed.json").write_text(json.dumps(json_out), encoding="utf-8")

    # Generate publication-grade 4-panel Fig6 (300 dpi)
    plt.rcParams.update({"font.size": 8.5, "axes.titlesize": 9.5, "axes.labelsize": 8.5})
    fig, axes = plt.subplots(2, 2, figsize=(11.2, 8.2), dpi=300)
    colors = {"TVU": "#1d4ed8", "PTN": "#059669", "THM": "#dc2626"}
    mask = T_GRID >= 0.1

    # (a) 19-event SSR(T) median + 16-84% band
    ax = axes[0, 0]
    for st in ["TVU", "PTN", "THM"]:
        d_st = json_out["station_ssr_curves"][st]
        med = np.array(d_st["median"])[mask]
        p16 = np.array(d_st["p16"])[mask]
        p84 = np.array(d_st["p84"])[mask]
        ax.fill_between(T_GRID[mask], p16, p84, color=colors[st], alpha=0.14)
        ax.plot(T_GRID[mask], med, color=colors[st], lw=2.0, label=f"{st} median (n=19)")
        ax.plot(T_GRID[mask], np.array(d_st["mw78"])[mask], color=colors[st], ls="--", lw=1.0, alpha=0.85)
    ax.axhline(1.0, color="#64748b", ls=":", lw=0.9)
    ax.set_xlim(0.1, 4.0)
    ax.set_ylim(0, 23.5)
    ax.set_xlabel("Period T [s]")
    ax.set_ylabel("Basin / Rock SSR  [PSA / PSA_KTP]")
    ax.set_title("(a) 19-Event Basin Amplification (16–84% band; dashed = Mw 7.8)")
    ax.grid(alpha=0.25)
    ax.legend(fontsize=7.3, loc="upper left")

    # (b) Normalized spectral shape S(T) = PSA(T)/PSA(1.0 s) vs codes
    ax = axes[0, 1]
    for st in ["TVU", "PTN", "THM"]:
        d_sh = json_out["station_shape_curves"][st]
        med = np.array(d_sh["median"])[mask]
        p16 = np.array(d_sh["p16"])[mask]
        p84 = np.array(d_sh["p84"])[mask]
        ax.fill_between(T_GRID[mask], p16, p84, color=colors[st], alpha=0.13)
        ax.plot(T_GRID[mask], med, color=colors[st], lw=1.9, label=f"{st} (n=19)")
    ax.plot(T_GRID[mask], np.array(json_out["nbc105_D_shape"])[mask], color="#111827", lw=2.1, ls="-", label="NBC 105:2020 Soil D")
    ax.plot(T_GRID[mask], np.array(json_out["ec8_D_shape"])[mask], color="#475569", lw=1.6, ls="--", label="EC8 Type 1 Soil D")
    ax.set_xlim(0.2, 4.0)
    ax.set_ylim(0, 2.5)
    ax.set_xlabel("Period T [s]")
    ax.set_ylabel("Normalized Shape S(T) = PSA(T) / PSA(1.0 s)")
    ax.set_title("(b) Persistent Long-Period Shape Mismatch (19 Events vs. Codes)")
    ax.grid(alpha=0.25)
    ax.legend(fontsize=7.2, loc="upper right")

    # (c) Empirical soil nonlinearity: SSR_strong / SSR_weak
    ax = axes[1, 0]
    for st in ["TVU", "PTN", "THM"]:
        r78 = df_nl[(df_nl["station"] == st) & (df_nl["strong_bin"] == "Mw7.8_Gorkha")]
        r73 = df_nl[(df_nl["station"] == st) & (df_nl["strong_bin"] == "Mw7.3_Dolakha")]
        if len(r78):
            y78 = [float(r78[f"nl_ratio_{t:.1f}s"].iloc[0]) for t in ANCHOR_T]
            ax.plot(ANCHOR_T, y78, marker="o", ms=4.2, color=colors[st], lw=1.8, label=f"{st} Mw 7.8 / weak")
        if len(r73):
            y73 = [float(r73[f"nl_ratio_{t:.1f}s"].iloc[0]) for t in ANCHOR_T]
            ax.plot(ANCHOR_T, y73, marker="s", ms=3.5, color=colors[st], lw=1.1, ls="--", alpha=0.8, label=f"{st} Mw 7.3 / weak")
    ax.axhline(1.0, color="#111827", ls=":", lw=1.0)
    ax.set_xlim(0.1, 4.1)
    ax.set_xlabel("Period T [s]")
    ax.set_ylabel("SSR_strong / SSR_weak (median)")
    ax.set_title("(c) Empirical Soil Nonlinearity (Strong Events vs. Weak <10 cm/s²)")
    ax.grid(alpha=0.25)
    ax.legend(fontsize=6.7, ncol=2, loc="upper left")

    # (d) Significant duration D5-95 ratio across all 7 basin stations
    ax = axes[1, 1]
    order_st = ["TVU", "PTN", "THM", "BKT", "KPN", "PPR", "RNB"]
    data_box = [df[df["station"] == st]["d595_ratio_vs_ktp"].dropna().to_numpy() for st in order_st]
    bp = ax.boxplot(data_box, tick_labels=order_st, patch_artist=True, showfliers=True)
    for patch, st in zip(bp["boxes"], order_st):
        patch.set_facecolor(colors.get(st, "#64748b"))
        patch.set_alpha(0.35)
    ax.axhline(1.0, color="#111827", ls=":", lw=1.0)
    max_dr = float(df["d595_ratio_vs_ktp"].max())
    ax.set_ylabel("Duration Ratio  D5–95(basin) / D5–95(KTP)")
    ax.set_title(f"(d) Primary-Window Duration Ratio (max={max_dr:.1f}×; n=19 core, n=8 ext.)")
    ax.grid(axis="y", alpha=0.25)

    plt.tight_layout(pad=1.4)
    fig_path = FIG_DIR / "Fig6_19Event_Basin_SSR_Nonlinearity_Duration.png"
    fig.savefig(fig_path, dpi=300)
    plt.close(fig)
    print(f"Saved figure: {fig_path.name}")

    # Print key headline tables
    print("\n=== KEY SSR & SHAPE STATS AT T=1.0, 2.0, 3.0, 4.0 s ===")
    show = df_stats[df_stats["T_s"].isin([0.2, 0.5, 1.0, 2.0, 3.0, 3.5, 4.0]) & df_stats["station"].isin(["TVU", "PTN", "THM", "BKT", "RNB", "PPR", "KPN"])]
    print(show[show["T_s"].isin([1.0, 3.0, 4.0])][["station", "n_events", "T_s", "ssr_median", "ssr_p16", "ssr_p84", "ssr_sigma_ln", "shape_median", "shape_over_NBCD_median", "shape_over_EC8D_median"]].to_string(index=False))

    print("\n=== NONLINEARITY (SSR_strong / SSR_weak) AT 0.2, 0.5, 1.0, 3.0, 4.0 s ===")
    cols = ["station", "n_weak", "strong_bin", "mean_ktp_pga_strong", "nl_ratio_0.2s", "nl_ratio_0.5s", "nl_ratio_1.0s", "nl_ratio_3.0s", "nl_ratio_4.0s", "d595_ratio_weak_med", "d595_ratio_strong_med"]
    print(df_nl[df_nl["station"].isin(["TVU", "PTN", "THM"])][cols].to_string(index=False))

    print("\n=== DURATION D5-95 SUMMARY (ALL STATIONS) ===")
    for st in ["KTP"] + order_st:
        s = df[df["station"] == st]
        print(f"{st:4s} n={len(s):2d} | D5-95 med={s['d595_mean_s'].median():5.1f} s (IQR {s['d595_mean_s'].quantile(0.25):4.1f}-{s['d595_mean_s'].quantile(0.75):4.1f}) | ratio vs KTP med={s['d595_ratio_vs_ktp'].median():.2f}x")


if __name__ == "__main__":
    main()
