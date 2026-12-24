"""
Step 7: Direct Field-vs-1D-EQL Validation (19 Earthquakes), Vs ±20% Sensitivity,
        and True Multi-Damping (2%/5%/10%) Spectra.

Closes the remaining open Q1 reviewer items using exact real waveforms and the
exact verified 1D Kelvin-Voigt SH solver (transfer_1d_sh, vd91_eval) from Step 3:
  1. Vs ±20% scaling sensitivity on RATNA_BH2_120m, RATNA_BH2_Basin_340m, and
     DTPalace_326m_RealisticRho (Mw 7.8 KTP N/E; 18 runs).
  2. Full 19-event 1D EQL simulation (nfft=32768 so 180 s aftershocks never wrap)
     driven by all 19 real KTP rock earthquakes (N/E; 38 runs), computing:
       - Observed vs. 1D-EQL predicted period elongation & short-period deamplification
       - 19-event model-discrepancy factor B(T) = PSA_obs(T) / PSA_1D_EQL(T)
         (median, geom mean, sigma_ln, p16, p84, p95) at TVU, PTN, THM!
  3. True recomputed Nigam-Jennings PSA at damping zeta = 2%, 5%, 10% for
     Mw 7.8 Gorkha and Mw 7.3 Dolakha (replacing EC8 eta approximations).

Outputs:
  - tables/eql_vs_pm20_sensitivity.csv
  - tables/eql_19eq_basin_factor_stats.csv
  - tables/eql_19eq_runs.csv
  - tables/true_multidamping_psa_ratios.csv
  - figures/Fig7_19Event_EQL_Validation_and_Vs_Sensitivity.png
"""

from __future__ import annotations

import importlib.util
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.signal import find_peaks

BASE_DIR = Path(__file__).resolve().parent.parent
RAW_MAIN = BASE_DIR / "data" / "raw_selected" / "Report2015"
EXT_DIR = BASE_DIR / "data" / "external" / "shigefuji_2022" / "extracted" / "datasets"
TAB_DIR = BASE_DIR / "tables"
FIG_DIR = BASE_DIR / "figures"

# Import verified Step 3 & Step 6 functions
_s3_spec = importlib.util.spec_from_file_location("s03", BASE_DIR / "scripts" / "03_site_response_and_ssi.py")
_s03 = importlib.util.module_from_spec(_s3_spec)
assert _s3_spec.loader is not None
_s3_spec.loader.exec_module(_s03)

_s6_spec = importlib.util.spec_from_file_location("s06", BASE_DIR / "scripts" / "06_multievent_19eq_analysis.py")
_s06 = importlib.util.module_from_spec(_s6_spec)
assert _s6_spec.loader is not None
_s6_spec.loader.exec_module(_s06)

correct_mitutoyo = _s03.correct_mitutoyo_jep6a3
calc_psa = _s03.calc_psa_nigam_jennings
transfer_1d_sh = _s03.transfer_1d_sh
vd91_eval = _s03.vd91_eval
run_eql_16k = _s03.run_equivalent_linear_1d
compute_vs30 = _s03.compute_vs30
nbc_sa = _s03.nbc_105_2020_sa_cm_s2
ec8_sa = _s03.eurocode8_type1_sa_cm_s2
load_main_dat = _s03.load_gorkha_dat
load_shigefuji = _s06.load_shigefuji_txt
parse_events = _s06.parse_events

T_GRID = np.round(np.arange(0.0, 4.0001, 0.02), 2)
ANCHOR_T = [0.2, 0.3, 0.5, 0.7, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0]
T_IDX = {t: int(np.argmin(np.abs(T_GRID - t))) for t in ANCHOR_T}


def run_eql_safe_nfft(
    acc_rock_cm_s2: np.ndarray,
    dt: float,
    profile: list[dict[str, Any]],
    vs_rock: float = 1500.0,
    rho_rock: float = 2500.0,
    eff_strain_ratio: float = 0.65,
    max_iter: int = 20,
    tol: float = 0.005,
) -> dict[str, Any]:
    """Same exact algorithm as Step 3, using nfft=32768 so 180 s records never truncate."""
    sub_layers = []
    for lay in profile:
        max_h = max(3.0, lay["vs_m_s"] / 200.0)
        n_sub = max(1, int(np.ceil(lay["h_m"] / max_h)))
        for _ in range(n_sub):
            sub_layers.append({"h_m": lay["h_m"] / n_sub, "vs0": lay["vs_m_s"], "rho": lay["rho_kg_m3"], "pi": lay["pi"]})
    n_lay = len(sub_layers)
    h_arr = np.array([l["h_m"] for l in sub_layers], dtype=np.float64)
    vs0_arr = np.array([l["vs0"] for l in sub_layers], dtype=np.float64)
    rho_arr = np.array([l["rho"] for l in sub_layers], dtype=np.float64)
    pi_arr = [l["pi"] for l in sub_layers]

    acc_m_s2 = (acc_rock_cm_s2 - np.mean(acc_rock_cm_s2)) / 100.0
    n = len(acc_m_s2)
    nfft = 32768 if n > 16384 else 16384
    freqs = np.fft.rfftfreq(nfft, d=dt)
    A_rock = np.fft.rfft(acc_m_s2, n=nfft)

    g_ratio = np.ones(n_lay, dtype=np.float64)
    xi = np.array([vd91_eval(1e-4, p)[1] for p in pi_arr], dtype=np.float64)
    H_surf_0, _ = transfer_1d_sh(freqs, h_arr, vs0_arr, rho_arr, xi, vs_rock, rho_rock)

    gamma_max_pct = np.zeros(n_lay, dtype=np.float64)
    iters = 0
    for it in range(max_iter):
        iters = it + 1
        vs_curr = vs0_arr * np.sqrt(g_ratio)
        H_surf, H_strain = transfer_1d_sh(freqs, h_arr, vs_curr, rho_arr, xi, vs_rock, rho_rock)
        new_g = np.zeros(n_lay, dtype=np.float64)
        new_xi = np.zeros(n_lay, dtype=np.float64)
        for m in range(n_lay):
            gamma_t = np.fft.irfft(H_strain[m] * A_rock, n=nfft)[:n]
            gmax = float(np.max(np.abs(gamma_t))) * 100.0
            gamma_max_pct[m] = gmax
            gg, d_dec = vd91_eval(eff_strain_ratio * gmax, pi_arr[m])
            new_g[m] = gg
            new_xi[m] = d_dec
        rel_diff = float(np.max(np.abs(new_g - g_ratio) / g_ratio))
        g_ratio = 0.7 * new_g + 0.3 * g_ratio
        xi = 0.7 * new_xi + 0.3 * xi
        if rel_diff < tol:
            break

    vs_final = vs0_arr * np.sqrt(g_ratio)
    H_surf_eq, _ = transfer_1d_sh(freqs, h_arr, vs_final, rho_arr, xi, vs_rock, rho_rock)
    acc_surf_cm_s2 = np.fft.irfft(H_surf_eq * A_rock, n=nfft)[:n] * 100.0

    m_f = (freqs >= 0.10) & (freqs <= 15.0)
    f_band = freqs[m_f]
    amp0 = np.abs(H_surf_0[m_f])
    ampeq = np.abs(H_surf_eq[m_f])
    f_qw_0 = 1.0 / (4.0 * float(np.sum(h_arr / vs0_arr)))
    pks0, _ = find_peaks(amp0, prominence=0.03, height=1.04)
    pks0_near = [int(i) for i in pks0 if 0.55 * f_qw_0 <= f_band[i] <= 1.65 * f_qw_0]
    f_fund_0 = float(f_band[pks0_near[0]]) if pks0_near else float(f_band[np.argmax(amp0)])

    f_qw_eq = 1.0 / (4.0 * float(np.sum(h_arr / vs_final)))
    m_eq = (f_band >= 0.06) & (f_band <= min(15.0, 1.15 * f_fund_0))
    f_sub, a_sub = f_band[m_eq], ampeq[m_eq]
    pks_eq, _ = find_peaks(a_sub, prominence=0.02, height=1.02)
    pks_near = [int(i) for i in pks_eq if 0.50 * f_qw_eq <= f_sub[i] <= min(1.50 * f_qw_eq, 1.05 * f_fund_0)]
    f_fund_eq = float(f_sub[pks_near[0]]) if pks_near else (float(f_sub[pks_eq[0]]) if len(pks_eq) else float(f_sub[np.argmax(a_sub)]))

    return {
        "acc_surf_cm_s2": acc_surf_cm_s2,
        "pga_surf_cm_s2": float(np.max(np.abs(acc_surf_cm_s2))),
        "f_fund_0_hz": f_fund_0,
        "T_fund_0_s": 1.0 / f_fund_0,
        "f_fund_eq_hz": f_fund_eq,
        "T_fund_eq_s": 1.0 / f_fund_eq,
        "elongation": (1.0 / f_fund_eq) / (1.0 / f_fund_0),
        "max_strain_pct": float(np.max(gamma_max_pct)),
        "min_g_gmax": float(np.min(g_ratio)),
        "max_damping_pct": float(100.0 * np.max(xi)),
        "iterations": iters,
    }


def scale_profile(layers: list[dict[str, Any]], factor: float) -> list[dict[str, Any]]:
    return [{**l, "vs_m_s": l["vs_m_s"] * factor} for l in layers]


def main() -> None:
    # Core profiles from Step 3
    base_profiles = {
        "RATNA_BH2_120m": (
            [
                {"h_m": 23.8, "vs_m_s": 147.5, "rho_kg_m3": 1750.0, "pi": 30},
                {"h_m": 87.2, "vs_m_s": 337.2, "rho_kg_m3": 1900.0, "pi": 30},
                {"h_m": 9.0, "vs_m_s": 501.0, "rho_kg_m3": 2050.0, "pi": 0},
            ],
            760.0, 2300.0,
        ),
        "RATNA_BH2_Basin_340m": (
            [
                {"h_m": 23.8, "vs_m_s": 147.5, "rho_kg_m3": 1750.0, "pi": 30},
                {"h_m": 87.2, "vs_m_s": 337.2, "rho_kg_m3": 1900.0, "pi": 30},
                {"h_m": 129.0, "vs_m_s": 501.0, "rho_kg_m3": 2050.0, "pi": 0},
                {"h_m": 100.0, "vs_m_s": 720.0, "rho_kg_m3": 2150.0, "pi": 0},
            ],
            1500.0, 2500.0,
        ),
        "DTPalace_326m_RealisticRho": (
            [
                {"h_m": 156.0, "vs_m_s": 280.0, "rho_kg_m3": 1800.0, "pi": 30},
                {"h_m": 170.0, "vs_m_s": 500.0, "rho_kg_m3": 2000.0, "pi": 0},
            ],
            950.0, 2200.0,
        ),
    }

    # Load Mw 7.8 KTP corrected N/E
    ktp_main, fs_main = load_main_dat(RAW_MAIN / "KTP_copy.dat")
    dt_main = 1.0 / fs_main
    ktp_n_corr = correct_mitutoyo(ktp_main[:, 1], dt_main)
    ktp_e_corr = correct_mitutoyo(ktp_main[:, 2], dt_main)

    # 1. Vs ±20% Sensitivity (Mw 7.8 KTP N/E; 18 runs)
    vs_rows = []
    for pname, (layers, vs_r, rho_r) in base_profiles.items():
        for fac in [0.80, 1.00, 1.20]:
            sc = scale_profile(layers, fac)
            vs30 = compute_vs30(sc)
            for comp, acc_in in [("N", ktp_n_corr), ("E", ktp_e_corr)]:
                res = run_eql_16k(acc_in, dt_main, sc, vs_rock=vs_r, rho_rock=rho_r)
                psa_s = calc_psa(res["acc_surf_cm_s2"], dt_main, T_GRID, zeta=0.05)
                vs_rows.append({
                    "profile": pname,
                    "vs_scale": fac,
                    "vs30_m_s": round(vs30, 1),
                    "ktp_comp": comp,
                    "T_fund_0_s": round(res["T_fund_0_s"], 3),
                    "T_fund_eq_s": round(res["T_fund_eq_s"], 3),
                    "elongation": round(res["fund_elongation_ratio"], 3),
                    "pga_surf_cm_s2": round(res["pga_surf_cm_s2"], 2),
                    "max_strain_pct": round(res["max_shear_strain_pct"], 4),
                    "min_g_gmax": round(res["min_g_gmax"], 3),
                    "max_damping_pct": round(res["max_damping_pct"], 2),
                    "psa_1.0s": round(float(psa_s[T_IDX[1.0]]), 2),
                    "psa_3.0s": round(float(psa_s[T_IDX[3.0]]), 2),
                    "psa_4.0s": round(float(psa_s[T_IDX[4.0]]), 2),
                })
    df_vs = pd.DataFrame(vs_rows)
    df_vs.to_csv(TAB_DIR / "eql_vs_pm20_sensitivity.csv", index=False)
    print("=== 1. Vs ±20% SENSITIVITY (Mw 7.8 KTP N/E) ===")
    print(df_vs[df_vs["profile"].isin(["RATNA_BH2_120m", "RATNA_BH2_Basin_340m", "DTPalace_326m_RealisticRho"])][
        ["profile", "vs_scale", "vs30_m_s", "ktp_comp", "T_fund_0_s", "T_fund_eq_s", "elongation", "max_strain_pct", "psa_3.0s", "psa_4.0s"]
    ].to_string(index=False))

    # 2. Full 19-event 1D EQL on RATNA_BH2_Basin_340m (nfft=32768 safe for 180 s)
    events = parse_events()
    df_obs = pd.read_csv(TAB_DIR / "multievent_19eq_records.csv", dtype={"event_id": str})
    lay340, vsr340, rhor340 = base_profiles["RATNA_BH2_Basin_340m"]

    eql_runs = []
    eql_psa_map: dict[str, np.ndarray] = {}
    eql_ssr_map: dict[str, np.ndarray] = {}

    for ev in events:
        eid = ev["event_id"]
        if ev["is_mainshock"]:
            arr, fs = load_main_dat(RAW_MAIN / "KTP_copy.dat")
        else:
            arr, fs = load_shigefuji(EXT_DIR / eid / f"KTP{eid[2:]}.txt")
        dt = 1.0 / fs
        kn = correct_mitutoyo(arr[:, 1], dt)
        ke = correct_mitutoyo(arr[:, 2], dt)

        psa_kn = calc_psa(kn, dt, T_GRID, zeta=0.05)
        psa_ke = calc_psa(ke, dt, T_GRID, zeta=0.05)
        psa_k_gm = np.sqrt(np.maximum(psa_kn, 1e-12) * np.maximum(psa_ke, 1e-12))

        rn = run_eql_safe_nfft(kn, dt, lay340, vs_rock=vsr340, rho_rock=rhor340)
        re = run_eql_safe_nfft(ke, dt, lay340, vs_rock=vsr340, rho_rock=rhor340)
        psa_sn = calc_psa(rn["acc_surf_cm_s2"], dt, T_GRID, zeta=0.05)
        psa_se = calc_psa(re["acc_surf_cm_s2"], dt, T_GRID, zeta=0.05)
        psa_s_gm = np.sqrt(np.maximum(psa_sn, 1e-12) * np.maximum(psa_se, 1e-12))

        eql_psa_map[eid] = psa_s_gm
        eql_ssr_map[eid] = psa_s_gm / np.maximum(psa_k_gm, 1e-12)

        ktp_pga = float(np.sqrt(np.max(np.abs(kn)) * np.max(np.abs(ke))))
        row = {
            "event_id": eid,
            "mag_str": ev["mag_str"],
            "ktp_pga_gm_cm_s2": round(ktp_pga, 3),
            "T_fund_0_s": round(rn["T_fund_0_s"], 3),
            "T_fund_eq_mean_s": round(0.5 * (rn["T_fund_eq_s"] + re["T_fund_eq_s"]), 3),
            "elongation_mean": round(0.5 * (rn["elongation"] + re["elongation"]), 3),
            "max_strain_max_pct": round(max(rn["max_strain_pct"], re["max_strain_pct"]), 4),
            "min_g_gmax_min": round(min(rn["min_g_gmax"], re["min_g_gmax"]), 3),
            "max_damping_max_pct": round(max(rn["max_damping_pct"], re["max_damping_pct"]), 2),
        }
        for t in ANCHOR_T:
            row[f"eql_psa_{t:.1f}s"] = round(float(psa_s_gm[T_IDX[t]]), 4)
            row[f"eql_ssr_{t:.1f}s"] = round(float(eql_ssr_map[eid][T_IDX[t]]), 4)
        eql_runs.append(row)

    df_eql = pd.DataFrame(eql_runs)
    df_eql.to_csv(TAB_DIR / "eql_19eq_runs.csv", index=False)

    # 19-event model-discrepancy factor B(T) = PSA_obs(T) / PSA_1D_EQL(T) + 95% bootstrap CIs
    rng = np.random.default_rng(20261224)
    n_boot = 10000
    b_rows = []
    for st in ["TVU", "PTN", "THM"]:
        sub = df_obs[df_obs["station"] == st].set_index("event_id")
        for t in ANCHOR_T:
            b_vals = []
            for eid in df_eql["event_id"]:
                p_obs = float(sub.loc[eid, f"psa_{t:.1f}s"])
                p_eql = float(eql_psa_map[eid][T_IDX[t]])
                b_vals.append(p_obs / max(p_eql, 1e-12))
            b_arr = np.array(b_vals)
            lb = np.log(b_arr)
            boot_idx = rng.integers(0, len(b_arr), size=(n_boot, len(b_arr)))
            boot_meds = np.median(b_arr[boot_idx], axis=1)
            ci_lo, ci_hi = np.percentile(boot_meds, [2.5, 97.5])
            b_rows.append({
                "station": st,
                "n_events": len(b_arr),
                "T_s": t,
                "B_median": round(float(np.median(b_arr)), 3),
                "B_ci95_lo": round(float(ci_lo), 3),
                "B_ci95_hi": round(float(ci_hi), 3),
                "B_geom_mean": round(float(np.exp(np.mean(lb))), 3),
                "B_sigma_ln": round(float(np.std(lb, ddof=1)), 3),
                "B_p16": round(float(np.percentile(b_arr, 16)), 3),
                "B_p84": round(float(np.percentile(b_arr, 84)), 3),
                "B_p95": round(float(np.percentile(b_arr, 95)), 3),
                "B_mw78": round(float(b_vals[0]), 3),
            })
    df_b = pd.DataFrame(b_rows)
    df_b.to_csv(TAB_DIR / "eql_19eq_basin_factor_stats.csv", index=False)
    print("\n=== 2. 19-EVENT MODEL-DISCREPANCY B(T) = PSA_obs / PSA_1D_EQL (Basin-340m) ===")
    print(df_b[df_b["T_s"].isin([1.0, 2.0, 3.0, 3.5, 4.0])].to_string(index=False))

    # 95% bootstrap CIs for per-event significant duration ratios (D5-95 / D5-95_KTP)
    dur_rows = []
    for st in ["TVU", "PTN", "THM", "BKT", "PPR", "RNB", "KPN"]:
        d_arr = df_obs[df_obs["station"] == st]["d595_ratio_vs_ktp"].dropna().to_numpy(dtype=np.float64)
        b_idx = rng.integers(0, len(d_arr), size=(n_boot, len(d_arr)))
        b_meds = np.median(d_arr[b_idx], axis=1)
        lo, hi = np.percentile(b_meds, [2.5, 97.5])
        dur_rows.append({
            "station": st,
            "n_events": int(len(d_arr)),
            "median_ratio_vs_ktp": round(float(np.median(d_arr)), 3),
            "ci95_lo": round(float(lo), 3),
            "ci95_hi": round(float(hi), 3),
            "includes_1.0": bool(lo <= 1.0 <= hi),
        })
    df_dur = pd.DataFrame(dur_rows)
    df_dur.to_csv(TAB_DIR / "duration_ratio_bootstrap_cis.csv", index=False)
    print("\n=== 2b. DURATION RATIO MEDIAN & 95% BOOTSTRAP CI ===")
    print(df_dur.to_string(index=False))

    # Compare 1D-EQL predicted nonlinearity vs observed (Mw 7.8 / weak)
    weak_ids = df_eql[df_eql["ktp_pga_gm_cm_s2"] < 10.0]["event_id"].tolist()
    eql_nl_78 = [float(eql_ssr_map["201504250611"][T_IDX[t]] / np.median([eql_ssr_map[w][T_IDX[t]] for w in weak_ids])) for t in ANCHOR_T]
    eql_nl_73 = [float(eql_ssr_map["201505120705"][T_IDX[t]] / np.median([eql_ssr_map[w][T_IDX[t]] for w in weak_ids])) for t in ANCHOR_T]
    print("\n=== 1D EQL PREDICTED SSR_strong / SSR_weak (Basin-340m, n_weak=11) ===")
    for t, r73, r78 in zip(ANCHOR_T, eql_nl_73, eql_nl_78):
        print(f"  T={t:.1f} s | Mw7.3={r73:.3f} | Mw7.8={r78:.3f}")

    # 3. True recomputed multi-damping PSA (zeta = 2%, 5%, 10%) for Mw 7.8 & Mw 7.3
    nbc_d = nbc_sa(T_GRID, "D", Z=0.35)
    ec8_d = ec8_sa(T_GRID, "D", ag_g=0.35)
    dmp_rows = []
    for label, is_main, eid in [("Mw7.8_Gorkha", True, "201504250611"), ("Mw7.3_Dolakha", False, "201505120705")]:
        for st, t_list in [("THM", [3.0, 3.5, 4.0]), ("TVU", [3.0, 3.5, 4.0]), ("PTN", [3.0, 3.5, 4.0])]:
            if is_main:
                arr, fs = load_main_dat(RAW_MAIN / f"{st}_copy.dat")
            else:
                arr, fs = load_shigefuji(EXT_DIR / eid / f"{st}{eid[2:]}.txt")
            dt = 1.0 / fs
            an, ae = correct_mitutoyo(arr[:, 1], dt), correct_mitutoyo(arr[:, 2], dt)
            for zeta in [0.02, 0.05, 0.10]:
                pn = calc_psa(an, dt, T_GRID, zeta=zeta)
                pe = calc_psa(ae, dt, T_GRID, zeta=zeta)
                pgm = np.sqrt(pn * pe)
                for t in t_list:
                    idx = T_IDX[t]
                    val = float(pgm[idx])
                    dmp_rows.append({
                        "event": label,
                        "station": st,
                        "T_s": t,
                        "damping_pct": int(round(zeta * 100)),
                        "psa_gm_cm_s2": round(val, 2),
                        "ratio_vs_NBCD_5pct": round(val / float(nbc_d[idx]), 3),
                        "ratio_vs_EC8D_5pct": round(val / float(ec8_d[idx]), 3),
                    })
    df_dmp = pd.DataFrame(dmp_rows)
    df_dmp.to_csv(TAB_DIR / "true_multidamping_psa_ratios.csv", index=False)
    print("\n=== 3. TRUE RECOMPUTED MULTI-DAMPING PSA (2%/5%/10%, Mw 7.8) ===")
    print(df_dmp[(df_dmp["event"] == "Mw7.8_Gorkha") & (
        ((df_dmp["station"] == "THM") & (df_dmp["T_s"] == 4.0)) |
        ((df_dmp["station"] == "TVU") & (df_dmp["T_s"] == 3.0))
    )].to_string(index=False))

    # Build publication-grade 4-panel Fig7
    plt.rcParams.update({"font.size": 8.4, "axes.titlesize": 9.3, "axes.labelsize": 8.4})
    fig, axes = plt.subplots(2, 2, figsize=(11.2, 8.2), dpi=300)
    cols = {"TVU": "#1d4ed8", "PTN": "#059669", "THM": "#dc2626"}

    # (a) Vs ±20% sensitivity on elongation & PSA(3s/4s)
    ax = axes[0, 0]
    p_order = ["RATNA_BH2_120m", "RATNA_BH2_Basin_340m", "DTPalace_326m_RealisticRho"]
    p_labels = ["RATNA 120 m", "RATNA 340 m", "DTPalace 326 m"]
    x = np.arange(len(p_order))
    w = 0.25
    for k, (fac, col, lbl) in enumerate([(0.80, "#2563eb", "Vs × 0.80"), (1.00, "#475569", "Vs × 1.00 (base)"), (1.20, "#ea580c", "Vs × 1.20")]):
        vals = [df_vs[(df_vs["profile"] == p) & (df_vs["vs_scale"] == fac)]["psa_3.0s"].mean() for p in p_order]
        ax.bar(x + (k - 1) * w, vals, width=w, color=col, alpha=0.88, label=lbl)
    ax.axhline(495.7, color="#dc2626", ls="--", lw=1.4, label="Observed TVU 3.0 s (495.7)")
    ax.set_xticks(x)
    ax.set_xticklabels(p_labels)
    ax.set_ylim(0, 560)
    ax.set_ylabel("Mean 1D EQL PSA(3.0 s) [cm/s²]")
    ax.set_title("(a) Vs ±20% Sensitivity vs. Observed TVU Demand")
    ax.grid(axis="y", alpha=0.25)
    ax.legend(fontsize=7.0, loc="upper left")

    # (b) Field vs. 1D-EQL period elongation vs KTP PGA
    ax = axes[0, 1]
    ax.semilogx(df_eql["ktp_pga_gm_cm_s2"], df_eql["elongation_mean"], "o-", color="#111827", ms=4.5, lw=1.2, alpha=0.85, label="1D EQL Basin-340 m (n=19)")
    # Overlay actual field peak-period elongation for Mw 7.3 & Mw 7.8 vs 19-event median
    ax.scatter([65.11, 193.89], [2.42 / 2.32, 3.20 / 2.32], s=60, marker="^", color="#1d4ed8", zorder=5, label="Observed TVU peak shift")
    ax.scatter([65.11, 193.89], [3.00 / 3.02, 3.86 / 3.02], s=60, marker="s", color="#059669", zorder=5, label="Observed PTN peak shift")
    ax.scatter([65.11, 193.89], [3.58 / 3.30, 4.00 / 3.30], s=60, marker="D", color="#dc2626", zorder=5, label="Observed THM peak shift (≥)")
    ax.axhline(1.0, color="#64748b", ls=":", lw=0.9)
    ax.set_xlabel("KTP Rock PGA_GM [cm/s²]")
    ax.set_ylabel("Period Elongation Ratio  T_eq / T_0")
    ax.set_title("(b) 1D EQL Over-Predicts Period Softening vs. Observed Field Shift")
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(fontsize=6.9, loc="upper left")

    # (c) Observed vs 1D-EQL predicted SSR_strong / SSR_weak (Mw 7.8)
    ax = axes[1, 0]
    df_nl = pd.read_csv(TAB_DIR / "multievent_nonlinearity_summary.csv")
    for st in ["TVU", "PTN", "THM"]:
        r78 = df_nl[(df_nl["station"] == st) & (df_nl["strong_bin"] == "Mw7.8_Gorkha")]
        y78 = [float(r78[f"nl_ratio_{t:.1f}s"].iloc[0]) for t in ANCHOR_T]
        ax.plot(ANCHOR_T, y78, marker="o", ms=3.8, color=cols[st], lw=1.4, alpha=0.85, label=f"Observed {st} Mw 7.8 / weak")
    ax.plot(ANCHOR_T, eql_nl_78, marker="^", ms=5.0, color="#111827", lw=2.2, ls="--", label="1D EQL Basin-340 m Mw 7.8 / weak")
    ax.axhline(1.0, color="#64748b", ls=":", lw=0.9)
    ax.set_xlim(0.1, 4.1)
    ax.set_ylim(0, 1.45)
    ax.set_xlabel("Period T [s]")
    ax.set_ylabel("SSR_Mw7.8 / SSR_weak")
    ax.set_title("(c) Field vs. 1D-EQL Nonlinearity (Mw 7.8 vs. Weak <10 cm/s²)")
    ax.grid(alpha=0.25)
    ax.legend(fontsize=7.0, loc="upper left")

    # (d) 19-event empirical basin discrepancy factor B(T) = PSA_obs / PSA_1D_EQL
    ax = axes[1, 1]
    for st in ["TVU", "PTN", "THM"]:
        sb = df_b[df_b["station"] == st]
        ts = sb["T_s"].to_numpy()
        med = sb["B_median"].to_numpy()
        p16 = sb["B_p16"].to_numpy()
        p84 = sb["B_p84"].to_numpy()
        ax.fill_between(ts, p16, p84, color=cols[st], alpha=0.14)
        ax.plot(ts, med, marker="o", ms=3.6, color=cols[st], lw=1.9, label=f"{st} B(T) median (n=19)")
    ax.axhline(1.0, color="#111827", ls=":", lw=1.0)
    ax.set_xlim(0.1, 4.1)
    ax.set_xlabel("Period T [s]")
    ax.set_ylabel("B(T) = PSA_obs / PSA_1D_EQL (Basin-340 m)")
    ax.set_title("(d) 19-Event Model-Discrepancy B(T) (16–84% band)")
    ax.grid(alpha=0.25)
    ax.legend(fontsize=7.1, loc="upper right")

    plt.tight_layout(pad=1.4)
    fp = FIG_DIR / "Fig7_19Event_EQL_Validation_and_Vs_Sensitivity.png"
    fig.savefig(fp, dpi=300)
    plt.close(fig)
    print(f"\nSaved figure: {fp.name}")


if __name__ == "__main__":
    main()
