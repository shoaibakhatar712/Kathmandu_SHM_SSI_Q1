"""
Step 9: Station-Specific 1D EQL Validation Using Bijukchhen et al. (2017)
        Velocity Models for TVU (325 m), PTN (350 m), and THM (460 m).

Digitization provenance:
  Exact vector-path coordinates extracted from the CC BY 4.0 published PDF of:
  Bijukchhen, S. M., Takai, N., Shigefuji, M., Ichiyanagi, M., Sasatani, T., &
  Sugimura, Y. (2017), Earth, Planets and Space, 69, Article 97, Figure 8
  (doi:10.1186/s40623-017-0685-4; HUSCAP archive 2115/66867).

Notes:
  - Bedrock halfspace Vs = 3,200 m/s (seismic basement, matching Bijukchhen 2017).
  - All 1D EQL runs use the exact published pyStrata Vucetic & Dobry (1991) curves
    (PI = 30 for soft lacustrine clay Vs <= 350 m/s; PI = 0 for deeper granular /
    weathered layers Vs >= 400 m/s), effective strain 0.65 * gamma_max, nfft=32768.
  - Because Bijukchhen et al. (2017) do not tabulate layer densities, standard
    Kathmandu alluvial/bedrock densities consistent with SAFER/GEO-591 (Gilder et
    al. 2020) are assigned: 1800/1900/1950/2000/2100/2200/2600 kg/m^3.
  - We also evaluate Bijukchhen's linear viscoelastic baseline (Q = 0.1 * Vs, i.e.,
    damping xi = 1 / (2Q) = 5 / Vs) for Mw 7.8 to check pure elastic resonance vs.
    nonlinear EQL damping.

Outputs:
  - tables/bijukchhen2017_station_profiles.csv
  - tables/bijukchhen2017_eql_runs.csv
  - tables/bijukchhen2017_19eq_basin_factor_stats.csv
  - figures/Fig9_Bijukchhen2017_Station_EQL_vs_Observed.png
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

BASE_DIR = Path(__file__).resolve().parent.parent
RAW_MAIN = BASE_DIR / "data" / "raw_selected" / "Report2015"
EXT_DIR = BASE_DIR / "data" / "external" / "shigefuji_2022" / "extracted" / "datasets"
TAB_DIR = BASE_DIR / "tables"
FIG_DIR = BASE_DIR / "figures"

# Import verified Step 3, Step 6, and Step 7 helpers
_s3_spec = importlib.util.spec_from_file_location("s03", BASE_DIR / "scripts" / "03_site_response_and_ssi.py")
_s03 = importlib.util.module_from_spec(_s3_spec)
assert _s3_spec.loader is not None
_s3_spec.loader.exec_module(_s03)

_s6_spec = importlib.util.spec_from_file_location("s06", BASE_DIR / "scripts" / "06_multievent_19eq_analysis.py")
_s06 = importlib.util.module_from_spec(_s6_spec)
assert _s6_spec.loader is not None
_s6_spec.loader.exec_module(_s06)

_s7_spec = importlib.util.spec_from_file_location("s07", BASE_DIR / "scripts" / "07_eql_vs_19eq_validation.py")
_s07 = importlib.util.module_from_spec(_s7_spec)
assert _s7_spec.loader is not None
_s7_spec.loader.exec_module(_s07)

correct_mitutoyo = _s03.correct_mitutoyo_jep6a3
calc_psa = _s03.calc_psa_nigam_jennings
transfer_1d_sh = _s03.transfer_1d_sh
load_main_dat = _s03.load_gorkha_dat
load_shigefuji = _s06.load_shigefuji_txt
parse_events = _s06.parse_events
run_eql_safe = _s07.run_eql_safe_nfft

T_GRID = np.round(np.arange(0.0, 4.0001, 0.02), 2)
ANCHOR_T = [0.2, 0.3, 0.5, 0.7, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0]
T_IDX = {t: int(np.argmin(np.abs(T_GRID - t))) for t in ANCHOR_T}

# Exact vector-digitized Bijukchhen et al. (2017, EPS 69:97, Fig. 8) 1-D models
# All depths & Vs snapped to the exact plotted grid steps (5 m, 50 m/s; max residual < 1.5 m/s).
BIJUKCHHEN_PROFILES: dict[str, tuple[list[dict[str, Any]], float, float]] = {
    "TVU": (
        [
            {"h_m": 20.0, "vs_m_s": 200.0, "rho_kg_m3": 1800.0, "pi": 30},
            {"h_m": 60.0, "vs_m_s": 300.0, "rho_kg_m3": 1900.0, "pi": 30},
            {"h_m": 75.0, "vs_m_s": 350.0, "rho_kg_m3": 1950.0, "pi": 30},
            {"h_m": 30.0, "vs_m_s": 400.0, "rho_kg_m3": 2000.0, "pi": 0},
            {"h_m": 120.0, "vs_m_s": 500.0, "rho_kg_m3": 2100.0, "pi": 0},
            {"h_m": 20.0, "vs_m_s": 700.0, "rho_kg_m3": 2200.0, "pi": 0},
        ],
        3200.0,
        2600.0,
    ),
    "PTN": (
        [
            {"h_m": 20.0, "vs_m_s": 200.0, "rho_kg_m3": 1800.0, "pi": 30},
            {"h_m": 130.0, "vs_m_s": 300.0, "rho_kg_m3": 1900.0, "pi": 30},
            {"h_m": 30.0, "vs_m_s": 400.0, "rho_kg_m3": 2000.0, "pi": 0},
            {"h_m": 150.0, "vs_m_s": 500.0, "rho_kg_m3": 2100.0, "pi": 0},
            {"h_m": 20.0, "vs_m_s": 700.0, "rho_kg_m3": 2200.0, "pi": 0},
        ],
        3200.0,
        2600.0,
    ),
    "THM": (
        [
            {"h_m": 20.0, "vs_m_s": 200.0, "rho_kg_m3": 1800.0, "pi": 30},
            {"h_m": 210.0, "vs_m_s": 300.0, "rho_kg_m3": 1900.0, "pi": 30},
            {"h_m": 30.0, "vs_m_s": 400.0, "rho_kg_m3": 2000.0, "pi": 0},
            {"h_m": 180.0, "vs_m_s": 500.0, "rho_kg_m3": 2100.0, "pi": 0},
            {"h_m": 20.0, "vs_m_s": 700.0, "rho_kg_m3": 2200.0, "pi": 0},
        ],
        3200.0,
        2600.0,
    ),
}


def run_linear_q01vs(acc_rock_cm_s2: np.ndarray, dt: float, profile: list[dict[str, Any]], vs_rock: float, rho_rock: float) -> np.ndarray:
    """Linear viscoelastic 1D SH using Bijukchhen et al. (2017) damping Q = 0.1 * Vs (xi = 5 / Vs)."""
    h_arr = np.array([l["h_m"] for l in profile], dtype=np.float64)
    vs_arr = np.array([l["vs_m_s"] for l in profile], dtype=np.float64)
    rho_arr = np.array([l["rho_kg_m3"] for l in profile], dtype=np.float64)
    xi_arr = 1.0 / (2.0 * 0.1 * vs_arr)  # xi = 1/(2Q) = 5/Vs
    xi_rock = 1.0 / (2.0 * 0.1 * vs_rock)

    acc_m_s2 = (acc_rock_cm_s2 - np.mean(acc_rock_cm_s2)) / 100.0
    n = len(acc_m_s2)
    nfft = 32768 if n > 16384 else 16384
    freqs = np.fft.rfftfreq(nfft, d=dt)
    A_rock = np.fft.rfft(acc_m_s2, n=nfft)
    H_surf, _ = transfer_1d_sh(freqs, h_arr, vs_arr, rho_arr, xi_arr, vs_rock, rho_rock, xi_rock=xi_rock)
    return np.fft.irfft(H_surf * A_rock, n=nfft)[:n] * 100.0


def main() -> None:
    # 1. Save digitized profile table
    prof_rows = []
    for st, (layers, vsr, rhor) in BIJUKCHHEN_PROFILES.items():
        z = 0.0
        for idx, l in enumerate(layers, 1):
            prof_rows.append({
                "station": st,
                "layer": idx,
                "z_top_m": z,
                "z_bot_m": z + l["h_m"],
                "thickness_m": l["h_m"],
                "vs_m_s": l["vs_m_s"],
                "rho_kg_m3_assumed": l["rho_kg_m3"],
                "pi_assumed": l["pi"],
                "vs_bedrock_m_s": vsr,
            })
            z += l["h_m"]
    pd.DataFrame(prof_rows).to_csv(TAB_DIR / "bijukchhen2017_station_profiles.csv", index=False)

    # 2. Load 19-event records & run station-specific 1D EQL (both N & E components)
    events = parse_events()
    df_obs = pd.read_csv(TAB_DIR / "multievent_19eq_records.csv", dtype={"event_id": str})
    df_ratna_b = pd.read_csv(TAB_DIR / "eql_19eq_basin_factor_stats.csv")

    ktp_cache: dict[str, tuple[np.ndarray, np.ndarray, float]] = {}
    for ev in events:
        eid = ev["event_id"]
        if ev["is_mainshock"]:
            arr, fs = load_main_dat(RAW_MAIN / "KTP_copy.dat")
        else:
            arr, fs = load_shigefuji(EXT_DIR / eid / f"KTP{eid[2:]}.txt")
        dt = 1.0 / fs
        ktp_cache[eid] = (correct_mitutoyo(arr[:, 1], dt), correct_mitutoyo(arr[:, 2], dt), dt)

    run_rows = []
    psa_eql_map: dict[tuple[str, str], np.ndarray] = {}
    psa_lin_mw78: dict[str, np.ndarray] = {}

    print("=== RUNNING 114 STATION-SPECIFIC 1D EQL SIMULATIONS (BIJUKCHHEN 2017, Vs_rock=3200 m/s) ===")
    for st, (layers, vsr, rhor) in BIJUKCHHEN_PROFILES.items():
        # Linear Mw 7.8 baseline (Bijukchhen Q=0.1*Vs)
        kn78, ke78, dt78 = ktp_cache["201504250611"]
        ln_s = run_linear_q01vs(kn78, dt78, layers, vsr, rhor)
        le_s = run_linear_q01vs(ke78, dt78, layers, vsr, rhor)
        psa_lin_mw78[st] = np.sqrt(calc_psa(ln_s, dt78, T_GRID, 0.05) * calc_psa(le_s, dt78, T_GRID, 0.05))

        for ev in events:
            eid = ev["event_id"]
            kn, ke, dt = ktp_cache[eid]
            rn = run_eql_safe(kn, dt, layers, vs_rock=vsr, rho_rock=rhor)
            re = run_eql_safe(ke, dt, layers, vs_rock=vsr, rho_rock=rhor)
            psan = calc_psa(rn["acc_surf_cm_s2"], dt, T_GRID, 0.05)
            psae = calc_psa(re["acc_surf_cm_s2"], dt, T_GRID, 0.05)
            pg = np.sqrt(np.maximum(psan, 1e-12) * np.maximum(psae, 1e-12))
            psa_eql_map[(st, eid)] = pg

            row = {
                "station": st,
                "event_id": eid,
                "mag_str": ev["mag_str"],
                "ktp_pga_gm_cm_s2": round(float(np.sqrt(np.max(np.abs(kn)) * np.max(np.abs(ke)))), 3),
                "T_fund_0_s": round(rn["T_fund_0_s"], 3),
                "T_fund_eq_mean_s": round(0.5 * (rn["T_fund_eq_s"] + re["T_fund_eq_s"]), 3),
                "elongation_mean": round(0.5 * (rn["elongation"] + re["elongation"]), 3),
                "max_strain_pct": round(max(rn["max_strain_pct"], re["max_strain_pct"]), 4),
                "min_g_gmax": round(min(rn["min_g_gmax"], re["min_g_gmax"]), 3),
                "max_damping_pct": round(max(rn["max_damping_pct"], re["max_damping_pct"]), 2),
                "psa_1.0s": round(float(pg[T_IDX[1.0]]), 2),
                "psa_3.0s": round(float(pg[T_IDX[3.0]]), 2),
                "psa_3.5s": round(float(pg[T_IDX[3.5]]), 2),
                "psa_4.0s": round(float(pg[T_IDX[4.0]]), 2),
            }
            run_rows.append(row)

    df_runs = pd.DataFrame(run_rows)
    df_runs.to_csv(TAB_DIR / "bijukchhen2017_eql_runs.csv", index=False)

    print("\n=== Mw 7.8 & Mw 7.3 STATION-SPECIFIC 1D EQL SUMMARY ===")
    print(df_runs[df_runs["event_id"].isin(["201504250611", "201505120705"])][
        ["station", "mag_str", "T_fund_0_s", "T_fund_eq_mean_s", "elongation_mean", "max_strain_pct", "min_g_gmax", "max_damping_pct", "psa_3.0s", "psa_4.0s"]
    ].to_string(index=False))

    # 3. Compute station-specific B_bij(T) = PSA_obs(T) / PSA_1D_EQL_bij(T) + 95% bootstrap CIs
    rng = np.random.default_rng(20261224)
    n_boot = 10000
    b_rows = []
    for st in ["TVU", "PTN", "THM"]:
        sub = df_obs[df_obs["station"] == st].set_index("event_id")
        for t in ANCHOR_T:
            vals = []
            for ev in events:
                eid = ev["event_id"]
                p_obs = float(sub.loc[eid, f"psa_{t:.1f}s"])
                p_eq = float(psa_eql_map[(st, eid)][T_IDX[t]])
                vals.append(p_obs / max(p_eq, 1e-12))
            arr = np.array(vals)
            lb = np.log(arr)
            b_idx = rng.integers(0, len(arr), size=(n_boot, len(arr)))
            b_meds = np.median(arr[b_idx], axis=1)
            lo, hi = np.percentile(b_meds, [2.5, 97.5])
            rat_row = df_ratna_b[(df_ratna_b["station"] == st) & (df_ratna_b["T_s"] == t)]
            b_ratna = float(rat_row["B_median"].iloc[0]) if len(rat_row) else np.nan
            b_rows.append({
                "station": st,
                "n_events": len(arr),
                "T_s": t,
                "B_bij_median": round(float(np.median(arr)), 3),
                "B_bij_ci95_lo": round(float(lo), 3),
                "B_bij_ci95_hi": round(float(hi), 3),
                "B_bij_sigma_ln": round(float(np.std(lb, ddof=1)), 3),
                "B_bij_p16": round(float(np.percentile(arr, 16)), 3),
                "B_bij_p84": round(float(np.percentile(arr, 84)), 3),
                "B_bij_mw78": round(float(vals[0]), 3),
                "B_ratna_median": round(b_ratna, 3),
            })
    df_b = pd.DataFrame(b_rows)
    df_b.to_csv(TAB_DIR / "bijukchhen2017_19eq_basin_factor_stats.csv", index=False)

    print("\n=== BIJUKCHHEN 2017 vs RATNA_340m 19-EVENT B(T) ===")
    print(df_b[df_b["T_s"].isin([0.2, 1.0, 2.0, 3.0, 3.5, 4.0])].to_string(index=False))

    # Print linear vs EQL vs observed at Mw 7.8 (3.0 s & 4.0 s)
    print("\n=== Mw 7.8 PSA: OBSERVED vs BIJUKCHHEN 1D LINEAR (Q=0.1*Vs) vs BIJUKCHHEN 1D EQL ===")
    for st in ["TVU", "PTN", "THM"]:
        sub = df_obs[(df_obs["station"] == st) & (df_obs["event_id"] == "201504250611")].iloc[0]
        for t in [3.0, 3.5, 4.0]:
            obs = float(sub[f"psa_{t:.1f}s"])
            lin = float(psa_lin_mw78[st][T_IDX[t]])
            eql = float(psa_eql_map[(st, "201504250611")][T_IDX[t]])
            print(f"  {st} T={t:.1f}s | Obs={obs:6.1f} | Lin={lin:6.1f} (Obs/Lin={obs/lin:.2f}x) | EQL={eql:6.1f} (Obs/EQL={obs/eql:.2f}x)")

    # 4. Build publication-grade 4-panel Fig9
    plt.rcParams.update({"font.size": 8.4, "axes.titlesize": 9.3, "axes.labelsize": 8.4})
    fig, axes = plt.subplots(2, 2, figsize=(11.4, 8.2), dpi=300)
    cols = {"TVU": "#1d4ed8", "PTN": "#059669", "THM": "#dc2626"}

    # (a) Exact vector-digitized Bijukchhen (2017) 1D Vs profiles vs RATNA_340m
    ax = axes[0, 0]
    for st in ["TVU", "PTN", "THM"]:
        layers, vsr, _ = BIJUKCHHEN_PROFILES[st]
        zs, vs = [], []
        z = 0.0
        for l in layers:
            zs += [z, z + l["h_m"]]
            vs += [l["vs_m_s"], l["vs_m_s"]]
            z += l["h_m"]
        zs += [z, 510.0]
        vs += [vsr, vsr]
        ax.plot(vs, zs, color=cols[st], lw=2.0, label=f"Bijukchhen {st} ({int(z)} m)")
    # Overlay RATNA_BH2_Basin_340m
    rz = [0, 23.8, 23.8, 111, 111, 240, 240, 340, 340, 510]
    rv = [147.5, 147.5, 337.2, 337.2, 501, 501, 720, 720, 1500, 1500]
    ax.plot(rv, rz, color="#111827", lw=1.7, ls="--", label="RATNA_BH2_340m (1,500 m/s rock)")
    ax.set_ylim(510, 0)
    ax.set_xlim(0, 3400)
    ax.set_xlabel("Shear-wave velocity Vs [m/s]")
    ax.set_ylabel("Depth [m]")
    ax.set_title("(a) Station-Specific 1D Models (Bijukchhen et al., 2017)")
    ax.grid(alpha=0.25)
    ax.legend(fontsize=7.0, loc="lower left")

    # (b) Mw 7.8 PSA: Observed vs Bijukchhen Linear (Q=0.1Vs) vs Bijukchhen EQL at THM & TVU
    ax = axes[0, 1]
    for st in ["TVU", "THM"]:
        sub = df_obs[(df_obs["station"] == st) & (df_obs["event_id"] == "201504250611")].iloc[0]
        obs_y = [float(sub[f"psa_{t:.1f}s"]) for t in ANCHOR_T]
        lin_y = [float(psa_lin_mw78[st][T_IDX[t]]) for t in ANCHOR_T]
        eql_y = [float(psa_eql_map[(st, "201504250611")][T_IDX[t]]) for t in ANCHOR_T]
        ax.plot(ANCHOR_T, obs_y, color=cols[st], lw=2.2, label=f"{st} Obs Mw 7.8")
        ax.plot(ANCHOR_T, lin_y, color=cols[st], lw=1.3, ls=":", label=f"{st} 1D Linear (Q=0.1Vs)")
        ax.plot(ANCHOR_T, eql_y, color=cols[st], lw=1.6, ls="--", label=f"{st} 1D EQL (VD91)")
    ax.set_xlim(0.1, 4.1)
    ax.set_xlabel("Period T [s]")
    ax.set_ylabel("5%-Damped GM PSA [cm/s²]")
    ax.set_title("(b) Mw 7.8: Observed vs. Station-Specific 1D Linear & EQL")
    ax.grid(alpha=0.25)
    ax.legend(fontsize=6.5, ncol=2, loc="upper right")

    # (c) 19-event B_bij(T) vs B_RATNA(T) at TVU, PTN, THM
    ax = axes[1, 0]
    for st in ["TVU", "PTN", "THM"]:
        sb = df_b[df_b["station"] == st]
        ts = sb["T_s"].to_numpy()
        ax.fill_between(ts, sb["B_bij_p16"], sb["B_bij_p84"], color=cols[st], alpha=0.12)
        ax.plot(ts, sb["B_bij_median"], marker="o", ms=3.5, color=cols[st], lw=1.9, label=f"{st} Bijukchhen 2017")
        ax.plot(ts, sb["B_ratna_median"], ls="--", color=cols[st], lw=1.1, alpha=0.75, label=f"{st} RATNA_340m")
    ax.axhline(1.0, color="#111827", ls=":", lw=1.0)
    ax.set_xlim(0.1, 4.1)
    ax.set_xlabel("Period T [s]")
    ax.set_ylabel("B(T) = PSA_obs / PSA_1D_EQL")
    ax.set_title("(c) 19-Event B(T): Bijukchhen (solid) vs. RATNA (dashed)")
    ax.grid(alpha=0.25)
    ax.legend(fontsize=6.5, ncol=2, loc="upper left")

    # (d) Period elongation T_eq/T_0 vs KTP PGA for all 3 station models
    ax = axes[1, 1]
    for st in ["TVU", "PTN", "THM"]:
        sr = df_runs[df_runs["station"] == st].sort_values("ktp_pga_gm_cm_s2")
        ax.semilogx(sr["ktp_pga_gm_cm_s2"], sr["elongation_mean"], "o-", ms=3.4, lw=1.3, color=cols[st], label=f"1D EQL {st}")
    ax.scatter([193.89, 193.89, 193.89], [3.20 / 2.32, 3.86 / 3.02, 4.00 / 3.30], s=65, marker="*", color="#111827", zorder=6, label="Obs Mw 7.8 peak shift")
    ax.axhline(1.0, color="#64748b", ls=":", lw=0.9)
    ax.set_xlabel("KTP Rock PGA_GM [cm/s²]")
    ax.set_ylabel("Period Elongation  T_eq / T_0")
    ax.set_title("(d) Station-Specific 1D EQL Elongation vs. Observed Mw 7.8")
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(fontsize=7.0, loc="upper left")

    plt.tight_layout(pad=1.4)
    fp = FIG_DIR / "Fig9_Bijukchhen2017_Station_EQL_vs_Observed.png"
    fig.savefig(fp, dpi=300)
    plt.close(fig)
    print(f"\nSaved figure: {fp.name}")


if __name__ == "__main__":
    main()
