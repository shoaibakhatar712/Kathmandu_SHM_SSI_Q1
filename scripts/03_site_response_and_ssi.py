"""
Step 3: 1D Equivalent-Linear Site Response Analysis (SHAKE91/DEEPSOIL-type),
        Strong-Motion Verification (KTP/PTN/THM/TVU + Mitutoyo JEP-6A3-2),
        NBC 105:2020 & Eurocode 8 Comparison, and Soil-Structure Resonance Matrix.

Strictly read-only on data/raw_selected/.
Outputs:
  - tables/site_response_1d_summary.csv
  - tables/soil_structure_resonance_matrix.csv
  - data/processed/site_response_detailed.json
"""

from __future__ import annotations

import json
import struct
from pathlib import Path
from typing import Any

import numpy as np
import openpyxl
import pandas as pd
from scipy.signal import lfilter

BASE_DIR = Path(__file__).resolve().parent.parent
RAW_DIR = BASE_DIR / "data" / "raw_selected"
PROC_DIR = BASE_DIR / "data" / "processed"
TAB_DIR = BASE_DIR / "tables"
PROC_DIR.mkdir(parents=True, exist_ok=True)
TAB_DIR.mkdir(parents=True, exist_ok=True)

G_CM_S2 = 980.665


# ---------------------------------------------------------------------------
# Strong Motion Parsing, Mitutoyo JEP-6A3-2 Sensor Correction, & Fast PSA
# ---------------------------------------------------------------------------
def load_gorkha_dat(path: Path) -> tuple[np.ndarray, float]:
    """Load 4-column [time, N, E, U] strong-motion acceleration [cm/s^2]."""
    fs_hz = 100.0
    rows = []
    with open(path, "r", encoding="utf-8", errors="replace") as f:
        for line in f:
            s = line.strip()
            if s.startswith("#"):
                if "Sampling Freq(Hz)" in s:
                    fs_hz = float(s.split("Sampling Freq(Hz)")[1].strip())
            elif s:
                rows.append([float(x) for x in s.split()])
    arr = np.array(rows, dtype=np.float64)
    return arr, fs_hz


def correct_mitutoyo_jep6a3(acc: np.ndarray, dt: float, f0: float = 3.0, h: float = 26.0) -> np.ndarray:
    """
    Deconvolve Mitutoyo JEP-6A3-2 moving-coil accelerometer response:
      H_sens(iw) = (i * 2*h*w0*w) / (w0^2 - w^2 + i*2*h*w0*w)
    Regularized with cosine high-pass taper 0.03..0.06 Hz.
    """
    x = acc - np.mean(acc)
    n = len(x)
    nfft = 2 * n
    freqs = np.fft.rfftfreq(nfft, d=dt)
    w = 2.0 * np.pi * freqs
    w0 = 2.0 * np.pi * f0
    H_inv = np.zeros_like(w, dtype=np.complex128)
    m = freqs >= 0.03
    H_sens = (1j * 2.0 * h * w0 * w[m]) / (w0**2 - w[m] ** 2 + 1j * 2.0 * h * w0 * w[m])
    H_inv[m] = 1.0 / H_sens
    taper = (freqs >= 0.03) & (freqs < 0.06)
    H_inv[taper] *= 0.5 * (1.0 - np.cos(np.pi * (freqs[taper] - 0.03) / 0.03))
    y = np.fft.irfft(np.fft.rfft(x, n=nfft) * H_inv, n=nfft)[:n]
    return y


def calc_psa_nigam_jennings(acc: np.ndarray, dt: float, T_arr: np.ndarray, zeta: float = 0.05) -> np.ndarray:
    """Exact piecewise-linear Nigam-Jennings (1969) SDOF PSA via 2nd-order IIR filter."""
    psa = np.zeros(len(T_arr), dtype=np.float64)
    f_in = np.concatenate([[0.0], -acc])
    sq = np.sqrt(1.0 - zeta**2)
    for idx_t, T in enumerate(T_arr):
        if T <= 0.0:
            psa[idx_t] = float(np.max(np.abs(acc)))
            continue
        wn = 2.0 * np.pi / T
        wd = wn * sq
        e = np.exp(-zeta * wn * dt)
        s = np.sin(wd * dt)
        c = np.cos(wd * dt)
        a11 = e * (zeta / sq * s + c)
        a12 = e / wd * s
        a21 = -wn / sq * e * s
        a22 = e * (c - zeta / sq * s)
        wn2 = wn**2
        wn3 = wn**3
        b11 = e * (((2.0 * zeta**2 - 1.0) / (wn2 * dt) + zeta / wn) * s / wd + (2.0 * zeta / (wn3 * dt) + 1.0 / wn2) * c) - 2.0 * zeta / (wn3 * dt)
        b12 = -e * (((2.0 * zeta**2 - 1.0) / (wn2 * dt)) * s / wd + 2.0 * zeta / (wn3 * dt) * c) - 1.0 / wn2 + 2.0 * zeta / (wn3 * dt)
        b21 = e * (((2.0 * zeta**2 - 1.0) / (wn2 * dt) + zeta / wn) * (c - zeta / sq * s) - (2.0 * zeta / (wn3 * dt) + 1.0 / wn2) * (wd * s + zeta * wn * c)) + 1.0 / (wn2 * dt)
        b22 = -e * (((2.0 * zeta**2 - 1.0) / (wn2 * dt)) * (c - zeta / sq * s) - (2.0 * zeta / (wn3 * dt)) * (wd * s + zeta * wn * c)) - 1.0 / (wn2 * dt)
        den = np.array([1.0, -(a11 + a22), a11 * a22 - a12 * a21])
        num = np.array([b12, b11 - a22 * b12 + a12 * b22, a12 * b21 - a22 * b11])
        u = lfilter(num, den, f_in)[1:]
        psa[idx_t] = wn2 * float(np.max(np.abs(u)))
    return psa


def load_spettri_nepal() -> pd.DataFrame:
    wb = openpyxl.load_workbook(RAW_DIR / "Report2015/spettriNepal_copy.xlsx", data_only=True)
    ws = wb[wb.sheetnames[0]]
    headers = [ws.cell(1, c).value for c in range(1, ws.max_column + 1)]
    vals = [[ws.cell(r, c).value for c in range(1, ws.max_column + 1)] for r in range(2, ws.max_row + 1)]
    return pd.DataFrame(vals, columns=headers)


# ---------------------------------------------------------------------------
# Subsoil Model Decoders
# ---------------------------------------------------------------------------
def decode_subsoil_dat(path: Path) -> list[dict[str, float]]:
    with open(path, "rb") as f:
        b = f.read()
    _, n_layers = struct.unpack("<2i", b[24:32])
    layers = []
    for i in range(n_layers):
        off = 32 + i * 32
        if off + 32 > len(b):
            break
        h_km, vp_kms, vs_kms, rho = struct.unpack("<4d", b[off : off + 32])
        layers.append(
            {
                "thickness_m": float(h_km * 1000.0),
                "Vp_m_s": float(vp_kms * 1000.0),
                "Vs_m_s": float(vs_kms * 1000.0),
                "rho_g_cm3": float(rho),
            }
        )
    return layers


# ---------------------------------------------------------------------------
# Vucetic & Dobry (1991) Nonlinear Soil Curves (pyStrata published_curves.toml digitization)
# + 1D Equivalent-Linear SH
# ---------------------------------------------------------------------------
VD91_GAMMA_PCT = np.array([1e-4, 3.16e-4, 1e-3, 3.16e-3, 1e-2, 3.16e-2, 1e-1, 3.16e-1, 1.0], dtype=np.float64)
VD91_CURVES = {
    0: {  # PI = 0 (Sand / Gravel; pyStrata digitization of Vucetic & Dobry, 1991)
        "g_gmax": np.array([1.00, 1.00, 0.96, 0.88, 0.70, 0.47, 0.26, 0.11, 0.03]),
        "d_pct": np.array([1.00, 1.00, 1.00, 3.00, 5.40, 9.80, 15.00, 20.30, 24.00]),
    },
    30: {  # PI = 30 (Kathmandu lacustrine clay; pyStrata digitization of Vucetic & Dobry, 1991)
        "g_gmax": np.array([1.00, 1.00, 1.00, 0.98, 0.90, 0.75, 0.53, 0.35, 0.17]),
        "d_pct": np.array([1.00, 1.00, 1.00, 2.10, 3.80, 5.90, 8.80, 12.50, 16.90]),
    },
}


def vd91_eval(gamma_eff_pct: float, pi: int) -> tuple[float, float]:
    """Interpolate Vucetic & Dobry (1991) G/Gmax and damping ratio xi (decimal) on log-strain."""
    c = VD91_CURVES[pi]
    lx = np.log10(np.clip(gamma_eff_pct, 1e-4, 1.0))
    lgrid = np.log10(VD91_GAMMA_PCT)
    gg = float(np.interp(lx, lgrid, c["g_gmax"]))
    d_dec = float(np.interp(lx, lgrid, c["d_pct"])) / 100.0
    return gg, d_dec


def transfer_1d_sh(
    freqs: np.ndarray,
    thicknesses_m: np.ndarray,
    vs_m_s: np.ndarray,
    rho_kg_m3: np.ndarray,
    xi: np.ndarray,
    vs_rock: float,
    rho_rock: float,
    xi_rock: float = 0.01,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Exact Thomson-Haskell / Kramer (1996) 1D viscoelastic SH-wave transfer functions:
      - H_surf: soil free surface / rock outcrop amplitude ratio (complex, shape n_f)
      - H_strain_mid: mid-layer shear strain / rock outcrop acceleration [s^2/m] (complex, shape n_layers x n_f)
        so gamma_m(w) = H_strain_mid(m, w) * A_outcrop(w).
    """
    n_layers = len(thicknesses_m)
    n_f = len(freqs)
    omega = 2.0 * np.pi * freqs

    # Complex shear-wave velocity Vs* = Vs * sqrt(1 + i*2*xi) (Kelvin-Voigt)
    vs_star = vs_m_s * np.sqrt(1.0 + 2j * xi)
    G_star = rho_kg_m3 * (vs_star**2)
    vs_r_star = vs_rock * np.sqrt(1.0 + 2j * xi_rock)
    G_r_star = rho_rock * (vs_r_star**2)

    # Start at surface layer 0: A0 = 1.0, B0 = 1.0 (surface displacement u0 = 2.0)
    A = np.ones(n_f, dtype=np.complex128)
    B = np.ones(n_f, dtype=np.complex128)
    A_layers = np.zeros((n_layers, n_f), dtype=np.complex128)
    B_layers = np.zeros((n_layers, n_f), dtype=np.complex128)

    for m in range(n_layers):
        A_layers[m] = A
        B_layers[m] = B
        k_m = omega / vs_star[m]
        hm = thicknesses_m[m]
        e_pos = np.exp(1j * k_m * hm)
        e_neg = np.exp(-1j * k_m * hm)

        if m < n_layers - 1:
            k_next = omega / vs_star[m + 1]
            alpha = np.where(
                omega > 0,
                (k_m * G_star[m]) / (k_next * G_star[m + 1]),
                (rho_kg_m3[m] * vs_star[m]) / (rho_kg_m3[m + 1] * vs_star[m + 1]),
            )
        else:
            k_next = omega / vs_r_star
            alpha = np.where(
                omega > 0,
                (k_m * G_star[m]) / (k_next * G_r_star),
                (rho_kg_m3[m] * vs_star[m]) / (rho_rock * vs_r_star),
            )

        A_next = 0.5 * (A * (1.0 + alpha) * e_pos + B * (1.0 - alpha) * e_neg)
        B_next = 0.5 * (A * (1.0 - alpha) * e_pos + B * (1.0 + alpha) * e_neg)
        A, B = A_next, B_next

    # Rock outcrop displacement = 2 * A_halfspace; soil surface displacement = 2.0
    H_surf = 1.0 / A
    H_surf = np.where(freqs == 0.0, 1.0 + 0j, H_surf)

    # Mid-layer shear strain / rock outcrop acceleration:
    # u(z) = A_m e^{i k_m z} + B_m e^{-i k_m z} => du/dz = i k_m (A_m e^{i k_m z} - B_m e^{-i k_m z})
    # Since u_outcrop = -a_outcrop / w^2 (in freq domain) and u_outcrop = 2*A_halfspace:
    # gamma_mid / a_outcrop = (-1 / w^2) * i*k_m * (A_m e^{i k_m h/2} - B_m e^{-i k_m h/2}) / (2 * A_halfspace)
    #                       = -i / (2 * w * vs_star[m] * A_halfspace) * (A_m e^{...} - B_m e^{-...})
    H_strain_mid = np.zeros((n_layers, n_f), dtype=np.complex128)
    for m in range(n_layers):
        k_m = omega / vs_star[m]
        half_h = 0.5 * thicknesses_m[m]
        du = A_layers[m] * np.exp(1j * k_m * half_h) - B_layers[m] * np.exp(-1j * k_m * half_h)
        with np.errstate(divide="ignore", invalid="ignore"):
            H_strain_mid[m] = np.where(
                freqs > 0.0, -1j * du / (2.0 * omega * vs_star[m] * A), 0.0 + 0j
            )
    return H_surf, H_strain_mid


def run_equivalent_linear_1d(
    acc_rock_cm_s2: np.ndarray,
    dt: float,
    profile: list[dict[str, Any]],
    vs_rock: float = 1500.0,
    rho_rock: float = 2400.0,
    eff_strain_ratio: float = 0.65,
    max_iter: int = 20,
    tol: float = 0.005,
) -> dict[str, Any]:
    """
    Iterative 1D Equivalent-Linear Site Response Analysis.
    profile: list of dicts with h_m, vs_m_s, rho_kg_m3, pi (0 or 30).
    """
    # Subdivide thick layers so max layer thickness <= min_vs / (10 * 25 Hz) ~ 6-12 m
    sub_layers = []
    for lay in profile:
        max_h = max(3.0, lay["vs_m_s"] / 200.0)
        n_sub = max(1, int(np.ceil(lay["h_m"] / max_h)))
        for _ in range(n_sub):
            sub_layers.append(
                {
                    "h_m": lay["h_m"] / n_sub,
                    "vs0": lay["vs_m_s"],
                    "rho": lay["rho_kg_m3"],
                    "pi": lay["pi"],
                }
            )

    n_lay = len(sub_layers)
    h_arr = np.array([l["h_m"] for l in sub_layers], dtype=np.float64)
    vs0_arr = np.array([l["vs0"] for l in sub_layers], dtype=np.float64)
    rho_arr = np.array([l["rho"] for l in sub_layers], dtype=np.float64)
    pi_arr = [l["pi"] for l in sub_layers]

    acc_m_s2 = (acc_rock_cm_s2 - np.mean(acc_rock_cm_s2)) / 100.0
    n = len(acc_m_s2)
    nfft = 16384  # df = 100 / 16384 = 0.0061 Hz (high resolution at 0.2-0.4 Hz)
    freqs = np.fft.rfftfreq(nfft, d=dt)
    A_rock = np.fft.rfft(acc_m_s2, n=nfft)

    # Initial low-strain properties (gamma = 1e-4 %)
    g_ratio = np.ones(n_lay, dtype=np.float64)
    xi = np.array([vd91_eval(1e-4, p)[1] for p in pi_arr], dtype=np.float64)

    # Compute low-strain transfer function first
    H_surf_0, _ = transfer_1d_sh(freqs, h_arr, vs0_arr, rho_arr, xi, vs_rock, rho_rock)

    gamma_max_pct = np.zeros(n_lay, dtype=np.float64)
    iters_used = 0
    for it in range(max_iter):
        iters_used = it + 1
        vs_curr = vs0_arr * np.sqrt(g_ratio)
        H_surf, H_strain = transfer_1d_sh(freqs, h_arr, vs_curr, rho_arr, xi, vs_rock, rho_rock)

        new_g = np.zeros(n_lay, dtype=np.float64)
        new_xi = np.zeros(n_lay, dtype=np.float64)
        for m in range(n_lay):
            gamma_t = np.fft.irfft(H_strain[m] * A_rock, n=nfft)[:n]
            gmax = float(np.max(np.abs(gamma_t))) * 100.0  # in %
            gamma_max_pct[m] = gmax
            geff = eff_strain_ratio * gmax
            gg, d_dec = vd91_eval(geff, pi_arr[m])
            new_g[m] = gg
            new_xi[m] = d_dec

        rel_diff = float(np.max(np.abs(new_g - g_ratio) / g_ratio))
        g_ratio = 0.7 * new_g + 0.3 * g_ratio
        xi = 0.7 * new_xi + 0.3 * xi
        if rel_diff < tol:
            break

    vs_final = vs0_arr * np.sqrt(g_ratio)
    H_surf_eq, _ = transfer_1d_sh(freqs, h_arr, vs_final, rho_arr, xi, vs_rock, rho_rock)
    acc_surf_m_s2 = np.fft.irfft(H_surf_eq * A_rock, n=nfft)[:n]
    acc_surf_cm_s2 = acc_surf_m_s2 * 100.0

    # Check both (a) fundamental mode (lowest-frequency significant resonance peak >= 0.10 Hz,
    # tracked into [0.06, 1.10 * f_fund_0] after softening) and (b) global argmax amplitude peak
    # so shallow-vs-deep mode jumping is explicitly separated.
    from scipy.signal import find_peaks

    m_f = (freqs >= 0.10) & (freqs <= 15.0)
    f_band = freqs[m_f]
    amp0 = np.abs(H_surf_0[m_f])
    ampeq = np.abs(H_surf_eq[m_f])
    f_dom_0 = float(f_band[np.argmax(amp0)])
    f_dom_eq = float(f_band[np.argmax(ampeq)])

    f_qw_0 = 1.0 / (4.0 * float(np.sum(h_arr / vs0_arr)))
    pks0, _ = find_peaks(amp0, prominence=0.03, height=1.04)
    pks0_near = [int(idx) for idx in pks0 if 0.55 * f_qw_0 <= f_band[idx] <= 1.65 * f_qw_0]
    if len(pks0_near) > 0:
        f_fund_0 = float(f_band[pks0_near[0]])
    elif len(pks0) > 0:
        f_fund_0 = float(f_band[pks0[0]])
    else:
        f_fund_0 = f_dom_0

    f_qw_eq = 1.0 / (4.0 * float(np.sum(h_arr / vs_final)))
    m_fund_eq = (f_band >= 0.06) & (f_band <= min(15.0, 1.15 * f_fund_0))
    amp_eq_sub = ampeq[m_fund_eq]
    f_eq_sub = f_band[m_fund_eq]
    pks_eq, _ = find_peaks(amp_eq_sub, prominence=0.02, height=1.02)
    pks_eq_near = [int(idx) for idx in pks_eq if 0.50 * f_qw_eq <= f_eq_sub[idx] <= min(1.50 * f_qw_eq, 1.05 * f_fund_0)]
    if len(pks_eq_near) > 0:
        f_fund_eq = float(f_eq_sub[pks_eq_near[0]])
    elif len(pks_eq) > 0:
        f_fund_eq = float(f_eq_sub[pks_eq[0]])
    else:
        f_fund_eq = float(f_eq_sub[np.argmax(amp_eq_sub)]) if len(f_eq_sub) else f_dom_eq

    # Check if there is also a shallow secondary peak (> 0.85 Hz)
    m_hi = (freqs >= 0.85) & (freqs <= 15.0)
    f_hi_0 = float(freqs[m_hi][np.argmax(np.abs(H_surf_0[m_hi]))])
    f_hi_eq = float(freqs[m_hi][np.argmax(np.abs(H_surf_eq[m_hi]))])

    return {
        "acc_surf_cm_s2": acc_surf_cm_s2,
        "pga_rock_cm_s2": float(np.max(np.abs(acc_rock_cm_s2 - np.mean(acc_rock_cm_s2)))),
        "pga_surf_cm_s2": float(np.max(np.abs(acc_surf_cm_s2))),
        "pga_amp_factor": float(np.max(np.abs(acc_surf_cm_s2)) / max(np.max(np.abs(acc_rock_cm_s2 - np.mean(acc_rock_cm_s2))), 1e-9)),
        "f_fund_0_hz": f_fund_0,
        "T_fund_0_s": 1.0 / f_fund_0,
        "f_fund_eq_hz": f_fund_eq,
        "T_fund_eq_s": 1.0 / f_fund_eq,
        "fund_elongation_ratio": (1.0 / f_fund_eq) / (1.0 / f_fund_0),
        "f_dom_0_hz": f_dom_0,
        "T_dom_0_s": 1.0 / f_dom_0,
        "f_dom_eq_hz": f_dom_eq,
        "T_dom_eq_s": 1.0 / f_dom_eq,
        "mode_jump_flagged": bool(abs(f_dom_0 - f_fund_0) / f_fund_0 > 0.25),
        "amp_tf_0": float(np.max(amp0)),
        "amp_tf_eq": float(np.max(ampeq)),
        "f_hi_0_hz": f_hi_0,
        "f_hi_eq_hz": f_hi_eq,
        "max_shear_strain_pct": float(np.max(gamma_max_pct)),
        "min_g_gmax": float(np.min(g_ratio)),
        "max_damping_pct": float(100.0 * np.max(xi)),
        "iterations": iters_used,
    }


def compute_vs30(profile: list[dict[str, Any]]) -> float:
    rem = 30.0
    tt = 0.0
    for lay in profile:
        take = min(rem, lay["h_m"])
        tt += take / lay["vs_m_s"]
        rem -= take
        if rem <= 1e-9:
            break
    if rem > 1e-9:
        tt += rem / profile[-1]["vs_m_s"]
    return 30.0 / tt


# ---------------------------------------------------------------------------
# Design Spectra: NBC 105:2020 & Eurocode 8 (Type 1)
# ---------------------------------------------------------------------------
def nbc_105_2020_sa_cm_s2(T_arr: np.ndarray, soil_type: str = "D", Z: float = 0.35) -> np.ndarray:
    """
    NBC 105:2020 (Nepal) Elastic Site Spectra for Kathmandu (Z = 0.35g, I = 1.0):
      Soil C: Ta=0.11, Tc=1.0, Td=4.0, alpha=2.5, K=1.8
      Soil D: Ta=0.50, Tc=2.0, Td=5.0, alpha=2.25, K=0.8
    """
    params = {
        "C": (0.11, 1.0, 4.0, 2.50, 1.8),
        "D": (0.50, 2.0, 5.0, 2.25, 0.8),
    }
    Ta, Tc, Td, alpha, K = params[soil_type]
    Ch = np.zeros_like(T_arr, dtype=np.float64)
    for i, T in enumerate(T_arr):
        if T < Ta:
            Ch[i] = 1.0 + (alpha - 1.0) * (T / Ta)
        elif T <= Tc:
            Ch[i] = alpha
        elif T <= Td:
            Ch[i] = alpha * (K + (1.0 - K) * (Tc / T) ** 2) * (Tc / T) ** 2
        else:
            Ch[i] = alpha * (K + (1.0 - K) * (Tc / Td) ** 2) * (Tc / Td) ** 2 * (Td / T) ** 2
    return Z * Ch * G_CM_S2


def eurocode8_type1_sa_cm_s2(T_arr: np.ndarray, soil_type: str = "D", ag_g: float = 0.35) -> np.ndarray:
    """EN 1998-1:2004 Type 1 Elastic Response Spectrum (5% damping)."""
    params = {
        "C": (1.15, 0.20, 0.60, 2.0),
        "D": (1.35, 0.20, 0.80, 2.0),
    }
    S, TB, TC, TD = params[soil_type]
    Se = np.zeros_like(T_arr, dtype=np.float64)
    for i, T in enumerate(T_arr):
        if T < TB:
            Se[i] = ag_g * S * (1.0 + (T / TB) * 1.5)
        elif T <= TC:
            Se[i] = ag_g * S * 2.5
        elif T <= TD:
            Se[i] = ag_g * S * 2.5 * (TC / T)
        else:
            Se[i] = ag_g * S * 2.5 * (TC * TD / (T**2))
    return Se * G_CM_S2


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main() -> None:
    # 1. Parse strong motion stations & verify against spettriNepal_copy.xlsx
    print("=== 1. Gorkha Strong-Motion Verification (Raw vs Mitutoyo JEP-6A3-2 vs xlsx) ===")
    df_spec = load_spettri_nepal()
    T_grid = df_spec["X"].values.astype(np.float64)
    stations = {}
    verif_summary = {}
    for stn, col_n, col_e in [("KTP", "KTP_N", "KTP_E"), ("PTN", "PTN_N", "PTN_E"), ("THM", "THM_N", "THM_E"), ("TVU", "TVU_N", "TVN_E")]:
        arr, fs = load_gorkha_dat(RAW_DIR / "Report2015" / f"{stn}_copy.dat")
        dt = 1.0 / fs
        raw_n = arr[:, 1] - np.mean(arr[:, 1])
        raw_e = arr[:, 2] - np.mean(arr[:, 2])
        corr_n = correct_mitutoyo_jep6a3(arr[:, 1], dt)
        corr_e = correct_mitutoyo_jep6a3(arr[:, 2], dt)
        psa_raw_n = calc_psa_nigam_jennings(raw_n, dt, T_grid)
        psa_raw_e = calc_psa_nigam_jennings(raw_e, dt, T_grid)
        psa_corr_n = calc_psa_nigam_jennings(corr_n, dt, T_grid)
        psa_corr_e = calc_psa_nigam_jennings(corr_e, dt, T_grid)
        stations[stn] = {
            "dt": dt,
            "raw_N": raw_n,
            "raw_E": raw_e,
            "corr_N": corr_n,
            "corr_E": corr_e,
            "psa_raw_N": psa_raw_n,
            "psa_raw_E": psa_raw_e,
            "psa_corr_N": psa_corr_n,
            "psa_corr_E": psa_corr_e,
        }
        verif_summary[stn] = {
            "pga_raw_N": round(float(np.max(np.abs(raw_n))), 2),
            "pga_raw_E": round(float(np.max(np.abs(raw_e))), 2),
            "pga_corr_N": round(float(np.max(np.abs(corr_n))), 2),
            "pga_corr_E": round(float(np.max(np.abs(corr_e))), 2),
            "mae_raw_vs_xlsx_N": round(float(np.mean(np.abs(psa_raw_n - df_spec[col_n].values))), 2),
            "mae_raw_vs_xlsx_E": round(float(np.mean(np.abs(psa_raw_e - df_spec[col_e].values))), 2),
            "psa_max_xlsx_N": round(float(df_spec[col_n].max()), 2),
            "psa_max_xlsx_E": round(float(df_spec[col_e].max()), 2),
            "psa_max_corr_N": round(float(psa_corr_n.max()), 2),
            "psa_max_corr_E": round(float(psa_corr_e.max()), 2),
        }
        print(f"  {stn}: {verif_summary[stn]}")

    # 2. Inspect SubsoilModel.dat files & RATNA/AVEL/mod-curvaBH2.txt
    print("\n=== 2. Subsoil Models & Anomalies ===")
    dt_sub = decode_subsoil_dat(RAW_DIR / "Survey2015/Downtown-building42floors/DTPalace/GRILLA92 27-nov-2015 09-25-36  828/SubsoilModel.dat")
    mh_sub = decode_subsoil_dat(RAW_DIR / "Survey2015/MotherHood/GRILLA05 9-dic-2015 15-21-47  431/SubsoilModel.dat")
    bh2_sub = decode_subsoil_dat(RAW_DIR / "Survey2015/BH2-borehole/GRILLA07 9-dic-2015 15-23-27  695/SubsoilModel.dat")
    print("  DTPalace GRILLA92 SubsoilModel.dat:", dt_sub)
    print("  FLAG ANOMALY: DTPalace Layer 2 has rho=0.4 g/cm3 (unphysical) and Layer 4 halfspace Vs=0.0!")
    print("  MotherHood GRILLA05 SubsoilModel.dat:", mh_sub)
    print("  BH2 GRILLA07 SubsoilModel.dat:", bh2_sub)

    # Parse mod-curvaBH2.txt
    bh2_pts = np.loadtxt(RAW_DIR / "Survey2018/RATNA/AVEL/mod-curvaBH2.txt")
    print("  RATNA mod-curvaBH2.txt:\n", bh2_pts)

    # Define calibrated 1D soil profiles with explicit provenance tags
    profiles: dict[str, dict[str, Any]] = {
        "RATNA_BH2_120m": {
            "notes": "mod-curvaBH2.txt (120 m) over engineering rock Vs=760 m/s",
            "vs_rock": 760.0,
            "rho_rock": 2300.0,
            "layers": [
                {"h_m": 23.8, "vs_m_s": 147.5, "rho_kg_m3": 1750.0, "pi": 30, "prov": "logged (mod-curvaBH2.txt)"},
                {"h_m": 87.2, "vs_m_s": 337.2, "rho_kg_m3": 1900.0, "pi": 30, "prov": "logged (mod-curvaBH2.txt)"},
                {"h_m": 9.0, "vs_m_s": 501.0, "rho_kg_m3": 2050.0, "pi": 0, "prov": "logged (mod-curvaBH2.txt)"},
            ],
        },
        "RATNA_BH2_Basin_340m": {
            "notes": "mod-curvaBH2.txt extended to basin bedrock (340 m) matching f0~0.30 Hz",
            "vs_rock": 1500.0,
            "rho_rock": 2500.0,
            "layers": [
                {"h_m": 23.8, "vs_m_s": 147.5, "rho_kg_m3": 1750.0, "pi": 30, "prov": "logged (mod-curvaBH2.txt)"},
                {"h_m": 87.2, "vs_m_s": 337.2, "rho_kg_m3": 1900.0, "pi": 30, "prov": "logged (mod-curvaBH2.txt)"},
                {"h_m": 129.0, "vs_m_s": 501.0, "rho_kg_m3": 2050.0, "pi": 0, "prov": "extended_synthetic (+120 m at 501 m/s)"},
                {"h_m": 100.0, "vs_m_s": 720.0, "rho_kg_m3": 2150.0, "pi": 0, "prov": "extended_synthetic (basal gravel 720 m/s)"},
            ],
        },
        "RATNA_BH2_Basin_SandPI0": {
            "notes": "Sensitivity: mod-curvaBH2 basin 340m using PI=0 sand curves throughout",
            "vs_rock": 1500.0,
            "rho_rock": 2500.0,
            "layers": [
                {"h_m": 23.8, "vs_m_s": 147.5, "rho_kg_m3": 1750.0, "pi": 0, "prov": "logged_Vs_PI0_sensitivity"},
                {"h_m": 87.2, "vs_m_s": 337.2, "rho_kg_m3": 1900.0, "pi": 0, "prov": "logged_Vs_PI0_sensitivity"},
                {"h_m": 129.0, "vs_m_s": 501.0, "rho_kg_m3": 2050.0, "pi": 0, "prov": "extended_synthetic_PI0"},
                {"h_m": 100.0, "vs_m_s": 720.0, "rho_kg_m3": 2150.0, "pi": 0, "prov": "extended_synthetic_PI0"},
            ],
        },
        "DTPalace_326m_RealisticRho": {
            "notes": "DTPalace GRILLA92 top 326m over Vs=950 m/s halfspace, corrected rho2=2000 kg/m3",
            "vs_rock": 950.0,
            "rho_rock": 2200.0,
            "layers": [
                {"h_m": 156.0, "vs_m_s": 280.0, "rho_kg_m3": 1800.0, "pi": 30, "prov": "SubsoilModel.dat (GRILLA92 HVSR-constrained)"},
                {"h_m": 170.0, "vs_m_s": 500.0, "rho_kg_m3": 2000.0, "pi": 0, "prov": "SubsoilModel.dat (rho2 corrected 0.4->2.0 g/cm3)"},
            ],
        },
        "DTPalace_1116m_RealisticRho": {
            "notes": "DTPalace GRILLA92 full 1116m (rho2=2000 corrected) over Vs=1500 m/s bedrock",
            "vs_rock": 1500.0,
            "rho_rock": 2500.0,
            "layers": [
                {"h_m": 156.0, "vs_m_s": 280.0, "rho_kg_m3": 1800.0, "pi": 30, "prov": "SubsoilModel.dat (GRILLA92)"},
                {"h_m": 170.0, "vs_m_s": 500.0, "rho_kg_m3": 2000.0, "pi": 0, "prov": "SubsoilModel.dat (rho2 corrected 0.4->2.0 g/cm3)"},
                {"h_m": 790.0, "vs_m_s": 950.0, "rho_kg_m3": 2100.0, "pi": 0, "prov": "SubsoilModel.dat (GRILLA92 unverified HVSR deep layer)"},
            ],
        },
        "DTPalace_1116m_RawAnomalyRho04": {
            "notes": "ANOMALY TEST: raw GRILLA92 rho2=400 kg/m3 (0.4 g/cm3)",
            "vs_rock": 1500.0,
            "rho_rock": 2500.0,
            "layers": [
                {"h_m": 156.0, "vs_m_s": 280.0, "rho_kg_m3": 1800.0, "pi": 30, "prov": "SubsoilModel.dat (GRILLA92 raw)"},
                {"h_m": 170.0, "vs_m_s": 500.0, "rho_kg_m3": 400.0, "pi": 0, "prov": "SubsoilModel.dat (RAW ANOMALY rho2=0.4 g/cm3)"},
                {"h_m": 790.0, "vs_m_s": 950.0, "rho_kg_m3": 2000.0, "pi": 0, "prov": "SubsoilModel.dat (GRILLA92 raw)"},
            ],
        },
        "MotherHood_49m_Shallow": {
            "notes": "MotherHood GRILLA05 shallow 49m profile over Vs=400 m/s",
            "vs_rock": 400.0,
            "rho_rock": 2100.0,
            "layers": [
                {"h_m": 8.0, "vs_m_s": 140.0, "rho_kg_m3": 1800.0, "pi": 30, "prov": "SubsoilModel.dat (GRILLA05)"},
                {"h_m": 41.0, "vs_m_s": 240.0, "rho_kg_m3": 1900.0, "pi": 30, "prov": "SubsoilModel.dat (GRILLA05)"},
            ],
        },
        "MotherHood_250m_Basin": {
            "notes": "MotherHood GRILLA05 extended to 250m basin over Vs=1200 m/s bedrock",
            "vs_rock": 1200.0,
            "rho_rock": 2400.0,
            "layers": [
                {"h_m": 8.0, "vs_m_s": 140.0, "rho_kg_m3": 1800.0, "pi": 30, "prov": "SubsoilModel.dat (GRILLA05)"},
                {"h_m": 41.0, "vs_m_s": 240.0, "rho_kg_m3": 1900.0, "pi": 30, "prov": "SubsoilModel.dat (GRILLA05)"},
                {"h_m": 101.0, "vs_m_s": 400.0, "rho_kg_m3": 2100.0, "pi": 0, "prov": "extended_synthetic (deep sand/stiff clay 400 m/s)"},
                {"h_m": 100.0, "vs_m_s": 600.0, "rho_kg_m3": 2150.0, "pi": 0, "prov": "extended_synthetic (deep basal gravel 600 m/s)"},
            ],
        },
        "BH2_GRILLA07_82m": {
            "notes": "BH2 GRILLA07 SubsoilModel.dat (82m) over Vs=465 m/s",
            "vs_rock": 465.0,
            "rho_rock": 2200.0,
            "layers": [
                {"h_m": 2.5, "vs_m_s": 155.0, "rho_kg_m3": 1600.0, "pi": 30, "prov": "SubsoilModel.dat (GRILLA07)"},
                {"h_m": 79.5, "vs_m_s": 230.0, "rho_kg_m3": 1900.0, "pi": 30, "prov": "SubsoilModel.dat (GRILLA07)"},
            ],
        },
    }

    # Export reproducible layer-by-layer soil column definitions
    col_rows = []
    for pname, pcfg in profiles.items():
        z_cur = 0.0
        for idx_l, lay in enumerate(pcfg["layers"], start=1):
            col_rows.append(
                {
                    "profile": pname,
                    "layer_idx": idx_l,
                    "top_z_m": round(z_cur, 1),
                    "bot_z_m": round(z_cur + lay["h_m"], 1),
                    "h_m": lay["h_m"],
                    "vs_m_s": lay["vs_m_s"],
                    "rho_kg_m3": lay["rho_kg_m3"],
                    "pi": lay["pi"],
                    "halfspace_vs_m_s": pcfg["vs_rock"],
                    "halfspace_rho_kg_m3": pcfg["rho_rock"],
                    "provenance": lay["prov"],
                }
            )
            z_cur += lay["h_m"]
    pd.DataFrame(col_rows).to_csv(TAB_DIR / "soil_column_definitions.csv", index=False)

    # 3. Run 1D Equivalent-Linear Site Response for KTP N & E (raw + sensor-corrected)
    print("\n=== 3. Running 1D Equivalent-Linear Site Response Analysis ===")
    sr_rows = []
    psa_curves = {"T_s": [round(float(t), 4) for t in T_grid]}
    # Store BOTH raw xlsx spectra AND unified Mitutoyo-corrected observed PSA
    for col in ["KTP_N", "KTP_E", "PTN_N", "PTN_E", "THM_N", "THM_E", "TVU_N", "TVN_E"]:
        psa_curves[f"obs_raw_{col}"] = [round(float(x), 2) for x in df_spec[col].values]
    for stn in ("KTP", "PTN", "THM", "TVU"):
        psa_curves[f"obs_corr_{stn}_N"] = [round(float(x), 2) for x in stations[stn]["psa_corr_N"]]
        psa_curves[f"obs_corr_{stn}_E"] = [round(float(x), 2) for x in stations[stn]["psa_corr_E"]]
        # Compute exact raw vs corr % diff over 0.1..4.0 s
        m_diff = T_grid >= 0.10
        gm_raw = np.sqrt(stations[stn]["psa_raw_N"] * stations[stn]["psa_raw_E"])
        gm_corr = np.sqrt(stations[stn]["psa_corr_N"] * stations[stn]["psa_corr_E"])
        rel_pct = 100.0 * np.abs(gm_corr[m_diff] - gm_raw[m_diff]) / np.maximum(gm_raw[m_diff], 1e-9)
        verif_summary[stn]["corr_vs_raw_gm_diff_01_40_max_pct"] = round(float(rel_pct.max()), 2)
        verif_summary[stn]["corr_vs_raw_gm_diff_01_40_med_pct"] = round(float(np.median(rel_pct)), 2)

    for st in ("C", "D"):
        psa_curves[f"NBC105_2020_Soil{st}_Z035"] = [round(float(x), 2) for x in nbc_105_2020_sa_cm_s2(T_grid, st, Z=0.35)]
        psa_curves[f"EC8_Type1_Soil{st}_ag035"] = [round(float(x), 2) for x in eurocode8_type1_sa_cm_s2(T_grid, st, ag_g=0.35)]
        psa_curves[f"EC8_Type1_Soil{st}_ag026"] = [round(float(x), 2) for x in eurocode8_type1_sa_cm_s2(T_grid, st, ag_g=0.26)]

    # Compute NBC105 / EC8 values at key periods + exact observed corr station code ratios
    nbc_d = nbc_105_2020_sa_cm_s2(T_grid, "D", Z=0.35)
    ec8_d = eurocode8_type1_sa_cm_s2(T_grid, "D", ag_g=0.35)
    k10 = int(np.argmin(np.abs(T_grid - 1.0)))
    k20 = int(np.argmin(np.abs(T_grid - 2.0)))
    k30 = int(np.argmin(np.abs(T_grid - 3.0)))
    k35 = int(np.argmin(np.abs(T_grid - 3.5)))
    k40 = int(np.argmin(np.abs(T_grid - 4.0)))

    obs_code_summary = {}
    for stn in ("KTP", "PTN", "THM", "TVU"):
        sn, se = stations[stn]["psa_corr_N"], stations[stn]["psa_corr_E"]
        sgm = np.sqrt(sn * se)
        obs_code_summary[stn] = {
            "pga_corr_N": round(float(np.max(np.abs(stations[stn]["corr_N"]))), 2),
            "pga_corr_E": round(float(np.max(np.abs(stations[stn]["corr_E"]))), 2),
            "psa_max_corr_N": round(float(sn.max()), 2),
            "T_max_corr_N": round(float(T_grid[np.argmax(sn)]), 2),
            "psa_max_corr_E": round(float(se.max()), 2),
            "T_max_corr_E": round(float(T_grid[np.argmax(se)]), 2),
            "gm_T1s": round(float(sgm[k10]), 2),
            "gm_T3s": round(float(sgm[k30]), 2),
            "gm_T35s": round(float(sgm[k35]), 2),
            "gm_T4s": round(float(sgm[k40]), 2),
            "corr_N_T4s": round(float(sn[k40]), 2),
            "corr_E_T4s": round(float(se[k40]), 2),
            "ratio_gm_nbcD_T1s": round(float(sgm[k10] / nbc_d[k10]), 3),
            "ratio_gm_nbcD_T3s": round(float(sgm[k30] / nbc_d[k30]), 3),
            "ratio_gm_nbcD_T35s": round(float(sgm[k35] / nbc_d[k35]), 3),
            "ratio_gm_nbcD_T4s": round(float(sgm[k40] / nbc_d[k40]), 3),
            "ratio_gm_ec8D_T35s": round(float(sgm[k35] / ec8_d[k35]), 3),
            "ratio_gm_ec8D_T4s": round(float(sgm[k40] / ec8_d[k40]), 3),
        }
    print("  Unified Mitutoyo-corrected observed station ratios:")
    print(json.dumps(obs_code_summary, indent=2))

    for pname, pcfg in profiles.items():
        vs30 = compute_vs30(pcfg["layers"])
        for input_mode, comp in [("raw", "N"), ("raw", "E"), ("corr", "N"), ("corr", "E")]:
            acc_in = stations["KTP"][f"{input_mode}_{comp}"]
            res = run_equivalent_linear_1d(
                acc_in,
                dt=0.01,
                profile=pcfg["layers"],
                vs_rock=pcfg["vs_rock"],
                rho_rock=pcfg["rho_rock"],
            )
            psa_surf = calc_psa_nigam_jennings(res["acc_surf_cm_s2"], 0.01, T_grid)
            sr_rows.append(
                {
                    "profile": pname,
                    "input_mode": input_mode,
                    "ktp_comp": comp,
                    "vs30_m_s": round(vs30, 1),
                    "total_depth_m": round(sum(l["h_m"] for l in pcfg["layers"]), 1),
                    "vs_rock_m_s": pcfg["vs_rock"],
                    "f_fund_0_hz": round(res["f_fund_0_hz"], 4),
                    "T_fund_0_s": round(res["T_fund_0_s"], 3),
                    "f_fund_eq_hz": round(res["f_fund_eq_hz"], 4),
                    "T_fund_eq_s": round(res["T_fund_eq_s"], 3),
                    "fund_elongation_ratio": round(res["fund_elongation_ratio"], 3),
                    "f_dom_0_hz": round(res["f_dom_0_hz"], 4),
                    "T_dom_0_s": round(res["T_dom_0_s"], 3),
                    "f_dom_eq_hz": round(res["f_dom_eq_hz"], 4),
                    "T_dom_eq_s": round(res["T_dom_eq_s"], 3),
                    "mode_jump_flagged": res["mode_jump_flagged"],
                    "f_hi_0_hz": round(res["f_hi_0_hz"], 4),
                    "f_hi_eq_hz": round(res["f_hi_eq_hz"], 4),
                    "pga_rock_cm_s2": round(res["pga_rock_cm_s2"], 2),
                    "pga_surf_cm_s2": round(res["pga_surf_cm_s2"], 2),
                    "pga_amp": round(res["pga_amp_factor"], 3),
                    "max_strain_pct": round(res["max_shear_strain_pct"], 4),
                    "min_G_Gmax": round(res["min_g_gmax"], 3),
                    "max_damping_pct": round(res["max_damping_pct"], 2),
                    "psa_max_cm_s2": round(float(psa_surf.max()), 2),
                    "psa_peak_T_s": round(float(T_grid[np.argmax(psa_surf)]), 2),
                    "psa_T1s_cm_s2": round(float(psa_surf[k10]), 2),
                    "psa_T2s_cm_s2": round(float(psa_surf[k20]), 2),
                    "psa_T3s_cm_s2": round(float(psa_surf[k30]), 2),
                    "ratio_vs_NBCD_T1s": round(float(psa_surf[k10] / nbc_d[k10]), 3),
                    "ratio_vs_NBCD_T3s": round(float(psa_surf[k30] / nbc_d[k30]), 3),
                    "iterations": res["iterations"],
                    "notes": pcfg["notes"],
                }
            )
            if input_mode == "corr":
                psa_curves[f"sim_{pname}_{comp}"] = [round(float(x), 2) for x in psa_surf]

    df_sr = pd.DataFrame(sr_rows)
    df_sr.to_csv(TAB_DIR / "site_response_1d_summary.csv", index=False)
    print(
        df_sr[df_sr["input_mode"] == "corr"][
            [
                "profile",
                "ktp_comp",
                "T_fund_0_s",
                "T_fund_eq_s",
                "fund_elongation_ratio",
                "T_dom_0_s",
                "T_dom_eq_s",
                "mode_jump_flagged",
                "pga_surf_cm_s2",
                "max_strain_pct",
                "min_G_Gmax",
                "psa_max_cm_s2",
            ]
        ].to_string(index=False)
    )

    # 3b. Controlled Depth x Vs_rock Sensitivity Matrix on RATNA_BH2
    print("\n=== 3b. Controlled Depth x Vs_rock Sensitivity Matrix (RATNA_BH2) ===")
    sens_rows = []
    depth_cfgs = {
        120: [
            {"h_m": 23.8, "vs_m_s": 147.5, "rho_kg_m3": 1750.0, "pi": 30},
            {"h_m": 87.2, "vs_m_s": 337.2, "rho_kg_m3": 1900.0, "pi": 30},
            {"h_m": 9.0, "vs_m_s": 501.0, "rho_kg_m3": 2050.0, "pi": 0},
        ],
        240: [
            {"h_m": 23.8, "vs_m_s": 147.5, "rho_kg_m3": 1750.0, "pi": 30},
            {"h_m": 87.2, "vs_m_s": 337.2, "rho_kg_m3": 1900.0, "pi": 30},
            {"h_m": 129.0, "vs_m_s": 501.0, "rho_kg_m3": 2050.0, "pi": 0},
        ],
        340: [
            {"h_m": 23.8, "vs_m_s": 147.5, "rho_kg_m3": 1750.0, "pi": 30},
            {"h_m": 87.2, "vs_m_s": 337.2, "rho_kg_m3": 1900.0, "pi": 30},
            {"h_m": 129.0, "vs_m_s": 501.0, "rho_kg_m3": 2050.0, "pi": 0},
            {"h_m": 100.0, "vs_m_s": 720.0, "rho_kg_m3": 2150.0, "pi": 0},
        ],
    }
    for H_m, lay_list in depth_cfgs.items():
        for vs_rk in (760.0, 1000.0, 1500.0):
            rho_rk = 2300.0 if vs_rk <= 800 else (2400.0 if vs_rk <= 1100 else 2500.0)
            for comp in ("N", "E"):
                acc_in = stations["KTP"][f"corr_{comp}"]
                res = run_equivalent_linear_1d(acc_in, dt=0.01, profile=lay_list, vs_rock=vs_rk, rho_rock=rho_rk)
                psa_surf = calc_psa_nigam_jennings(res["acc_surf_cm_s2"], 0.01, T_grid)
                sens_rows.append(
                    {
                        "total_depth_m": H_m,
                        "vs_rock_m_s": vs_rk,
                        "ktp_comp": comp,
                        "T_fund_0_s": round(res["T_fund_0_s"], 3),
                        "T_fund_eq_s": round(res["T_fund_eq_s"], 3),
                        "fund_elongation": round(res["fund_elongation_ratio"], 3),
                        "pga_surf_cm_s2": round(res["pga_surf_cm_s2"], 2),
                        "max_strain_pct": round(res["max_shear_strain_pct"], 4),
                        "min_G_Gmax": round(res["min_g_gmax"], 3),
                        "psa_max_cm_s2": round(float(psa_surf.max()), 2),
                        "psa_T1s_cm_s2": round(float(psa_surf[k10]), 2),
                        "psa_T3s_cm_s2": round(float(psa_surf[k30]), 2),
                    }
                )
    df_sens = pd.DataFrame(sens_rows)
    df_sens.to_csv(TAB_DIR / "eql_depth_vsrock_sensitivity.csv", index=False)
    print(df_sens[df_sens["ktp_comp"] == "E"][["total_depth_m", "vs_rock_m_s", "T_fund_0_s", "T_fund_eq_s", "fund_elongation", "pga_surf_cm_s2", "max_strain_pct", "psa_T1s_cm_s2", "psa_T3s_cm_s2"]].to_string(index=False))

    # 4. Soil-Structure Resonance Compatibility Matrix R_T = T_bldg / T_site
    print("\n=== 4. Soil-Structure Period Compatibility Matrix ===")
    df_hvsr = pd.read_csv(TAB_DIR / "site_hvsr_peaks.csv")
    df_oma = pd.read_csv(TAB_DIR / "oma_building_modal_summary.csv")

    def get_hvsr(rid: str, col: str) -> float:
        return float(df_hvsr.loc[df_hvsr["record_id"] == rid, col].iloc[0])

    def get_oma(rid: str, col: str) -> float:
        return float(df_oma.loc[df_oma["record_id"] == rid, col].iloc[0])

    dt_eq = df_sr[(df_sr["profile"] == "DTPalace_326m_RealisticRho") & (df_sr["input_mode"] == "corr")]
    ratna_eq = df_sr[(df_sr["profile"] == "RATNA_BH2_Basin_340m") & (df_sr["input_mode"] == "corr")]
    mh_eq = df_sr[(df_sr["profile"] == "MotherHood_49m_Shallow") & (df_sr["input_mode"] == "corr")]

    dt_f1 = get_oma("DT_floor14", "fdd_f1_hz")
    dt_T1 = 1.0 / dt_f1
    dt_f2 = get_oma("DT_floor14", "fdd_f2_hz")
    dt_T2 = 1.0 / dt_f2

    tc_f_ew = get_oma("TC_7p", "p_ew_f1_hz")
    tc_T_ew = 1.0 / tc_f_ew
    tc_f_ns = get_oma("TC_7p", "p_ns_f1_hz")
    tc_T_ns = 1.0 / tc_f_ns

    # Standardize Apeiron_2F on FDD f1 (4.1719 Hz), consistent with Downtown & TimeCollege
    ap_f1 = get_oma("AP15_2p", "fdd_f1_hz")
    ap_T1 = 1.0 / ap_f1

    ssi_cases = [
        # Downtown 14F (verified DT_Basement & DT_basement2 HVSR f0; no hardcoded 0.275 Hz)
        ("Downtown_14F_Mode1", "Trans_NS_EW_30deg", dt_f1, dt_T1, "DT_Point4_FF_local", get_hvsr("DT_Point4_FF", "f_basin_hz"), 1.0 / get_hvsr("DT_Point4_FF", "f_basin_hz"), "Local_HVSR_shallow"),
        ("Downtown_14F_Mode1", "Trans_NS_EW_30deg", dt_f1, dt_T1, "DT_Basement_HVSR", get_hvsr("DT_Basement", "f_basin_hz"), 1.0 / get_hvsr("DT_Basement", "f_basin_hz"), "Basin_deep_f0_basement1"),
        ("Downtown_14F_Mode1", "Trans_NS_EW_30deg", dt_f1, dt_T1, "DT_basement2_HVSR", get_hvsr("DT_basement2", "f_basin_hz"), 1.0 / get_hvsr("DT_basement2", "f_basin_hz"), "Basin_deep_f0_basement2"),
        ("Downtown_14F_Mode1", "Trans_NS_EW_30deg", dt_f1, dt_T1, "DT_Basin_EQL_326m", float(dt_eq["f_fund_eq_hz"].mean()), float(dt_eq["T_fund_eq_s"].mean()), "1D_EQL_DTPalace_326m"),
        ("Downtown_14F_Mode2", "2nd_Mode", dt_f2, dt_T2, "DT_Point4_FF_local", get_hvsr("DT_Point4_FF", "f_basin_hz"), 1.0 / get_hvsr("DT_Point4_FF", "f_basin_hz"), "Local_HVSR_shallow"),
        # Time College 7F
        ("TimeCollege_7F_EW", "Trans_EW_90deg", tc_f_ew, tc_T_ew, "BH2_GRILLA07_local", get_hvsr("BH2_2015", "f_basin_hz"), 1.0 / get_hvsr("BH2_2015", "f_basin_hz"), "Local_HVSR_shallow"),
        ("TimeCollege_7F_EW", "Trans_EW_90deg", tc_f_ew, tc_T_ew, "TC_Basement_deep_f0", get_hvsr("TC_Basement", "f_basin_hz"), 1.0 / get_hvsr("TC_Basement", "f_basin_hz"), "Basin_deep_f0"),
        ("TimeCollege_7F_EW", "Trans_EW_90deg", tc_f_ew, tc_T_ew, "RATNA_BH2_Basin_EQ", float(ratna_eq["f_fund_eq_hz"].mean()), float(ratna_eq["T_fund_eq_s"].mean()), "1D_EQL_Basin_softened"),
        ("TimeCollege_7F_NS", "Trans_NS_0deg", tc_f_ns, tc_T_ns, "BH2_GRILLA07_local", get_hvsr("BH2_2015", "f_basin_hz"), 1.0 / get_hvsr("BH2_2015", "f_basin_hz"), "Local_HVSR_shallow"),
        ("TimeCollege_7F_NS", "Trans_NS_0deg", tc_f_ns, tc_T_ns, "TC_Basement_deep_f0", get_hvsr("TC_Basement", "f_basin_hz"), 1.0 / get_hvsr("TC_Basement", "f_basin_hz"), "Basin_deep_f0"),
        # Apeiron House 2F (standardized on FDD f1 = 4.1719 Hz)
        ("Apeiron_2F", "Trans_NS_EW_FDD", ap_f1, ap_T1, "AP15_Outside_deep", get_hvsr("AP15_Outside", "f_basin_hz"), 1.0 / get_hvsr("AP15_Outside", "f_basin_hz"), "Basin_deep_f0_2015"),
        ("Apeiron_2F", "Trans_NS_EW_FDD", ap_f1, ap_T1, "AP18_c0AAS_deep", get_hvsr("AP18_c0aas", "f_basin_hz"), 1.0 / get_hvsr("AP18_c0aas", "f_basin_hz"), "Basin_deep_f0_2018"),
        ("Apeiron_2F", "Trans_NS_EW_FDD", ap_f1, ap_T1, "AP15_Basement_local", get_hvsr("AP15_Basement", "f_basin_hz"), 1.0 / get_hvsr("AP15_Basement", "f_basin_hz"), "Local_shallow_mode"),
        # MotherHood (no verified upper-floor building mode)
        ("MotherHood_SiteOnly", "NULL_NoUpperFloor", np.nan, np.nan, "MH_4_HVSR_local", get_hvsr("MH_4", "f_struct_hz"), 1.0 / get_hvsr("MH_4", "f_struct_hz"), "Weak_local_soil_peak"),
        ("MotherHood_SiteOnly", "NULL_NoUpperFloor", np.nan, np.nan, "MH_49m_1D_EQL", float(mh_eq["f_fund_eq_hz"].mean()), float(mh_eq["T_fund_eq_s"].mean()), "1D_EQL_GRILLA05_49m"),
        # Baluwatar (purely free-field deep basin f0 on both 1 Hz c0AAS and 4.5 Hz c0844)
        ("Baluwatar_SiteOnly", "NULL_FreeFieldSoil", np.nan, np.nan, "BALU_c0AAS_deep", get_hvsr("BALU18_c0aas1", "f_basin_hz"), 1.0 / get_hvsr("BALU18_c0aas1", "f_basin_hz"), "Basin_deep_f0_c0AAS"),
        ("Baluwatar_SiteOnly", "NULL_FreeFieldSoil", np.nan, np.nan, "BALU_c0844_deep", get_hvsr("BALU18_c0844", "f_basin_hz"), 1.0 / get_hvsr("BALU18_c0844", "f_basin_hz"), "Basin_deep_f0_c0844"),
    ]

    ssi_rows = []
    for bldg, mode, fb, tb, sref, fs, ts, stype in ssi_cases:
        if np.isnan(tb):
            rt = np.nan
            flag = "NO_BUILDING_MODE_SITE_ONLY"
        else:
            rt = tb / ts
            if 0.75 <= rt <= 1.33:
                flag = "CRITICAL_RESONANCE (0.75<=RT<=1.33)"
            elif 0.60 <= rt <= 1.50:
                flag = "MODERATE_PROXIMITY"
            else:
                flag = "DECOUPLED"
        ssi_rows.append(
            {
                "building_or_site": bldg,
                "structural_mode": mode,
                "f_bldg_hz": round(fb, 4) if np.isfinite(fb) else np.nan,
                "T_bldg_s": round(tb, 4) if np.isfinite(tb) else np.nan,
                "site_reference": sref,
                "site_mode_type": stype,
                "f_site_hz": round(fs, 4),
                "T_site_s": round(ts, 4),
                "R_T_Tbldg_over_Tsite": round(rt, 3) if np.isfinite(rt) else np.nan,
                "resonance_regime": flag,
            }
        )

    df_ssi = pd.DataFrame(ssi_rows)
    df_ssi.to_csv(TAB_DIR / "soil_structure_resonance_matrix.csv", index=False)
    print(df_ssi.to_string(index=False))

    # Save detailed JSON
    with open(PROC_DIR / "site_response_detailed.json", "w", encoding="utf-8") as f:
        json.dump(
            {
                "strong_motion_verification": verif_summary,
                "observed_code_summary_corr": obs_code_summary,
                "subsoil_raw_dtpalace": dt_sub,
                "subsoil_raw_motherhood": mh_sub,
                "subsoil_raw_bh2": bh2_sub,
                "psa_curves": psa_curves,
            },
            f,
            indent=2,
        )


if __name__ == "__main__":
    main()


if __name__ == "__main__":
    main()
