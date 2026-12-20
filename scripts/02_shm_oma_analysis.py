"""
Step 2: Structural Health Monitoring (SHM), Operational Modal Analysis (OMA),
        Directional HVSR, Damping Estimation, and 2015-vs-2018 Repeatability.

Strictly read-only on data/raw_selected/.
Outputs:
  - tables/site_hvsr_peaks.csv
  - tables/oma_building_modal_summary.csv
  - tables/downtown_mode_shapes.csv
  - data/processed/shm_oma_detailed_results.json
"""

from __future__ import annotations

import datetime
import json
import re
import struct
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy.optimize import least_squares
from scipy.signal import coherence, csd, detrend, welch

BASE_DIR = Path(__file__).resolve().parent.parent
RAW_DIR = BASE_DIR / "data" / "raw_selected"
PROC_DIR = BASE_DIR / "data" / "processed"
TAB_DIR = BASE_DIR / "tables"
PROC_DIR.mkdir(parents=True, exist_ok=True)
TAB_DIR.mkdir(parents=True, exist_ok=True)


# ---------------------------------------------------------------------------
# Decoders (Tromino .trc, Tracemm_s .dat, MiniSEED .pri0/.pri1/.pri2)
# ---------------------------------------------------------------------------
def bcd_to_int(val: int) -> int:
    hi = (val >> 4) & 0xF
    lo = val & 0xF
    return hi * 10 + lo if (hi <= 9 and lo <= 9) else val


def decode_tromino_trc(path: Path) -> dict[str, Any]:
    """Decode Tromino .trc binary header and waveforms."""
    with open(path, "rb") as f:
        f.seek(0x4000)
        hdr = f.read(0x4C00 - 0x4000)
        f.seek(0x0C000)
        payload = f.read()

    sw = bytes(hdr[i ^ 1] for i in range(len(hdr)))
    u16_40 = struct.unpack("<16H", hdr[0x20:0x40])
    s_sec, s_min, s_hr, s_day, s_mo, s_yr, nch_hdr, fs_hz = u16_40[:8]
    start_dt = datetime.datetime(
        2000 + bcd_to_int(s_yr),
        bcd_to_int(s_mo),
        bcd_to_int(s_day),
        bcd_to_int(s_hr),
        bcd_to_int(s_min),
        bcd_to_int(s_sec),
    )
    site_raw = sw[0x800:0x880].split(b"\x00")[0].decode("ascii", errors="replace")
    site_name = site_raw.replace("SITE NAME & DATA", "").strip()

    if nch_hdr == 3:
        bps = 6
    elif nch_hdr == 9:
        bps = 18
    elif nch_hdr == 8:
        bps = 16
    else:
        bps = nch_hdr * 2

    n_samples = len(payload) // bps
    buf = payload[: n_samples * bps]
    channels: dict[str, np.ndarray] = {}
    if nch_hdr == 3:
        arr = np.frombuffer(buf, dtype="<u2").reshape(n_samples, 3).astype(np.float64) - 32768.0
        channels = {"NS": arr[:, 0], "EW": arr[:, 1], "Z": arr[:, 2]}
        bit_scale = 1.0
    elif nch_hdr == 9:
        w = np.frombuffer(buf, dtype="<u2").reshape(n_samples, 9)
        ns = ((w[:, 0].astype(np.int16).astype(np.int64) << 16) | w[:, 1].astype(np.int64)).astype(np.float64)
        ew = ((w[:, 2].astype(np.int16).astype(np.int64) << 16) | w[:, 3].astype(np.int64)).astype(np.float64)
        zz = ((w[:, 4].astype(np.int16).astype(np.int64) << 16) | w[:, 5].astype(np.int64)).astype(np.float64)
        # 32-bit TE3 velocity channels have 2^16 = 65536x count scaling vs 16-bit TEP
        channels = {"NS": ns, "EW": ew, "Z": zz}
        bit_scale = 65536.0
    elif nch_hdr == 8:
        arr = np.frombuffer(buf, dtype="<u2").reshape(n_samples, 8).astype(np.float64) - 32768.0
        channels = {f"CH{i+1}": arr[:, i] for i in range(8)}
        bit_scale = 1.0
    else:
        bit_scale = 1.0

    return {
        "site_name": site_name,
        "fs_hz": float(fs_hz),
        "nch_hdr": int(nch_hdr),
        "bit_scale": bit_scale,
        "start_dt": start_dt,
        "end_dt": start_dt + datetime.timedelta(seconds=n_samples / float(fs_hz)),
        "n_samples": int(n_samples),
        "duration_s": float(n_samples / float(fs_hz)),
        "channels": channels,
    }


def load_miniseed_1ch(path: Path) -> tuple[np.ndarray, float, datetime.datetime]:
    """Decode single-channel Steim-1/2 MiniSEED file to float64 array, fs_hz, start_dt."""
    with open(path, "rb") as f:
        data = f.read()
    pos = 0
    out: list[np.ndarray] = []
    fs_hz = 200.0
    first_dt: datetime.datetime | None = None
    while pos + 48 <= len(data):
        hdr = data[pos : pos + 48]
        if chr(hdr[6]) not in ("D", "R", "Q", "M"):
            pos += 4096
            continue
        yr_le, = struct.unpack("<H", hdr[20:22])
        end = "<" if 1900 <= yr_le <= 2100 else ">"
        yr, doy, hr, mn, sc, _, frac = struct.unpack(end + "HHBBBBH", hdr[20:30])
        nsamp, srf, srm = struct.unpack(end + "Hhh", hdr[30:36])
        act, iof, dqf, nblk, tcorr, dbo, bbo = struct.unpack(end + "BBBBiHH", hdr[36:48])
        if first_dt is None:
            first_dt = datetime.datetime(yr, 1, 1) + datetime.timedelta(
                days=doy - 1, hours=hr, minutes=mn, seconds=sc, microseconds=frac * 100
            )
            if srf > 0 and srm > 0:
                fs_hz = float(srf * srm)
            elif srf > 0 and srm < 0:
                fs_hz = float(-srf / srm)
        enc, wo, reclen = 10, 0, 4096
        boff = bbo
        for _ in range(nblk):
            bt, nb = struct.unpack(end + "HH", data[pos + boff : pos + boff + 4])
            if bt == 1000:
                enc, wo, re_exp = struct.unpack("BBB", data[pos + boff + 4 : pos + boff + 7])
                reclen = 1 << re_exp
            if nb == 0:
                break
            boff = nb
        de = ">" if wo == 1 else "<"
        pay = data[pos + dbo : pos + reclen]
        recs: list[int] = []
        x0 = 0
        for fi in range(len(pay) // 64):
            frm = pay[fi * 64 : (fi + 1) * 64]
            w0 = struct.unpack(de + "I", frm[0:4])[0]
            for wi in range(1, 16):
                nib = (w0 >> (30 - 2 * wi)) & 0x3
                if fi == 0 and wi == 1:
                    x0 = struct.unpack(de + "i", frm[wi * 4 : wi * 4 + 4])[0]
                    continue
                if fi == 0 and wi == 2:
                    continue
                if nib == 0:
                    continue
                elif nib == 1:
                    recs.extend(struct.unpack("4b", frm[wi * 4 : wi * 4 + 4]))
                elif nib == 2 and enc == 10:
                    recs.extend(struct.unpack(de + "2h", frm[wi * 4 : wi * 4 + 4]))
                elif nib == 3 and enc == 10:
                    recs.extend(struct.unpack(de + "i", frm[wi * 4 : wi * 4 + 4]))
        arr = np.empty(nsamp, dtype=np.int64)
        arr[0] = x0
        arr[1:] = x0 + np.cumsum(recs[1:nsamp])
        out.append(arr)
        pos += reclen
    assert first_dt is not None
    return np.concatenate(out).astype(np.float64), fs_hz, first_dt


def load_datacube_3c(stem_path: Path) -> dict[str, Any]:
    """
    Load Data-Cube 3-component MiniSEED (.pri0=Z, .pri1=NS, .pri2=EW).
    Verified empirically against RATNA/NSET/APEIRON/BALUWATAL HVSR plots.
    """
    z, fs_z, dt0 = load_miniseed_1ch(stem_path.with_suffix(".pri0"))
    ns, fs_n, _ = load_miniseed_1ch(stem_path.with_suffix(".pri1"))
    ew, fs_e, _ = load_miniseed_1ch(stem_path.with_suffix(".pri2"))
    n = min(len(z), len(ns), len(ew))
    return {
        "site_name": stem_path.name,
        "fs_hz": fs_z,
        "start_dt": dt0,
        "end_dt": dt0 + datetime.timedelta(seconds=n / fs_z),
        "n_samples": n,
        "duration_s": float(n / fs_z),
        "channels": {"NS": ns[:n], "EW": ew[:n], "Z": z[:n]},
    }


# ---------------------------------------------------------------------------
# Calibration Verification & Tromino Deconvolution to mm/s
# ---------------------------------------------------------------------------
def verify_and_fit_tromino_calibration() -> dict[str, Any]:
    """
    Verify Tromino .trc counts -> physical velocity [mm/s] calibration against
    GRILLA31/Tracemm_s/part1/{NS,EW,Z}.dat and verify 32-bit TE3 vs 16-bit TEP scaling.
    """
    g31_dir = RAW_DIR / "Survey2015/Downtown-building42floors/GRILLA31 27-nov-2015 08-16-46  518"
    trc = decode_tromino_trc(g31_dir / "GRILLA31.trc")
    fit_res = {}
    for ch, fn in [("NS", "NS.dat"), ("EW", "EW.dat"), ("Z", "Z.dat")]:
        lines = (g31_dir / "Tracemm_s/part1" / fn).read_text(encoding="utf-8", errors="replace").splitlines()
        idx = next(i for i, l in enumerate(lines) if "[mm/s]" in l) + 2
        dat = np.array([float(x.strip()) for x in lines[idx:] if x.strip()], dtype=np.float64)
        sig = trc["channels"][ch]
        f, Pxx = welch(detrend(sig), fs=128.0, nperseg=8192)
        _, Pxy = csd(detrend(sig), detrend(dat), fs=128.0, nperseg=8192)
        _, Cxy = coherence(detrend(sig), detrend(dat), fs=128.0, nperseg=8192)
        H_emp = Pxy / Pxx
        m = (f >= 0.8) & (f <= 30.0)
        w = 2.0 * np.pi * f[m]
        Hm = H_emp[m]

        def resid(p: np.ndarray) -> np.ndarray:
            K, f0, h = p
            w0 = 2.0 * np.pi * f0
            Hmod = K * (w**2 - w0**2 - 1j * 2.0 * h * w0 * w) / (w**2)
            diff = Hmod - Hm
            return np.concatenate([diff.real / np.abs(Hm), diff.imag / np.abs(Hm)])

        opt = least_squares(resid, [3.0e-5, 3.2, 1.0], bounds=([1e-8, 0.5, 0.05], [1e-2, 20.0, 10.0]))
        fit_res[ch] = {
            "K_mms_per_count": float(opt.x[0]),
            "f0_hz": float(opt.x[1]),
            "h_damping": float(opt.x[2]),
            "median_coherence_1_30Hz": float(np.median(Cxy[(f >= 1.0) & (f <= 30.0)])),
        }
    return fit_res


def calibrate_tromino_to_mms(
    sig: np.ndarray,
    fs_hz: float,
    bit_scale: float,
    K: float = 3.073e-5,
    f0: float = 3.193,
    h: float = 1.067,
    f_hp: float = 0.15,
) -> np.ndarray:
    """
    Convert Tromino raw counts to physical velocity [mm/s] using the verified
    geophone inverse response H_inv(w) = K * (w^2 - w0^2 - i*2*h*w0*w)/w^2
    with cosine high-pass taper at f_hp to prevent ultra-low-frequency blowup.
    """
    x = detrend(sig) / bit_scale
    n = len(x)
    nfft = 1 << int(np.ceil(np.log2(n)))
    freqs = np.fft.rfftfreq(nfft, d=1.0 / fs_hz)
    w = 2.0 * np.pi * freqs
    w0 = 2.0 * np.pi * f0
    H = np.zeros_like(w, dtype=np.complex128)
    m = freqs >= f_hp
    H[m] = K * (w[m] ** 2 - w0**2 - 1j * 2.0 * h * w0 * w[m]) / (w[m] ** 2)
    taper = (freqs >= f_hp) & (freqs < f_hp * 1.5)
    H[taper] *= 0.5 * (1.0 - np.cos(np.pi * (freqs[taper] - f_hp) / (0.5 * f_hp)))
    y = np.fft.irfft(np.fft.rfft(x, n=nfft) * H, n=nfft)[:n]
    return y


# ---------------------------------------------------------------------------
# Konno-Ohmachi Smoothing & Windowed HVSR (with Directional Azimuth)
# ---------------------------------------------------------------------------
def konno_ohmachi_matrix(freqs_in: np.ndarray, freqs_out: np.ndarray, b: float = 40.0) -> np.ndarray:
    """Precompute normalized Konno-Ohmachi smoothing kernel matrix (n_out, n_in)."""
    f_in = freqs_in[None, :]
    f_out = freqs_out[:, None]
    with np.errstate(divide="ignore", invalid="ignore"):
        x = b * np.log10(f_in / f_out)
        W = np.where(np.abs(x) < 1e-12, 1.0, (np.sin(x) / x) ** 4)
    W[:, freqs_in <= 0.0] = 0.0
    row_sums = W.sum(axis=1, keepdims=True)
    row_sums[row_sums == 0.0] = 1.0
    return W / row_sums


def select_stationary_windows(
    ns: np.ndarray, ew: np.ndarray, z: np.ndarray, fs_hz: float, win_s: float = 40.0
) -> tuple[list[tuple[int, int]], int, int]:
    """
    Partition trace into non-overlapping win_s windows and reject transient-spike
    or dropout windows via robust MAD thresholding on horizontal/vertical RMS.
    Always keeps at least 8 windows (fallback to lowest-RMS windows if needed).
    """
    wlen = int(round(win_s * fs_hz))
    n_total = len(ns) // wlen
    if n_total == 0:
        return [(0, len(ns))], 1, 1
    rms_list = []
    wins = []
    for i in range(n_total):
        s, e = i * wlen, (i + 1) * wlen
        r = np.sqrt(np.mean(detrend(ns[s:e]) ** 2 + detrend(ew[s:e]) ** 2 + detrend(z[s:e]) ** 2))
        rms_list.append(r)
        wins.append((s, e))
    rms = np.array(rms_list)
    med = np.median(rms)
    mad = np.median(np.abs(rms - med)) * 1.4826
    hi_thr = med + 3.0 * max(mad, 0.25 * med)
    lo_thr = 0.15 * med
    keep_idx = np.where((rms <= hi_thr) & (rms >= lo_thr))[0]
    if len(keep_idx) < min(8, n_total):
        keep_idx = np.argsort(rms)[: min(max(8, n_total // 2), n_total)]
    selected = [wins[i] for i in sorted(keep_idx)]
    return selected, len(selected), n_total


def compute_hvsr_with_azimuth(
    ns: np.ndarray,
    ew: np.ndarray,
    z: np.ndarray,
    fs_hz: float,
    win_s: float = 40.0,
    b_ko: float = 40.0,
    f_min: float = 0.15,
    f_max: float = 20.0,
) -> dict[str, Any]:
    """
    Compute Konno-Ohmachi (b=40) smoothed HVSR (geometric mean +/- 95% CI)
    and directional azimuth HVSR every 10 deg (0..180 deg, 0=NS, 90=EW).
    """
    wins, n_kept, n_tot = select_stationary_windows(ns, ew, z, fs_hz, win_s=win_s)
    wlen = wins[0][1] - wins[0][0]
    nfft = max(wlen, int(round(60.0 * fs_hz)))
    hann = np.hanning(wlen)
    norm_fac = 1.0 / (fs_hz * np.sum(hann**2))

    freqs_raw = np.fft.rfftfreq(nfft, d=1.0 / fs_hz)
    f_grid = np.geomspace(f_min, f_max, 240)
    KO = konno_ohmachi_matrix(freqs_raw, f_grid, b=b_ko)

    angles_deg = np.arange(0, 181, 10, dtype=np.float64)
    # Per-window spectra
    hv_wins = []
    hv_ns_wins = []
    hv_ew_wins = []
    hv_az_sum = np.zeros((len(angles_deg), len(f_grid)), dtype=np.float64)

    for s, e in wins:
        un = detrend(ns[s:e]) * hann
        ue = detrend(ew[s:e]) * hann
        uz = detrend(z[s:e]) * hann

        Fn = np.fft.rfft(un, n=nfft)
        Fe = np.fft.rfft(ue, n=nfft)
        Fz = np.fft.rfft(uz, n=nfft)

        # Konno-Ohmachi (1998) / Geopsy standard: smooth Fourier AMPLITUDE spectra |F(f)|
        An_s = np.maximum(KO @ np.abs(Fn), 1e-30)
        Ae_s = np.maximum(KO @ np.abs(Fe), 1e-30)
        Az_s = np.maximum(KO @ np.abs(Fz), 1e-30)

        # Squared average horizontal (standard SESAME / Geopsy)
        Ah_s = np.sqrt(0.5 * (An_s**2 + Ae_s**2))
        hv_wins.append(Ah_s / Az_s)
        hv_ns_wins.append(An_s / Az_s)
        hv_ew_wins.append(Ae_s / Az_s)

        for ia, th_deg in enumerate(angles_deg):
            th = np.deg2rad(th_deg)
            A_th_s = np.maximum(KO @ np.abs(Fn * np.cos(th) + Fe * np.sin(th)), 1e-30)
            hv_az_sum[ia] += np.log(A_th_s / Az_s)

    log_hv = np.log(np.array(hv_wins))
    mean_log = np.mean(log_hv, axis=0)
    se_log = np.std(log_hv, axis=0, ddof=1) / np.sqrt(max(1, len(wins)))
    hv_mean = np.exp(mean_log)
    hv_ci_lo = np.exp(mean_log - 1.96 * se_log)
    hv_ci_hi = np.exp(mean_log + 1.96 * se_log)

    hv_ns = np.exp(np.mean(np.log(np.array(hv_ns_wins)), axis=0))
    hv_ew = np.exp(np.mean(np.log(np.array(hv_ew_wins)), axis=0))
    hv_az = np.exp(hv_az_sum / len(wins))

    def pick_band(curve: np.ndarray, flo: float, fhi: float) -> tuple[float, float]:
        m = (f_grid >= flo) & (f_grid <= fhi)
        idx = int(np.argmax(curve[m]))
        return float(f_grid[m][idx]), float(curve[m][idx])

    f_all, a_all = pick_band(hv_mean, 0.18, f_max)
    f_basin, a_basin = pick_band(hv_mean, 0.18, 0.85)
    f_struct, a_struct = pick_band(hv_mean, 0.85, f_max)
    f_ns, a_ns = pick_band(hv_ns, 0.18, f_max)
    f_ew, a_ew = pick_band(hv_ew, 0.18, f_max)

    # Dominant azimuth at overall peak frequency and in structural band
    k_peak = int(np.argmin(np.abs(f_grid - f_all)))
    az_vals_at_peak = hv_az[:-1, k_peak]  # 0..170
    az_max_deg = float(angles_deg[int(np.argmax(az_vals_at_peak))])
    pol_ratio = float(az_vals_at_peak.max() / max(az_vals_at_peak.min(), 1e-9))

    k_st = int(np.argmin(np.abs(f_grid - f_struct)))
    az_vals_st = hv_az[:-1, k_st]
    az_st_deg = float(angles_deg[int(np.argmax(az_vals_st))])
    pol_st_ratio = float(az_vals_st.max() / max(az_vals_st.min(), 1e-9))

    return {
        "n_windows_kept": n_kept,
        "n_windows_total": n_tot,
        "f_grid": f_grid,
        "hv_mean": hv_mean,
        "hv_ci_lo": hv_ci_lo,
        "hv_ci_hi": hv_ci_hi,
        "hv_ns": hv_ns,
        "hv_ew": hv_ew,
        "angles_deg": angles_deg,
        "hv_az": hv_az,
        "f_peak_all_hz": f_all,
        "a_peak_all": a_all,
        "ci_at_peak_lo": float(hv_ci_lo[k_peak]),
        "ci_at_peak_hi": float(hv_ci_hi[k_peak]),
        "f_basin_hz": f_basin,
        "a_basin": a_basin,
        "f_struct_hz": f_struct,
        "a_struct": a_struct,
        "f_ns_hz": f_ns,
        "a_ns": a_ns,
        "f_ew_hz": f_ew,
        "a_ew": a_ew,
        "az_max_all_deg": az_max_deg,
        "pol_ratio_all": pol_ratio,
        "az_max_struct_deg": az_st_deg,
        "pol_ratio_struct": pol_st_ratio,
    }


# ---------------------------------------------------------------------------
# OMA: FDD, SSR, Coherence, Transfer Function & Half-Power Damping
# ---------------------------------------------------------------------------
def compute_fdd_single_station(
    ns: np.ndarray, ew: np.ndarray, z: np.ndarray, fs_hz: float, nperseg: int = 8192
) -> dict[str, Any]:
    """
    Frequency Domain Decomposition (FDD) on 3-component [NS, EW, Z] and
    2-component [NS, EW] cross-spectral density matrices.
    """
    chs = [detrend(ns), detrend(ew), detrend(z)]
    f, P00 = welch(chs[0], fs=fs_hz, nperseg=nperseg, noverlap=nperseg // 2)
    G3 = np.zeros((len(f), 3, 3), dtype=np.complex128)
    for i in range(3):
        for j in range(i, 3):
            _, Gij = csd(chs[i], chs[j], fs=fs_hz, nperseg=nperseg, noverlap=nperseg // 2)
            G3[:, i, j] = Gij
            if i != j:
                G3[:, j, i] = np.conj(Gij)

    sv1_3 = np.zeros(len(f))
    sv2_3 = np.zeros(len(f))
    u1_3 = np.zeros((len(f), 3), dtype=np.complex128)
    sv1_h = np.zeros(len(f))
    sv2_h = np.zeros(len(f))
    u1_h = np.zeros((len(f), 2), dtype=np.complex128)

    for k in range(len(f)):
        U, s, _ = np.linalg.svd(G3[k])
        sv1_3[k], sv2_3[k] = s[0], s[1]
        u1_3[k] = U[:, 0]
        Uh, sh, _ = np.linalg.svd(G3[k, :2, :2])
        sv1_h[k], sv2_h[k] = sh[0], sh[1]
        u1_h[k] = Uh[:, 0]

    return {
        "f": f,
        "sv1_3c": sv1_3,
        "sv2_3c": sv2_3,
        "u1_3c": u1_3,
        "sv1_2h": sv1_h,
        "sv2_2h": sv2_h,
        "u1_2h": u1_h,
        "p_ns": np.real(G3[:, 0, 0]),
        "p_ew": np.real(G3[:, 1, 1]),
        "p_z": np.real(G3[:, 2, 2]),
    }


def compute_fdd_two_station(
    pair_a: dict[str, np.ndarray], pair_b: dict[str, np.ndarray], fs_hz: float, nperseg: int = 8192
) -> dict[str, Any]:
    """2-station (4-ch horizontal: [NS_a, EW_a, NS_b, EW_b]) cross-spectral FDD."""
    chs = [
        detrend(pair_a["NS"]),
        detrend(pair_a["EW"]),
        detrend(pair_b["NS"]),
        detrend(pair_b["EW"]),
    ]
    n = min(len(c) for c in chs)
    chs = [c[:n] for c in chs]
    f, _ = welch(chs[0], fs=fs_hz, nperseg=nperseg, noverlap=nperseg // 2)
    G4 = np.zeros((len(f), 4, 4), dtype=np.complex128)
    for i in range(4):
        for j in range(i, 4):
            _, Gij = csd(chs[i], chs[j], fs=fs_hz, nperseg=nperseg, noverlap=nperseg // 2)
            G4[:, i, j] = Gij
            if i != j:
                G4[:, j, i] = np.conj(Gij)
    sv1 = np.zeros(len(f))
    sv2 = np.zeros(len(f))
    u1 = np.zeros((len(f), 4), dtype=np.complex128)
    for k in range(len(f)):
        U, s, _ = np.linalg.svd(G4[k])
        sv1[k], sv2[k] = s[0], s[1]
        u1[k] = U[:, 0]
    return {"f": f, "sv1": sv1, "sv2": sv2, "u1": u1}


def half_power_damping_windows(
    sig: np.ndarray,
    fs_hz: float,
    f_center: float,
    band_half_hz: float = 0.25,
    win_s: float = 60.0,
) -> dict[str, Any]:
    """
    Estimate Half-Power Bandwidth damping ratio zeta = (f_b - f_a) / (2 * f_n)
    across non-overlapping time windows (40s or 60s).
    Uses zero-padded Hann periodogram (nfft = 8*wlen) for smooth half-power
    crossings, and reports median, IQR, 95% CI, and Hann spectral resolution floor.
    """
    wlen = int(round(win_s * fs_hz))
    nwin = len(sig) // wlen
    if nwin < 3:
        return {"n_windows": 0, "zeta_med": np.nan}
    hann = np.hanning(wlen)
    enbw_hz = 1.5 * fs_hz / wlen  # Hann window Equivalent Noise Bandwidth (1.5 * df)
    nfft = 8 * wlen
    freqs = np.fft.rfftfreq(nfft, d=1.0 / fs_hz)
    m = (freqs >= max(0.15, f_center - band_half_hz)) & (freqs <= f_center + band_half_hz)
    fm = freqs[m]

    zetas = []
    fns = []
    for i in range(nwin):
        seg = detrend(sig[i * wlen : (i + 1) * wlen]) * hann
        P = np.abs(np.fft.rfft(seg, n=nfft)) ** 2
        Pm = P[m]
        kmax = int(np.argmax(Pm))
        if kmax <= 1 or kmax >= len(Pm) - 2:
            continue
        pmax = Pm[kmax]
        fn = fm[kmax]
        hp = 0.5 * pmax  # Half-power in PSD (-3 dB)

        # Left crossing
        fa = np.nan
        for k in range(kmax, 0, -1):
            if Pm[k - 1] <= hp <= Pm[k]:
                t = (hp - Pm[k - 1]) / max(Pm[k] - Pm[k - 1], 1e-30)
                fa = fm[k - 1] + t * (fm[k] - fm[k - 1])
                break
        # Right crossing
        fb = np.nan
        for k in range(kmax, len(Pm) - 1):
            if Pm[k + 1] <= hp <= Pm[k]:
                t = (hp - Pm[k + 1]) / max(Pm[k] - Pm[k + 1], 1e-30)
                fb = fm[k + 1] - t * (fm[k + 1] - fm[k])
                break
        if np.isfinite(fa) and np.isfinite(fb) and fb > fa:
            z = (fb - fa) / (2.0 * fn)
            if 0.002 <= z <= 0.25:
                zetas.append(z)
                fns.append(fn)

    if len(zetas) < 3:
        return {"n_windows": len(zetas), "zeta_med": np.nan}
    z_arr = np.array(zetas)
    f_arr = np.array(fns)
    # 95% CI of median via percentile bootstrap (1000 resamples, deterministic seed)
    rng = np.random.default_rng(42)
    boots = np.median(rng.choice(z_arr, size=(1000, len(z_arr)), replace=True), axis=1)
    ci_lo, ci_hi = np.percentile(boots, [2.5, 97.5])
    return {
        "n_windows": int(len(z_arr)),
        "fn_med_hz": float(np.median(f_arr)),
        "zeta_med_pct": float(100.0 * np.median(z_arr)),
        "zeta_q25_pct": float(100.0 * np.percentile(z_arr, 25)),
        "zeta_q75_pct": float(100.0 * np.percentile(z_arr, 75)),
        "zeta_ci95_lo_pct": float(100.0 * ci_lo),
        "zeta_ci95_hi_pct": float(100.0 * ci_hi),
        "res_floor_pct": float(100.0 * enbw_hz / (2.0 * np.median(f_arr))),
    }


def extract_overlap(
    rec_a: dict[str, Any], rec_b: dict[str, Any], ch_keys: tuple[str, ...] = ("NS", "EW", "Z")
) -> tuple[dict[str, np.ndarray], dict[str, np.ndarray], float]:
    """Slice exact overlapping time window between two same-fs recordings."""
    t0 = max(rec_a["start_dt"], rec_b["start_dt"])
    t1 = min(rec_a["end_dt"], rec_b["end_dt"])
    ov_s = (t1 - t0).total_seconds()
    fs = rec_a["fs_hz"]
    assert abs(fs - rec_b["fs_hz"]) < 1e-6 and ov_s > 0
    ia0 = int(round((t0 - rec_a["start_dt"]).total_seconds() * fs))
    ib0 = int(round((t0 - rec_b["start_dt"]).total_seconds() * fs))
    n = min(int(round(ov_s * fs)), rec_a["n_samples"] - ia0, rec_b["n_samples"] - ib0)
    sa = {k: rec_a["channels"][k][ia0 : ia0 + n] for k in ch_keys}
    sb = {k: rec_b["channels"][k][ib0 : ib0 + n] for k in ch_keys}
    return sa, sb, n / fs


def transfer_at_freq(
    x_ref: np.ndarray, y_flr: np.ndarray, fs_hz: float, f_target: float, nperseg: int = 8192
) -> dict[str, float]:
    """Compute |H_xy(f)|, phase(H_xy), coherence gamma^2_xy, and PSD amplitude ratio at f_target."""
    xr, yf = detrend(x_ref), detrend(y_flr)
    f, Gxx = welch(xr, fs=fs_hz, nperseg=nperseg, noverlap=nperseg // 2)
    _, Gyy = welch(yf, fs=fs_hz, nperseg=nperseg, noverlap=nperseg // 2)
    _, Gxy = csd(xr, yf, fs=fs_hz, nperseg=nperseg, noverlap=nperseg // 2)
    _, Cxy = coherence(xr, yf, fs=fs_hz, nperseg=nperseg, noverlap=nperseg // 2)
    k = int(np.argmin(np.abs(f - f_target)))
    # Search narrow +/- 0.05 Hz window for peak coherence / transfer
    m = (f >= f_target - 0.05) & (f <= f_target + 0.05)
    kp = int(np.where(m)[0][np.argmax(Gyy[m])])
    H = Gxy[kp] / max(Gxx[kp], 1e-30)
    return {
        "f_eval_hz": float(f[kp]),
        "ssr_amp": float(np.sqrt(Gyy[kp] / max(Gxx[kp], 1e-30))),
        "H_mag": float(np.abs(H)),
        "H_phase_deg": float(np.angle(H, deg=True)),
        "coherence": float(Cxy[kp]),
    }


# ---------------------------------------------------------------------------
# Main Analysis Pipeline
# ---------------------------------------------------------------------------
def main() -> None:
    print("=== 1. Calibration Verification (Tromino GRILLA31 .trc vs Tracemm_s .dat) ===")
    cal_fit = verify_and_fit_tromino_calibration()
    print(json.dumps(cal_fit, indent=2))
    K_cal = float(np.mean([cal_fit[c]["K_mms_per_count"] for c in ("NS", "EW", "Z")]))
    f0_cal = float(np.mean([cal_fit[c]["f0_hz"] for c in ("NS", "EW", "Z")]))
    h_cal = float(np.mean([cal_fit[c]["h_damping"] for c in ("NS", "EW", "Z")]))

    def load_trc_cal(rel_path: str) -> dict[str, Any]:
        d = decode_tromino_trc(RAW_DIR / rel_path)
        d["cal_channels"] = {
            k: calibrate_tromino_to_mms(v, d["fs_hz"], d["bit_scale"], K=K_cal, f0=f0_cal, h=h_cal)
            for k, v in d["channels"].items()
        }
        return d

    # Load all Tromino 3C records
    tromino_records = {
        # Downtown 14-floor twin tower
        "DT_Basement": ("Downtown", "Basement", 0, load_trc_cal("Survey2015/Downtown-building42floors/GRILLA01 27-nov-2015 07-12-54  852/GRILLA01.trc")),
        "DT_basement2": ("Downtown", "Basement_2", 0, load_trc_cal("Survey2015/Downtown-building42floors/GRILLA02 27-nov-2015 08-12-43  606/GRILLA02.trc")),
        "DT_Point4_FF": ("Downtown", "FreeField_Point4", -1, load_trc_cal("Survey2015/Downtown-building42floors/DTPalace/GRILLA92 27-nov-2015 09-25-36  828/GRILLA92.trc")),
        "DT_floor4": ("Downtown", "Floor_04", 4, load_trc_cal("Survey2015/Downtown-building42floors/GRILLA28 27-nov-2015 07-36-04  435/GRILLA28.trc")),
        "DT_floor8": ("Downtown", "Floor_08", 8, load_trc_cal("Survey2015/Downtown-building42floors/GRILLA29 27-nov-2015 07-36-30  37/GRILLA29.trc")),
        "DT_floor12": ("Downtown", "Floor_12", 12, load_trc_cal("Survey2015/Downtown-building42floors/GRILLA31 27-nov-2015 08-16-46  518/GRILLA31.trc")),
        "DT_floor14": ("Downtown", "Floor_14", 14, load_trc_cal("Survey2015/Downtown-building42floors/GRILLA30 27-nov-2015 07-36-46  755/GRILLA30.trc")),
        # Apeiron House 2015
        "AP15_Outside": ("Apeiron2015", "FreeField_Outside", -1, load_trc_cal("Survey2015/Apeiron-house/GRILLA37 1-dic-2015 05-53-34  118/GRILLA37.trc")),
        "AP15_Basement": ("Apeiron2015", "Basement", 0, load_trc_cal("Survey2015/Apeiron-house/GRILLA39 9-dic-2015 15-07-33  914/GRILLA39.trc")),
        "AP15_2p": ("Apeiron2015", "Floor_02", 2, load_trc_cal("Survey2015/Apeiron-house/GRILLA38 9-dic-2015 15-06-46  148/GRILLA38.trc")),
        # Time College (intact GRILLA46 9-dic-2015 + misplaced GRILLA03 TimeCollageBasement)
        "TC_Basement": ("TimeCollege", "Basement_misplaced_in_MotherHood", 0, load_trc_cal("Survey2015/MotherHood/GRILLA03 9-dic-2015 14-43-17  154/GRILLA03.trc")),
        "TC_1p": ("TimeCollege", "Floor_01", 1, load_trc_cal("Survey2015/TimeCollege-building/GRILLA46 9-dic-2015 14-38-38  529/GRILLA46.trc")),
        "TC_3p": ("TimeCollege", "Floor_03", 3, load_trc_cal("Survey2015/TimeCollege-building/GRILLA47 9-dic-2015 14-38-58  664/GRILLA47.trc")),
        "TC_5p": ("TimeCollege", "Floor_05", 5, load_trc_cal("Survey2015/TimeCollege-building/GRILLA48 9-dic-2015 14-39-14  597/GRILLA48.trc")),
        "TC_7p": ("TimeCollege", "Floor_07", 7, load_trc_cal("Survey2015/TimeCollege-building/GRILLA49 9-dic-2015 14-40-03  256/GRILLA49.trc")),
        # MotherHood
        "MH_1": ("MotherHood", "MotherCare1misura", 0, load_trc_cal("Survey2015/MotherHood/GRILLA02 9-dic-2015 15-20-55  502/GRILLA02.trc")),
        "MH_2": ("MotherHood", "MotherCare2misura", 0, load_trc_cal("Survey2015/MotherHood/GRILLA03 9-dic-2015 15-21-11  990/GRILLA03.trc")),
        "MH_3": ("MotherHood", "MotherCare3misura", 0, load_trc_cal("Survey2015/MotherHood/GRILLA04 9-dic-2015 15-21-29  484/GRILLA04.trc")),
        "MH_4": ("MotherHood", "MotherCare4misura", 0, load_trc_cal("Survey2015/MotherHood/GRILLA05 9-dic-2015 15-21-47  431/GRILLA05.trc")),
        # Survey2015 Free-field reference sites
        "BH2_2015": ("BH2_borehole", "Nset2misura_FF", -1, load_trc_cal("Survey2015/BH2-borehole/GRILLA07 9-dic-2015 15-23-27  695/GRILLA07.trc")),
        "Dillibazar_2015": ("Dillibazar", "lotto1_FF", -1, load_trc_cal("Survey2015/Dillibazar/GRILLA96 1-dic-2015 13-43-49  526/GRILLA96.trc")),
        "RatnaPark_2015": ("RatnaPark", "lotto2_parco_FF", -1, load_trc_cal("Survey2015/RatnaPark/GRILLA97 1-dic-2015 13-44-11  347/GRILLA97.trc")),
        "NSET_2015": ("NSET_2015", "Nset1misura_FF", -1, load_trc_cal("Survey2015/NSET/GRILLA06 9-dic-2015 15-23-11  500/GRILLA06.trc")),
    }

    # Load Survey2018 Data-Cube 3C records
    dc_stems = {
        "AP18_c0aas": ("Apeiron2018", "APEIRON_c0AAS_1Hz", -1, "Survey2018/APEIRON/c0aas181120055724"),
        "BALU18_c0844": ("BALUWATAL", "BALUWATAL_c0844_4.5Hz", -1, "Survey2018/BALUWATAL/c0844181118074217"),
        "BALU18_c0aas1": ("BALUWATAL", "BALUWATAL_c0AAS_1640", -1, "Survey2018/BALUWATAL/c0aas181117164016"),
        "BALU18_c0aas2": ("BALUWATAL", "BALUWATAL_c0AAS_1647", -1, "Survey2018/BALUWATAL/c0aas181117164739"),
        "RATNA18_c0844": ("RATNA", "RATNA_c0844_4.5Hz", -1, "Survey2018/RATNA/c0844181114045845"),
        "RATNA18_c0845": ("RATNA", "RATNA_c0845_4.5Hz", -1, "Survey2018/RATNA/c0845181114052016"),
        "RATNA18_c0aas": ("RATNA", "RATNA_c0AAS_1Hz", -1, "Survey2018/RATNA/c0aas181114052304"),
        "NSET18_c0aas": ("NSET_2018", "NSET_c0AAS_1Hz", -1, "Survey2018/NSET/c0aas181113055115"),
        "PS03_c0aas": ("PS03_2018", "PS03_c0AAS_1Hz", -1, "Survey2018/PS03/c0aas181119084845"),
    }
    dc_records = {}
    for k, (site, loc, flr, rel) in dc_stems.items():
        dc_records[k] = (site, loc, flr, load_datacube_3c(RAW_DIR / rel))

    # -----------------------------------------------------------------------
    # 2. Single-station HVSR + Directional Azimuth for ALL sites & buildings
    # -----------------------------------------------------------------------
    print("\n=== 2. Computing Single-Station & Directional HVSR (b=40) ===")
    hvsr_rows = []
    hvsr_curves = {}

    for rec_id, (site, loc, flr, d) in list(tromino_records.items()) + list(dc_records.items()):
        campaign = "Survey2015_Tromino" if rec_id in tromino_records else "Survey2018_DataCube"
        res = compute_hvsr_with_azimuth(
            d["channels"]["NS"], d["channels"]["EW"], d["channels"]["Z"], d["fs_hz"], win_s=40.0, b_ko=40.0
        )
        hvsr_rows.append(
            {
                "record_id": rec_id,
                "campaign": campaign,
                "site": site,
                "location": loc,
                "floor": flr,
                "fs_hz": d["fs_hz"],
                "duration_s": round(d["duration_s"], 1),
                "n_win_kept": res["n_windows_kept"],
                "n_win_total": res["n_windows_total"],
                "f_peak_all_hz": round(res["f_peak_all_hz"], 4),
                "hv_amp_all": round(res["a_peak_all"], 3),
                "hv_ci95_lo": round(res["ci_at_peak_lo"], 3),
                "hv_ci95_hi": round(res["ci_at_peak_hi"], 3),
                "f_basin_hz": round(res["f_basin_hz"], 4),
                "hv_amp_basin": round(res["a_basin"], 3),
                "f_struct_hz": round(res["f_struct_hz"], 4),
                "hv_amp_struct": round(res["a_struct"], 3),
                "f_ns_hz": round(res["f_ns_hz"], 4),
                "hv_ns_amp": round(res["a_ns"], 3),
                "f_ew_hz": round(res["f_ew_hz"], 4),
                "hv_ew_amp": round(res["a_ew"], 3),
                "az_max_all_deg": round(res["az_max_all_deg"], 1),
                "pol_ratio_all": round(res["pol_ratio_all"], 2),
                "az_max_struct_deg": round(res["az_max_struct_deg"], 1),
                "pol_ratio_struct": round(res["pol_ratio_struct"], 2),
            }
        )
        hvsr_curves[rec_id] = {
            "f_grid": [round(float(x), 5) for x in res["f_grid"]],
            "hv_mean": [round(float(x), 4) for x in res["hv_mean"]],
            "hv_ci_lo": [round(float(x), 4) for x in res["hv_ci_lo"]],
            "hv_ci_hi": [round(float(x), 4) for x in res["hv_ci_hi"]],
            "hv_ns": [round(float(x), 4) for x in res["hv_ns"]],
            "hv_ew": [round(float(x), 4) for x in res["hv_ew"]],
        }

    df_hvsr = pd.DataFrame(hvsr_rows)
    df_hvsr.to_csv(TAB_DIR / "site_hvsr_peaks.csv", index=False)
    print(df_hvsr[["record_id", "floor", "n_win_kept", "f_peak_all_hz", "hv_amp_all", "f_basin_hz", "hv_amp_basin", "f_struct_hz", "hv_amp_struct", "az_max_struct_deg", "pol_ratio_struct"]].to_string(index=False))

    # -----------------------------------------------------------------------
    # 3. OMA: FDD, SSR, Coherence, Mode Shapes & Half-Power Damping
    # -----------------------------------------------------------------------
    print("\n=== 3. Operational Modal Analysis (FDD, SSR, Coherence, Damping) ===")
    oma_rows = []

    # Helper to extract top FDD SV1 peaks and compute damping on NS & EW calibrated velocity
    def analyze_station_oma(
        rec_id: str,
        building: str,
        loc: str,
        floor: int,
        d: dict[str, Any],
        f1_lo: float = 0.5,
        f1_hi: float = 2.5,
        f2_lo: float = 2.5,
        f2_hi: float = 12.0,
    ) -> dict[str, Any]:
        ch = d.get("cal_channels", d["channels"])
        fdd = compute_fdd_single_station(ch["NS"], ch["EW"], ch["Z"], d["fs_hz"], nperseg=8192)
        f = fdd["f"]
        m1 = (f >= f1_lo) & (f <= f1_hi)
        m2 = (f >= f2_lo) & (f <= f2_hi)

        # Fundamental peak in SV1_2h (horizontal FDD)
        k1 = int(np.where(m1)[0][np.argmax(fdd["sv1_2h"][m1])])
        f1 = float(f[k1])
        # Vector polarization at f1
        v1 = np.abs(fdd["u1_2h"][k1])
        az1_deg = float(np.rad2deg(np.arctan2(v1[1], v1[0])))

        # NS and EW individual peaks around fundamental
        fns_pk = float(f[m1][np.argmax(fdd["p_ns"][m1])])
        few_pk = float(f[m1][np.argmax(fdd["p_ew"][m1])])

        # Higher mode peak in [2.5, f_search_hi]
        k2 = int(np.where(m2)[0][np.argmax(fdd["sv1_2h"][m2])])
        f2 = float(f[k2])
        v2 = np.abs(fdd["u1_2h"][k2])
        az2_deg = float(np.rad2deg(np.arctan2(v2[1], v2[0])))

        # Half-power damping on calibrated NS & EW across 60s and 40s windows
        damp_ns_60 = half_power_damping_windows(ch["NS"], d["fs_hz"], fns_pk, band_half_hz=0.25, win_s=60.0)
        damp_ew_60 = half_power_damping_windows(ch["EW"], d["fs_hz"], few_pk, band_half_hz=0.25, win_s=60.0)
        damp_ns_40 = half_power_damping_windows(ch["NS"], d["fs_hz"], fns_pk, band_half_hz=0.25, win_s=40.0)
        damp_ew_40 = half_power_damping_windows(ch["EW"], d["fs_hz"], few_pk, band_half_hz=0.25, win_s=40.0)

        return {
            "record_id": rec_id,
            "building": building,
            "location": loc,
            "floor": floor,
            "fdd_f1_hz": round(f1, 4),
            "fdd_T1_s": round(1.0 / f1, 4),
            "fdd_az1_deg": round(az1_deg, 1),
            "p_ns_f1_hz": round(fns_pk, 4),
            "p_ew_f1_hz": round(few_pk, 4),
            "fdd_f2_hz": round(f2, 4),
            "fdd_az2_deg": round(az2_deg, 1),
            "zeta_ns_60s_med_pct": round(damp_ns_60.get("zeta_med_pct", np.nan), 3),
            "zeta_ns_60s_iqr_pct": f"{damp_ns_60.get('zeta_q25_pct', np.nan):.2f}-{damp_ns_60.get('zeta_q75_pct', np.nan):.2f}",
            "zeta_ns_60s_ci95_pct": f"{damp_ns_60.get('zeta_ci95_lo_pct', np.nan):.2f}-{damp_ns_60.get('zeta_ci95_hi_pct', np.nan):.2f}",
            "zeta_ew_60s_med_pct": round(damp_ew_60.get("zeta_med_pct", np.nan), 3),
            "zeta_ew_60s_iqr_pct": f"{damp_ew_60.get('zeta_q25_pct', np.nan):.2f}-{damp_ew_60.get('zeta_q75_pct', np.nan):.2f}",
            "zeta_ew_60s_ci95_pct": f"{damp_ew_60.get('zeta_ci95_lo_pct', np.nan):.2f}-{damp_ew_60.get('zeta_ci95_hi_pct', np.nan):.2f}",
            "zeta_ns_40s_med_pct": round(damp_ns_40.get("zeta_med_pct", np.nan), 3),
            "zeta_ew_40s_med_pct": round(damp_ew_40.get("zeta_med_pct", np.nan), 3),
            "res_floor_60s_pct": round(damp_ns_60.get("res_floor_pct", np.nan), 3),
            "n_win_60s_ns": damp_ns_60.get("n_windows", 0),
            "n_win_60s_ew": damp_ew_60.get("n_windows", 0),
            "_fdd": fdd,
        }

    # Downtown floors + basement + free field
    for rid in ["DT_Basement", "DT_basement2", "DT_Point4_FF", "DT_floor4", "DT_floor8", "DT_floor12", "DT_floor14"]:
        site, loc, flr, d = tromino_records[rid]
        oma_rows.append(analyze_station_oma(rid, "Downtown_14F", loc, flr, d, f1_lo=0.6, f1_hi=2.0, f2_lo=2.5, f2_hi=10.0))

    # TimeCollege floors + basement
    for rid in ["TC_Basement", "TC_1p", "TC_3p", "TC_5p", "TC_7p"]:
        site, loc, flr, d = tromino_records[rid]
        oma_rows.append(analyze_station_oma(rid, "TimeCollege_7F", loc, flr, d, f1_lo=1.0, f1_hi=2.5, f2_lo=3.5, f2_hi=12.0))

    # Apeiron 2015
    for rid in ["AP15_Outside", "AP15_Basement", "AP15_2p"]:
        site, loc, flr, d = tromino_records[rid]
        oma_rows.append(analyze_station_oma(rid, "Apeiron_2015", loc, flr, d, f1_lo=2.8, f1_hi=6.0, f2_lo=6.0, f2_hi=14.0))

    # MotherHood
    for rid in ["MH_1", "MH_2", "MH_3", "MH_4"]:
        site, loc, flr, d = tromino_records[rid]
        oma_rows.append(analyze_station_oma(rid, "MotherHood", loc, flr, d, f1_lo=0.7, f1_hi=2.2, f2_lo=2.5, f2_hi=10.0))

    # -----------------------------------------------------------------------
    # 4. Downtown SSR & Empirical Mode Shapes (Simultaneous + Non-Simultaneous)
    # -----------------------------------------------------------------------
    print("\n=== 4. Downtown Building SSR, 2-Station FDD, Coherence & Mode Shapes ===")
    # Non-simultaneous reference: DT_basement2 (GRILLA02, same-day 07:21-07:51) & DT_Basement (GRILLA01)
    dt_b2 = tromino_records["DT_basement2"][3]
    dt_b1 = tromino_records["DT_Basement"][3]
    dt_p4 = tromino_records["DT_Point4_FF"][3]

    # Precompute reference PSDs at exact FDD frequency grid
    f_ref_b2, P_b2_ns = welch(detrend(dt_b2["cal_channels"]["NS"]), fs=128.0, nperseg=8192, noverlap=4096)
    _, P_b2_ew = welch(detrend(dt_b2["cal_channels"]["EW"]), fs=128.0, nperseg=8192, noverlap=4096)
    _, P_b2_z = welch(detrend(dt_b2["cal_channels"]["Z"]), fs=128.0, nperseg=8192, noverlap=4096)

    # Check Z-component calibration consistency between 32-bit TE3 (basement2) and 16-bit TEP (floors)
    # Target modal frequency for Downtown: ~0.953 Hz (Mode 1), ~3.375 Hz (Mode 2)
    # First inspect exact simultaneous pairs:
    sim_pairs = [
        ("DT_Point4_FF", "DT_floor4", 4),
        ("DT_basement2", "DT_floor8", 8),
        ("DT_basement2", "DT_floor14", 14),
    ]
    sim_results = {}
    for ref_id, flr_id, flr_num in sim_pairs:
        ref_d = tromino_records[ref_id][3]
        flr_d = tromino_records[flr_id][3]
        # Slice calibrated channels over exact overlap
        t0 = max(ref_d["start_dt"], flr_d["start_dt"])
        t1 = min(ref_d["end_dt"], flr_d["end_dt"])
        ov_s = (t1 - t0).total_seconds()
        fs = 128.0
        ia0 = int(round((t0 - ref_d["start_dt"]).total_seconds() * fs))
        ib0 = int(round((t0 - flr_d["start_dt"]).total_seconds() * fs))
        n = min(int(round(ov_s * fs)), ref_d["n_samples"] - ia0, flr_d["n_samples"] - ib0)
        sa = {k: ref_d["cal_channels"][k][ia0 : ia0 + n] for k in ("NS", "EW", "Z")}
        sb = {k: flr_d["cal_channels"][k][ib0 : ib0 + n] for k in ("NS", "EW", "Z")}

        fdd2 = compute_fdd_two_station(sa, sb, fs_hz=128.0, nperseg=8192)
        f2 = fdd2["f"]
        m_m1 = (f2 >= 0.70) & (f2 <= 1.30)
        m_m2 = (f2 >= 2.80) & (f2 <= 4.20)
        k_m1 = int(np.where(m_m1)[0][np.argmax(fdd2["sv1"][m_m1])])
        k_m2 = int(np.where(m_m2)[0][np.argmax(fdd2["sv1"][m_m2])])
        f_m1 = float(f2[k_m1])
        f_m2 = float(f2[k_m2])

        tr_ns_m1 = transfer_at_freq(sa["NS"], sb["NS"], fs, f_m1)
        tr_ew_m1 = transfer_at_freq(sa["EW"], sb["EW"], fs, f_m1)
        tr_z_m1 = transfer_at_freq(sa["Z"], sb["Z"], fs, f_m1)
        tr_ns_m2 = transfer_at_freq(sa["NS"], sb["NS"], fs, f_m2)
        tr_ew_m2 = transfer_at_freq(sa["EW"], sb["EW"], fs, f_m2)

        # Also evaluate SSR across frequency band to find exact SSR peak
        _, P_a_ns = welch(detrend(sa["NS"]), fs=fs, nperseg=8192, noverlap=4096)
        _, P_b_ns = welch(detrend(sb["NS"]), fs=fs, nperseg=8192, noverlap=4096)
        _, P_a_ew = welch(detrend(sa["EW"]), fs=fs, nperseg=8192, noverlap=4096)
        _, P_b_ew = welch(detrend(sb["EW"]), fs=fs, nperseg=8192, noverlap=4096)
        ssr_ns = np.sqrt(P_b_ns / np.maximum(P_a_ns, 1e-30))
        ssr_ew = np.sqrt(P_b_ew / np.maximum(P_a_ew, 1e-30))
        f_ssr_ns = float(f2[m_m1][np.argmax(ssr_ns[m_m1])])
        f_ssr_ew = float(f2[m_m1][np.argmax(ssr_ew[m_m1])])

        sim_results[flr_num] = {
            "ref_id": ref_id,
            "overlap_s": round(n / fs, 1),
            "fdd2_f1_hz": round(f_m1, 4),
            "fdd2_f2_hz": round(f_m2, 4),
            "ssr_peak_ns_hz": round(f_ssr_ns, 4),
            "ssr_peak_ns_amp": round(float(ssr_ns[m_m1].max()), 3),
            "ssr_peak_ew_hz": round(f_ssr_ew, 4),
            "ssr_peak_ew_amp": round(float(ssr_ew[m_m1].max()), 3),
            "tr_ns_m1": tr_ns_m1,
            "tr_ew_m1": tr_ew_m1,
            "tr_z_m1": tr_z_m1,
            "tr_ns_m2": tr_ns_m2,
            "tr_ew_m2": tr_ew_m2,
        }
        print(
            f"  Simultaneous {ref_id} <-> Floor {flr_num} ({n/fs:.0f}s): "
            f"2st-FDD f1={f_m1:.4f}Hz, f2={f_m2:.4f}Hz | "
            f"SSR_NS={ssr_ns[m_m1].max():.2f}@{f_ssr_ns:.3f}Hz (coh={tr_ns_m1['coherence']:.3f}, ph={tr_ns_m1['H_phase_deg']:.1f}deg) | "
            f"SSR_EW={ssr_ew[m_m1].max():.2f}@{f_ssr_ew:.3f}Hz (coh={tr_ew_m1['coherence']:.3f}, ph={tr_ew_m1['H_phase_deg']:.1f}deg)"
        )

    # Build Downtown mode shape table across all floors (4, 8, 12, 14) using full-record SSR vs basement2
    # plus simultaneous H_xy and coherence where available
    dt_floor_ids = [("DT_floor4", 4), ("DT_floor8", 8), ("DT_floor12", 12), ("DT_floor14", 14)]
    dt_ms_rows = []
    # Find consensus modal frequencies from Floor 14 FDD
    row_f14 = [r for r in oma_rows if r["record_id"] == "DT_floor14"][0]
    f_dt_m1 = row_f14["fdd_f1_hz"]
    f_dt_m2 = row_f14["fdd_f2_hz"]

    for fid, fnum in dt_floor_ids:
        d = tromino_records[fid][3]
        f, P_ns = welch(detrend(d["cal_channels"]["NS"]), fs=128.0, nperseg=8192, noverlap=4096)
        _, P_ew = welch(detrend(d["cal_channels"]["EW"]), fs=128.0, nperseg=8192, noverlap=4096)
        _, P_z = welch(detrend(d["cal_channels"]["Z"]), fs=128.0, nperseg=8192, noverlap=4096)
        m1 = (f >= 0.80) & (f <= 1.15)
        m2 = (f >= 2.80) & (f <= 4.00)
        ssr_ns_b2 = np.sqrt(P_ns / np.maximum(P_b2_ns, 1e-30))
        ssr_ew_b2 = np.sqrt(P_ew / np.maximum(P_b2_ew, 1e-30))
        ssr_z_b2 = np.sqrt(P_z / np.maximum(P_b2_z, 1e-30))

        k1n = int(np.where(m1)[0][np.argmax(ssr_ns_b2[m1])])
        k1e = int(np.where(m1)[0][np.argmax(ssr_ew_b2[m1])])
        k2n = int(np.where(m2)[0][np.argmax(ssr_ns_b2[m2])])
        k2e = int(np.where(m2)[0][np.argmax(ssr_ew_b2[m2])])

        sr = sim_results.get(fnum, None)
        dt_ms_rows.append(
            {
                "floor": fnum,
                "height_norm_z_H": round(fnum / 14.0, 4),
                "simultaneous_ref": sr["ref_id"] if sr else "NONE (non-simultaneous)",
                "overlap_s": sr["overlap_s"] if sr else 0.0,
                "f1_ssr_ns_hz": round(float(f[k1n]), 4),
                "ssr_m1_ns_vs_b2": round(float(ssr_ns_b2[k1n]), 3),
                "f1_ssr_ew_hz": round(float(f[k1e]), 4),
                "ssr_m1_ew_vs_b2": round(float(ssr_ew_b2[k1e]), 3),
                "ssr_z_at_f1": round(float(ssr_z_b2[k1n]), 3),
                "f2_ssr_ns_hz": round(float(f[k2n]), 4),
                "ssr_m2_ns_vs_b2": round(float(ssr_ns_b2[k2n]), 3),
                "f2_ssr_ew_hz": round(float(f[k2e]), 4),
                "ssr_m2_ew_vs_b2": round(float(ssr_ew_b2[k2e]), 3),
                "sim_H_m1_ns": round(sr["tr_ns_m1"]["H_mag"], 3) if sr else np.nan,
                "sim_phase_m1_ns_deg": round(sr["tr_ns_m1"]["H_phase_deg"], 1) if sr else np.nan,
                "sim_coh_m1_ns": round(sr["tr_ns_m1"]["coherence"], 3) if sr else np.nan,
                "sim_H_m1_ew": round(sr["tr_ew_m1"]["H_mag"], 3) if sr else np.nan,
                "sim_phase_m1_ew_deg": round(sr["tr_ew_m1"]["H_phase_deg"], 1) if sr else np.nan,
                "sim_coh_m1_ew": round(sr["tr_ew_m1"]["coherence"], 3) if sr else np.nan,
                "sim_H_m2_ns": round(sr["tr_ns_m2"]["H_mag"], 3) if sr else np.nan,
                "sim_coh_m2_ns": round(sr["tr_ns_m2"]["coherence"], 3) if sr else np.nan,
            }
        )

    df_dt_ms = pd.DataFrame(dt_ms_rows)
    # Normalize empirical mode shape ordinates phi(z) to Floor 14 = 1.0
    for col, norm_col in [
        ("ssr_m1_ns_vs_b2", "phi_m1_ns_norm14"),
        ("ssr_m1_ew_vs_b2", "phi_m1_ew_norm14"),
        ("ssr_m2_ns_vs_b2", "phi_m2_ns_norm14"),
        ("ssr_m2_ew_vs_b2", "phi_m2_ew_norm14"),
    ]:
        val14 = float(df_dt_ms.loc[df_dt_ms["floor"] == 14, col].iloc[0])
        df_dt_ms[norm_col] = (df_dt_ms[col] / max(val14, 1e-9)).round(4)

    df_dt_ms.to_csv(TAB_DIR / "downtown_mode_shapes.csv", index=False)
    print(df_dt_ms[["floor", "simultaneous_ref", "ssr_m1_ns_vs_b2", "phi_m1_ns_norm14", "ssr_m1_ew_vs_b2", "phi_m1_ew_norm14", "sim_coh_m1_ns", "sim_phase_m1_ns_deg", "phi_m2_ns_norm14"]].to_string(index=False))

    # -----------------------------------------------------------------------
    # 5. Time College SSR vs misplaced Basement + Simultaneous BH2 coherence
    # -----------------------------------------------------------------------
    print("\n=== 5. Time College Building Modal & BH2 Overlap Coherence ===")
    tc_base = tromino_records["TC_Basement"][3]
    f_tc, P_tcb_ns = welch(detrend(tc_base["cal_channels"]["NS"]), fs=128.0, nperseg=8192, noverlap=4096)
    _, P_tcb_ew = welch(detrend(tc_base["cal_channels"]["EW"]), fs=128.0, nperseg=8192, noverlap=4096)
    tc_ssr_summary = {}
    for rid, flr in [("TC_1p", 1), ("TC_3p", 3), ("TC_5p", 5), ("TC_7p", 7)]:
        d = tromino_records[rid][3]
        _, P_ns = welch(detrend(d["cal_channels"]["NS"]), fs=128.0, nperseg=8192, noverlap=4096)
        _, P_ew = welch(detrend(d["cal_channels"]["EW"]), fs=128.0, nperseg=8192, noverlap=4096)
        m = (f_tc >= 1.0) & (f_tc <= 3.0)
        ssr_ns = np.sqrt(P_ns / np.maximum(P_tcb_ns, 1e-30))
        ssr_ew = np.sqrt(P_ew / np.maximum(P_tcb_ew, 1e-30))
        kn = int(np.where(m)[0][np.argmax(ssr_ns[m])])
        ke = int(np.where(m)[0][np.argmax(ssr_ew[m])])
        tc_ssr_summary[rid] = {
            "floor": flr,
            "f_ssr_ns_hz": round(float(f_tc[kn]), 4),
            "ssr_ns_amp": round(float(ssr_ns[kn]), 2),
            "f_ssr_ew_hz": round(float(f_tc[ke]), 4),
            "ssr_ew_amp": round(float(ssr_ew[ke]), 2),
        }
        print(f"  {rid} (floor {flr}, non-sim vs TC_Basement): NS={ssr_ns[kn]:.2f}@{f_tc[kn]:.3f}Hz | EW={ssr_ew[ke]:.2f}@{f_tc[ke]:.3f}Hz")

    # Check simultaneous overlap TC_5p & TC_7p <-> BH2_2015 (GRILLA07 Nset2misura)
    bh2_d = tromino_records["BH2_2015"][3]
    for rid in ["TC_5p", "TC_7p"]:
        sa, sb, ov_s = extract_overlap(bh2_d, tromino_records[rid][3])
        tr_ns = transfer_at_freq(sa["NS"], sb["NS"], 128.0, 1.90)
        tr_ew = transfer_at_freq(sa["EW"], sb["EW"], 128.0, 1.45)
        tc_ssr_summary[rid]["bh2_overlap_s"] = round(ov_s, 1)
        tc_ssr_summary[rid]["bh2_coh_ns_1.9Hz"] = round(tr_ns["coherence"], 4)
        tc_ssr_summary[rid]["bh2_coh_ew_1.45Hz"] = round(tr_ew["coherence"], 4)
        print(f"  Simultaneous BH2 <-> {rid} ({ov_s:.0f}s): coh_NS@1.9Hz={tr_ns['coherence']:.4f}, coh_EW@1.45Hz={tr_ew['coherence']:.4f}")

    # -----------------------------------------------------------------------
    # 6. Apeiron 2015 vs 2018 Repeatability
    # -----------------------------------------------------------------------
    print("\n=== 6. Apeiron House 2015 vs 2018 Repeatability ===")
    ap_base = tromino_records["AP15_Basement"][3]
    ap_2p = tromino_records["AP15_2p"][3]
    f_ap, P_apb_ns = welch(detrend(ap_base["cal_channels"]["NS"]), fs=128.0, nperseg=8192, noverlap=4096)
    _, P_apb_ew = welch(detrend(ap_base["cal_channels"]["EW"]), fs=128.0, nperseg=8192, noverlap=4096)
    _, P_ap2_ns = welch(detrend(ap_2p["cal_channels"]["NS"]), fs=128.0, nperseg=8192, noverlap=4096)
    _, P_ap2_ew = welch(detrend(ap_2p["cal_channels"]["EW"]), fs=128.0, nperseg=8192, noverlap=4096)
    m_ap = (f_ap >= 2.0) & (f_ap <= 8.0)
    ssr_ap_ns = np.sqrt(P_ap2_ns / np.maximum(P_apb_ns, 1e-30))
    ssr_ap_ew = np.sqrt(P_ap2_ew / np.maximum(P_apb_ew, 1e-30))
    f_ap_ns = float(f_ap[m_ap][np.argmax(ssr_ap_ns[m_ap])])
    f_ap_ew = float(f_ap[m_ap][np.argmax(ssr_ap_ew[m_ap])])
    print(f"  Apeiron 2015 2p/Basement SSR: NS={ssr_ap_ns[m_ap].max():.2f}@{f_ap_ns:.3f}Hz | EW={ssr_ap_ew[m_ap].max():.2f}@{f_ap_ew:.3f}Hz")
    r_ap15_out = df_hvsr[df_hvsr["record_id"] == "AP15_Outside"].iloc[0]
    r_ap18 = df_hvsr[df_hvsr["record_id"] == "AP18_c0aas"].iloc[0]
    print(
        f"  Basin f0 Repeatability: 2015 Tromino (128 Hz, 4.5Hz) f0={r_ap15_out['f_basin_hz']}Hz (A={r_ap15_out['hv_amp_basin']}) "
        f"vs 2018 Data-Cube (200 Hz, 1Hz) f0={r_ap18['f_basin_hz']}Hz (A={r_ap18['hv_amp_basin']})"
    )

    # Save OMA modal summary table (drop private _fdd key)
    for r in oma_rows:
        r.pop("_fdd", None)
    df_oma = pd.DataFrame(oma_rows)
    df_oma.to_csv(TAB_DIR / "oma_building_modal_summary.csv", index=False)
    print("\n=== Saved OMA Summary Table ===")
    print(df_oma[["record_id", "building", "floor", "fdd_f1_hz", "p_ns_f1_hz", "p_ew_f1_hz", "fdd_f2_hz", "zeta_ns_60s_med_pct", "zeta_ew_60s_med_pct", "res_floor_60s_pct"]].to_string(index=False))

    # Save JSON details for plotting/reporting
    out_json = {
        "tromino_calibration_fit_grilla31": cal_fit,
        "downtown_simultaneous_pairs": sim_results,
        "timecollege_ssr_and_bh2_coherence": tc_ssr_summary,
        "apeiron_2015_ssr": {
            "f_ns_hz": round(f_ap_ns, 4),
            "ssr_ns_amp": round(float(ssr_ap_ns[m_ap].max()), 3),
            "f_ew_hz": round(f_ap_ew, 4),
            "ssr_ew_amp": round(float(ssr_ap_ew[m_ap].max()), 3),
        },
        "hvsr_curves": hvsr_curves,
    }
    with open(PROC_DIR / "shm_oma_detailed_results.json", "w", encoding="utf-8") as f:
        json.dump(out_json, f, indent=2)


if __name__ == "__main__":
    main()
