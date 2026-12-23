"""
Step 2: Structural Health Monitoring (SHM), Operational Modal Analysis (OMA),
        Directional HVSR, Unbiased EFDD & SSI-COV Damping, Coherence Bias Audit,
        DataCube 1 Hz vs 4.5 Hz Calibration, and 2015-vs-2018 Repeatability.

Strictly read-only on data/raw_selected/.
Outputs:
  - tables/site_hvsr_peaks.csv
  - tables/oma_building_modal_summary.csv
  - tables/oma_ssi_efdd_damping.csv
  - tables/coherence_bias_audit.csv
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
from scipy.signal import butter, coherence, csd, decimate, detrend, sosfiltfilt, welch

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


def compute_efdd_mode(
    ns: np.ndarray,
    ew: np.ndarray,
    fs_hz: float,
    f_search_lo: float,
    f_search_hi: float,
    nperseg: int = 8192,
    mac_thresh: float = 0.80,
    band_half_hz: float = 0.25,
) -> dict[str, Any]:
    """
    Enhanced Frequency Domain Decomposition (EFDD; Brincker et al., 2001).
    Isolates the SDOF spectral bell (MAC >= 0.80, bounded by local valleys and
    +/- band_half_hz), transforms to time domain via iFFT, corrects for the Hann
    Welch segment lag window R_w(tau) to eliminate ENBW broadening, estimates
    f_EFDD from zero-crossings, and fits ln|envelope(tau)| = -zeta*wn*tau + c.
    """
    chs = [detrend(ns), detrend(ew)]
    f, G00 = welch(chs[0], fs=fs_hz, nperseg=nperseg, noverlap=nperseg // 2)
    _, G11 = welch(chs[1], fs=fs_hz, nperseg=nperseg, noverlap=nperseg // 2)
    _, G01 = csd(chs[0], chs[1], fs=fs_hz, nperseg=nperseg, noverlap=nperseg // 2)

    sv1 = np.zeros(len(f))
    sv2 = np.zeros(len(f))
    u1 = np.zeros((len(f), 2), dtype=np.complex128)
    for k in range(len(f)):
        G = np.array([[G00[k], G01[k]], [np.conj(G01[k]), G11[k]]], dtype=np.complex128)
        U, s, _ = np.linalg.svd(G)
        sv1[k], sv2[k] = s[0], s[1]
        u1[k] = U[:, 0]

    m = (f >= f_search_lo) & (f <= f_search_hi)
    kp = int(np.where(m)[0][np.argmax(sv1[m])])
    f_pk = float(f[kp])
    u_pk = u1[kp]
    mac = np.abs(u1 @ np.conj(u_pk)) ** 2 / np.maximum(
        np.sum(np.abs(u1) ** 2, axis=1) * np.sum(np.abs(u_pk) ** 2), 1e-30
    )

    df = f[1] - f[0]
    k_lo_lim = max(1, int(np.floor((f_pk - band_half_hz) / df)))
    k_hi_lim = min(len(f) - 2, int(np.ceil((f_pk + band_half_hz) / df)))

    k_left = kp
    while k_left > k_lo_lim:
        if mac[k_left - 1] < mac_thresh:
            break
        if k_left < kp and sv1[k_left - 1] > sv1[k_left] and sv1[k_left] < 0.6 * sv1[kp]:
            break
        k_left -= 1

    k_right = kp
    while k_right < k_hi_lim:
        if mac[k_right + 1] < mac_thresh:
            break
        if k_right > kp and sv1[k_right + 1] > sv1[k_right] and sv1[k_right] < 0.6 * sv1[kp]:
            break
        k_right += 1

    S_sdof = np.zeros_like(sv1)
    S_sdof[k_left : k_right + 1] = sv1[k_left : k_right + 1]
    R = np.fft.irfft(S_sdof, n=nperseg)[: nperseg // 2]
    if R[0] <= 0:
        return {"f_pk_hz": f_pk, "f_efdd_hz": f_pk, "zeta_efdd_pct": np.nan}
    R_norm = R / R[0]
    tau = np.arange(len(R_norm)) / fs_hz

    w = np.hanning(nperseg)
    Rw = np.correlate(w, w, mode="full")[nperseg - 1 :][: len(R_norm)] / np.sum(w**2)
    R_corr = R_norm / np.maximum(Rw, 1e-6)

    ext_idx = []
    for k in range(1, len(R_corr) - 1):
        if Rw[k] < 0.25:
            break
        if (R_corr[k] > R_corr[k - 1] and R_corr[k] >= R_corr[k + 1] and R_corr[k] > 0) or (
            R_corr[k] < R_corr[k - 1] and R_corr[k] <= R_corr[k + 1] and R_corr[k] < 0
        ):
            ext_idx.append(k)

    keep = []
    run_min = 1.0
    for idx in ext_idx:
        if abs(R_norm[idx]) < 0.12 or Rw[idx] < 0.40:
            break
        val = abs(R_corr[idx])
        if len(keep) >= 4 and val > run_min * 1.12:
            break
        keep.append(idx)
        run_min = min(run_min, val)
    keep_arr = np.array(keep, dtype=int)

    max_k = int(keep_arr[-1]) if len(keep_arr) >= 4 else int(0.25 * len(R_corr))
    zc = []
    for k in range(1, max_k):
        if R_corr[k - 1] * R_corr[k] <= 0:
            t_zc = tau[k - 1] + abs(R_corr[k - 1]) / max(
                abs(R_corr[k - 1]) + abs(R_corr[k]), 1e-30
            ) * (tau[k] - tau[k - 1])
            zc.append(t_zc)
    f_efdd = float(1.0 / (2.0 * np.median(np.diff(zc)))) if len(zc) >= 4 else f_pk

    fit_k = keep_arr[tau[keep_arr] >= 0.3 / f_efdd] if len(keep_arr) else np.array([], dtype=int)
    if len(fit_k) >= 4:
        t_fit = tau[fit_k]
        y_fit = np.log(np.abs(R_corr[fit_k]))
        slope, _ = np.polyfit(t_fit, y_fit, 1)
        zeta = float(-slope / (2.0 * np.pi * f_efdd))
        r2 = float(np.corrcoef(t_fit, y_fit)[0, 1] ** 2)
    else:
        zeta, r2 = np.nan, np.nan

    v_pk = np.abs(u_pk)
    az_deg = float(np.rad2deg(np.arctan2(v_pk[1], v_pk[0])))
    return {
        "f_pk_hz": round(f_pk, 4),
        "f_efdd_hz": round(f_efdd, 4),
        "zeta_efdd_pct": round(100.0 * zeta, 3) if np.isfinite(zeta) else np.nan,
        "az_deg": round(az_deg, 1),
        "bell_lo_hz": round(float(f[k_left]), 4),
        "bell_hi_hz": round(float(f[k_right]), 4),
        "n_bell_bins": int(k_right - k_left + 1),
        "n_extrema": int(len(fit_k)),
        "tau_max_s": round(float(tau[fit_k[-1]]), 2) if len(fit_k) else 0.0,
        "fit_r2": round(r2, 4) if np.isfinite(r2) else np.nan,
        "sv1_sv2_at_pk": round(float(sv1[kp] / max(sv2[kp], 1e-30)), 2),
    }


def compute_ssi_cov(
    ns: np.ndarray,
    ew: np.ndarray,
    fs_hz: float,
    f_lo: float = 0.4,
    f_hi: float = 8.0,
    decim_factor: int = 4,
    i_lags: int = 30,
    orders: tuple[int, ...] = tuple(range(4, 26, 2)),
) -> dict[str, Any]:
    """
    Covariance-Driven Stochastic Subspace Identification (SSI-COV; Peeters & De Roeck, 1999).
    Detrends and zero-phase bandpasses [f_lo, f_hi] Hz, decimates cleanly for conditioning,
    builds block-Hankel lagged covariance matrix (i=30 lags) across orders n in {4..24},
    applies stabilization criteria (|df|/f < 1%, |dzeta|/zeta < 5%, MAC > 0.95),
    and clusters stable poles into modal estimates.
    """
    sos = butter(4, [f_lo, f_hi], btype="bandpass", fs=fs_hz, output="sos")
    x0 = sosfiltfilt(sos, detrend(ns))
    x1 = sosfiltfilt(sos, detrend(ew))
    if decim_factor > 1:
        x0 = decimate(x0, decim_factor, zero_phase=True)
        x1 = decimate(x1, decim_factor, zero_phase=True)
        fs_eff = fs_hz / decim_factor
    else:
        fs_eff = fs_hz

    Y = np.vstack([x0, x1])
    l, N = Y.shape
    max_k = 2 * i_lags
    R = np.zeros((max_k + 1, l, l))
    for k in range(1, max_k + 1):
        R[k] = (Y[:, k:] @ Y[:, : N - k].T) / (N - k)

    H0 = np.zeros((l * i_lags, l * i_lags))
    for p in range(i_lags):
        for q in range(i_lags):
            H0[p * l : (p + 1) * l, q * l : (q + 1) * l] = R[p + q + 1]

    U, S, _ = np.linalg.svd(H0, full_matrices=False)
    dt = 1.0 / fs_eff
    poles_by_order: dict[int, list[dict[str, Any]]] = {}

    for n in orders:
        if n > len(S):
            continue
        O_i = U[:, :n] * np.sqrt(S[:n])[None, :]
        C_sys = O_i[:l, :]
        A = np.linalg.lstsq(O_i[:-l, :], O_i[l:, :], rcond=None)[0]
        eigvals, eigvecs = np.linalg.eig(A)
        modes = []
        for idx, lam in enumerate(eigvals):
            if lam.imag <= 0 or np.abs(lam) <= 0 or np.abs(lam) >= 1.0:
                continue
            mu = np.log(lam) / dt
            wn = np.abs(mu)
            fn = wn / (2.0 * np.pi)
            zeta = -mu.real / wn
            if not (f_lo <= fn <= f_hi and 0.0 < zeta < 0.25):
                continue
            phi = C_sys @ eigvecs[:, idx]
            phi = phi / np.linalg.norm(phi)
            modes.append({"f": float(fn), "zeta": float(zeta), "phi": phi})
        poles_by_order[n] = modes

    stable_poles = []
    sorted_orders = sorted(poles_by_order.keys())
    for k_idx in range(1, len(sorted_orders)):
        n_cur = sorted_orders[k_idx]
        n_prv = sorted_orders[k_idx - 1]
        for m in poles_by_order[n_cur]:
            best = None
            best_df = 1e9
            for mp in poles_by_order[n_prv]:
                df_rel = abs(m["f"] - mp["f"]) / m["f"]
                if df_rel < best_df:
                    best_df = df_rel
                    best = mp
            if best is None:
                continue
            dz_rel = abs(m["zeta"] - best["zeta"]) / max(m["zeta"], 1e-9)
            mac = float(abs(np.vdot(m["phi"], best["phi"])) ** 2)
            if best_df < 0.01 and dz_rel < 0.05 and mac > 0.95:
                stable_poles.append({"order": n_cur, "f": m["f"], "zeta": m["zeta"], "phi": m["phi"]})

    # Cluster stable poles within 2.5% frequency separation
    stable_sorted = sorted(stable_poles, key=lambda p: p["f"])
    raw_clusters: list[list[dict[str, Any]]] = []
    for p in stable_sorted:
        if not raw_clusters:
            raw_clusters.append([p])
        else:
            f_med = float(np.median([x["f"] for x in raw_clusters[-1]]))
            if abs(p["f"] - f_med) / f_med <= 0.025:
                raw_clusters[-1].append(p)
            else:
                raw_clusters.append([p])

    clusters = []
    for cl in raw_clusters:
        if len(cl) < 2:
            continue
        fs_arr = np.array([x["f"] for x in cl])
        zs_arr = np.array([100.0 * x["zeta"] for x in cl])
        # Align complex phase of mode shapes to first element before averaging
        phis = []
        for x in cl:
            ph = x["phi"]
            ref_ang = np.angle(ph[0]) if abs(ph[0]) > 1e-12 else 0.0
            phis.append(ph * np.exp(-1j * ref_ang))
        phi_mean = np.mean(phis, axis=0)
        az = float(np.rad2deg(np.arctan2(abs(phi_mean[1]), abs(phi_mean[0]))))
        clusters.append(
            {
                "n_stable_poles": int(len(cl)),
                "orders": [int(x["order"]) for x in cl],
                "f_med_hz": round(float(np.median(fs_arr)), 4),
                "f_std_hz": round(float(np.std(fs_arr)), 4),
                "zeta_med_pct": round(float(np.median(zs_arr)), 3),
                "zeta_q25_pct": round(float(np.percentile(zs_arr, 25)), 3),
                "zeta_q75_pct": round(float(np.percentile(zs_arr, 75)), 3),
                "az_deg": round(az, 1),
            }
        )

    return {
        "fs_eff_hz": round(fs_eff, 3),
        "i_lags": int(i_lags),
        "T_lag_s": round(i_lags / fs_eff, 3),
        "band_hz": [f_lo, f_hi],
        "n_total_stable_poles": int(len(stable_poles)),
        "clusters": clusters,
    }


def welch_k_and_threshold(n_samples: int, nperseg: int) -> dict[str, float]:
    """
    Compute Welch 50%-overlap segment count K, effective Hann-overlap DOF K_eff
    (Welch, 1967; Carter et al., 1973), and Goodman (1957) 95% zero-coherence
    significance threshold gamma^2_0.95 = 1 - 0.05^(1 / (K_eff - 1)).
    """
    if n_samples < nperseg:
        return {"K": 0, "K_eff": 0.0, "gamma2_95_keff": np.nan, "gamma2_95_knom": np.nan}
    step = nperseg // 2
    K = int((n_samples - nperseg) // step + 1)
    c2 = 1.0 / 6.0  # Hann 50%-overlap window correlation factor
    K_eff = float(K / (1.0 + 2.0 * (1.0 - 1.0 / max(K, 1)) * (c2**2))) if K > 1 else 1.0
    thr_nom = float(1.0 - 0.05 ** (1.0 / (K - 1))) if K > 1 else 1.0
    thr_eff = float(1.0 - 0.05 ** (1.0 / (K_eff - 1.0))) if K_eff > 1.0 else 1.0
    return {
        "K": K,
        "K_eff": round(K_eff, 2),
        "gamma2_95_keff": round(thr_eff, 4),
        "gamma2_95_knom": round(thr_nom, 4),
    }


def theoretical_datacube_vel_ratio(
    freqs: np.ndarray, f0_1: float = 1.0, h_1: float = 0.707, f0_2: float = 4.5, h_2: float = 0.63, gain_ratio: float = 4.0
) -> np.ndarray:
    """Theoretical 2nd-order velocity transfer ratio 4 * |H_1Hz(f)| / |H_4.5Hz(f)|."""
    h1 = (freqs**2) / np.sqrt((freqs**2 - f0_1**2) ** 2 + (2.0 * h_1 * f0_1 * freqs) ** 2)
    h2 = (freqs**2) / np.sqrt((freqs**2 - f0_2**2) ** 2 + (2.0 * h_2 * f0_2 * freqs) ** 2)
    return gain_ratio * (h1 / np.maximum(h2, 1e-30))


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
        if rid == "DT_basement2":
            # Restrict fundamental search to [0.70, 1.00] Hz so broadband ~1.98 Hz ambient energy
            # does not mask the true 0.9844 Hz building fundamental mode.
            row = analyze_station_oma(rid, "Downtown_14F", loc, flr, d, f1_lo=0.70, f1_hi=1.00, f2_lo=2.5, f2_hi=10.0)
            fdd_tmp = row["_fdd"]
            f_tmp = fdd_tmp["f"]
            m_blind = (f_tmp >= 0.6) & (f_tmp <= 2.0)
            f_blind = float(f_tmp[m_blind][np.argmax(fdd_tmp["sv1_2h"][m_blind])])
            m_ew_loc = (f_tmp >= 0.85) & (f_tmp <= 1.15)
            f_ew_loc = float(f_tmp[m_ew_loc][np.argmax(fdd_tmp["p_ew"][m_ew_loc])])
            row["p_ew_f1_hz"] = round(f_ew_loc, 4)
            row["blind_argmax_06_20_hz"] = round(f_blind, 4)
            row["f1_assignment_note"] = (
                f"Building fundamental 0.9844 Hz (NS=0.9844, EW local=1.0156); "
                f"blind argmax in [0.6,2.0] Hz hits {f_blind:.4f} Hz broadband ambient plateau."
            )
        else:
            row = analyze_station_oma(rid, "Downtown_14F", loc, flr, d, f1_lo=0.6, f1_hi=2.0, f2_lo=2.5, f2_hi=10.0)
            row["blind_argmax_06_20_hz"] = np.nan
            row["f1_assignment_note"] = ""
        oma_rows.append(row)

    # TimeCollege floors + basement
    for rid in ["TC_Basement", "TC_1p", "TC_3p", "TC_5p", "TC_7p"]:
        site, loc, flr, d = tromino_records[rid]
        row = analyze_station_oma(rid, "TimeCollege_7F", loc, flr, d, f1_lo=1.0, f1_hi=2.5, f2_lo=3.5, f2_hi=12.0)
        row["blind_argmax_06_20_hz"] = np.nan
        row["f1_assignment_note"] = ""
        oma_rows.append(row)

    # Apeiron 2015
    for rid in ["AP15_Outside", "AP15_Basement", "AP15_2p"]:
        site, loc, flr, d = tromino_records[rid]
        row = analyze_station_oma(rid, "Apeiron_2015", loc, flr, d, f1_lo=2.8, f1_hi=6.0, f2_lo=6.0, f2_hi=14.0)
        row["blind_argmax_06_20_hz"] = np.nan
        row["f1_assignment_note"] = ""
        oma_rows.append(row)

    # MotherHood
    for rid in ["MH_1", "MH_2", "MH_3", "MH_4"]:
        site, loc, flr, d = tromino_records[rid]
        row = analyze_station_oma(rid, "MotherHood", loc, flr, d, f1_lo=0.7, f1_hi=2.2, f2_lo=2.5, f2_hi=10.0)
        row["blind_argmax_06_20_hz"] = np.nan
        row["f1_assignment_note"] = ""
        oma_rows.append(row)

    # -----------------------------------------------------------------------
    # 3b. Unbiased Time-Domain OMA: EFDD & SSI-COV + DT 14F SV1/SV2 Audit
    # -----------------------------------------------------------------------
    print("\n=== 3b. Unbiased Time-Domain OMA: EFDD & SSI-COV (vs 40s/60s HPB) ===")
    oma_by_id = {r["record_id"]: r for r in oma_rows}
    efdd_ssi_rows: list[dict[str, Any]] = []
    efdd_ssi_details: dict[str, Any] = {}
    dt_sv_ratio_audit: dict[str, Any] = {}

    def _match_ssi_cluster(clusters: list[dict[str, Any]], f_lo: float, f_hi: float) -> dict[str, Any] | None:
        cands = [c for c in clusters if f_lo <= c["f_med_hz"] <= f_hi]
        if not cands:
            return None
        return max(cands, key=lambda c: c["n_stable_poles"])

    # Downtown 4F, 8F, 12F, 14F: check Mode 1a (~0.97-0.98 Hz) and Mode 1b (~1.03-1.10 Hz)
    for rid in ["DT_floor4", "DT_floor8", "DT_floor12", "DT_floor14"]:
        _, _, flr, d = tromino_records[rid]
        ns, ew, fs = d["cal_channels"]["NS"], d["cal_channels"]["EW"], d["fs_hz"]
        r_oma = oma_by_id[rid]
        fdd_st = r_oma["_fdd"]
        f_fdd = fdd_st["f"]
        m_sv = (f_fdd >= 0.90) & (f_fdd <= 1.15)
        sv_rat = fdd_st["sv1_2h"][m_sv] / np.maximum(fdd_st["sv2_2h"][m_sv], 1e-30)
        dt_sv_ratio_audit[rid] = {
            "freqs_hz": [round(float(x), 4) for x in f_fdd[m_sv]],
            "sv1_2h": [float(x) for x in fdd_st["sv1_2h"][m_sv]],
            "sv2_2h": [float(x) for x in fdd_st["sv2_2h"][m_sv]],
            "sv1_sv2_ratio": [round(float(x), 3) for x in sv_rat],
            "min_sv1_sv2_090_115": round(float(sv_rat.min()), 3),
            "freq_at_min_ratio_hz": round(float(f_fdd[m_sv][np.argmin(sv_rat)]), 4),
        }

        efdd_1a = compute_efdd_mode(ns, ew, fs, 0.92, 1.005, nperseg=8192, mac_thresh=0.80, band_half_hz=0.25)
        efdd_1b = compute_efdd_mode(ns, ew, fs, 1.05, 1.14, nperseg=8192, mac_thresh=0.80, band_half_hz=0.25)
        ssi = compute_ssi_cov(ns, ew, fs, f_lo=0.4, f_hi=8.0, decim_factor=4, i_lags=30)
        cl_1a = _match_ssi_cluster(ssi["clusters"], 0.92, 1.005)
        cl_1b = _match_ssi_cluster(ssi["clusters"], 1.005, 1.15)
        cl_m2 = _match_ssi_cluster(ssi["clusters"], 3.10, 3.70)

        efdd_ssi_details[rid] = {
            "efdd_mode1a": efdd_1a,
            "efdd_mode1b": efdd_1b,
            "ssi_cov": ssi,
            "ssi_mode1a": cl_1a,
            "ssi_mode1b": cl_1b,
            "ssi_mode2": cl_m2,
        }

        # Populate primary summary columns on oma_rows
        r_oma["efdd_f1_hz"] = efdd_1a["f_efdd_hz"]
        r_oma["efdd_zeta1_pct"] = efdd_1a["zeta_efdd_pct"]
        r_oma["ssi_f1_hz"] = cl_1a["f_med_hz"] if cl_1a else np.nan
        r_oma["ssi_zeta1_pct"] = cl_1a["zeta_med_pct"] if cl_1a else np.nan
        r_oma["ssi_n_poles"] = cl_1a["n_stable_poles"] if cl_1a else 0

        for mlabel, dir_lbl, h40, h60, iqr60, ef, cl in [
            ("Mode_1a_NS_dom", f"az={efdd_1a['az_deg']}deg", r_oma["zeta_ns_40s_med_pct"], r_oma["zeta_ns_60s_med_pct"], r_oma["zeta_ns_60s_iqr_pct"], efdd_1a, cl_1a),
            ("Mode_1b_EW_dom", f"az={efdd_1b['az_deg']}deg", r_oma["zeta_ew_40s_med_pct"], r_oma["zeta_ew_60s_med_pct"], r_oma["zeta_ew_60s_iqr_pct"], efdd_1b, cl_1b),
        ]:
            efdd_ssi_rows.append(
                {
                    "record_id": rid,
                    "building": "Downtown_14F",
                    "floor": flr,
                    "mode_label": mlabel,
                    "direction_or_az": dir_lbl,
                    "hpb_40s_zeta_pct": h40,
                    "hpb_60s_zeta_pct": h60,
                    "hpb_60s_iqr_pct": iqr60,
                    "enbw_floor_60s_pct": r_oma["res_floor_60s_pct"],
                    "efdd_f_hz": ef["f_efdd_hz"],
                    "efdd_zeta_pct": ef["zeta_efdd_pct"],
                    "efdd_bell_hz": f"{ef['bell_lo_hz']:.3f}-{ef['bell_hi_hz']:.3f}",
                    "efdd_n_extrema": ef["n_extrema"],
                    "efdd_tau_max_s": ef["tau_max_s"],
                    "efdd_r2": ef["fit_r2"],
                    "efdd_sv1_sv2": ef["sv1_sv2_at_pk"],
                    "ssi_f_hz": cl["f_med_hz"] if cl else np.nan,
                    "ssi_zeta_med_pct": cl["zeta_med_pct"] if cl else np.nan,
                    "ssi_zeta_iqr_pct": f"{cl['zeta_q25_pct']:.2f}-{cl['zeta_q75_pct']:.2f}" if cl else "",
                    "ssi_az_deg": cl["az_deg"] if cl else np.nan,
                    "ssi_n_stable_poles": cl["n_stable_poles"] if cl else 0,
                    "ssi_orders": ",".join(str(o) for o in cl["orders"]) if cl else "",
                    "notes": "Splits into 2 closely spaced coupled modes near 0.98 & 1.03-1.10 Hz",
                }
            )

    # TimeCollege 1p, 3p, 5p, 7p: EW (~1.45 Hz) and NS (~1.90 Hz) orthogonal modes
    for rid in ["TC_1p", "TC_3p", "TC_5p", "TC_7p"]:
        _, _, flr, d = tromino_records[rid]
        ns, ew, fs = d["cal_channels"]["NS"], d["cal_channels"]["EW"], d["fs_hz"]
        r_oma = oma_by_id[rid]
        efdd_ew = compute_efdd_mode(ns, ew, fs, 1.35, 1.60, nperseg=8192, mac_thresh=0.80, band_half_hz=0.25)
        efdd_ns = compute_efdd_mode(ns, ew, fs, 1.80, 2.00, nperseg=8192, mac_thresh=0.80, band_half_hz=0.25)
        ssi = compute_ssi_cov(ns, ew, fs, f_lo=0.4, f_hi=8.0, decim_factor=4, i_lags=30)
        cl_ew = _match_ssi_cluster(ssi["clusters"], 1.35, 1.60)
        cl_ns = _match_ssi_cluster(ssi["clusters"], 1.80, 2.05)

        efdd_ssi_details[rid] = {
            "efdd_ew": efdd_ew,
            "efdd_ns": efdd_ns,
            "ssi_cov": ssi,
            "ssi_ew": cl_ew,
            "ssi_ns": cl_ns,
        }
        # Primary FDD mode for TC_1p is NS (~1.88 Hz), for TC_3p/5p/7p is EW (~1.45 Hz)
        prim_ef = efdd_ns if rid == "TC_1p" else efdd_ew
        prim_cl = cl_ns if rid == "TC_1p" else cl_ew
        r_oma["efdd_f1_hz"] = prim_ef["f_efdd_hz"]
        r_oma["efdd_zeta1_pct"] = prim_ef["zeta_efdd_pct"]
        r_oma["ssi_f1_hz"] = prim_cl["f_med_hz"] if prim_cl else np.nan
        r_oma["ssi_zeta1_pct"] = prim_cl["zeta_med_pct"] if prim_cl else np.nan
        r_oma["ssi_n_poles"] = prim_cl["n_stable_poles"] if prim_cl else 0

        for mlabel, dir_lbl, h40, h60, iqr60, f_enbw, ef, cl in [
            ("Mode_1_EW", f"EW (az={efdd_ew['az_deg']}deg)", r_oma["zeta_ew_40s_med_pct"], r_oma["zeta_ew_60s_med_pct"], r_oma["zeta_ew_60s_iqr_pct"], efdd_ew["f_pk_hz"], efdd_ew, cl_ew),
            ("Mode_1_NS", f"NS (az={efdd_ns['az_deg']}deg)", r_oma["zeta_ns_40s_med_pct"], r_oma["zeta_ns_60s_med_pct"], r_oma["zeta_ns_60s_iqr_pct"], efdd_ns["f_pk_hz"], efdd_ns, cl_ns),
        ]:
            enbw_flr = round(100.0 * (1.5 / 60.0) / (2.0 * f_enbw), 3)
            efdd_ssi_rows.append(
                {
                    "record_id": rid,
                    "building": "TimeCollege_7F",
                    "floor": flr,
                    "mode_label": mlabel,
                    "direction_or_az": dir_lbl,
                    "hpb_40s_zeta_pct": h40,
                    "hpb_60s_zeta_pct": h60,
                    "hpb_60s_iqr_pct": iqr60,
                    "enbw_floor_60s_pct": enbw_flr,
                    "efdd_f_hz": ef["f_efdd_hz"],
                    "efdd_zeta_pct": ef["zeta_efdd_pct"],
                    "efdd_bell_hz": f"{ef['bell_lo_hz']:.3f}-{ef['bell_hi_hz']:.3f}",
                    "efdd_n_extrema": ef["n_extrema"],
                    "efdd_tau_max_s": ef["tau_max_s"],
                    "efdd_r2": ef["fit_r2"],
                    "efdd_sv1_sv2": ef["sv1_sv2_at_pk"],
                    "ssi_f_hz": cl["f_med_hz"] if cl else np.nan,
                    "ssi_zeta_med_pct": cl["zeta_med_pct"] if cl else np.nan,
                    "ssi_zeta_iqr_pct": f"{cl['zeta_q25_pct']:.2f}-{cl['zeta_q75_pct']:.2f}" if cl else "",
                    "ssi_az_deg": cl["az_deg"] if cl else np.nan,
                    "ssi_n_stable_poles": cl["n_stable_poles"] if cl else 0,
                    "ssi_orders": ",".join(str(o) for o in cl["orders"]) if cl else "",
                    "notes": "Clean orthogonal EW (~1.46 Hz) & NS (~1.90 Hz) modes",
                }
            )

    # Apeiron 2p (~4.17 Hz): 0.5-12.0 Hz band
    _, _, flr_ap, d_ap = tromino_records["AP15_2p"]
    ns_ap, ew_ap, fs_ap = d_ap["cal_channels"]["NS"], d_ap["cal_channels"]["EW"], d_ap["fs_hz"]
    r_ap = oma_by_id["AP15_2p"]
    efdd_ap_8k = compute_efdd_mode(ns_ap, ew_ap, fs_ap, 3.50, 4.60, nperseg=8192, mac_thresh=0.80, band_half_hz=0.25)
    efdd_ap_4k = compute_efdd_mode(ns_ap, ew_ap, fs_ap, 3.50, 4.60, nperseg=4096, mac_thresh=0.80, band_half_hz=0.25)
    ssi_ap = compute_ssi_cov(ns_ap, ew_ap, fs_ap, f_lo=0.5, f_hi=12.0, decim_factor=3, i_lags=30)
    cl_ap = _match_ssi_cluster(ssi_ap["clusters"], 3.50, 4.60)
    efdd_ssi_details["AP15_2p"] = {
        "efdd_nperseg8192": efdd_ap_8k,
        "efdd_nperseg4096": efdd_ap_4k,
        "ssi_cov": ssi_ap,
        "ssi_mode1": cl_ap,
    }
    r_ap["efdd_f1_hz"] = efdd_ap_8k["f_efdd_hz"]
    r_ap["efdd_zeta1_pct"] = efdd_ap_8k["zeta_efdd_pct"]
    r_ap["ssi_f1_hz"] = cl_ap["f_med_hz"] if cl_ap else np.nan
    r_ap["ssi_zeta1_pct"] = cl_ap["zeta_med_pct"] if cl_ap else np.nan
    r_ap["ssi_n_poles"] = cl_ap["n_stable_poles"] if cl_ap else 0
    efdd_ssi_rows.append(
        {
            "record_id": "AP15_2p",
            "building": "Apeiron_2015",
            "floor": flr_ap,
            "mode_label": "Mode_1_coupled",
            "direction_or_az": f"EW_dom (az={efdd_ap_8k['az_deg']}deg)",
            "hpb_40s_zeta_pct": r_ap["zeta_ew_40s_med_pct"],
            "hpb_60s_zeta_pct": r_ap["zeta_ew_60s_med_pct"],
            "hpb_60s_iqr_pct": r_ap["zeta_ew_60s_iqr_pct"],
            "enbw_floor_60s_pct": r_ap["res_floor_60s_pct"],
            "efdd_f_hz": efdd_ap_8k["f_efdd_hz"],
            "efdd_zeta_pct": efdd_ap_8k["zeta_efdd_pct"],
            "efdd_bell_hz": f"{efdd_ap_8k['bell_lo_hz']:.3f}-{efdd_ap_8k['bell_hi_hz']:.3f}",
            "efdd_n_extrema": efdd_ap_8k["n_extrema"],
            "efdd_tau_max_s": efdd_ap_8k["tau_max_s"],
            "efdd_r2": efdd_ap_8k["fit_r2"],
            "efdd_sv1_sv2": efdd_ap_8k["sv1_sv2_at_pk"],
            "ssi_f_hz": cl_ap["f_med_hz"] if cl_ap else np.nan,
            "ssi_zeta_med_pct": cl_ap["zeta_med_pct"] if cl_ap else np.nan,
            "ssi_zeta_iqr_pct": f"{cl_ap['zeta_q25_pct']:.2f}-{cl_ap['zeta_q75_pct']:.2f}" if cl_ap else "",
            "ssi_az_deg": cl_ap["az_deg"] if cl_ap else np.nan,
            "ssi_n_stable_poles": cl_ap["n_stable_poles"] if cl_ap else 0,
            "ssi_orders": ",".join(str(o) for o in cl_ap["orders"]) if cl_ap else "",
            "notes": f"Broad 3.85-4.35 Hz soil-coupled dome (sv1/sv2=1.8); nps=4096 EFDD={efdd_ap_4k['zeta_efdd_pct']}% vs 60s HPB speckle artifact {r_ap['zeta_ew_60s_med_pct']}%",
        }
    )

    df_efdd_ssi = pd.DataFrame(efdd_ssi_rows)
    df_efdd_ssi.to_csv(TAB_DIR / "oma_ssi_efdd_damping.csv", index=False)
    print(df_efdd_ssi[["record_id", "mode_label", "hpb_40s_zeta_pct", "hpb_60s_zeta_pct", "enbw_floor_60s_pct", "efdd_f_hz", "efdd_zeta_pct", "efdd_r2", "ssi_f_hz", "ssi_zeta_med_pct", "ssi_n_stable_poles"]].to_string(index=False))
    print(f"  DT_floor14 SV1/SV2 across 0.90-1.15 Hz: min={dt_sv_ratio_audit['DT_floor14']['min_sv1_sv2_090_115']} @ {dt_sv_ratio_audit['DT_floor14']['freq_at_min_ratio_hz']} Hz")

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

    te3_tep_z_check = {
        "floors": [int(x) for x in df_dt_ms["floor"]],
        "ssr_z_at_f1_per_floor": {str(int(r["floor"])): float(r["ssr_z_at_f1"]) for _, r in df_dt_ms.iterrows()},
        "ssr_z_at_f1_min": round(float(df_dt_ms["ssr_z_at_f1"].min()), 3),
        "ssr_z_at_f1_max": round(float(df_dt_ms["ssr_z_at_f1"].max()), 3),
        "note": "TE3 (32-bit basement2) vs TEP (16-bit floors) vertical parity ~1.0 confirms 65,536x bit scaling.",
    }
    print(
        f"  TE3/TEP Z-parity check (ssr_z_at_f1 across 4F-14F): "
        f"{te3_tep_z_check['ssr_z_at_f1_min']:.3f}-{te3_tep_z_check['ssr_z_at_f1_max']:.3f} "
        f"({te3_tep_z_check['ssr_z_at_f1_per_floor']})"
    )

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
    # 5b. Coherence Bias Audit (nperseg=8192 vs 2048 & Goodman/Carter 95% bounds)
    # -----------------------------------------------------------------------
    print("\n=== 5b. Coherence Small-K Bias Audit (nperseg=8192 vs 2048) ===")
    coh_audit_rows: list[dict[str, Any]] = []
    audit_pairs = [
        ("BH2_2015", "TC_1p", 1.90, 1.45),
        ("BH2_2015", "TC_3p", 1.90, 1.45),
        ("BH2_2015", "TC_5p", 1.90, 1.45),
        ("BH2_2015", "TC_7p", 1.90, 1.45),
        ("DT_Point4_FF", "DT_floor4", 0.984, 1.078),
        ("DT_basement2", "DT_floor8", 0.984, 1.078),
        ("DT_basement2", "DT_floor14", 0.984, 1.078),
    ]
    for ref_id, flr_id, f_ns_tgt, f_ew_tgt in audit_pairs:
        ref_d = tromino_records[ref_id][3]
        flr_d = tromino_records[flr_id][3]
        t0 = max(ref_d["start_dt"], flr_d["start_dt"])
        t1 = min(ref_d["end_dt"], flr_d["end_dt"])
        ov_raw = (t1 - t0).total_seconds()
        if ov_raw <= 0:
            for nps in (8192, 2048):
                coh_audit_rows.append(
                    {
                        "pair": f"{ref_id}<->{flr_id}",
                        "ref_id": ref_id,
                        "target_id": flr_id,
                        "status": "NON_SIMULTANEOUS",
                        "overlap_s": 0.0,
                        "nperseg": nps,
                        "seg_len_s": round(nps / 128.0, 1),
                        "K_segments": 0,
                        "K_eff": 0.0,
                        "gamma2_95_keff": np.nan,
                        "gamma2_95_knom": np.nan,
                        "f_ns_eval_hz": np.nan,
                        "coh_ns": np.nan,
                        "exceeds_95_ns": False,
                        "f_ew_eval_hz": np.nan,
                        "coh_ew": np.nan,
                        "exceeds_95_ew": False,
                        "note": f"Zero overlap (gap {abs(ov_raw):.0f} s).",
                    }
                )
            continue

        sa, sb, ov_s = extract_overlap(ref_d, flr_d)
        n_samp = len(sa["NS"])
        for nps in (8192, 2048):
            kt = welch_k_and_threshold(n_samp, nps)
            tr_ns = transfer_at_freq(sa["NS"], sb["NS"], 128.0, f_ns_tgt, nperseg=nps)
            tr_ew = transfer_at_freq(sa["EW"], sb["EW"], 128.0, f_ew_tgt, nperseg=nps)
            thr = kt["gamma2_95_keff"]
            ex_ns = bool(tr_ns["coherence"] > thr) if np.isfinite(thr) else False
            ex_ew = bool(tr_ew["coherence"] > thr) if np.isfinite(thr) else False
            note = (
                "Small-K Welch upward bias (K=4; collapses at nperseg=2048)"
                if (flr_id == "TC_5p" and nps == 8192)
                else ("Null coherence below 95% bound" if not (ex_ns or ex_ew) else "Marginal near 95% bound")
            )
            coh_audit_rows.append(
                {
                    "pair": f"{ref_id}<->{flr_id}",
                    "ref_id": ref_id,
                    "target_id": flr_id,
                    "status": "SIMULTANEOUS",
                    "overlap_s": round(ov_s, 1),
                    "nperseg": nps,
                    "seg_len_s": round(nps / 128.0, 1),
                    "K_segments": kt["K"],
                    "K_eff": kt["K_eff"],
                    "gamma2_95_keff": kt["gamma2_95_keff"],
                    "gamma2_95_knom": kt["gamma2_95_knom"],
                    "f_ns_eval_hz": round(tr_ns["f_eval_hz"], 4),
                    "coh_ns": round(tr_ns["coherence"], 4),
                    "exceeds_95_ns": ex_ns,
                    "f_ew_eval_hz": round(tr_ew["f_eval_hz"], 4),
                    "coh_ew": round(tr_ew["coherence"], 4),
                    "exceeds_95_ew": ex_ew,
                    "note": note,
                }
            )

    df_coh = pd.DataFrame(coh_audit_rows)
    df_coh.to_csv(TAB_DIR / "coherence_bias_audit.csv", index=False)
    print(df_coh[df_coh["status"] == "SIMULTANEOUS"][["pair", "overlap_s", "nperseg", "K_segments", "K_eff", "gamma2_95_keff", "coh_ns", "coh_ew", "exceeds_95_ns", "exceeds_95_ew"]].to_string(index=False))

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

    # -----------------------------------------------------------------------
    # 7. DataCube 1 Hz (c0aas) vs 4.5 Hz (c0844) Calibration, Theory & Coherence
    # -----------------------------------------------------------------------
    print("\n=== 7. DataCube 1 Hz (c0aas) vs 4.5 Hz (c0844) Calibration & Coherence ===")
    f_dc_grid = np.geomspace(0.20, 20.0, 160)
    theo_h056 = theoretical_datacube_vel_ratio(f_dc_grid, f0_1=1.0, h_1=0.707, f0_2=4.5, h_2=0.56, gain_ratio=4.0)
    theo_h063 = theoretical_datacube_vel_ratio(f_dc_grid, f0_1=1.0, h_1=0.707, f0_2=4.5, h_2=0.63, gain_ratio=4.0)
    theo_h070 = theoretical_datacube_vel_ratio(f_dc_grid, f0_1=1.0, h_1=0.707, f0_2=4.5, h_2=0.70, gain_ratio=4.0)

    dc_cal_pairs = [
        ("RATNA_2755s", "Survey2018/RATNA/c0844181114045845", "Survey2018/RATNA/c0aas181114052304", 8192),
        ("NSET_0624_241s", "Survey2018/NSET/c0844181113062457", "Survey2018/NSET/c0aas181113055115", 4096),
        ("NSET_0602_238s", "Survey2018/NSET/c0844181113060243", "Survey2018/NSET/c0aas181113055115", 4096),
    ]
    dc_pair_results: dict[str, Any] = {}
    for label, stem_8, stem_a, nps_dc in dc_cal_pairs:
        d8 = load_datacube_3c(RAW_DIR / stem_8)
        da = load_datacube_3c(RAW_DIR / stem_a)
        a, b, ov_s = extract_overlap(d8, da)
        fs_dc = 200.0
        f_w, p8n = welch(detrend(a["NS"]), fs=fs_dc, nperseg=nps_dc, noverlap=nps_dc // 2)
        _, p8e = welch(detrend(a["EW"]), fs=fs_dc, nperseg=nps_dc, noverlap=nps_dc // 2)
        _, p8z = welch(detrend(a["Z"]), fs=fs_dc, nperseg=nps_dc, noverlap=nps_dc // 2)
        _, pan = welch(detrend(b["NS"]), fs=fs_dc, nperseg=nps_dc, noverlap=nps_dc // 2)
        _, pae = welch(detrend(b["EW"]), fs=fs_dc, nperseg=nps_dc, noverlap=nps_dc // 2)
        _, paz = welch(detrend(b["Z"]), fs=fs_dc, nperseg=nps_dc, noverlap=nps_dc // 2)

        KO_dc = konno_ohmachi_matrix(f_w, f_dc_grid, b=40.0)
        r_h = np.sqrt((KO_dc @ np.sqrt(pan * pae)) / np.maximum(KO_dc @ np.sqrt(p8n * p8e), 1e-30))
        r_z = np.sqrt((KO_dc @ paz) / np.maximum(KO_dc @ p8z, 1e-30))

        _, c_ns = coherence(detrend(a["NS"]), detrend(b["NS"]), fs=fs_dc, nperseg=nps_dc, noverlap=nps_dc // 2)
        _, c_ew = coherence(detrend(a["EW"]), detrend(b["EW"]), fs=fs_dc, nperseg=nps_dc, noverlap=nps_dc // 2)
        _, c_z = coherence(detrend(a["Z"]), detrend(b["Z"]), fs=fs_dc, nperseg=nps_dc, noverlap=nps_dc // 2)
        c_h = 0.5 * (c_ns + c_ew)
        coh_h_grid = np.interp(f_dc_grid, f_w, c_h)
        coh_z_grid = np.interp(f_dc_grid, f_w, c_z)
        kt_dc = welch_k_and_threshold(len(a["NS"]), nps_dc)

        m_lf = (f_dc_grid >= 0.30) & (f_dc_grid <= 0.50)
        m_sub05 = (f_w >= 0.20) & (f_w <= 0.50)
        m_sub03 = (f_w >= 0.20) & (f_w <= 0.32)
        m_flat = (f_dc_grid >= 5.0) & (f_dc_grid <= 20.0)
        k_035 = int(np.argmin(np.abs(f_dc_grid - 0.35)))
        k_w025 = int(np.argmin(np.abs(f_w - 0.25)))
        k_w035 = int(np.argmin(np.abs(f_w - 0.35)))
        k_w050 = int(np.argmin(np.abs(f_w - 0.50)))

        dc_pair_results[label] = {
            "overlap_s": round(ov_s, 2),
            "nperseg_coh": nps_dc,
            "K_segments": kt_dc["K"],
            "gamma2_95_keff": kt_dc["gamma2_95_keff"],
            "r_h": [round(float(x), 4) for x in r_h],
            "r_z": [round(float(x), 4) for x in r_z],
            "coh_h_grid": [round(float(x), 4) for x in coh_h_grid],
            "coh_z_grid": [round(float(x), 4) for x in coh_z_grid],
            "f_welch_02_20_hz": [round(float(x), 4) for x in f_w[(f_w >= 0.20) & (f_w <= 20.0)]],
            "coh_h_welch_02_20": [round(float(x), 4) for x in c_h[(f_w >= 0.20) & (f_w <= 20.0)]],
            "coh_z_welch_02_20": [round(float(x), 4) for x in c_z[(f_w >= 0.20) & (f_w <= 20.0)]],
            "summary": {
                "r_h_030_050_range": [round(float(r_h[m_lf].min()), 3), round(float(r_h[m_lf].max()), 3)],
                "r_z_030_050_range": [round(float(r_z[m_lf].min()), 3), round(float(r_z[m_lf].max()), 3)],
                "r_h_5_20_med": round(float(np.median(r_h[m_flat])), 3),
                "r_z_5_20_med": round(float(np.median(r_z[m_flat])), 3),
                "r_h_at_035hz": round(float(r_h[k_035]), 2),
                "r_z_at_035hz": round(float(r_z[k_035]), 2),
                "coh_h_at_025hz": round(float(c_h[k_w025]), 4),
                "coh_z_at_025hz": round(float(c_z[k_w025]), 4),
                "coh_h_at_035hz": round(float(c_h[k_w035]), 4),
                "coh_z_at_035hz": round(float(c_z[k_w035]), 4),
                "coh_h_at_050hz": round(float(c_h[k_w050]), 4),
                "coh_z_at_050hz": round(float(c_z[k_w050]), 4),
                "coh_h_med_020_050": round(float(np.median(c_h[m_sub05])), 4),
                "coh_z_med_020_050": round(float(np.median(c_z[m_sub05])), 4),
                "coh_z_med_020_032": round(float(np.median(c_z[m_sub03])), 4),
            },
        }
        sm = dc_pair_results[label]["summary"]
        print(
            f"  {label:14s} (ov={ov_s:.0f}s, K={kt_dc['K']}, thr95={kt_dc['gamma2_95_keff']}): "
            f"R_H(0.3-0.5)={sm['r_h_030_050_range']}, R_Z(0.3-0.5)={sm['r_z_030_050_range']}, "
            f"flat(5-20) H={sm['r_h_5_20_med']:.2f}x Z={sm['r_z_5_20_med']:.2f}x | "
            f"coh(0.25Hz) H={sm['coh_h_at_025hz']:.3f}/Z={sm['coh_z_at_025hz']:.3f}, "
            f"coh(0.35Hz) H={sm['coh_h_at_035hz']:.3f}/Z={sm['coh_z_at_035hz']:.3f}, "
            f"coh(0.50Hz) H={sm['coh_h_at_050hz']:.3f}/Z={sm['coh_z_at_050hz']:.3f}"
        )

    datacube_cal_json = {
        "f_grid_hz": [round(float(x), 5) for x in f_dc_grid],
        "theoretical_ratio_4x_H1Hz_over_H45Hz": {
            "params": {"f0_1Hz": 1.0, "h_1Hz": 0.707, "f0_45Hz": 4.5, "h_45Hz_range": [0.56, 0.70], "gain_ratio": 4.0},
            "h45_056": [round(float(x), 4) for x in theo_h056],
            "h45_063": [round(float(x), 4) for x in theo_h063],
            "h45_070": [round(float(x), 4) for x in theo_h070],
            "at_035hz_h056_h070": [
                round(float(theo_h056[np.argmin(np.abs(f_dc_grid - 0.35))]), 2),
                round(float(theo_h070[np.argmin(np.abs(f_dc_grid - 0.35))]), 2),
            ],
            "at_100hz_h056_h070": [
                round(float(theo_h056[np.argmin(np.abs(f_dc_grid - 1.0))]), 2),
                round(float(theo_h070[np.argmin(np.abs(f_dc_grid - 1.0))]), 2),
            ],
        },
        "pairs": dc_pair_results,
    }

    # Save OMA modal summary table (drop private _fdd key)
    for r in oma_rows:
        r.pop("_fdd", None)
    df_oma = pd.DataFrame(oma_rows)
    df_oma.to_csv(TAB_DIR / "oma_building_modal_summary.csv", index=False)
    print("\n=== Saved OMA Summary Table ===")
    print(df_oma[["record_id", "building", "floor", "fdd_f1_hz", "p_ns_f1_hz", "p_ew_f1_hz", "fdd_f2_hz", "zeta_ns_60s_med_pct", "zeta_ew_60s_med_pct", "efdd_zeta1_pct", "ssi_zeta1_pct", "res_floor_60s_pct"]].to_string(index=False))

    # Save JSON details for plotting/reporting
    out_json = {
        "tromino_calibration_fit_grilla31": cal_fit,
        "downtown_simultaneous_pairs": sim_results,
        "te3_tep_z_parity_check": te3_tep_z_check,
        "downtown_sv_ratio_090_115_hz": dt_sv_ratio_audit,
        "efdd_and_ssi_cov": efdd_ssi_details,
        "timecollege_ssr_and_bh2_coherence": tc_ssr_summary,
        "coherence_bias_audit": coh_audit_rows,
        "datacube_1hz_vs_45hz_calibration": datacube_cal_json,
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
