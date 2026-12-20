"""
Step 1: Decode and Audit All Seismic / Ambient Vibration Signal & Subsoil Files
Strictly read-only on data/raw_selected/. Outputs:
  - data/processed/signal_audit_inventory.csv
  - data/processed/audit_summary_details.json
"""

from __future__ import annotations

import datetime
import json
import os
import re
import struct
from pathlib import Path
from typing import Any

import numpy as np
import openpyxl
import pandas as pd
from scipy.signal import coherence

BASE_DIR = Path(__file__).resolve().parent.parent
RAW_DIR = BASE_DIR / "data" / "raw_selected"
PROC_DIR = BASE_DIR / "data" / "processed"
PROC_DIR.mkdir(parents=True, exist_ok=True)


def bcd_to_int(val: int) -> int:
    """Convert a 2-digit BCD byte (0x00..0x99) to decimal int; fallback if >9 nibble."""
    hi = (val >> 4) & 0xF
    lo = val & 0xF
    if hi <= 9 and lo <= 9:
        return hi * 10 + lo
    return val


def decode_tromino_trc(path: Path, load_waveforms: bool = False) -> dict[str, Any]:
    """
    Decode Tromino/Grilla .trc binary format.
    Verified layout:
      - 0x0000..0x3FFF (16384 B): blank padding (0xFF or 0x00)
      - 0x4000..0xBFFF (32768 B): header blocks:
          * 0x4000..0x401F: byte-swapped 16-bit ASCII magic "NAKAGRILLA FLASHCARD HEADER 0001"
          * 0x4020..0x403F (16x uint16 LE): BCD start time (sec, min, hr, day, mo, yr),
                            nch_words (idx 6), fs_hz (idx 7)
          * 0x4220..0x422B (6x uint16 LE): BCD end time (sec, min, hr, day, mo, yr)
          * 0x4400..0x44FF: byte-swapped channel labels (NORTH SOUTH, EAST WEST, UP DOWN, ...)
          * 0x4800..0x48FF: byte-swapped "SITE NAME & DATA      <site_label>"
      - 0xC000..EOF: raw interleaved samples
          * nch=3 (16-bit format): <u2 - 32768, 6 B/sample -> (N, 3) [NS, EW, Z]
          * nch=9 (32-bit + 16-bit acc format): 18 B/sample = 9x <u2:
              3 velocimetric channels as (int16_le(w_hi)<<16) | uint16_le(w_lo)
              + 3 accelerometric channels as (<u2 - 32768)
          * nch=8 (Continuous 8-ch array): <u2 - 32768, 16 B/sample -> (N, 8)
    """
    sz = path.stat().st_size
    with open(path, "rb") as f:
        f.seek(0x4000)
        hdr = f.read(0x4C00 - 0x4000)
        if load_waveforms:
            f.seek(0x0C000)
            payload = f.read()
        else:
            payload = b""

    sw = bytes(hdr[i ^ 1] for i in range(len(hdr)))
    magic = sw[:32].decode("ascii", errors="replace").rstrip("\x00")
    u16_40 = struct.unpack("<16H", hdr[0x20:0x40])
    s_sec, s_min, s_hr, s_day, s_mo, s_yr, nch_hdr, fs_hz = u16_40[:8]
    u16_42 = struct.unpack("<24H", hdr[0x200:0x230])
    e_sec, e_min, e_hr, e_day, e_mo, e_yr = u16_42[16:22]

    def parse_dt(yr: int, mo: int, dy: int, hr: int, mn: int, sc: int) -> datetime.datetime | None:
        try:
            return datetime.datetime(
                2000 + bcd_to_int(yr),
                bcd_to_int(mo),
                bcd_to_int(dy),
                bcd_to_int(hr),
                bcd_to_int(mn),
                bcd_to_int(sc),
            )
        except ValueError:
            return None

    start_dt = parse_dt(s_yr, s_mo, s_day, s_hr, s_min, s_sec)
    end_dt = parse_dt(e_yr, e_mo, e_day, e_hr, e_min, e_sec)

    site_raw = sw[0x800:0x880].split(b"\x00")[0].decode("ascii", errors="replace")
    site_name = site_raw.replace("SITE NAME & DATA", "").strip()

    ch_raw = sw[0x400:0x500]
    ch_labels = [
        m.group(0).decode("ascii", errors="replace").strip()
        for m in re.finditer(rb"[A-Za-z0-9\+\-\s]{4,16}", ch_raw)
        if m.group(0).strip()
    ]

    payload_bytes = max(0, sz - 0x0C000)
    if nch_hdr == 3:
        bytes_per_sample = 6
        phys_channels = 3
        fmt_desc = "16-bit_3ch_vel"
    elif nch_hdr == 9:
        bytes_per_sample = 18
        phys_channels = 6  # 3x 32-bit vel + 3x 16-bit acc
        fmt_desc = "32-bit_3ch_vel+16-bit_3ch_acc"
    elif nch_hdr == 8:
        bytes_per_sample = 16
        phys_channels = 8
        fmt_desc = "16-bit_8ch_array"
    else:
        bytes_per_sample = nch_hdr * 2
        phys_channels = nch_hdr
        fmt_desc = f"unknown_{nch_hdr}w"

    n_samples = payload_bytes // bytes_per_sample if bytes_per_sample else 0
    remainder_bytes = payload_bytes % bytes_per_sample if bytes_per_sample else payload_bytes
    duration_s = n_samples / fs_hz if fs_hz else 0.0
    hdr_dur_s = (end_dt - start_dt).total_seconds() if (start_dt and end_dt) else np.nan

    res: dict[str, Any] = {
        "magic": magic,
        "site_name": site_name,
        "channel_labels_hdr": "; ".join(ch_labels),
        "nch_hdr_words": nch_hdr,
        "phys_channels": phys_channels,
        "bytes_per_sample": bytes_per_sample,
        "sample_format": fmt_desc,
        "fs_hz": float(fs_hz),
        "start_utc_or_local": start_dt.isoformat() if start_dt else "",
        "end_utc_or_local": end_dt.isoformat() if end_dt else "",
        "n_samples": int(n_samples),
        "duration_s": float(duration_s),
        "hdr_duration_s": float(hdr_dur_s) if not np.isnan(hdr_dur_s) else np.nan,
        "remainder_bytes": int(remainder_bytes),
        "payload_bytes": int(payload_bytes),
    }

    if load_waveforms and n_samples > 0:
        usable = n_samples * bytes_per_sample
        buf = payload[:usable]
        if nch_hdr == 3:
            arr = np.frombuffer(buf, dtype="<u2").reshape(n_samples, 3).astype(np.float64) - 32768.0
            res["channels"] = {"NS": arr[:, 0], "EW": arr[:, 1], "Z": arr[:, 2]}
        elif nch_hdr == 9:
            w = np.frombuffer(buf, dtype="<u2").reshape(n_samples, 9)
            ns = ((w[:, 0].astype(np.int16).astype(np.int64) << 16) | w[:, 1].astype(np.int64)).astype(np.float64)
            ew = ((w[:, 2].astype(np.int16).astype(np.int64) << 16) | w[:, 3].astype(np.int64)).astype(np.float64)
            zz = ((w[:, 4].astype(np.int16).astype(np.int64) << 16) | w[:, 5].astype(np.int64)).astype(np.float64)
            acc_y = w[:, 6].astype(np.float64) - 32768.0
            acc_x = w[:, 7].astype(np.float64) - 32768.0
            acc_z = w[:, 8].astype(np.float64) - 32768.0
            res["channels"] = {"NS": ns, "EW": ew, "Z": zz, "ACC_Y": acc_y, "ACC_X": acc_x, "ACC_Z": acc_z}
        elif nch_hdr == 8:
            arr = np.frombuffer(buf, dtype="<u2").reshape(n_samples, 8).astype(np.float64) - 32768.0
            res["channels"] = {f"CH{i+1}": arr[:, i] for i in range(8)}
    return res


def parse_grilla_txt(path: Path) -> dict[str, Any]:
    """Parse Grilla summary metadata .txt file."""
    with open(path, "r", encoding="utf-8", errors="replace") as f:
        text = f.read()

    def grab(pattern: str) -> str:
        m = re.search(pattern, text)
        return m.group(1).strip() if m else ""

    lines = [l.strip().strip('"').strip() for l in text.splitlines() if l.strip()]
    site_id = lines[0] if lines else ""
    hv_m = re.search(r"Max\. H/V at\s*([0-9.]+)\s*.*?\s*([0-9.]+)\s*Hz", text)
    return {
        "site_id_txt": site_id,
        "trace_len_txt": grab(r'Trace length:\s*([^"]+)'),
        "start_txt": grab(r'Start recording:\s*([^"]+)'),
        "end_txt": grab(r'End recording:\s*([^"]+)'),
        "fs_txt": grab(r'Sampling rate:\s*([^"]+)'),
        "win_size_txt": grab(r'Window size:\s*([^"]+)'),
        "smoothing_txt": grab(r'Smoothing:\s*([^"]+)'),
        "hv_peak_hz_txt": float(hv_m.group(1)) if hv_m else np.nan,
        "hv_peak_err_hz_txt": float(hv_m.group(2)) if hv_m else np.nan,
        "instrument_txt": grab(r'Instrument:\s*([^"]+)'),
        "data_format_txt": grab(r'Data format:\s*([^"]+)'),
        "full_scale_mv_txt": grab(r'Full scale \[mV\]:\s*([^"]+)'),
        "channel_labels_txt": grab(r'Channel labels:\s*([^"]+)'),
    }


def inspect_grilla_bin(path: Path) -> dict[str, Any]:
    """Inspect Grilla processed HVSR .bin binary file (200-byte header + float32 spectral blocks)."""
    sz = path.stat().st_size
    with open(path, "rb") as f:
        hdr = f.read(200)
    u32 = struct.unpack("<10I", hdr[:40])
    f32 = struct.unpack("<20f", hdr[:80])
    inst = hdr[0x58:0x78].split(b"\x00")[0].decode("ascii", errors="replace").strip()
    return {
        "bin_size": sz,
        "bin_trace_s": int(u32[1]),
        "bin_win_s": int(u32[2]),
        "bin_smooth": round(float(f32[3]), 4),
        "bin_fmax_hz": float(f32[10]),
        "bin_hv_f0_hz": round(float(f32[12]), 5),
        "bin_hv_amp": round(float(f32[15]), 4),
        "bin_inst": inst,
    }


def decode_miniseed(path: Path) -> dict[str, Any]:
    """Pure-Python MiniSEED decoder supporting Steim-1 (enc=10) & Steim-2 (enc=11)."""
    sz = path.stat().st_size
    with open(path, "rb") as f:
        data = f.read()

    pos = 0
    total_samples = 0
    n_records = 0
    bad_records = 0
    steim_ok = True
    first_start: datetime.datetime | None = None
    last_end: datetime.datetime | None = None
    meta: dict[str, Any] = {}
    samples_list: list[np.ndarray] = []

    while pos + 48 <= len(data):
        hdr = data[pos : pos + 48]
        ind = chr(hdr[6])
        if ind not in ("D", "R", "Q", "M"):
            bad_records += 1
            pos += 4096
            continue

        yr_le, = struct.unpack("<H", hdr[20:22])
        endian = "<" if 1900 <= yr_le <= 2100 else ">"
        yr, doy, hr, mn, sc, _, frac = struct.unpack(endian + "HHBBBBH", hdr[20:30])
        nsamp, srf, srm = struct.unpack(endian + "Hhh", hdr[30:36])
        act, iof, dqf, nblk, tcorr, dbo, bbo = struct.unpack(endian + "BBBBiHH", hdr[36:48])

        if srf > 0 and srm > 0:
            sr = float(srf * srm)
        elif srf > 0 and srm < 0:
            sr = float(-srf / srm)
        elif srf < 0 and srm > 0:
            sr = float(-srm / srf)
        elif srf < 0 and srm < 0:
            sr = float(1.0 / (srf * srm))
        else:
            sr = 0.0

        enc, word_order, reclen = 10, 0, 4096
        boff = bbo
        for _ in range(nblk):
            if pos + boff + 7 > len(data):
                break
            bt, nb = struct.unpack(endian + "HH", data[pos + boff : pos + boff + 4])
            if bt == 1000:
                enc, word_order, re_exp = struct.unpack("BBB", data[pos + boff + 4 : pos + boff + 7])
                reclen = 1 << re_exp
            if nb == 0:
                break
            boff = nb

        if pos + reclen > len(data):
            bad_records += 1
            break

        try:
            rec_dt = datetime.datetime(yr, 1, 1) + datetime.timedelta(
                days=doy - 1, hours=hr, minutes=mn, seconds=sc, microseconds=frac * 100
            )
        except ValueError:
            bad_records += 1
            pos += reclen
            continue

        if first_start is None:
            first_start = rec_dt
            meta = {
                "station": hdr[8:13].decode("ascii", errors="replace").strip(),
                "channel": hdr[15:18].decode("ascii", errors="replace").strip(),
                "fs_hz": sr,
                "encoding": enc,
                "word_order": word_order,
                "reclen": reclen,
                "endian": endian,
            }

        last_end = rec_dt + datetime.timedelta(seconds=nsamp / sr) if sr > 0 else rec_dt

        d_end = ">" if word_order == 1 else "<"
        payload = data[pos + dbo : pos + reclen]
        nframes = len(payload) // 64
        recs: list[int] = []
        x0 = xn = 0
        for fi in range(nframes):
            frm = payload[fi * 64 : (fi + 1) * 64]
            w0 = struct.unpack(d_end + "I", frm[0:4])[0]
            for wi in range(1, 16):
                nib = (w0 >> (30 - 2 * wi)) & 0x3
                if fi == 0 and wi == 1:
                    x0 = struct.unpack(d_end + "i", frm[wi * 4 : wi * 4 + 4])[0]
                    continue
                if fi == 0 and wi == 2:
                    xn = struct.unpack(d_end + "i", frm[wi * 4 : wi * 4 + 4])[0]
                    continue
                if nib == 0:
                    continue
                elif nib == 1:
                    recs.extend(struct.unpack("4b", frm[wi * 4 : wi * 4 + 4]))
                elif nib == 2:
                    if enc == 10:
                        recs.extend(struct.unpack(d_end + "2h", frm[wi * 4 : wi * 4 + 4]))
                    elif enc == 11:
                        val = struct.unpack(d_end + "I", frm[wi * 4 : wi * 4 + 4])[0]
                        dnib = (val >> 30) & 0x3
                        if dnib == 1:
                            v = val & 0x3FFFFFFF
                            if v & 0x20000000:
                                v -= 0x40000000
                            recs.append(v)
                        elif dnib == 2:
                            for sh in (15, 0):
                                v = (val >> sh) & 0x7FFF
                                if v & 0x4000:
                                    v -= 0x8000
                                recs.append(v)
                        elif dnib == 3:
                            for sh in (20, 10, 0):
                                v = (val >> sh) & 0x3FF
                                if v & 0x200:
                                    v -= 0x400
                                recs.append(v)
                elif nib == 3:
                    if enc == 10:
                        recs.extend(struct.unpack(d_end + "i", frm[wi * 4 : wi * 4 + 4]))
                    elif enc == 11:
                        val = struct.unpack(d_end + "I", frm[wi * 4 : wi * 4 + 4])[0]
                        dnib = (val >> 30) & 0x3
                        if dnib == 0:
                            for sh in (24, 18, 12, 6, 0):
                                v = (val >> sh) & 0x3F
                                if v & 0x20:
                                    v -= 0x40
                                recs.append(v)
                        elif dnib == 1:
                            for sh in (25, 20, 15, 10, 5, 0):
                                v = (val >> sh) & 0x1F
                                if v & 0x10:
                                    v -= 0x20
                                recs.append(v)
                        elif dnib == 2:
                            for sh in (24, 20, 16, 12, 8, 4, 0):
                                v = (val >> sh) & 0xF
                                if v & 0x8:
                                    v -= 0x10
                                recs.append(v)

        if nsamp > 0 and len(recs) >= nsamp:
            arr = np.empty(nsamp, dtype=np.int64)
            arr[0] = x0
            arr[1:] = x0 + np.cumsum(recs[1:nsamp])
            if int(arr[-1]) != xn:
                steim_ok = False
            samples_list.append(arr)
            total_samples += nsamp
        n_records += 1
        pos += reclen

    if first_start is None:
        return {
            "status": "CORRUPT_NON_MINISEED",
            "file_size": sz,
            "n_records": n_records,
            "bad_records": bad_records,
            "n_samples": 0,
            "duration_s": 0.0,
        }

    data_arr = np.concatenate(samples_list) if samples_list else np.array([], dtype=np.int64)
    dur_s = (last_end - first_start).total_seconds() if (first_start and last_end) else 0.0
    return {
        "status": "OK" if (bad_records == 0 and steim_ok) else f"WARN(bad={bad_records},steim={steim_ok})",
        "file_size": sz,
        "station": meta.get("station", ""),
        "channel": meta.get("channel", ""),
        "fs_hz": meta.get("fs_hz", 0.0),
        "encoding": f"Steim-{meta.get('encoding') - 9}" if meta.get("encoding") in (10, 11) else str(meta.get("encoding")),
        "reclen": meta.get("reclen", 4096),
        "n_records": n_records,
        "bad_records": bad_records,
        "steim_verified": steim_ok,
        "start_utc": first_start.isoformat(),
        "end_utc": last_end.isoformat() if last_end else "",
        "n_samples": int(total_samples),
        "duration_s": float(dur_s),
        "data_min": int(data_arr.min()) if data_arr.size else 0,
        "data_max": int(data_arr.max()) if data_arr.size else 0,
        "data_std": float(data_arr.std()) if data_arr.size else 0.0,
    }


def decode_datacube_raw(path: Path) -> dict[str, Any]:
    """
    Decode raw GIPP Data-Cube stream (.AAS, .844).
    Header: 0xF0 + ASCII ';' key=value pairs.
    Sample blocks: 0x80 (normal) or 0x90 (PPS-marked), followed by 4*CH_NUM bytes (7-bit packed 24-bit signed).
    GPS blocks: 0xA0..0xAF -> NMEA-like >RPV / >RTM strings.
    """
    sz = path.stat().st_size
    with open(path, "rb") as f:
        data = f.read()

    i = 1
    while i < len(data) and data[i] < 0x80:
        i += 1
    hdr_str = data[1:i].decode("ascii", errors="replace").strip()
    hdr = dict(item.split("=", 1) for item in hdr_str.split(";") if "=" in item)
    nch = int(hdr.get("CH_NUM", 3))
    fs_hz = float(hdr.get("S_RATE", 200))
    gain = int(hdr.get("P_AMPL", 0))
    f_time = int(hdr.get("F_TIME", 0))

    # Fast tag scan in numpy
    arr_u8 = np.frombuffer(data, dtype=np.uint8)
    n = len(arr_u8)
    pos = i
    n_samples = 0
    n_pps = 0
    gps_times: list[datetime.datetime] = []
    blk_len = 1 + 4 * nch

    # Also check header start date/time (S_DATE=YY/MM/DD, S_TIME=HH:MM:SS)
    hdr_start = None
    if "S_DATE" in hdr and "S_TIME" in hdr:
        try:
            yy, mm, dd = [int(x) for x in hdr["S_DATE"].split("/")]
            hh, mn, sc = [int(x) for x in hdr["S_TIME"].split(":")]
            hdr_start = datetime.datetime(2000 + yy, mm, dd, hh, mn, sc)
        except Exception:
            hdr_start = None

    while pos < n:
        tag = int(arr_u8[pos])
        if tag < 0x80:
            pos += 1
            continue
        t_hi = tag & 0xF0
        if t_hi in (0x80, 0x90) and pos + blk_len <= n:
            if np.all(arr_u8[pos + 1 : pos + blk_len] < 0x80):
                n_samples += 1
                if t_hi == 0x90:
                    n_pps += 1
                pos += blk_len
                continue
        if t_hi == 0xA0:
            j = pos + 1
            while j < n and arr_u8[j] < 0x80:
                j += 1
            txt = data[pos + 1 : j].decode("ascii", errors="replace")
            m = re.search(r">RTM(\d{2})(\d{2})(\d{2})(\d{3})(\d{2})(\d{2})(\d{4})", txt)
            if m:
                hh, mn, sc, ms, dd, mm, yyyy = [int(g) for g in m.groups()]
                try:
                    gps_times.append(datetime.datetime(yyyy, mm, dd, hh, mn, sc, ms * 1000))
                except ValueError:
                    pass
            pos = j
            continue
        j = pos + 1
        while j < n and arr_u8[j] < 0x80:
            j += 1
        pos = j

    dur_s = n_samples / fs_hz if fs_hz else 0.0
    start_dt = hdr_start
    end_dt = (start_dt + datetime.timedelta(seconds=dur_s)) if start_dt else None
    if gps_times:
        gps_first = gps_times[0]
        gps_last = gps_times[-1]
    else:
        gps_first = gps_last = None

    return {
        "status": "OK",
        "file_size": sz,
        "dev_no": hdr.get("DEV_NO", ""),
        "gipp_v": hdr.get("GIPP_V", ""),
        "n_channels": nch,
        "fs_hz": fs_hz,
        "gain_p_ampl": gain,
        "f_time_delay_samples": f_time,
        "gps_on": hdr.get("GPS_ON", ""),
        "n_samples": n_samples,
        "n_pps_marks": n_pps,
        "duration_s": dur_s,
        "hdr_start": start_dt.isoformat() if start_dt else "",
        "hdr_end": end_dt.isoformat() if end_dt else "",
        "gps_first_utc": gps_first.isoformat() if gps_first else "",
        "gps_last_utc": gps_last.isoformat() if gps_last else "",
        "n_gps_fixes": len(gps_times),
    }


def decode_subsoil_model(path: Path) -> dict[str, Any]:
    """Decode Grilla SubsoilModel.dat binary file."""
    with open(path, "rb") as f:
        b = f.read()
    fmin, fmax, df = struct.unpack("<3d", b[:24])
    flag, n_layers = struct.unpack("<2i", b[24:32])
    layers = []
    for i in range(n_layers):
        off = 32 + i * 32
        if off + 32 > len(b):
            break
        h_km, vp_kms, vs_kms, rho = struct.unpack("<4d", b[off : off + 32])
        layers.append(
            {
                "layer": i + 1,
                "thickness_m": round(h_km * 1000.0, 2),
                "Vp_m_s": round(vp_kms * 1000.0, 2),
                "Vs_m_s": round(vs_kms * 1000.0, 2),
                "rho_g_cm3": round(rho, 3),
            }
        )
    return {
        "file": str(path.relative_to(RAW_DIR)),
        "size_bytes": len(b),
        "fmin_hz": fmin,
        "fmax_hz": fmax,
        "df_hz": df,
        "n_layers": n_layers,
        "layers": layers,
    }


def audit_report2015() -> tuple[list[dict[str, Any]], dict[str, Any]]:
    rows = []
    rep_dir = RAW_DIR / "Report2015"
    for fn in ["KTP_copy.dat", "PTN_copy.dat", "THM_copy.dat", "TVU_copy.dat"]:
        p = rep_dir / fn
        meta = {}
        data_rows = []
        with open(p, "r", encoding="utf-8", errors="replace") as f:
            for line in f:
                s = line.strip()
                if s.startswith("#"):
                    for k in [
                        "Station CODE",
                        "Station Lat.",
                        "Station Long.",
                        "Station Height(m)",
                        "Bldg. Type",
                        "Installed Floor",
                        "Sampling Freq(Hz)",
                        "Duration Time(s)",
                        "First sample is at",
                        "Sensor type",
                        "Logger type",
                    ]:
                        if k in s:
                            meta[k] = s.split(k, 1)[1].strip()
                elif s:
                    data_rows.append([float(x) for x in s.split()])
        arr = np.array(data_rows, dtype=np.float64)
        fs_hz = float(meta.get("Sampling Freq(Hz)", 100))
        start_str = meta.get("First sample is at", "").replace("(UTC)", "").strip()
        start_dt = datetime.datetime.strptime(start_str, "%Y-%m-%d %H:%M:%S.%f")
        end_dt = start_dt + datetime.timedelta(seconds=len(arr) / fs_hz)
        rows.append(
            {
                "campaign": "Report2015_Gorkha",
                "site_folder": "Report2015",
                "file_relpath": str(p.relative_to(RAW_DIR)),
                "file_type": "StrongMotion_ASCII_dat",
                "instrument_or_unit": meta.get("Station CODE", fn[:3]),
                "site_label": f"{meta.get('Bldg. Type', '')} {meta.get('Installed Floor', '')}".strip(),
                "channels": "Time; North; East; Up [cm/s^2]",
                "n_channels": 3,
                "fs_hz": fs_hz,
                "n_samples": int(len(arr)),
                "duration_s": float(len(arr) / fs_hz),
                "start_time": start_dt.isoformat(),
                "end_time": end_dt.isoformat(),
                "encoding_or_format": "ASCII_4col_uncorrected",
                "status": "OK",
                "notes": (
                    f"PGA(cm/s^2): N={np.max(np.abs(arr[:,1])):.2f}, "
                    f"E={np.max(np.abs(arr[:,2])):.2f}, U={np.max(np.abs(arr[:,3])):.2f}; "
                    f"Lat={meta.get('Station Lat.')}, Lon={meta.get('Station Long.')}"
                ),
            }
        )

    # Audit spettriNepal_copy.xlsx
    xlsx_p = rep_dir / "spettriNepal_copy.xlsx"
    wb = openpyxl.load_workbook(xlsx_p, data_only=True)
    ws = wb[wb.sheetnames[0]]
    headers = [ws.cell(1, c).value for c in range(1, ws.max_column + 1)]
    vals = []
    for r in range(2, ws.max_row + 1):
        vals.append([ws.cell(r, c).value for c in range(1, ws.max_column + 1)])
    df_spec = pd.DataFrame(vals, columns=headers)
    spec_info = {
        "file": str(xlsx_p.relative_to(RAW_DIR)),
        "sheet": wb.sheetnames[0],
        "n_rows": len(df_spec),
        "T_min_s": float(df_spec["X"].min()),
        "T_max_s": float(df_spec["X"].max()),
        "dT_s": float(np.median(np.diff(df_spec["X"].values))),
        "columns": headers,
        "peak_psa_cm_s2": {c: round(float(df_spec[c].max()), 2) for c in headers[1:]},
        "peak_T_s": {c: round(float(df_spec.loc[df_spec[c].idxmax(), "X"]), 2) for c in headers[1:]},
    }
    rows.append(
        {
            "campaign": "Report2015_Gorkha",
            "site_folder": "Report2015",
            "file_relpath": str(xlsx_p.relative_to(RAW_DIR)),
            "file_type": "ResponseSpectra_xlsx",
            "instrument_or_unit": "KTP/PTN/THM/TVU",
            "site_label": "Response_Spectra_PSA",
            "channels": "; ".join(headers),
            "n_channels": len(headers) - 1,
            "fs_hz": np.nan,
            "n_samples": len(df_spec),
            "duration_s": np.nan,
            "start_time": "",
            "end_time": "",
            "encoding_or_format": "XLSX",
            "status": "OK",
            "notes": f"T={spec_info['T_min_s']}..{spec_info['T_max_s']}s (dT={spec_info['dT_s']}s); peak PSA={spec_info['peak_psa_cm_s2']}",
        }
    )
    return rows, spec_info


def verify_grilla31_coherence() -> dict[str, Any]:
    """Cross-verify decoded GRILLA31.trc against calibrated Tracemm_s/part1/{NS,EW,Z}.dat."""
    g31 = RAW_DIR / "Survey2015" / "Downtown-building42floors" / "GRILLA31 27-nov-2015 08-16-46  518"
    trc = decode_tromino_trc(g31 / "GRILLA31.trc", load_waveforms=True)

    def load_dat(p: Path) -> np.ndarray:
        with open(p, "r", encoding="utf-8", errors="replace") as f:
            lines = f.readlines()
        idx = next(i for i, l in enumerate(lines) if "[mm/s]" in l) + 2
        return np.array([float(x.strip()) for x in lines[idx:] if x.strip()], dtype=np.float64)

    out = {}
    for ch_name, dat_fn in [("NS", "NS.dat"), ("EW", "EW.dat"), ("Z", "Z.dat")]:
        ref = load_dat(g31 / "Tracemm_s" / "part1" / dat_fn)
        sig = trc["channels"][ch_name]
        f, cxy = coherence(sig[1024:], ref[1024:], fs=128.0, nperseg=2048)
        m = (f >= 1.0) & (f <= 30.0)
        out[ch_name] = {
            "n_samples_trc": len(sig),
            "n_samples_dat": len(ref),
            "median_coherence_1_30Hz": round(float(np.median(cxy[m])), 6),
        }
    return out


def compute_overlaps(records: list[dict[str, Any]]) -> list[dict[str, Any]]:
    """Compute exact pairwise temporal overlaps within campaigns/sites."""
    overlaps = []
    parsed = []
    for r in records:
        if r["start_time"] and r["end_time"] and r["status"].startswith("OK"):
            try:
                t0 = datetime.datetime.fromisoformat(r["start_time"])
                t1 = datetime.datetime.fromisoformat(r["end_time"])
                parsed.append((r, t0, t1))
            except ValueError:
                pass

    # Group by (campaign, site_folder) for Survey2015 and Survey2018
    # Plus check cross-site overlaps within Survey2015 on same date
    for i in range(len(parsed)):
        ri, a0, a1 = parsed[i]
        for j in range(i + 1, len(parsed)):
            rj, b0, b1 = parsed[j]
            if ri["campaign"] != rj["campaign"]:
                continue
            # Avoid comparing pri0/pri1/pri2 of the SAME unit/recording
            if ri["file_type"].startswith("MiniSEED") and rj["file_type"].startswith("MiniSEED"):
                stem_i = Path(ri["file_relpath"]).stem
                stem_j = Path(rj["file_relpath"]).stem
                if stem_i == stem_j and ri["site_folder"] == rj["site_folder"]:
                    continue
                # Only compare pri0 against pri0 across units/files to avoid 9x redundancy
                if not (ri["file_relpath"].endswith(".pri0") and rj["file_relpath"].endswith(".pri0")):
                    continue
            if ri["site_folder"] != rj["site_folder"]:
                # Only report cross-site overlaps for Survey2015 if they actually overlap in time
                if ri["campaign"] != "Survey2015_Tromino":
                    continue
            ov_start = max(a0, b0)
            ov_end = min(a1, b1)
            ov_s = (ov_end - ov_start).total_seconds()
            if ov_s > 0:
                overlaps.append(
                    {
                        "campaign": ri["campaign"],
                        "site_a": ri["site_folder"],
                        "file_a": Path(ri["file_relpath"]).name,
                        "label_a": ri["site_label"],
                        "site_b": rj["site_folder"],
                        "file_b": Path(rj["file_relpath"]).name,
                        "label_b": rj["site_label"],
                        "overlap_start": ov_start.isoformat(),
                        "overlap_end": ov_end.isoformat(),
                        "overlap_s": round(ov_s, 3),
                        "same_site": ri["site_folder"] == rj["site_folder"],
                    }
                )
    return overlaps


def main() -> None:
    rows: list[dict[str, Any]] = []

    # 1. Audit Survey2015 Tromino files (.trc, .txt, .bin)
    s2015_dir = RAW_DIR / "Survey2015"
    for dp, _, fns in sorted(os.walk(s2015_dir)):
        dp_path = Path(dp)
        rel_dp = dp_path.relative_to(s2015_dir)
        site_folder = rel_dp.parts[0] if rel_dp.parts else ""
        trcs = sorted([f for f in fns if f.lower().endswith(".trc")])
        txts = sorted([f for f in fns if f.lower().endswith(".txt") and f.lower().startswith("grilla")])
        bins = sorted([f for f in fns if f.lower().endswith(".bin")])

        txt_meta = parse_grilla_txt(dp_path / txts[0]) if txts else {}
        bin_meta = inspect_grilla_bin(dp_path / bins[0]) if bins else {}

        for trc_fn in trcs:
            trc_p = dp_path / trc_fn
            dec = decode_tromino_trc(trc_p, load_waveforms=False)
            notes_parts = []
            status = "OK"
            if dec["remainder_bytes"] != 0:
                status = f"WARN_TRUNCATED(rem={dec['remainder_bytes']}B)"
                notes_parts.append(f"Payload not multiple of sample stride (rem={dec['remainder_bytes']}B)")
            if not txts:
                notes_parts.append("No Grilla .txt summary in folder")
            if not bins:
                notes_parts.append("No Grilla .bin spectral file in folder")
            if txt_meta.get("instrument_txt"):
                notes_parts.append(f"Inst={txt_meta['instrument_txt']}")
            if txt_meta and not np.isnan(txt_meta.get("hv_peak_hz_txt", np.nan)):
                notes_parts.append(
                    f"Grilla_HV={txt_meta['hv_peak_hz_txt']}+/-{txt_meta['hv_peak_err_hz_txt']}Hz"
                )
            if bin_meta:
                notes_parts.append(f"n_bin={len(bins)} (win={bin_meta['bin_win_s']}s, df={1/32 if bin_meta['bin_win_s']==20 else 1/64:.5f}Hz)")
            if dec["site_name"] and site_folder.lower().startswith("mother") and "timecollage" in dec["site_name"].lower():
                status = "WARN_MISPLACED_FILE"
                notes_parts.append("MISPLACED: TimeCollegeBasement stored inside MotherHood folder")
            if not np.isnan(dec["hdr_duration_s"]) and abs(dec["duration_s"] - dec["hdr_duration_s"]) > 2.0:
                notes_parts.append(
                    f"Duration mismatch: payload={dec['duration_s']:.2f}s vs hdr_end-start={dec['hdr_duration_s']:.2f}s"
                )

            rows.append(
                {
                    "campaign": "Survey2015_Tromino",
                    "site_folder": site_folder,
                    "file_relpath": str(trc_p.relative_to(RAW_DIR)),
                    "file_type": "Tromino_trc",
                    "instrument_or_unit": txt_meta.get("instrument_txt", "Tromino_from_trc"),
                    "site_label": dec["site_name"] or txt_meta.get("site_id_txt", ""),
                    "channels": dec["channel_labels_hdr"] or txt_meta.get("channel_labels_txt", ""),
                    "n_channels": dec["phys_channels"],
                    "fs_hz": dec["fs_hz"],
                    "n_samples": dec["n_samples"],
                    "duration_s": round(dec["duration_s"], 3),
                    "start_time": dec["start_utc_or_local"],
                    "end_time": dec["end_utc_or_local"],
                    "encoding_or_format": dec["sample_format"],
                    "status": status,
                    "notes": "; ".join(notes_parts),
                }
            )

        # Record .txt and .bin summaries as metadata/spectral inventory entries (not waveforms)
        for txt_fn in txts[:1]:
            tp = dp_path / txt_fn
            rows.append(
                {
                    "campaign": "Survey2015_Tromino",
                    "site_folder": site_folder,
                    "file_relpath": str(tp.relative_to(RAW_DIR)),
                    "file_type": "Grilla_HVSR_summary_txt",
                    "instrument_or_unit": txt_meta.get("instrument_txt", ""),
                    "site_label": txt_meta.get("site_id_txt", ""),
                    "channels": txt_meta.get("channel_labels_txt", ""),
                    "n_channels": np.nan,
                    "fs_hz": float(txt_meta["fs_txt"].replace("Hz", "").strip()) if txt_meta.get("fs_txt") else np.nan,
                    "n_samples": 0,
                    "duration_s": np.nan,
                    "start_time": txt_meta.get("start_txt", ""),
                    "end_time": txt_meta.get("end_txt", ""),
                    "encoding_or_format": f"ASCII_summary ({txt_meta.get('data_format_txt','')})",
                    "status": "METADATA_ONLY",
                    "notes": f"Summary metadata ({len(txts)} .txt files in folder); HV={txt_meta.get('hv_peak_hz_txt')}Hz",
                }
            )
        for bin_fn in bins[:1]:
            bp = dp_path / bin_fn
            bm = inspect_grilla_bin(bp)
            rows.append(
                {
                    "campaign": "Survey2015_Tromino",
                    "site_folder": site_folder,
                    "file_relpath": str(bp.relative_to(RAW_DIR)),
                    "file_type": "Grilla_HVSR_spectra_bin",
                    "instrument_or_unit": bm["bin_inst"],
                    "site_label": txt_meta.get("site_id_txt", ""),
                    "channels": "HVSR_spectral_curves_float32",
                    "n_channels": np.nan,
                    "fs_hz": bm["bin_fmax_hz"] * 2.0,
                    "n_samples": (bm["bin_size"] - 200) // 4,
                    "duration_s": float(bm["bin_trace_s"]),
                    "start_time": "",
                    "end_time": "",
                    "encoding_or_format": "Binary_200B_hdr+float32_spectra",
                    "status": "SPECTRA_ONLY",
                    "notes": f"{len(bins)} .bin files in folder; win={bm['bin_win_s']}s, f0={bm['bin_hv_f0_hz']}Hz",
                }
            )

    # 2. Audit Survey2018 Data-Cube (.pri0/.pri1/.pri2, .AAS/.844, NSET-Avel .txt)
    s2018_dir = RAW_DIR / "Survey2018"
    for dp, _, fns in sorted(os.walk(s2018_dir)):
        dp_path = Path(dp)
        rel_dp = dp_path.relative_to(s2018_dir)
        site_folder = rel_dp.parts[0] if rel_dp.parts else ""
        is_test_dup = "test" in [p.lower() for p in rel_dp.parts]

        for fn in sorted(fns):
            p = dp_path / fn
            ext = p.suffix.lower()
            if ext in (".pri0", ".pri1", ".pri2"):
                dec = decode_miniseed(p)
                note = f"reclen={dec.get('reclen')}, n_rec={dec.get('n_records')}, std={dec.get('data_std', 0):.1f}"
                if is_test_dup:
                    note += "; DUPLICATE in BH1-borehole/test"
                rows.append(
                    {
                        "campaign": "Survey2018_DataCube",
                        "site_folder": site_folder,
                        "file_relpath": str(p.relative_to(RAW_DIR)),
                        "file_type": f"MiniSEED_{ext[1:]}",
                        "instrument_or_unit": dec.get("station", ""),
                        "site_label": str(rel_dp),
                        "channels": dec.get("channel", ext[1:]),
                        "n_channels": 1,
                        "fs_hz": dec.get("fs_hz", np.nan),
                        "n_samples": dec.get("n_samples", 0),
                        "duration_s": round(dec.get("duration_s", 0.0), 3),
                        "start_time": dec.get("start_utc", ""),
                        "end_time": dec.get("end_utc", ""),
                        "encoding_or_format": dec.get("encoding", ""),
                        "status": dec["status"],
                        "notes": note,
                    }
                )
            elif ext in (".aas", ".844"):
                dec = decode_datacube_raw(p)
                rows.append(
                    {
                        "campaign": "Survey2018_DataCube",
                        "site_folder": site_folder,
                        "file_relpath": str(p.relative_to(RAW_DIR)),
                        "file_type": f"DataCube_raw_{ext[1:]}",
                        "instrument_or_unit": f"c0{dec['dev_no'].lower()}",
                        "site_label": str(rel_dp),
                        "channels": "p0; p1; p2 (24-bit 7-bit-packed)",
                        "n_channels": dec["n_channels"],
                        "fs_hz": dec["fs_hz"],
                        "n_samples": dec["n_samples"],
                        "duration_s": round(dec["duration_s"], 3),
                        "start_time": dec["hdr_start"],
                        "end_time": dec["hdr_end"],
                        "encoding_or_format": f"GIPP_{dec['gipp_v']}_gain{dec['gain_p_ampl']}",
                        "status": dec["status"],
                        "notes": (
                            f"PPS={dec['n_pps_marks']}, GPS_fixes={dec['n_gps_fixes']}, "
                            f"GPS_first={dec['gps_first_utc']}, F_TIME={dec['f_time_delay_samples']}"
                        ),
                    }
                )
            elif site_folder == "NSET-Avel" and ext == ".txt":
                # Count header and lines quickly
                with open(p, "r", encoding="utf-8", errors="replace") as f:
                    hdr_lines = []
                    n_data = 0
                    first_ts = ""
                    last_ts = ""
                    for line in f:
                        if line.startswith("#"):
                            hdr_lines.append(line.strip())
                        elif line.strip():
                            if not first_ts:
                                parts = line.split()
                                first_ts = f"{parts[0]}T{parts[1]}"
                            last_ts_line = line
                            n_data += 1
                    if n_data:
                        parts = last_ts_line.split()
                        last_ts = f"{parts[0]}T{parts[1]}"
                unit = next((l.split(":")[1].strip() for l in hdr_lines if "recording unit" in l), "")
                gain_l = next((l.split(":")[1].strip() for l in hdr_lines if "amplification" in l), "")
                sr_l = next((l.split(":")[1].strip().split()[0] for l in hdr_lines if "sample rate" in l), "200")
                fs_hz = float(sr_l)
                rows.append(
                    {
                        "campaign": "Survey2018_DataCube",
                        "site_folder": site_folder,
                        "file_relpath": str(p.relative_to(RAW_DIR)),
                        "file_type": "DataCube_ASCII_cube2ascii",
                        "instrument_or_unit": unit,
                        "site_label": "NSET-Avel",
                        "channels": "p0; p1; p2",
                        "n_channels": 3,
                        "fs_hz": fs_hz,
                        "n_samples": n_data,
                        "duration_s": round(n_data / fs_hz, 3),
                        "start_time": first_ts,
                        "end_time": last_ts,
                        "encoding_or_format": f"ASCII_resampled_gain{gain_l}",
                        "status": "OK",
                        "notes": "Converted ASCII export matching Survey2018/NSET MiniSEED",
                    }
                )

    # 3. Audit Report2015
    rep_rows, spec_info = audit_report2015()
    rows.extend(rep_rows)

    # 4. Audit Subsoil models
    subsoil_models = []
    for p in sorted(RAW_DIR.rglob("SubsoilModel.dat")):
        subsoil_models.append(decode_subsoil_model(p))

    bh2_txt = RAW_DIR / "Survey2018" / "RATNA" / "AVEL" / "mod-curvaBH2.txt"
    bh2_pts = []
    with open(bh2_txt, "r", encoding="utf-8") as f:
        for line in f:
            if line.strip():
                z, vs = [float(x) for x in line.split()]
                bh2_pts.append({"depth_m": z, "Vs_m_s": vs})

    # 5. Cross-verify GRILLA31 .trc vs calibrated .dat
    g31_check = verify_grilla31_coherence()

    # 6. Compute overlaps
    overlaps = compute_overlaps(rows)

    df = pd.DataFrame(rows)
    csv_out = PROC_DIR / "signal_audit_inventory.csv"
    df.to_csv(csv_out, index=False)

    details = {
        "grilla31_trc_vs_dat_coherence": g31_check,
        "report2015_spettriNepal": spec_info,
        "subsoil_models": subsoil_models,
        "ratna_mod_curvaBH2": bh2_pts,
        "overlaps": overlaps,
    }
    json_out = PROC_DIR / "audit_summary_details.json"
    with open(json_out, "w", encoding="utf-8") as f:
        json.dump(details, f, indent=2)

    print(f"Saved {len(df)} rows to {csv_out}")
    print(f"Saved detailed audit JSON to {json_out}")
    print("\n--- GRILLA31 .trc vs .dat verification ---")
    print(json.dumps(g31_check, indent=2))
    print("\n--- SubsoilModel.dat & mod-curvaBH2.txt ---")
    print(json.dumps(subsoil_models, indent=2))
    print("RATNA mod-curvaBH2:", bh2_pts)
    print(f"\n--- Detected Overlaps ({len(overlaps)}) ---")
    for ov in overlaps:
        print(
            f"  [{ov['campaign']}] {ov['site_a']}/{ov['file_a']} ({ov['label_a']}) <-> "
            f"{ov['site_b']}/{ov['file_b']} ({ov['label_b']}): "
            f"{ov['overlap_s']} s ({ov['overlap_start']} .. {ov['overlap_end']})"
        )


if __name__ == "__main__":
    main()
