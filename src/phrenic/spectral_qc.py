"""Continuous time-frequency signal quality (SQI), log-frequency PSD, and cross-channel coherence."""

from __future__ import annotations

import itertools
from dataclasses import dataclass, field

import numpy as np
import pandas as pd
from scipy import signal

_INK = "#0f172a"
_SLATE = "#475569"
_BLUE = "#0284c7"
_VERMILION = "#dc2626"
_TEAL = "#0f766e"
_AMBER = "#d97706"
_CARD_BAND = "#b45309"
_BG = "#faf9f5"

_COMPANION_LABELS = {
    "airflow": "Spirometry airflow",
    "nasal_pressure": "Nasal pressure",
    "capnogram": "Capnogram (CO2)",
    "rip": "RIP belt",
    "rip_chest": "Chest strap",
    "rip_abdomen": "Abdomen strap",
    "belt": "DC belt",
    "ac_belt": "AC belt",
    "impedance": "Thoracic impedance",
    "thermistor": "Thermistor",
    "mri_b0": "MRI B0",
    "ecg": "ECG heart-rate (RSA)",
    "ppg": "PPG (baseline & pulse)",
}

_RESP_COMPANION_KEYS = {
    "airflow",
    "nasal_pressure",
    "capnogram",
    "rip",
    "rip_chest",
    "rip_abdomen",
    "belt",
    "ac_belt",
    "impedance",
    "thermistor",
    "mri_b0",
}


@dataclass
class CrossChannelSpectrum:
    """Normalised log-frequency PSD and coherence for one companion channel."""

    key: str
    label: str
    kind: str  # "respiratory" | "cardiac_hr" | "ppg"
    f_psd: np.ndarray
    psd_db: np.ndarray
    f_coh: np.ndarray
    coherence: np.ndarray
    coh_at_f0: float | None
    peak_hz: float | None = None


@dataclass
class SpectralQC:
    """Whole-run and time-resolved spectral quality diagnostics."""

    f_psd: np.ndarray
    psd_median_db: np.ndarray
    psd_mean_db: np.ndarray
    f0_hz: float
    f0_prominence_db: float
    harmonic_concentration: float
    resp_band_fraction: float
    spike_lift_db: float
    stft_time_s: np.ndarray
    stft_freq_hz: np.ndarray
    stft_power_db: np.ndarray
    sqi_trace: np.ndarray
    gain_db_trace: np.ndarray
    purity_trace: np.ndarray
    sqi_mean: float
    sqi_median: float
    sqi_p10: float
    low_sqi_fraction: float
    cross_channels: dict[str, CrossChannelSpectrum] = field(default_factory=dict)

    def summary_dict(self) -> dict[str, float | dict[str, float] | None]:
        """Compact JSON-friendly scalar summary for DetectionResult.qc_summary."""
        coh_map = {
            k: round(float(v.coh_at_f0), 3)
            for k, v in self.cross_channels.items()
            if v.coh_at_f0 is not None and np.isfinite(v.coh_at_f0)
        }
        return {
            "sqi_mean": float(self.sqi_mean),
            "sqi_median": float(self.sqi_median),
            "sqi_p10": float(self.sqi_p10),
            "low_sqi_fraction": float(self.low_sqi_fraction),
            "spectral_f0_hz": float(self.f0_hz),
            "spectral_f0_bpm": float(60.0 * self.f0_hz),
            "spectral_f0_prominence_db": float(self.f0_prominence_db),
            "harmonic_concentration": float(self.harmonic_concentration),
            "resp_band_snr": float(self.resp_band_fraction),
            "spike_lift_db": float(self.spike_lift_db),
            "cross_channel_coherence_at_f0": coh_map,
        }


def _fill_finite(x: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    arr = np.asarray(x, float)
    ok = np.isfinite(arr)
    if not ok.any():
        return np.zeros_like(arr), ok
    if ok.all():
        return arr.copy(), ok
    idx = np.arange(len(arr))
    return np.interp(idx, idx[ok], arr[ok]), ok


def _ecg_to_hr_tachogram(
    ecg: np.ndarray, fs: float, t_src: np.ndarray, t_dst: np.ndarray
) -> tuple[np.ndarray | None, float | None]:
    """Derive a zero-centred instantaneous heart-rate tachogram (bpm) from raw ECG."""
    if fs <= 20.0 or len(ecg) < round(12.0 * fs):
        return None, None
    x, ok = _fill_finite(ecg)
    if ok.sum() < round(12.0 * fs):
        return None, None
    x = x - np.median(x)
    hi = min(30.0, 0.45 * fs)
    lo = min(10.0, hi * 0.4)
    if hi <= lo:
        return None, None
    sos = signal.butter(3, [lo, hi], btype="bandpass", fs=fs, output="sos")
    ef = signal.sosfiltfilt(sos, x)
    lp = signal.butter(2, min(8.0, 0.40 * fs), btype="low", fs=fs, output="sos")
    env = signal.sosfiltfilt(lp, ef * ef)
    p95 = float(np.percentile(env, 95))
    if p95 <= 0.0:
        return None, None
    peaks, _ = signal.find_peaks(env, distance=max(1, round(0.38 * fs)), prominence=0.25 * p95)
    if len(peaks) < 8:
        return None, None
    t_r = t_src[peaks]
    rr = np.diff(t_r)
    good = (rr > 0.35) & (rr < 1.8)
    if good.sum() < 6:
        return None, None
    hr_bpm = 60.0 / rr[good]
    t_mid = 0.5 * (t_r[:-1][good] + t_r[1:][good])
    hr_grid = np.interp(t_dst, t_mid, hr_bpm)
    hr_grid = hr_grid - np.median(hr_grid)
    return hr_grid, float(np.median(hr_bpm) / 60.0)


def _robust_psd_db(
    x: np.ndarray, fs: float, nperseg: int, norm_band: tuple[float, float]
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    x0 = x - np.median(x)
    f, p = signal.welch(x0, fs=fs, nperseg=nperseg, average="median", detrend="linear")
    m = (f >= norm_band[0]) & (f <= norm_band[1])
    ref = float(np.max(p[m])) if (m.any() and float(np.max(p[m])) > 0.0) else float(np.max(p))
    db = 10.0 * np.log10(np.maximum(p / max(ref, 1e-20), 1e-10))
    return f, db, p


def _pick_respiratory_f0(
    f_w: np.ndarray, p_med: np.ndarray, f_hi: float, *, max_resp_hz: float = 0.75
) -> tuple[float, float]:
    """Pick respiratory fundamental f0 (Hz) and peak prominence (dB) without locking onto 1/f drift edges."""
    # Restrict peak/prominence search to f >= 0.04 Hz so the detrended DC (0 Hz) null
    # cannot inflate prominence for a flat low-frequency drift shelf at 0.08–0.12 Hz.
    sub_m = (f_w >= 0.03) & (f_w <= f_hi)
    f_sub = f_w[sub_m]
    p_sub = p_med[sub_m]
    p_db = 10.0 * np.log10(np.maximum(p_sub, 1e-30))
    hi_resp = min(max_resp_hz, f_hi)
    peaks, props = signal.find_peaks(p_db, prominence=0.5)
    cands: list[tuple[int, float, float]] = []
    for k, idx in enumerate(peaks):
        fv = float(f_sub[idx])
        if 0.055 <= fv <= hi_resp:
            cands.append((int(idx), float(props["prominences"][k]), float(p_db[idx])))

    if cands:
        # Filter out flat low-frequency AC-knee drift shelves (< 1.5 dB prominence below 0.14 Hz)
        # whenever a clearer interior respiratory peak exists above 0.14 Hz.
        sharp_mid = [c for c in cands if f_sub[c[0]] >= 0.14 and c[1] >= 1.5]
        pool = [c for c in cands if not (f_sub[c[0]] < 0.14 and c[1] < 1.5)] if sharp_mid else cands
        # Prefer strongest raw power among genuine peaks (keeps f0 ahead of weaker 2xf0 harmonics),
        # with a modest prominence bonus so a true narrow peak beats a broad drift lump.
        p_max = max(c[2] for c in pool)
        best = max(pool, key=lambda c: (c[2] - p_max) + 0.30 * min(c[1], 12.0))
        return float(f_sub[best[0]]), float(best[1])

    resp_m = (f_sub >= 0.055) & (f_sub <= hi_resp)
    if not resp_m.any():
        return 0.0, 0.0
    idx_raw = int(np.flatnonzero(resp_m)[int(np.argmax(p_sub[resp_m]))])
    return float(f_sub[idx_raw]), 0.0


def compute_spectral_qc(
    sig: np.ndarray,
    fs: float,
    *,
    time_s: np.ndarray | None = None,
    clip_mask: np.ndarray | None = None,
    loose_mask: np.ndarray | None = None,
    companion_channels: dict[str, tuple[np.ndarray, float, np.ndarray]] | None = None,
    sensor: str | None = None,
) -> SpectralQC | None:
    """Compute time-frequency SQI, robust log-frequency Welch PSD, and optional cross-channel coherence."""
    x_raw = np.asarray(sig, float)
    n = len(x_raw)
    if n < max(32, round(12.0 * fs)) or fs <= 1.5:
        return None

    t = np.arange(n, dtype=float) / fs if time_s is None else np.asarray(time_s, float)
    t0 = float(t[0]) if len(t) else 0.0
    dur_s = float(t[-1] - t[0]) if len(t) > 1 else n / fs
    if dur_s < 12.0:
        return None

    clip = np.zeros(n, bool) if clip_mask is None else np.asarray(clip_mask, bool)
    loose = ~np.isfinite(x_raw) if loose_mask is None else np.asarray(loose_mask, bool)
    xi, ok = _fill_finite(x_raw)
    if ok.sum() < max(32, round(12.0 * fs)):
        return None
    xi = xi - np.median(xi)

    scale = float(np.ptp(xi))
    if scale <= 1e-9 * max(1.0, float(np.max(np.abs(x_raw[ok])))):
        f_flat = np.linspace(0.05, min(2.5, 0.45 * fs), 32)
        t_flat = np.linspace(t0, t0 + dur_s, max(4, round(dur_s / 4.0)))
        zeros_db = np.full_like(f_flat, -40.0)
        return SpectralQC(
            f_psd=f_flat,
            psd_median_db=zeros_db,
            psd_mean_db=zeros_db.copy(),
            f0_hz=0.0,
            f0_prominence_db=0.0,
            harmonic_concentration=0.0,
            resp_band_fraction=0.0,
            spike_lift_db=0.0,
            stft_time_s=t_flat,
            stft_freq_hz=f_flat,
            stft_power_db=np.full((len(f_flat), len(t_flat)), -35.0),
            sqi_trace=np.zeros(len(t_flat), float),
            gain_db_trace=np.full(len(t_flat), -40.0),
            purity_trace=np.zeros(len(t_flat), float),
            sqi_mean=0.0,
            sqi_median=0.0,
            sqi_p10=0.0,
            low_sqi_fraction=1.0,
        )

    nperseg = min(n, max(32, round(30.0 * fs)))
    f_w, p_med = signal.welch(xi, fs=fs, nperseg=nperseg, average="median", detrend="linear")
    _, p_mean = signal.welch(xi, fs=fs, nperseg=nperseg, average="mean", detrend="linear")

    f_hi = min(2.5, 0.45 * fs)
    # Direct airway sensors carry no cardiac pulsation, so fast panting/hyperventilation
    # peaks above 0.75 Hz (45-96 bpm) are genuine breathing rather than cardiac noise.
    allow_pant = sensor in {"airflow", "nasal_pressure", "capnogram"}
    max_resp_hz = min(2.40, f_hi) if allow_pant else min(0.75, f_hi)
    f0_hz, f0_prom_db = _pick_respiratory_f0(f_w, p_med, f_hi, max_resp_hz=max_resp_hz)
    resp_hi_active = min(max(0.75, 1.25 * f0_hz), f_hi) if (allow_pant and f0_hz > 0.70) else min(0.75, f_hi)
    resp_lo_active = 0.055 if (0.055 <= f0_hz < 0.08) else 0.08
    resp_m = (f_w >= resp_lo_active) & (f_w <= resp_hi_active)
    wide_m = (f_w >= 0.05) & (f_w <= f_hi)
    hf_m = (f_w >= 0.85) & (f_w <= f_hi)
    if not resp_m.any() or float(p_med[wide_m].sum()) <= 0.0:
        return None

    f0_idx = int(np.argmin(np.abs(f_w - f0_hz))) if f0_hz > 0 else int(np.flatnonzero(resp_m)[0])
    ref_psd = float(p_med[f0_idx]) if f0_hz > 0 else float(np.max(p_med[resp_m]))
    if ref_psd <= 0.0:
        ref_psd = float(np.max(p_med[wide_m]))
    psd_med_db = 10.0 * np.log10(np.maximum(p_med / max(ref_psd, 1e-20), 1e-10))
    psd_mean_db = 10.0 * np.log10(np.maximum(p_mean / max(ref_psd, 1e-20), 1e-10))

    h1 = np.abs(f_w - f0_hz) <= max(0.06, 0.22 * f0_hz)
    h2 = np.abs(f_w - 2.0 * f0_hz) <= max(0.08, 0.22 * f0_hz)
    wide_sum = max(float(p_med[wide_m].sum()), 1e-20)
    harm_conc = float(np.clip(p_med[(h1 | h2) & wide_m].sum() / wide_sum, 0.0, 1.0))
    resp_frac = float(np.clip(p_med[resp_m].sum() / wide_sum, 0.0, 1.0))

    if hf_m.any() and float(p_med[hf_m].sum()) > 0.0 and float(p_mean[hf_m].sum()) > 0.0:
        spike_lift_db = float(10.0 * np.log10(p_mean[hf_m].sum() / p_med[hf_m].sum()))
    else:
        spike_lift_db = 0.0

    win_s = min(16.0, max(6.0, dur_s / 3.0))
    nper_stft = min(n, max(32, round(win_s * fs)))
    hop_s = 2.0 if dur_s >= 60.0 else 1.0
    hop = max(1, round(hop_s * fs))
    f_st, t_st_rel, Z = signal.stft(
        xi, fs=fs, window="hann", nperseg=nper_stft, noverlap=max(0, nper_stft - hop), detrend="linear"
    )
    P = np.abs(Z) ** 2

    m_resp = (f_st >= resp_lo_active) & (f_st <= resp_hi_active)
    m_wide = (f_st >= 0.05) & (f_st <= f_hi)
    p_resp_t = P[m_resp].sum(axis=0)
    p_wide_t = P[m_wide].sum(axis=0)

    f_resp_bins = f_st[m_resp]
    f0_t = f_resp_bins[np.argmax(P[m_resp], axis=0)] if len(f_resp_bins) else np.full(len(t_st_rel), f0_hz)
    purity_t = np.zeros(len(t_st_rel), float)
    for k in range(len(t_st_rel)):
        tot = float(p_wide_t[k])
        if tot <= 1e-20:
            continue
        fk = float(f0_t[k])
        hm = (
            (np.abs(f_st - fk) <= max(0.065, 0.25 * fk))
            | (np.abs(f_st - 2.0 * fk) <= max(0.08, 0.25 * fk))
        ) & m_wide
        purity_t[k] = float(P[hm, k].sum() / tot)

    half_w = nper_stft // 2
    valid_t = np.ones(len(t_st_rel), float)
    bad_samp = clip | loose | ~ok
    for k, tk in enumerate(t_st_rel):
        c = round(tk * fs)
        a, b = max(0, c - half_w), min(n, c + half_w)
        if b > a:
            valid_t[k] = 1.0 - float(bad_samp[a:b].mean())

    good_frames = (valid_t >= 0.70) & (p_resp_t > 1e-18)
    if good_frames.sum() >= 3:
        ref_p = float(np.percentile(p_resp_t[good_frames], 60))
    elif (p_resp_t > 0).any():
        ref_p = float(np.median(p_resp_t[p_resp_t > 0]))
    else:
        ref_p = 1.0
    gain_db_t = 10.0 * np.log10(np.maximum(p_resp_t / max(ref_p, 1e-20), 1e-6))

    c_purity = np.clip((purity_t - 0.25) / 0.55, 0.0, 1.0)
    c_gain = np.minimum(
        np.clip((gain_db_t + 18.0) / 12.0, 0.0, 1.0),
        np.clip((24.0 - gain_db_t) / 10.0, 0.0, 1.0),
    )
    sqi_t = (
        np.clip(valid_t, 0.0, 1.0)
        * (0.55 * c_purity + 0.45 * c_gain)
        * np.where(c_gain < 0.25, c_gain / 0.25, 1.0)
    )

    stft_freq = f_st[m_wide]
    P_vis = P[m_wide]
    p_peak_ref = (
        float(np.percentile(P[m_resp].max(axis=0)[good_frames], 60))
        if good_frames.sum() >= 3
        else float(np.max(P_vis))
    )
    stft_db = 10.0 * np.log10(np.maximum(P_vis / max(p_peak_ref, 1e-20), 1e-6))

    cross: dict[str, CrossChannelSpectrum] = {}
    if companion_channels:
        coh_win_s = min(30.0, max(10.0, dur_s / 5.0))
        nper_coh = min(n, max(32, round(coh_win_s * fs)))
        for key, spec in companion_channels.items():
            c_sig, c_fs, c_t = spec
            if key not in _RESP_COMPANION_KEYS and key not in {"ecg", "ppg"}:
                continue
            if len(c_sig) < 32 or c_fs <= 1.5:
                continue
            if key == "ecg":
                aligned, hr_hz = _ecg_to_hr_tachogram(c_sig, c_fs, c_t, t)
                if aligned is None:
                    continue
                kind = "cardiac_hr"
                norm_band = (0.08, min(0.75, f_hi))
                peak_hz = hr_hz
            else:
                cx, cok = _fill_finite(c_sig)
                if cok.sum() < 32 or float(np.std(cx)) < 1e-12:
                    continue
                if len(cx) == n and len(c_t) == n and float(np.max(np.abs(c_t - t))) <= 1.0 / max(fs, 1.0):
                    aligned = cx - np.median(cx)
                else:
                    aligned = np.interp(t, c_t, cx)
                    aligned = aligned - np.median(aligned)
                kind = "ppg" if key == "ppg" else "respiratory"
                norm_band = (0.08, f_hi) if key == "ppg" else (0.08, min(0.75, f_hi))
                peak_hz = None

            if float(np.std(aligned)) < 1e-12:
                continue
            f_c, db_c, p_c = _robust_psd_db(aligned, fs, nperseg, norm_band)
            if kind == "ppg":
                card_m = (f_c >= 0.80) & (f_c <= f_hi)
                if card_m.any() and float(np.max(p_c[card_m])) > 0:
                    peak_hz = float(f_c[card_m][np.argmax(p_c[card_m])])
            f_coh, coh = signal.coherence(xi, aligned, fs=fs, nperseg=nper_coh, detrend="linear")
            coh = np.nan_to_num(coh, nan=0.0, posinf=0.0, neginf=0.0)
            idx_f0 = int(np.argmin(np.abs(f_coh - f0_hz)))
            coh_f0 = float(np.clip(coh[idx_f0], 0.0, 1.0)) if len(coh) else None
            cross[key] = CrossChannelSpectrum(
                key=key,
                label=_COMPANION_LABELS.get(key, key),
                kind=kind,
                f_psd=f_c,
                psd_db=db_c,
                f_coh=f_coh,
                coherence=coh,
                coh_at_f0=coh_f0,
                peak_hz=peak_hz,
            )

    return SpectralQC(
        f_psd=f_w,
        psd_median_db=psd_med_db,
        psd_mean_db=psd_mean_db,
        f0_hz=f0_hz,
        f0_prominence_db=f0_prom_db,
        harmonic_concentration=harm_conc,
        resp_band_fraction=resp_frac,
        spike_lift_db=spike_lift_db,
        stft_time_s=t0 + t_st_rel,
        stft_freq_hz=stft_freq,
        stft_power_db=stft_db,
        sqi_trace=sqi_t,
        gain_db_trace=gain_db_t,
        purity_trace=purity_t,
        sqi_mean=float(np.mean(sqi_t)),
        sqi_median=float(np.median(sqi_t)),
        sqi_p10=float(np.percentile(sqi_t, 10)),
        low_sqi_fraction=float(np.mean(sqi_t < 0.40)),
        cross_channels=cross,
    )


def _style_log_freq_x(ax, f_hi: float) -> None:
    import matplotlib.ticker as mticker

    ax.set_xscale("log")
    ax.set_xlim(0.05, max(1.0, f_hi))
    ticks = [h for h in (0.05, 0.1, 0.2, 0.3, 0.5, 1.0, 1.5, 2.5) if h <= max(1.0, f_hi) + 1e-6]
    ax.set_xticks(ticks)
    ax.xaxis.set_minor_locator(mticker.NullLocator())
    ax.set_xticklabels([f"{h:g}" for h in ticks], fontsize=8.2, color=_INK)
    ax.axvspan(0.08, min(0.75, f_hi), color=_TEAL, alpha=0.09, zorder=0)
    if f_hi > 0.90:
        ax.axvspan(0.85, min(2.20, f_hi), color=_CARD_BAND, alpha=0.08, zorder=0)
    ax.grid(True, which="major", axis="both", color="#cbd5e1", linewidth=0.5, alpha=0.6)
    ax.set_facecolor("white")

    ax_top = ax.twiny()
    ax_top.set_xscale("log")
    ax_top.set_xlim(ax.get_xlim())
    ax_top.set_xticks(ticks)
    ax_top.xaxis.set_minor_locator(mticker.NullLocator())
    ax_top.set_xticklabels([f"{round(h * 60)}" for h in ticks], fontsize=7.8, color=_SLATE)
    ax_top.set_xlabel("Rate (breaths or beats / min)", fontsize=8.2, color=_SLATE, labelpad=4)
    ax_top.spines["top"].set_color("#94a3b8")


def _downsample_minmax(t: np.ndarray, y: np.ndarray, max_points: int = 3600) -> tuple[np.ndarray, np.ndarray]:
    n = len(t)
    if n <= max_points or max_points < 4:
        return t, y
    bins = max_points // 2
    edges = np.linspace(0, n, bins + 1, dtype=int)
    out_t: list[float] = []
    out_y: list[float] = []
    for a, b in itertools.pairwise(edges):
        if b <= a:
            continue
        seg = y[a:b]
        finite = np.flatnonzero(np.isfinite(seg))
        if not finite.size:
            continue
        lo = finite[int(np.argmin(seg[finite]))]
        hi = finite[int(np.argmax(seg[finite]))]
        if lo <= hi:
            out_t.extend([float(t[a + lo]), float(t[a + hi])])
            out_y.extend([float(seg[lo]), float(seg[hi])])
        else:
            out_t.extend([float(t[a + hi]), float(t[a + lo])])
            out_y.extend([float(seg[hi]), float(seg[lo])])
    return np.asarray(out_t, float), np.asarray(out_y, float)


def render_spectral_figure(
    sqc: SpectralQC,
    breaths: pd.DataFrame | None = None,
    *,
    signal_trace: np.ndarray | None = None,
    time_s: np.ndarray | None = None,
    clip_mask: np.ndarray | None = None,
    loose_mask: np.ndarray | None = None,
    primary_label: str = "Primary",
) -> object:
    """Render aligned breathing trace, spectrogram, continuous SQI, and log-frequency PSD (+ coherence)."""
    import matplotlib.ticker as mticker
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    has_multi = bool(sqc.cross_channels)
    has_wave = (
        signal_trace is not None
        and time_s is not None
        and len(signal_trace) >= 2
        and len(signal_trace) == len(time_s)
        and bool(np.isfinite(signal_trace).any())
    )
    fig = Figure(figsize=(11.8, 9.2 if has_wave else 7.8), facecolor="white")
    FigureCanvasAgg(fig)

    if has_wave:
        gs_time = fig.add_gridspec(
            3, 1, height_ratios=[0.95, 1.25, 0.58], left=0.068, right=0.915, top=0.958, bottom=0.415, hspace=0.28
        )
        ax_wave = fig.add_subplot(gs_time[0, 0])
        ax_spec = fig.add_subplot(gs_time[1, 0], sharex=ax_wave)
        ax_sqi = fig.add_subplot(gs_time[2, 0], sharex=ax_wave)
        gs_freq = fig.add_gridspec(
            1, 2 if has_multi else 1, left=0.068, right=0.915, top=0.295, bottom=0.058, wspace=0.22
        )
    else:
        ax_wave = None
        gs_time = fig.add_gridspec(
            2, 1, height_ratios=[1.25, 0.58], left=0.068, right=0.915, top=0.952, bottom=0.445, hspace=0.30
        )
        ax_spec = fig.add_subplot(gs_time[0, 0])
        ax_sqi = fig.add_subplot(gs_time[1, 0], sharex=ax_spec)
        gs_freq = fig.add_gridspec(
            1, 2 if has_multi else 1, left=0.068, right=0.915, top=0.315, bottom=0.065, wspace=0.22
        )

    t_lo = float(sqc.stft_time_s[0]) if len(sqc.stft_time_s) else 0.0
    t_hi = float(sqc.stft_time_s[-1]) if len(sqc.stft_time_s) else 1.0
    if has_wave and ax_wave is not None and signal_trace is not None and time_s is not None:
        tw = np.asarray(time_s, float)
        yw = np.asarray(signal_trace, float)
        t_lo, t_hi = float(tw[0]), float(tw[-1])
        tx, yx = _downsample_minmax(tw, yw, max_points=3600)
        ax_wave.set_facecolor(_BG)
        ok = np.isfinite(yw)
        y_lo, y_hi = np.quantile(yw[ok], [0.01, 0.99]) if ok.any() else (-1.0, 1.0)
        pad = 0.20 * max(float(y_hi - y_lo), 1e-6)
        ylim_lo, ylim_hi = float(y_lo - pad), float(y_hi + pad)
        ax_wave.set_ylim(ylim_lo, ylim_hi)
        if clip_mask is not None and len(clip_mask) == len(tw) and bool(np.any(clip_mask)):
            ax_wave.fill_between(tw, ylim_lo, ylim_hi, where=np.asarray(clip_mask, bool), color=_VERMILION, alpha=0.20, label="Clipped")
        if loose_mask is not None and len(loose_mask) == len(tw) and bool(np.any(loose_mask)):
            ax_wave.fill_between(tw, ylim_lo, ylim_hi, where=np.asarray(loose_mask, bool), color="#64748b", alpha=0.26, label="Loose / dropout")
        ax_wave.plot(tx, np.clip(yx, ylim_lo, ylim_hi), color=_INK, lw=0.85, zorder=4)
        off_hi = np.isfinite(yx) & (yx > ylim_hi)
        off_lo = np.isfinite(yx) & (yx < ylim_lo)
        if off_hi.any():
            ax_wave.scatter(tx[off_hi], np.full(int(off_hi.sum()), ylim_hi - 0.03 * (ylim_hi - ylim_lo)), marker="^", s=16, color=_VERMILION, zorder=6, label="Off-scale spike")
        if off_lo.any():
            ax_wave.scatter(tx[off_lo], np.full(int(off_lo.sum()), ylim_lo + 0.03 * (ylim_hi - ylim_lo)), marker="v", s=16, color=_VERMILION, zorder=6)
        ax_wave.set_xlim(t_lo, t_hi)
        ax_wave.set_ylabel("Signal", fontsize=8.5, color=_SLATE)
        ax_wave.tick_params(labelsize=8.0, colors=_SLATE, labelbottom=False)
        ax_wave.spines[["top", "right"]].set_visible(False)
        handles, _labels = ax_wave.get_legend_handles_labels()
        if handles:
            ax_wave.legend(loc="upper right", ncol=3, fontsize=7.4, frameon=True, facecolor="white", framealpha=0.88)
        lbl_wave = primary_label if len(primary_label) <= 44 else primary_label[:43] + "…"
        ax_wave.set_title(
            f"Primary Breathing Trace ({lbl_wave}, {t_hi - t_lo:.0f} s) — aligned with spectrogram & SQI below",
            loc="left",
            fontsize=9.1,
            weight="bold",
            color=_INK,
        )

    f_hi = float(np.max(sqc.stft_freq_hz)) if len(sqc.stft_freq_hz) else 2.5

    ax_spec.set_facecolor("#0f172a")
    im = None
    if len(sqc.stft_time_s) >= 2 and len(sqc.stft_freq_hz) >= 2:
        im = ax_spec.pcolormesh(
            sqc.stft_time_s,
            sqc.stft_freq_hz,
            np.clip(sqc.stft_power_db, -32.0, 6.0),
            shading="auto",
            cmap="magma",
            vmin=-32.0,
            vmax=6.0,
        )
    ax_spec.set_yscale("log")
    ax_spec.set_ylim(0.05, max(1.0, f_hi))
    yticks = [h for h in (0.05, 0.1, 0.2, 0.3, 0.5, 1.0, 1.5, 2.5) if h <= max(1.0, f_hi) + 1e-6]
    ax_spec.set_yticks(yticks)
    ax_spec.yaxis.set_minor_locator(mticker.NullLocator())
    ax_spec.set_yticklabels([f"{h:g}" for h in yticks], fontsize=8.0, color=_SLATE)
    ax_spec.set_ylabel("Freq (Hz, log)", fontsize=8.5, color=_SLATE)
    ax_spec.tick_params(labelbottom=False)

    med_det_hz = None
    if breaths is not None and not breaths.empty:
        durs = breaths["duration_s"].to_numpy(float)
        t_mid = 0.5 * (breaths["start_s"].to_numpy(float) + breaths["end_s"].to_numpy(float))
        valid_b = np.isfinite(durs) & (durs > 0.3) & (durs < 25.0)
        if valid_b.any():
            f_det = 1.0 / durs[valid_b]
            med_det_hz = float(np.median(f_det))
            in_view = (f_det >= 0.05) & (f_det <= max(1.0, f_hi))
            ax_spec.scatter(
                t_mid[valid_b][in_view],
                f_det[in_view],
                s=8,
                color="#38bdf8",
                alpha=0.82,
                edgecolors="none",
                label="phrenic breath rate (1/dur)",
                zorder=5,
            )
            ax_spec.legend(
                loc="upper right",
                fontsize=7.6,
                frameon=True,
                facecolor="#0f172a",
                edgecolor="#334155",
                labelcolor="white",
            )

    if has_wave:
        spec_prefix = "Time–Frequency Spectrogram"
    else:
        lbl_spec = primary_label if len(primary_label) <= 24 else primary_label[:23] + "…"
        spec_prefix = f"Time–Frequency Spectrogram ({lbl_spec})"
    ax_spec.set_title(
        f"{spec_prefix} · f0 = {sqc.f0_hz:.2f} Hz ({60 * sqc.f0_hz:.1f} bpm) · "
        f"Purity = {100 * sqc.harmonic_concentration:.0f}% · Spike lift = {sqc.spike_lift_db:+.1f} dB",
        loc="left",
        fontsize=9.0,
        weight="bold",
        color=_INK,
    )

    ax_sqi.set_facecolor(_BG)
    ax_sqi.plot(sqc.stft_time_s, sqc.sqi_trace, color=_TEAL, lw=1.4, zorder=4)
    ax_sqi.fill_between(sqc.stft_time_s, 0.0, sqc.sqi_trace, color=_TEAL, alpha=0.18, zorder=2)
    ax_sqi.fill_between(
        sqc.stft_time_s,
        sqc.sqi_trace,
        0.40,
        where=(sqc.sqi_trace < 0.40),
        color=_VERMILION,
        alpha=0.25,
        zorder=3,
    )
    ax_sqi.axhline(0.40, color=_VERMILION, ls=":", lw=0.9, alpha=0.8)
    ax_sqi.set_ylim(-0.04, 1.06)
    ax_sqi.set_yticks([0.0, 0.4, 1.0])
    ax_sqi.set_ylabel("SQI (0–1)", fontsize=8.5, color=_SLATE)
    ax_sqi.set_xlabel("Time (s)", fontsize=8.5, color=_SLATE)
    ax_sqi.set_xlim(t_lo, t_hi)
    ax_sqi.spines[["top", "right"]].set_visible(False)
    ax_sqi.tick_params(labelsize=8.0, colors=_SLATE)
    ax_sqi.set_title(
        f"Continuous Signal Quality Index · Mean {sqc.sqi_mean:.2f} · 10th pct {sqc.sqi_p10:.2f} · "
        f"Low-SQI (<0.40): {100 * sqc.low_sqi_fraction:.1f}%",
        loc="left",
        fontsize=8.6,
        weight="bold",
        color=_INK,
    )

    m_f = (sqc.f_psd >= 0.05) & (sqc.f_psd <= max(1.0, f_hi))
    if not has_multi:
        ax_psd = fig.add_subplot(gs_freq[0, 0])
        _style_log_freq_x(ax_psd, f_hi)
        ax_psd.plot(sqc.f_psd[m_f], sqc.psd_mean_db[m_f], color="#64748b", lw=1.1, ls=":", label="Raw mean Welch")
        ax_psd.plot(sqc.f_psd[m_f], sqc.psd_median_db[m_f], color=_INK, lw=1.9, label="Robust median Welch")
        if sqc.f0_hz >= 0.05:
            ax_psd.axvline(sqc.f0_hz, color=_TEAL, lw=1.3, label=f"Spectral f0: {sqc.f0_hz:.2f} Hz ({60 * sqc.f0_hz:.0f} bpm)")
            if 2.0 * sqc.f0_hz <= f_hi:
                ax_psd.axvline(2.0 * sqc.f0_hz, color=_TEAL, lw=1.0, ls=":", label=f"2×f0 harmonic ({2 * sqc.f0_hz:.2f} Hz)")
        if med_det_hz is not None and 0.05 <= med_det_hz <= f_hi:
            ax_psd.axvline(med_det_hz, color=_BLUE, lw=1.3, ls="--", label=f"phrenic rate: {med_det_hz:.2f} Hz ({60 * med_det_hz:.0f} bpm)")
        ax_psd.set_ylim(-42, 6)
        ax_psd.set_ylabel("Power vs. peak (dB)", fontsize=8.5, color=_SLATE)
        ax_psd.set_xlabel("Frequency (Hz, log scale)", fontsize=8.5, color=_SLATE)
        ax_psd.legend(loc="upper right", fontsize=7.6, frameon=True, facecolor="white", framealpha=0.92, edgecolor="#cbd5e1")
        ax_psd.set_title(
            "Log-Frequency 1D Spectrum (0.05–2.5 Hz): Fundamental, 2×f0 Harmonic, & Spike Lift",
            loc="left",
            fontsize=8.9,
            weight="bold",
            color=_INK,
            pad=34,
        )
    else:
        ax_psd = fig.add_subplot(gs_freq[0, 0])
        ax_coh = fig.add_subplot(gs_freq[0, 1])
        _style_log_freq_x(ax_psd, f_hi)
        _style_log_freq_x(ax_coh, f_hi)

        ax_psd.plot(sqc.f_psd[m_f], sqc.psd_median_db[m_f], color=_INK, lw=1.9, label=f"{primary_label} (primary)")
        if sqc.f0_hz >= 0.05:
            ax_psd.axvline(sqc.f0_hz, color=_TEAL, lw=1.1, alpha=0.8)
            ax_coh.axvline(sqc.f0_hz, color=_TEAL, lw=1.1, alpha=0.8)
            if 2.0 * sqc.f0_hz <= f_hi:
                ax_psd.axvline(2.0 * sqc.f0_hz, color=_TEAL, lw=0.9, ls=":", alpha=0.7)
                ax_coh.axvline(2.0 * sqc.f0_hz, color=_TEAL, lw=0.9, ls=":", alpha=0.7)

        palette = [_TEAL, _AMBER, "#2563eb", _VERMILION, "#7c3aed"]
        styles = ["-", "--", "-", "--", "-."]
        for i, cs in enumerate(sqc.cross_channels.values()):
            col = "#2563eb" if cs.kind == "cardiac_hr" else (_VERMILION if cs.kind == "ppg" else palette[i % len(palette)])
            ls = styles[i % len(styles)]
            mc = (cs.f_psd >= 0.05) & (cs.f_psd <= max(1.0, f_hi))
            ax_psd.plot(cs.f_psd[mc], cs.psd_db[mc], color=col, lw=1.5, ls=ls, alpha=0.9, label=cs.label)
            if cs.peak_hz is not None and 0.8 <= cs.peak_hz <= f_hi:
                ax_psd.axvline(cs.peak_hz, color=col, lw=0.9, ls=":", alpha=0.7)
                ax_coh.axvline(cs.peak_hz, color=col, lw=0.9, ls=":", alpha=0.7)

            mcoh = (cs.f_coh >= 0.05) & (cs.f_coh <= max(1.0, f_hi))
            c_txt = f" (at f0: {cs.coh_at_f0:.2f})" if cs.coh_at_f0 is not None else ""
            ax_coh.plot(cs.f_coh[mcoh], cs.coherence[mcoh], color=col, lw=1.6, ls=ls, label=f"{cs.label}{c_txt}")

        ax_psd.set_ylim(-42, 6)
        ax_psd.set_ylabel("Power vs. peak (dB)", fontsize=8.5, color=_SLATE)
        ax_psd.set_xlabel("Frequency (Hz, log scale)", fontsize=8.5, color=_SLATE)
        ax_psd.legend(loc="lower left", fontsize=7.4, frameon=True, facecolor="white", framealpha=0.92, edgecolor="#cbd5e1")
        ax_psd.set_title("Overlaid Channel Spectra (median Welch)", loc="left", fontsize=8.9, weight="bold", color=_INK, pad=34)

        ax_coh.axhline(0.5, color="#64748b", ls=":", lw=0.8, alpha=0.7)
        ax_coh.set_ylim(-0.04, 1.08)
        ax_coh.set_ylabel("Cross-channel coherence", fontsize=8.5, color=_SLATE)
        ax_coh.set_xlabel("Frequency (Hz, log scale)", fontsize=8.5, color=_SLATE)
        ax_coh.legend(loc="upper right", fontsize=7.4, frameon=True, facecolor="white", framealpha=0.92, edgecolor="#cbd5e1")
        ax_coh.set_title("Cross-Channel Coherence vs. Primary", loc="left", fontsize=8.9, weight="bold", color=_INK, pad=34)

    if im is not None:
        pos = ax_spec.get_position()
        cax = fig.add_axes([pos.x1 + 0.012, pos.y0, 0.014, pos.height])
        cbar = fig.colorbar(im, cax=cax)
        cbar.set_label("Power vs. ref (dB)", fontsize=7.8, color=_SLATE)
        cbar.ax.tick_params(labelsize=7.5, colors=_SLATE)
    return fig

