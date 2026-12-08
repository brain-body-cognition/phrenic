"""Standalone ECG/PPG derived respiration with honest SNR-based abstention."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd
from scipy.signal import butter, find_peaks, sosfiltfilt, welch

from .landmarks import (
    LANDMARK_COLUMNS,
    LandmarkResult,
    PolarityEstimate,
    extract_landmarks,
)


@dataclass
class CardiacRespResult:
    """Result of standalone ECG or PPG derived respiration estimation."""

    sensor: str
    status: str  # "timing_and_rate" | "rate_only" | "abstained"
    timing_abstained: bool
    abstention_reason: str | None
    rate_bpm: float | None
    rate_bpm_hdi_lo: float | None
    rate_bpm_hdi_hi: float | None
    derived_signal: np.ndarray
    derived_time_s: np.ndarray
    derived_fs: float
    landmarks: LandmarkResult
    snr: float
    channel_scores: dict[str, float]
    heart_rate_bpm: float | None
    rsa_sd_bpm: float | None


def _empty_landmarks(time_s: np.ndarray, fs: float, sensor: str) -> LandmarkResult:
    n = len(time_s)
    return LandmarkResult(
        breaths=pd.DataFrame(columns=LANDMARK_COLUMNS),
        states=np.full(n, 999, dtype=np.int16),
        state_runs=pd.DataFrame(
            columns=["state", "start_s", "end_s", "duration_s", "start_index", "stop_index", "segment"]
        ),
        polarity=PolarityEstimate(None, "unknown", 0.0, {}),
        clip_mask=np.zeros(n, dtype=bool),
        loose_mask=np.ones(n, dtype=bool),
        summary={
            "source_sensor": sensor,
            "sampling_rate_hz": float(fs),
            "clock_shift_s": 0.0,
            "clip_fraction": 0.0,
            "polarity_known": "unknown",
            "loose_fraction": 1.0,
        },
    )


def _detect_beats(signal: np.ndarray, fs: float, sensor: str, time_s: np.ndarray):
    """Detect cardiac beats and beat-by-beat amplitude modulation (EDR / PPG PWA)."""
    x = np.asarray(signal, dtype=float)
    ok = np.isfinite(x)
    if ok.sum() < max(16, round(15 * fs)):
        return None
    if not ok.all():
        x = np.interp(np.arange(len(x)), np.flatnonzero(ok), x[ok])

    if sensor == "ecg":
        hi = min(25.0, 0.45 * fs)
        lo = 5.0 if hi > 6.0 else max(0.5, 0.1 * hi)
        if hi <= lo or len(x) < 16:
            return None
        sos = butter(2, [lo, hi], fs=fs, btype="bandpass", output="sos")
        filt = sosfiltfilt(sos, x - np.median(x))
        if abs(np.quantile(filt, 0.005)) > np.quantile(filt, 0.995):
            filt = -filt
        height = float(np.quantile(filt, 0.995))
        if height <= 0:
            return None
        peaks = find_peaks(filt, distance=max(1, int(0.30 * fs)), prominence=0.25 * height)[0]
        if len(peaks) < 14:
            return None
        # Reject pure noise / disconnected leads: genuine QRS peaks rise sharply above baseline MAD.
        mad = 1.4826 * float(np.median(abs(filt - np.median(filt))))
        if float(np.median(filt[peaks])) < 4.5 * max(mad, 1e-12):
            return None
        # QRS peak-to-trough amplitude (ECG-derived respiration, EDR).
        rad = max(1, round(0.08 * fs))
        amps = np.array(
            [float(np.ptp(filt[max(0, p - rad) : min(len(filt), p + rad + 1)])) for p in peaks],
            dtype=float,
        )
        beat_t = time_s[peaks]
    else:
        hi = min(6.0, 0.45 * fs)
        lo = 0.5 if hi > 0.7 else 0.15
        if hi <= lo or len(x) < 16:
            return None
        sos = butter(2, [lo, hi], fs=fs, btype="bandpass", output="sos")
        filt = sosfiltfilt(sos, x - np.median(x))
        span = float(np.quantile(filt, 0.99) - np.quantile(filt, 0.01))
        if span <= 0:
            return None
        peaks = find_peaks(filt, distance=max(1, int(0.32 * fs)), prominence=0.20 * span)[0]
        if len(peaks) < 14:
            return None
        # Pulse wave amplitude (systolic peak minus preceding diastolic trough).
        look = max(1, round(0.35 * fs))
        amps = np.array(
            [float(filt[p] - np.min(filt[max(0, p - look) : p + 1])) for p in peaks],
            dtype=float,
        )
        # Compensate nominal 0.20 s peripheral pulse arrival time.
        beat_t = time_s[peaks] - 0.20

    rr = np.diff(beat_t)
    phys = (rr > 0.30) & (rr < 1.85)
    if phys.sum() < 12 or phys.mean() < 0.70:
        return None
    med_rr = float(np.median(rr[phys]))
    local_med = pd.Series(rr).rolling(9, center=True, min_periods=3).median().to_numpy()
    valid = phys & (abs(rr - local_med) <= 0.35 * np.maximum(local_med, 0.3))
    if valid.sum() < 12 or valid.mean() < 0.70:
        return None
    if float(np.std(rr[valid])) / max(med_rr, 1e-6) > 0.25:
        return None
    if sensor == "ppg":
        # Confirm genuine pulsatile periodicity at the detected cardiac period.
        lag = max(1, round(med_rr * fs))
        if lag < len(filt) - 10:
            a0, a1 = filt[:-lag], filt[lag:]
            s0, s1 = float(np.std(a0)), float(np.std(a1))
            if s0 <= 1e-12 or s1 <= 1e-12 or float(np.corrcoef(a0, a1)[0, 1]) < 0.25:
                return None
    return beat_t, rr, valid, amps, med_rr


def _spectral_quality(
    raw_mod: np.ndarray,
    band_mod: np.ndarray,
    fs: float,
    f_lo: float,
    f_hi: float,
) -> tuple[float, float, float, float]:
    """Return (snr, band_frac, peak_conc, peak_hz) using pre-bandpass raw modulation for band_frac."""
    if len(band_mod) < round(16 * fs) or np.std(band_mod) < 1e-12:
        return 0.0, 0.0, 0.0, np.nan
    nperseg = min(len(band_mod), max(32, round(45 * fs)))
    f_raw, psd_raw = welch(raw_mod - np.median(raw_mod), fs=fs, nperseg=nperseg, detrend="linear")
    wide = (f_raw >= 0.04) & (f_raw <= 0.90)
    resp_raw = (f_raw >= f_lo) & (f_raw <= f_hi)
    total_p = float(psd_raw[wide].sum())
    resp_raw_p = float(psd_raw[resp_raw].sum())
    band_frac = (resp_raw_p / total_p) if total_p > 0 else 0.0

    f, psd = welch(band_mod, fs=fs, nperseg=nperseg, detrend="linear")
    resp = (f >= f_lo) & (f <= f_hi)
    resp_p = float(psd[resp].sum())
    if resp_p <= 0 or not resp.any():
        return 0.0, 0.0, 0.0, np.nan
    f_resp = f[resp]
    p_resp = psd[resp]
    peak_hz = float(f_resp[int(np.argmax(p_resp))])
    near = abs(f_resp - peak_hz) <= 0.06
    peak_conc = float(p_resp[near].sum() / resp_p)
    snr = float(np.clip(0.50 * band_frac + 0.50 * peak_conc, 0.0, 1.0))
    return snr, band_frac, peak_conc, peak_hz


def _estimate_rate_hdi(y: np.ndarray, fs: float, f_lo: float, f_hi: float) -> tuple[float | None, float | None, float | None]:
    """Estimate run-level respiratory rate (bpm) and a spectral width estimate."""
    n = len(y)
    if n < round(16 * fs) or np.std(y) < 1e-12:
        return None, None, None
    nperseg = min(n, max(32, round(45 * fs)))
    f, psd = welch(y, fs=fs, nperseg=nperseg, detrend="linear")
    resp = (f >= f_lo) & (f <= f_hi)
    if not resp.any() or psd[resp].sum() <= 0:
        return None, None, None
    fr, pr = f[resp], psd[resp]
    pk_i = int(np.argmax(pr))
    pk_hz = float(fr[pk_i])

    half_h = 0.5 * float(pr[pk_i])
    left = pk_i
    while left > 0 and pr[left - 1] >= half_h:
        left -= 1
    right = pk_i
    while right + 1 < len(pr) and pr[right + 1] >= half_h:
        right += 1
    fwhm_bpm = max(1.0, 60.0 * float(fr[right] - fr[left]))

    win_peaks = []
    win_n = round(45 * fs)
    step_n = round(20 * fs)
    if n >= win_n + step_n:
        for start in range(0, n - win_n + 1, step_n):
            seg = y[start : start + win_n]
            if np.std(seg) < 1e-12:
                continue
            fw, pw = welch(seg, fs=fs, nperseg=len(seg), detrend="linear")
            rm = (fw >= f_lo) & (fw <= f_hi)
            if rm.any() and pw[rm].sum() > 0:
                win_peaks.append(60.0 * float(fw[rm][int(np.argmax(pw[rm]))]))

    rate_bpm = 60.0 * pk_hz
    if len(win_peaks) >= 3:
        arr = np.asarray(win_peaks, float)
        spread = float(np.quantile(arr, 0.90) - np.quantile(arr, 0.10)) * 0.5
        half_w = max(0.75 * fwhm_bpm, spread, 1.0)
    else:
        half_w = max(0.85 * fwhm_bpm, 1.5)
    lo_bpm = max(60.0 * f_lo, rate_bpm - half_w)
    hi_bpm = min(60.0 * f_hi, rate_bpm + half_w)
    return float(rate_bpm), float(lo_bpm), float(hi_bpm)


def extract_cardiac_respiration(
    signal: np.ndarray,
    fs: float,
    *,
    sensor: str = "ecg",
    time_s: np.ndarray | None = None,
    allow_timing: bool = False,
) -> CardiacRespResult:
    """Estimate derived respiration from standalone ECG or PPG with honest abstention.

    Combines heart-rate RSA (IBI modulation) and amplitude modulation (ECG QRS
    envelope or PPG pulse-wave amplitude) on a uniform 4 Hz grid. When respiratory
    modulation SNR is low (for example blunted RSA in older adults or motion-corrupted
    PPG) or aliased by the cardiac Nyquist rate, per-breath onset timing abstains and
    only the run-level spectral rate interval is returned.
    """
    if sensor not in {"ecg", "ppg"}:
        raise ValueError("Standalone cardiac respiration requires sensor='ecg' or 'ppg'")
    x = np.asarray(signal, dtype=float)
    if x.ndim != 1 or not x.size or not np.isfinite(fs) or fs <= 2.0:
        raise ValueError("Expected a nonempty 1D cardiac signal with fs > 2 Hz")
    t = np.arange(len(x)) / fs if time_s is None else np.asarray(time_s, dtype=float)
    if t.shape != x.shape or not np.isfinite(t).all() or (np.diff(t) <= 0).any():
        raise ValueError("Expected finite, increasing timestamps on the cardiac signal grid")

    fs_der = 4.0
    t_der = np.arange(t[0], t[-1] + 1e-9, 1.0 / fs_der)
    if len(t_der) < round(16 * fs_der):
        return CardiacRespResult(
            sensor=sensor,
            status="abstained",
            timing_abstained=True,
            abstention_reason="Recording shorter than 16 s; insufficient duration for cardiac-derived respiration.",
            rate_bpm=None,
            rate_bpm_hdi_lo=None,
            rate_bpm_hdi_hi=None,
            derived_signal=np.full(len(t_der), np.nan),
            derived_time_s=t_der,
            derived_fs=fs_der,
            landmarks=_empty_landmarks(t_der, fs_der, sensor),
            snr=0.0,
            channel_scores={},
            heart_rate_bpm=None,
            rsa_sd_bpm=None,
        )

    beats = _detect_beats(x, fs, sensor, t)
    if beats is None:
        return CardiacRespResult(
            sensor=sensor,
            status="abstained",
            timing_abstained=True,
            abstention_reason=f"Insufficient clean cardiac beats on {sensor.upper()} for derived respiration.",
            rate_bpm=None,
            rate_bpm_hdi_lo=None,
            rate_bpm_hdi_hi=None,
            derived_signal=np.full(len(t_der), np.nan),
            derived_time_s=t_der,
            derived_fs=fs_der,
            landmarks=_empty_landmarks(t_der, fs_der, sensor),
            snr=0.0,
            channel_scores={},
            heart_rate_bpm=None,
            rsa_sd_bpm=None,
        )

    beat_t, rr, valid, amps, med_rr = beats
    hr_bpm = 60.0 / med_rr
    f_hr = 1.0 / med_rr
    f_lo = 0.10
    f_hi = min(0.55, 0.45 * f_hr)
    if f_hi <= f_lo + 0.05:
        return CardiacRespResult(
            sensor=sensor,
            status="abstained",
            timing_abstained=True,
            abstention_reason="Heart rate too low for Nyquist-safe cardiac-derived respiration.",
            rate_bpm=None,
            rate_bpm_hdi_lo=None,
            rate_bpm_hdi_hi=None,
            derived_signal=np.full(len(t_der), np.nan),
            derived_time_s=t_der,
            derived_fs=fs_der,
            landmarks=_empty_landmarks(t_der, fs_der, sensor),
            snr=0.0,
            channel_scores={},
            heart_rate_bpm=hr_bpm,
            rsa_sd_bpm=None,
        )

    sos = butter(2, [f_lo, f_hi], fs=fs_der, btype="bandpass", output="sos")
    mid_t = 0.5 * (beat_t[:-1] + beat_t[1:])
    hr_raw = np.interp(t_der, mid_t[valid], 60.0 / rr[valid])
    rsa_wave = sosfiltfilt(sos, hr_raw - np.median(hr_raw))
    rsa_sd_bpm = (
        float(np.std(rsa_wave[round(3 * fs_der) : -round(3 * fs_der)]))
        if len(rsa_wave) > 28
        else float(np.std(rsa_wave))
    )

    good_beats = np.r_[valid, False] | np.r_[False, valid]
    amp_vals = amps[good_beats]
    amp_med = float(np.median(amp_vals))
    amp_mad = float(np.median(abs(amp_vals - amp_med))) + 1e-12
    amp_clip = np.clip(amp_vals, amp_med - 5 * amp_mad, amp_med + 5 * amp_mad)
    amp_raw = np.interp(t_der, beat_t[good_beats], amp_clip)
    amp_wave = sosfiltfilt(sos, amp_raw - np.median(amp_raw))

    candidates: dict[str, tuple[np.ndarray, float, float, float]] = {}
    snr_rsa, _bf_rsa, pc_rsa, pk_rsa = _spectral_quality(hr_raw, rsa_wave, fs_der, f_lo, f_hi)
    if rsa_sd_bpm < 0.35:
        snr_rsa *= rsa_sd_bpm / 0.35
    candidates["rsa"] = (rsa_wave, snr_rsa, pc_rsa, pk_rsa)

    snr_amp, _bf_amp, pc_amp, pk_amp = _spectral_quality(amp_raw, amp_wave, fs_der, f_lo, f_hi)
    # Spectral concentration alone can be high for numerical beat-sampling jitter.
    # Require amplitude modulation above the sub-percent level of the pulse.
    relative_sd = float(np.std(amp_wave)) / max(abs(amp_med), 1e-12)
    snr_amp *= min(1.0, relative_sd / 0.01)
    candidates["amp"] = (amp_wave, snr_amp, pc_amp, pk_amp)

    if sensor == "ppg":
        ok = np.isfinite(x)
        x_clean = x if ok.all() else np.interp(np.arange(len(x)), np.flatnonzero(ok), x[ok])
        # Filter on the acquisition clock before subsampling: pulse harmonics
        # otherwise fold into the respiratory band at 4 Hz.
        lowpass = butter(6, min(1.0, 0.4 * fs), fs=fs, output="sos")
        baseline = sosfiltfilt(lowpass, x_clean)
        riiv_raw = np.interp(t_der, t, baseline)
        riiv_wave = sosfiltfilt(sos, riiv_raw - np.median(riiv_raw))
        snr_riiv, _, pc_riiv, pk_riiv = _spectral_quality(riiv_raw, riiv_wave, fs_der, f_lo, f_hi)
        interior = riiv_wave[round(4 * fs_der) : -round(4 * fs_der)]
        pulse_span = float(np.quantile(x_clean, 0.95) - np.quantile(x_clean, 0.05))
        modulation = float(np.median(np.abs(interior - np.median(interior))))
        snr_riiv *= min(1.0, modulation / max(0.01 * pulse_span, 1e-12))
        candidates["riiv"] = (riiv_wave, snr_riiv, pc_riiv, pk_riiv)

    channel_scores = {k: round(v[1], 3) for k, v in candidates.items()}
    best_key = max(candidates, key=lambda k: candidates[k][1])
    best_wave, best_snr, best_pc, _best_pk = candidates[best_key]

    # Anchor fusion to the strongest modulation channel without flipping single-lead
    # QRS/PPG amplitude against RSA (which can lead lung volume by >90 deg or invert
    # under positive-pressure ventilation).
    ref_wave = best_wave
    fused = np.zeros_like(t_der)
    w_sum = 0.0
    for name, (wave, snr_k, _, _) in candidates.items():
        sd = float(np.std(wave))
        if sd <= 1e-12 or snr_k < 0.25:
            continue
        z = wave / sd
        r_ref = float(np.corrcoef(z, ref_wave / max(float(np.std(ref_wave)), 1e-12))[0, 1])
        if name == best_key:
            w = snr_k**2
            fused += w * z
            w_sum += w
        elif abs(r_ref) >= 0.35:
            sign = 1.0 if r_ref >= 0 else -1.0
            w = snr_k**2
            fused += w * sign * z
            w_sum += w
    if w_sum > 0:
        fused /= w_sum
    else:
        fused = best_wave / max(float(np.std(best_wave)), 1e-12)

    _, _, fused_pc, fused_pk = _spectral_quality(fused, fused, fs_der, f_lo, f_hi)
    eff_snr = best_snr
    rate_bpm, rate_lo, rate_hi = _estimate_rate_hdi(fused, fs_der, f_lo, f_hi)

    aliased = np.isfinite(fused_pk) and fused_pk > 0.40 * f_hr
    timing_ok = (
        allow_timing
        and eff_snr >= 0.50
        and max(best_pc, fused_pc) >= 0.45
        and (rsa_sd_bpm >= 0.45 or candidates["amp"][1] >= 0.52)
        and not aliased
        and rate_bpm is not None
    )

    if not timing_ok:
        if eff_snr < 0.28 or rate_bpm is None:
            status = "abstained"
            reason = (
                f"Standalone {sensor.upper()} respiratory modulation SNR too low "
                f"(SNR={eff_snr:.2f}, RSA SD={rsa_sd_bpm:.2f} bpm); abstaining from timing and rate."
            )
            rate_bpm = rate_lo = rate_hi = None
        else:
            status = "rate_only"
            if not allow_timing:
                reason = "Standalone timing disabled; returning run-level spectral rate interval."
            elif aliased:
                reason = (
                    f"Standalone {sensor.upper()} onset timing abstained (breathing rate approaches "
                    f"cardiac Nyquist); returning run-level spectral rate interval only."
                )
            else:
                reason = (
                    f"Standalone {sensor.upper()} onset timing abstained (low respiratory modulation SNR="
                    f"{eff_snr:.2f}, RSA SD={rsa_sd_bpm:.2f} bpm); returning run-level spectral rate interval only."
                )
        return CardiacRespResult(
            sensor=sensor,
            status=status,
            timing_abstained=True,
            abstention_reason=reason,
            rate_bpm=rate_bpm,
            rate_bpm_hdi_lo=rate_lo,
            rate_bpm_hdi_hi=rate_hi,
            derived_signal=fused,
            derived_time_s=t_der,
            derived_fs=fs_der,
            landmarks=_empty_landmarks(t_der, fs_der, sensor),
            snr=eff_snr,
            channel_scores=channel_scores,
            heart_rate_bpm=hr_bpm,
            rsa_sd_bpm=rsa_sd_bpm,
        )

    # Without a direct respiratory channel, single-lead cardiac modulation carries an
    # unidentifiable phase offset relative to lung volume peaks.
    land = extract_landmarks(fused, fs_der, sensor="belt", time_s=t_der, polarity="unknown")
    if not land.breaths.empty:
        med_period = 60.0 / rate_bpm
        phase_hw = 0.25 * med_period
        extra_hw = float(np.hypot(np.hypot(0.90 * med_rr, (1.0 - eff_snr) * 0.85), phase_hw))
        b = land.breaths.copy()
        for col in ("start_s", "insp_end_s"):
            old_hw = 0.5 * (b[f"{col}_hdi_hi"] - b[f"{col}_hdi_lo"])
            new_hw = np.minimum(np.hypot(old_hw, extra_hw), 0.45 * b["duration_s"])
            b[f"{col}_hdi_lo"] = np.maximum(t_der[0], b[col] - new_hw)
            b[f"{col}_hdi_hi"] = np.minimum(t_der[-1], b[col] + new_hw)
        b["source_sensor"] = sensor
        land.breaths = b
    land.summary["source_sensor"] = sensor
    land.summary["derived_from_cardiac"] = True
    land.summary["cardiac_resp_snr"] = eff_snr
    return CardiacRespResult(
        sensor=sensor,
        status="timing_and_rate",
        timing_abstained=False,
        abstention_reason=None,
        rate_bpm=rate_bpm,
        rate_bpm_hdi_lo=rate_lo,
        rate_bpm_hdi_hi=rate_hi,
        derived_signal=fused,
        derived_time_s=t_der,
        derived_fs=fs_der,
        landmarks=land,
        snr=eff_snr,
        channel_scores=channel_scores,
        heart_rate_bpm=hr_bpm,
        rsa_sd_bpm=rsa_sd_bpm,
    )

