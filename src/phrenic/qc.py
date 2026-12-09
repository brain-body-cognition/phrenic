"""Signal quality checks, normative resting advisories, and arbitrary window inspection."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import TYPE_CHECKING

import numpy as np
import pandas as pd
from scipy.signal import welch

from .priors import demographic_prior_params
from .spectral_qc import SpectralQC, compute_spectral_qc

if TYPE_CHECKING:
    from .detect import AnnotationResult
    from .unified import DetectionResult

_INK = "#0f172a"
_SLATE = "#475569"
_BLUE = "#0284c7"
_VERMILION = "#dc2626"
_TEAL = "#0d9488"
_AMBER = "#d97706"
_BG = "#faf9f5"


@dataclass
class WindowInspection:
    """Statistics, slices, and diagnostic figure for an arbitrary recording window."""

    start_s: float
    end_s: float
    stats: dict[str, float | int | bool | str | None]
    breaths: pd.DataFrame
    events: pd.DataFrame
    figure: object

    def save(self, output_path: str | Path, *, dpi: int = 160) -> Path:
        """Save the diagnostic window figure to PNG/PDF/SVG."""
        out = Path(output_path)
        out.parent.mkdir(parents=True, exist_ok=True)
        self.figure.savefig(out, dpi=dpi, facecolor=self.figure.get_facecolor())
        return out


def _fmt_span(a: float, b: float) -> str:
    return f"{a:.1f}–{b:.1f} s"


def _resp_band_snr(sig: np.ndarray, fs: float, loose_mask: np.ndarray) -> float | None:
    """Fraction of finite, non-loose spectral power in the 0.08–0.70 Hz respiratory band."""
    ok = np.isfinite(sig) & ~loose_mask
    if ok.sum() < max(32, round(20.0 * fs)) or fs <= 1.5:
        return None
    x = sig[ok]
    if float(np.std(x)) < 1e-12:
        return 0.0
    nperseg = min(len(x), max(32, round(30.0 * fs)))
    f, p = welch(x - np.median(x), fs=fs, nperseg=nperseg, detrend="linear")
    wide = (f >= 0.03) & (f <= min(5.0, 0.45 * fs))
    resp = (f >= 0.08) & (f <= 0.70)
    tot = float(p[wide].sum())
    if tot <= 0.0:
        return None
    return float(np.clip(p[resp].sum() / tot, 0.0, 1.0))


def _stiction_fraction(sig: np.ndarray, loose_mask: np.ndarray, clip_mask: np.ndarray) -> float | None:
    """Fraction of active non-clipped, non-loose sample steps with zero change."""
    active = np.isfinite(sig) & ~loose_mask & ~clip_mask
    if active.sum() < 20:
        return None
    pairs = active[1:] & active[:-1]
    if not pairs.any():
        return None
    scale = float(np.ptp(np.quantile(sig[active], [0.05, 0.95])))
    if scale <= 0.0:
        return 1.0
    tol = max(16.0 * np.finfo(float).eps * max(abs(float(np.max(sig[active]))), 1e-12), 1e-9 * scale)
    return float(np.mean(abs(np.diff(sig)[pairs]) <= tol))


def _estimate_cardiac_hr_bpm(
    cardiac: np.ndarray | None, fs: float | None, is_ppg: bool = False
) -> float | None:
    """Quick robust median heart rate (bpm) from companion ECG/PPG for fs/cardiac-lock checks."""
    if cardiac is None or fs is None or fs <= 2.0:
        return None
    from scipy.signal import butter, find_peaks, sosfiltfilt

    x = np.asarray(cardiac, float)
    ok = np.isfinite(x)
    if ok.sum() < round(12.0 * fs):
        return None
    if not ok.all():
        x = np.interp(np.arange(len(x)), np.flatnonzero(ok), x[ok])
    hi = min(6.0 if is_ppg else 25.0, 0.45 * fs)
    lo = 0.5 if is_ppg else (5.0 if hi > 6.0 else 0.5)
    if hi <= lo:
        return None
    filt = sosfiltfilt(butter(2, [lo, hi], fs=fs, btype="bandpass", output="sos"), x - np.median(x))
    if not is_ppg and abs(np.quantile(filt, 0.005)) > np.quantile(filt, 0.995):
        filt = -filt
    span = float(np.quantile(filt, 0.995) - np.quantile(filt, 0.005))
    if span <= 0.0:
        return None
    peaks = find_peaks(filt, distance=max(1, int(0.28 * fs)), prominence=0.22 * span)[0]
    if len(peaks) < 8:
        return None
    rr = np.diff(peaks) / fs
    phys = (rr > 0.25) & (rr < 2.2)
    if phys.sum() < 6:
        return None
    return float(60.0 / np.median(rr[phys]))


def run_detection_qc(
    breaths: pd.DataFrame,
    events: pd.DataFrame,
    primary_signal: np.ndarray,
    primary_time_s: np.ndarray,
    primary_fs: float,
    primary_sensor: str,
    clip_mask: np.ndarray,
    loose_mask: np.ndarray,
    polarity,
    scores: dict[str, float | None],
    *,
    polarity_override: bool = False,
    ecg: np.ndarray | None = None,
    ecg_fs: float | None = None,
    ppg: np.ndarray | None = None,
    ppg_fs: float | None = None,
    dual_strap_counts: tuple[int, int] | None = None,
    age: float | None = None,
    sex: str | None = None,
    height_cm: float | None = None,
    bmi: float | None = None,
    spectral_qc: SpectralQC | None = None,
) -> tuple[pd.DataFrame, list[str], list[str], dict]:
    """Attach per-breath QC flags and compute hard fault warnings + normative resting advisories."""
    warnings: list[str] = []
    advisories: list[str] = []
    b = breaths.copy()
    n_breaths = len(b)

    norm_params = demographic_prior_params(age=age, sex=sex, height_cm=height_cm, bmi=bmi)
    sqc = spectral_qc
    if sqc is None:
        sqc = compute_spectral_qc(
            primary_signal,
            primary_fs,
            time_s=primary_time_s,
            clip_mask=clip_mask,
            loose_mask=loose_mask,
            sensor=primary_sensor,
        )
    sqc_dict = sqc.summary_dict() if sqc is not None else {}

    if n_breaths == 0:
        b["qc_pass"] = pd.Series(dtype=bool)
        b["qc_flags"] = pd.Series(dtype="string")
        if sqc is not None and sqc.sqi_mean < 0.65:
            warnings.append(
                f"Low time-frequency signal quality (mean SQI {sqc.sqi_mean:.2f}; "
                f"{100.0 * sqc.low_sqi_fraction:.0f}% low-SQI frames) — signal appears flat, loose, or noise-dominated."
            )
        return b, warnings, advisories, {
            "n_breaths": 0,
            "n_qc_pass": 0,
            "qc_pass_fraction": 0.0,
            "max_duration_s": None,
            "n_long_cycles_gt12s": 0,
            "max_amplitude_ratio": None,
            "resp_band_snr": sqc_dict.get("resp_band_snr", _resp_band_snr(primary_signal, primary_fs, loose_mask)),
            "stiction_fraction": _stiction_fraction(primary_signal, loose_mask, clip_mask),
            "rate_norm_z": None,
            "worst_anomaly_window": None,
            **sqc_dict,
        }

    # --- 1. Per-breath QC flags ---
    durs = b["duration_s"].to_numpy(float)
    excs = b["excursion"].to_numpy(float)
    clipped_arr = b["clipped"].astype(bool).to_numpy()
    censored_arr = b["event_censored"].astype(bool).to_numpy() if "event_censored" in b else np.zeros(n_breaths, bool)

    clean_exc_pool = excs[np.isfinite(excs) & ~clipped_arr & ~censored_arr & (excs > 0)]
    if not clean_exc_pool.size:
        clean_exc_pool = excs[np.isfinite(excs) & (excs > 0)]
    med_exc = float(np.median(clean_exc_pool)) if clean_exc_pool.size else np.nan
    amp_ratios = excs / med_exc if (np.isfinite(med_exc) and med_exc > 0) else np.ones(n_breaths, float)
    med_rate_bpm = float(np.nanmedian(b["inst_rate_bpm"].to_numpy(float)))

    flags_list: list[str] = []
    for i in range(n_breaths):
        fl: list[str] = []
        if clipped_arr[i]:
            fl.append("clipped")
        if censored_arr[i]:
            fl.append("motion_or_fault")
        if np.isfinite(amp_ratios[i]) and (amp_ratios[i] > 6.0 or amp_ratios[i] < 0.12):
            fl.append("amplitude_outlier")
        if np.isfinite(durs[i]) and durs[i] > 15.0:
            fl.append("long_cycle")
        if med_rate_bpm < 30.0 and np.isfinite(durs[i]) and durs[i] < 1.0:
            fl.append("short_cycle")
        flags_list.append(",".join(fl))

    b["qc_flags"] = pd.Series(flags_list, index=b.index, dtype="string")
    b["qc_pass"] = b["qc_flags"].eq("")
    n_qc_pass = int(b["qc_pass"].sum())

    # --- 2. Tail & signal-integrity summary statistics ---
    max_dur_i = int(np.nanargmax(durs))
    max_dur_s = float(durs[max_dur_i])
    max_dur_span = (float(b["start_s"].iat[max_dur_i]), float(b["end_s"].iat[max_dur_i]))
    n_gt12 = int(np.sum(durs > 12.0))
    n_gt15 = int(np.sum(durs > 15.0))
    short_frac = float(np.mean(durs < 1.2))

    max_amp_i = int(np.nanargmax(amp_ratios)) if np.isfinite(amp_ratios).any() else 0
    max_amp_ratio = float(amp_ratios[max_amp_i]) if np.isfinite(amp_ratios[max_amp_i]) else None
    max_amp_span = (float(b["start_s"].iat[max_amp_i]), float(b["end_s"].iat[max_amp_i]))

    motion_frac = float(scores.get("motion_fraction") or 0.0)
    n_motion_events = int((events["subtype"] == "motion").sum()) if not events.empty else 0
    n_censored = int(censored_arr.sum())
    n_clipped_breaths = int(clipped_arr.sum())
    snr = (
        float(sqc.resp_band_fraction)
        if sqc is not None
        else _resp_band_snr(primary_signal, primary_fs, loose_mask)
    )
    stiction = (
        _stiction_fraction(primary_signal, loose_mask, clip_mask)
        if primary_sensor in {"belt", "ac_belt", "rip"}
        else None
    )

    # Track worst anomaly window for auto-zooming in save_detection_report().
    worst_anomaly: tuple[str, float, float] | None = None

    # --- 3. Hard signal / setup fault warnings ---
    if n_clipped_breaths > 0 and float(clip_mask.mean()) <= 0.001:
        c_i = int(np.flatnonzero(clipped_arr)[0])
        c_span = _fmt_span(float(b["start_s"].iat[c_i]), float(b["end_s"].iat[c_i]))
        warnings.append(
            f"{n_clipped_breaths} clipped breath{'s' if n_clipped_breaths > 1 else ''} detected "
            f"(first at {c_span}) — clipped peak depths censored."
        )

    if max_amp_ratio is not None and max_amp_ratio >= 15.0:
        span_txt = _fmt_span(*max_amp_span)
        warnings.append(
            f"Extreme amplitude spike ({max_amp_ratio:.1f}× median tidal excursion at {span_txt}) — "
            "likely belt tug, posture shift, or motion artefact."
        )
        worst_anomaly = (f"Auto-flagged: {max_amp_ratio:.0f}× amplitude spike", *max_amp_span)

    if max_dur_s >= 20.0 or (n_gt15 >= 3 and n_gt15 / n_breaths > 0.03):
        # Check whether the longest cycle is already explained by a detected hold.
        hold_ev = events[events["event_type"] == "pause_or_hold"] if not events.empty else pd.DataFrame()
        covered_by_hold = False
        if not hold_ev.empty:
            covered_by_hold = bool(
                ((hold_ev["onset_s"] <= max_dur_span[1]) & (hold_ev["end_s"] >= max_dur_span[0])).any()
            )
        span_txt = _fmt_span(*max_dur_span)
        if max_dur_s >= 20.0 or not covered_by_hold:
            warnings.append(
                f"{n_gt15} cycle{'s' if n_gt15 != 1 else ''} {'exceeds' if n_gt15 == 1 else 'exceed'} 15 s "
                f"(max {max_dur_s:.1f} s at {span_txt}) — inspect for decoupled belt, dropout, or prolonged hold."
            )
            if worst_anomaly is None or max_dur_s >= 20.0:
                worst_anomaly = (f"Auto-flagged: {max_dur_s:.1f} s long cycle", *max_dur_span)

    spike_lift_db = float(sqc.spike_lift_db) if sqc is not None else 0.0
    if motion_frac > 0.04 or (spike_lift_db >= 12.0 and motion_frac > 0.015):
        warnings.append(
            f"Frequent motion artefacts ({n_motion_events} bursts, {100.0 * motion_frac:.1f}% of recording; "
            f"HF spike lift {spike_lift_db:+.1f} dB)."
        )
    elif spike_lift_db >= 14.0 and n_motion_events >= 1:
        warnings.append(
            f"Strong transient high-frequency spikes (mean/median HF lift {spike_lift_db:+.1f} dB; "
            f"{n_motion_events} motion burst{'s' if n_motion_events != 1 else ''}) — inspect for belt tugs."
        )

    # Continuous time-frequency SQI checks (calibrated across clean, noisy, hold, and dead-strap cohorts).
    if sqc is not None:
        if sqc.sqi_mean < 0.65 or sqc.low_sqi_fraction > 0.12:
            warnings.append(
                f"Degraded time-frequency signal quality (mean SQI {sqc.sqi_mean:.2f}, "
                f"10th pct {sqc.sqi_p10:.2f}, {100.0 * sqc.low_sqi_fraction:.1f}% low-SQI frames) — "
                "inspect spectrogram for dropouts, weak coupling, or broadband noise."
            )
            if worst_anomaly is None and len(sqc.sqi_trace):
                lo_i = int(np.argmin(sqc.sqi_trace))
                tc = float(sqc.stft_time_s[lo_i])
                worst_anomaly = (f"Auto-flagged: lowest SQI ({sqc.sqi_trace[lo_i]:.2f})", tc - 10.0, tc + 10.0)
        if sqc.sqi_mean >= 0.50 and sqc.f0_hz >= 0.08 and sqc.f0_prominence_db >= 4.0:
            f0_bpm = 60.0 * sqc.f0_hz
            abs_diff = abs(med_rate_bpm - f0_bpm)
            rel_diff = abs_diff / max(f0_bpm, 1.0)
            # Require > 3.5 bpm (~1.75 Welch bins at 30 s) so 1-bin quantization at slow rates
            # never fires a false mismatch warning.
            if rel_diff > 0.28 and abs_diff > 3.5 and n_breaths >= 12:
                warnings.append(
                    f"Detected breathing rate ({med_rate_bpm:.1f} bpm) disagrees with spectral fundamental "
                    f"({f0_bpm:.1f} bpm) — check for over-splitting, missed breaths, or harmonic locking."
                )
        for cs in sqc.cross_channels.values():
            if cs.kind == "respiratory" and cs.coh_at_f0 is not None:
                if cs.key == "thermistor":
                    if cs.coh_at_f0 < 0.25:
                        advisories.append(
                            f"Secondary thermistor shows weak coherence ({cs.coh_at_f0:.2f} at f0) with primary "
                            "respiration — common during mouth-breathing or overnight sleep displacement."
                        )
                elif cs.coh_at_f0 < 0.35:
                    warnings.append(
                        f"Low cross-channel coherence ({cs.coh_at_f0:.2f} at f0) between primary channel and "
                        f"{cs.label} — inspect secondary respiratory sensor for slip, decoupling, or timing offset."
                    )

    if med_rate_bpm < 30.0 and short_frac > 0.10 and n_breaths >= 12:
        warnings.append(
            f"{100.0 * short_frac:.1f}% of detected cycles are shorter than 1.2 s — "
            "check for cardiac-ripple splitting or high-frequency noise."
        )

    # Companion HR check (catches wrong fs and cardiac-lock).
    hr_bpm = _estimate_cardiac_hr_bpm(ecg, ecg_fs, is_ppg=False)
    if hr_bpm is None:
        hr_bpm = _estimate_cardiac_hr_bpm(ppg, ppg_fs, is_ppg=True)
    if hr_bpm is not None:
        if hr_bpm < 38.0 or hr_bpm > 135.0:
            warnings.append(
                f"Companion cardiac rate is implausible ({hr_bpm:.0f} bpm) — "
                "check sampling frequency (fs) or lead quality."
            )
        elif abs(med_rate_bpm - hr_bpm) / max(hr_bpm, 1.0) <= 0.08:
            warnings.append(
                f"Detected breathing rate ({med_rate_bpm:.1f} bpm) matches cardiac heart rate "
                f"({hr_bpm:.1f} bpm) — belt may be locked onto cardiogenic pulsation."
            )

    # Polarity contradiction against strong cardiac RSA.
    rsa_align = polarity.evidence.get("rsa_alignment") if polarity.evidence else None
    rsa_plv = polarity.evidence.get("rsa_plv") if polarity.evidence else None
    if (
        polarity_override
        and polarity.polarity in (-1, 1)
        and rsa_align is not None
        and rsa_plv is not None
        and rsa_plv >= 0.45
        and polarity.polarity * rsa_align < -0.45
    ):
        warnings.append(
            f"Supplied polarity ({polarity.polarity:+d}) opposes strong cardiac RSA "
            f"(alignment {rsa_align:+.2f}, PLV {rsa_plv:.2f}) — belt may be inverted."
        )

    # Mechanical stiction / coarse quantization on belts.
    if stiction is not None and stiction > 0.65:
        warnings.append(
            f"{100.0 * stiction:.0f}% of active samples have zero step change — "
            "indicates mechanical tape stiction or coarse quantization that can add timing lag."
        )
    elif stiction is not None and stiction > 0.45:
        advisories.append(
            f"{100.0 * stiction:.0f}% of active belt samples have zero step change — "
            "moderate quantization or tape stiction; check timing lag against airflow if available."
        )

    # Calibrated physical units sanity checks.
    if primary_sensor == "airflow" and "vt_l" in b and b["vt_l"].notna().any():
        med_vt = float(np.nanmedian(b["vt_l"].to_numpy(float)))
        if med_vt < 0.12 or med_vt > 1.8:
            warnings.append(
                f"Median airflow tidal volume is {med_vt:.2f} L (expected ~0.2–1.2 L) — "
                "check flow calibration units (must be L/s, not mL/s or L/min)."
            )
    if primary_sensor == "capnogram" and "etco2" in b and b["etco2"].notna().any():
        med_et = float(np.nanmedian(b["etco2"].to_numpy(float)))
        if med_et < 15.0 or med_et > 65.0:
            advisories.append(
                f"Median end-tidal CO2 is {med_et:.1f} native units (typical human range 28–45 mmHg) — "
                "signal may be in % CO2, kPa, or uncalibrated units."
            )

    # Low respiratory-band SNR (when not fast panting).
    if snr is not None and snr < 0.25 and med_rate_bpm < 35.0:
        warnings.append(
            f"Low respiratory-band SNR ({100.0 * snr:.0f}% of power in 0.08–0.70 Hz) — "
            "heavy drift, mains hum, or weak belt coupling."
        )

    # Implausibly high sigh rate (soft advisory above awake-task upper tail).
    sigh_rate = scores.get("sigh_rate_per_min")
    if sigh_rate is not None and np.isfinite(sigh_rate) and sigh_rate > 2.5 and n_breaths >= 30:
        advisories.append(
            f"High deep-breath / sigh rate ({sigh_rate:.2f}/min) — "
            "inspect whether motion or drift swings are inflating sigh detections."
        )

    # Dual-strap breath-count disagreement.
    if dual_strap_counts is not None:
        nc, na = dual_strap_counts
        if min(nc, na) >= 5 and abs(nc - na) / max(nc, na) > 0.20:
            warnings.append(
                f"Chest ({nc} breaths) and abdomen ({na} breaths) straps disagree on cycle count by >20% — "
                "inspect individual straps for slip or noise."
            )

    # --- 4. Normative resting advisories (NormativePrior) ---
    rate_z = (med_rate_bpm - norm_params["rate_mu"]) / max(norm_params["rate_sd"], 1e-6)
    if med_rate_bpm < 4.5 or med_rate_bpm > 45.0:
        warnings.append(
            f"Median breathing rate ({med_rate_bpm:.1f} bpm) is outside physiological resting bounds — "
            "confirm sampling rate (fs) or exercise/paced protocol."
        )
    elif abs(rate_z) > 2.5:
        direction = "above" if rate_z > 0 else "below"
        advisories.append(
            f"Median breathing rate ({med_rate_bpm:.1f} bpm) sits {abs(rate_z):.1f} SD {direction} "
            f"typical resting norms ({norm_params['rate_mu']:.1f} ± {norm_params['rate_sd']:.1f} bpm) — "
            "normal for paced, sleep, or active tasks; otherwise check fs."
        )

    med_duty = float(np.nanmedian(b["duty_cycle"].to_numpy(float))) if "duty_cycle" in b else np.nan
    if np.isfinite(med_duty) and (med_duty > 0.62 or med_duty < 0.20):
        advisories.append(
            f"Unusual inspiratory duty cycle ({med_duty:.2f}; typical rest 0.33–0.48) — "
            "check belt orientation or prolonged hold protocol."
        )

    if primary_sensor == "airflow" and "vt_l" in b and b["vt_l"].notna().any():
        med_vt = float(np.nanmedian(b["vt_l"].to_numpy(float)))
        if 0.12 <= med_vt <= 1.8:
            vt_z = (np.log(med_vt) - np.log(norm_params["vt_mu"])) / max(norm_params["vt_log_sd"], 1e-6)
            if abs(vt_z) > 2.5:
                advisories.append(
                    f"Median tidal volume ({med_vt:.2f} L) sits {vt_z:+.1f} SD from normative resting "
                    f"expectation ({norm_params['vt_mu']:.2f} L)."
                )

    qc_summary = {
        "n_breaths": n_breaths,
        "n_qc_pass": n_qc_pass,
        "qc_pass_fraction": float(n_qc_pass / n_breaths),
        "median_rate_bpm": med_rate_bpm,
        "max_duration_s": max_dur_s,
        "max_duration_span_s": max_dur_span,
        "n_long_cycles_gt12s": n_gt12,
        "n_long_cycles_gt15s": n_gt15,
        "short_cycle_lt1_2s_fraction": short_frac,
        "max_amplitude_ratio": max_amp_ratio,
        "max_amplitude_span_s": max_amp_span,
        "n_motion_events": n_motion_events,
        "n_censored_breaths": n_censored,
        "resp_band_snr": snr,
        "stiction_fraction": stiction,
        "companion_hr_bpm": hr_bpm,
        "rate_norm_z": float(rate_z),
        "norm_rate_mu_bpm": float(norm_params["rate_mu"]),
        "norm_rate_sd_bpm": float(norm_params["rate_sd"]),
        "worst_anomaly_window": worst_anomaly,
        **sqc_dict,
    }
    return b, warnings, advisories, qc_summary


def inspect_window(
    result: DetectionResult | AnnotationResult,
    start_s: float,
    end_s: float,
    *,
    signal: np.ndarray | None = None,
    fs: float | None = None,
    time_s: np.ndarray | None = None,
    output_path: str | Path | None = None,
    show_states: bool = True,
    show_spectral: bool = True,
    title: str | None = None,
) -> WindowInspection:
    """Compute summary statistics and render a focused QC plot for any [start_s, end_s] window."""
    if not (np.isfinite(start_s) and np.isfinite(end_s) and end_s > start_s):
        raise ValueError("Expected finite window bounds with end_s > start_s")

    is_unified = hasattr(result, "primary_signal") and hasattr(result, "primary_time_s")
    sig = result.primary_signal if (is_unified and signal is None) else (
        None if signal is None else np.asarray(signal, float)
    )
    t = result.primary_time_s if (is_unified and time_s is None) else np.asarray(
        result.traces["time_s"] if time_s is None else time_s, float
    )
    rate_hz = float(result.primary_fs if (is_unified and fs is None) else (
        fs if fs is not None else result.summary.get("sampling_rate_hz", 1.0)
    ))
    sensor = str(result.primary_channel if is_unified else result.summary.get("source_sensor", "belt"))
    if sig is None or len(sig) != len(t):
        raise ValueError("Waveform signal matching time_s is required for inspect_window()")

    pol_sign = result.polarity.polarity if result.polarity.polarity in (-1, 1) else 1
    plot_sig = sig * pol_sign

    m = (t >= start_s) & (t <= end_s)
    if m.sum() < 2:
        raise ValueError(f"Window [{start_s}, {end_s}] s contains fewer than 2 samples")

    tw, yw = t[m], plot_sig[m]
    clip_w = result.landmarks.clip_mask[m]
    loose_w = result.landmarks.loose_mask[m]
    states_w = result.landmarks.states[m]

    b_all = result.breaths
    b_win = b_all[(b_all["end_s"] >= start_s) & (b_all["start_s"] <= end_s)].copy() if not b_all.empty else b_all.copy()
    ev_all = result.events
    ev_win = ev_all[(ev_all["end_s"] >= start_s) & (ev_all["onset_s"] <= end_s)].copy() if not ev_all.empty else ev_all.copy()

    # Window amplitude relative to whole-run median breath excursion.
    run_med_exc = (
        float(np.nanmedian(b_all["excursion"].to_numpy(float)))
        if (not b_all.empty and b_all["excursion"].notna().any())
        else np.nan
    )
    win_ptp = float(np.nanmax(yw) - np.nanmin(yw)) if np.isfinite(yw).any() else np.nan
    amp_ratio = float(win_ptp / run_med_exc) if (np.isfinite(run_med_exc) and run_med_exc > 0) else None

    n_b = len(b_win)
    n_pass = int(b_win["qc_pass"].sum()) if ("qc_pass" in b_win and n_b) else n_b
    n_cens = int(b_win["event_censored"].sum()) if ("event_censored" in b_win and n_b) else 0
    win_sqc = (
        compute_spectral_qc(yw, rate_hz, time_s=tw, clip_mask=clip_w, loose_mask=loose_w)
        if (end_s - start_s) >= 16.0
        else None
    )
    parent_sqc = getattr(result, "spectral_qc", None)
    sqi_win_mean: float | None = None
    if parent_sqc is not None and len(parent_sqc.stft_time_s):
        pm = (parent_sqc.stft_time_s >= start_s) & (parent_sqc.stft_time_s <= end_s)
        if pm.any():
            sqi_win_mean = float(np.mean(parent_sqc.sqi_trace[pm]))
    if sqi_win_mean is None and win_sqc is not None:
        sqi_win_mean = float(win_sqc.sqi_mean)

    stats = {
        "start_s": float(start_s),
        "end_s": float(end_s),
        "duration_s": float(end_s - start_s),
        "n_samples": int(m.sum()),
        "usable_pct": float(100.0 * (1.0 - loose_w.mean())),
        "clipped_pct": float(100.0 * clip_w.mean()),
        "loose_pct": float(100.0 * loose_w.mean()),
        "n_breaths": n_b,
        "n_qc_pass_breaths": n_pass,
        "n_censored_breaths": n_cens,
        "median_duration_s": float(np.nanmedian(b_win["duration_s"])) if n_b else None,
        "max_duration_s": float(np.nanmax(b_win["duration_s"])) if n_b else None,
        "median_rate_bpm": float(np.nanmedian(b_win["inst_rate_bpm"])) if n_b else None,
        "median_ie_ratio": float(np.nanmedian(b_win["ie_ratio"])) if n_b else None,
        "max_peak_dwell_s": float(np.nanmax(b_win["peak_dwell_s"])) if n_b else None,
        "max_trough_dwell_s": float(np.nanmax(b_win["trough_dwell_s"])) if n_b else None,
        "window_ptp_over_run_median": amp_ratio,
        "window_sqi_mean": sqi_win_mean,
        "window_f0_bpm": (60.0 * win_sqc.f0_hz) if (win_sqc is not None and win_sqc.f0_hz > 0) else None,
        "window_spike_lift_db": float(win_sqc.spike_lift_db) if win_sqc is not None else None,
        "n_events": len(ev_win),
        "event_types": tuple(sorted(ev_win["event_type"].unique().tolist())) if not ev_win.empty else (),
    }

    import matplotlib.ticker as mticker
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    plot_spec = bool(show_spectral and (end_s - start_s) >= 20.0 and (win_sqc is not None or parent_sqc is not None))
    if plot_spec:
        fig = Figure(figsize=(12.0, 6.2), layout="constrained", facecolor="white")
        FigureCanvasAgg(fig)
        ax, ax_sp = fig.subplots(2, 1, sharex=True, gridspec_kw={"height_ratios": [1.35, 1.0]})
    else:
        fig = Figure(figsize=(12.0, 4.0), layout="constrained", facecolor="white")
        FigureCanvasAgg(fig)
        ax = fig.subplots(1, 1)
        ax_sp = None
    ax.set_facecolor(_BG)

    ok_y = np.isfinite(yw)
    y_lo, y_hi = (float(np.nanmin(yw)), float(np.nanmax(yw))) if ok_y.any() else (-1.0, 1.0)
    pad = 0.14 * max(y_hi - y_lo, 1e-6)
    ax.set_ylim(y_lo - pad, y_hi + pad)

    if show_states:
        ax.fill_between(tw, y_lo - pad, y_hi + pad, where=(states_w == 1), color="#bbf7d0", alpha=0.25, label="Inhale")
        ax.fill_between(tw, y_lo - pad, y_hi + pad, where=(states_w == -1), color="#fecaca", alpha=0.25, label="Exhale")
        ax.fill_between(tw, y_lo - pad, y_hi + pad, where=(states_w == 2), color="#fde68a", alpha=0.35, label="Peak dwell")
        ax.fill_between(tw, y_lo - pad, y_hi + pad, where=(states_w == 0), color="#bfdbfe", alpha=0.30, label="Trough dwell")

    if clip_w.any():
        ax.fill_between(tw, y_lo - pad, y_hi + pad, where=clip_w, color=_VERMILION, alpha=0.22, label="Rail clip")
    if loose_w.any():
        ax.fill_between(tw, y_lo - pad, y_hi + pad, where=loose_w, color="#64748b", alpha=0.28, label="Loose / bad signal")

    ax.plot(tw, yw, color=_INK, lw=1.2, zorder=4, label="Waveform")

    if n_b:
        st_t = b_win["start_s"].to_numpy(float)
        pk_t = b_win["insp_end_s"].to_numpy(float)
        st_in = st_t[(st_t >= start_s) & (st_t <= end_s)]
        pk_in = pk_t[(pk_t >= start_s) & (pk_t <= end_s)]
        if len(st_in):
            ax.scatter(st_in, np.interp(st_in, tw, yw), color=_BLUE, s=42, zorder=6, label="Breath start")
        if len(pk_in):
            ax.scatter(pk_in, np.interp(pk_in, tw, yw), color=_VERMILION, marker="s", s=34, zorder=6, label="Insp end")
        if "start_s_hdi_lo" in b_win:
            for row in b_win.itertuples():
                if start_s <= row.start_s <= end_s and np.isfinite(row.start_s_hdi_lo) and np.isfinite(row.start_s_hdi_hi):
                    ax.axvspan(max(start_s, row.start_s_hdi_lo), min(end_s, row.start_s_hdi_hi), color=_BLUE, alpha=0.14, lw=0, zorder=2)

    rate_txt = f"{stats['median_rate_bpm']:.1f} bpm" if stats["median_rate_bpm"] is not None else "n/a"
    max_txt = f"{stats['max_duration_s']:.1f} s" if stats["max_duration_s"] is not None else "n/a"
    amp_txt = f"{amp_ratio:.1f}×" if amp_ratio is not None else "n/a"
    sqi_txt = f"{sqi_win_mean:.2f}" if sqi_win_mean is not None else "n/a"
    ev_parts = [f"{r.subtype}" for r in ev_win.head(3).itertuples()]
    ev_txt = ", ".join(ev_parts) + ("..." if len(ev_win) > 3 else "") if ev_parts else "none"
    heading = title or f"Window QC ({sensor}, {start_s:.1f}–{end_s:.1f} s, {rate_hz:.0f} Hz)"
    ax.set_title(
        f"{heading}\nBreaths: {n_b} ({n_pass} QC pass) · Rate: {rate_txt} · Max cycle: {max_txt} · "
        f"Amp/med: {amp_txt} · SQI: {sqi_txt} · Usable: {stats['usable_pct']:.0f}% · Events: {ev_txt}",
        loc="left",
        fontsize=9.0,
        weight="bold",
        color=_INK,
    )
    if ax_sp is None:
        ax.set_xlabel("Time (s)", fontsize=9, color=_SLATE)
    ax.set_ylabel("Signal", fontsize=9, color=_SLATE)
    ax.set_xlim(start_s, end_s)
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(labelsize=8.2, colors=_SLATE)
    ax.legend(loc="upper right", ncol=4, fontsize=7.5, frameon=True, facecolor="white", framealpha=0.90)

    if ax_sp is not None:
        src_sqc = (
            parent_sqc
            if (
                parent_sqc is not None
                and ((parent_sqc.stft_time_s >= start_s) & (parent_sqc.stft_time_s <= end_s)).sum() >= 3
            )
            else win_sqc
        )
        ax_sp.set_facecolor("#0f172a")
        if src_sqc is not None and len(src_sqc.stft_time_s) >= 2 and len(src_sqc.stft_freq_hz) >= 2:
            tm = (src_sqc.stft_time_s >= start_s - 4.0) & (src_sqc.stft_time_s <= end_s + 4.0)
            if tm.sum() >= 2:
                ax_sp.pcolormesh(
                    src_sqc.stft_time_s[tm],
                    src_sqc.stft_freq_hz,
                    np.clip(src_sqc.stft_power_db[:, tm], -32.0, 6.0),
                    shading="auto",
                    cmap="magma",
                    vmin=-32.0,
                    vmax=6.0,
                )
                ax_sq = ax_sp.twinx()
                ax_sq.plot(src_sqc.stft_time_s[tm], src_sqc.sqi_trace[tm], color="#38bdf8", lw=1.6, label="SQI (0–1)")
                ax_sq.axhline(0.40, color="#fbbf24", ls=":", lw=0.9, alpha=0.85)
                ax_sq.set_ylim(-0.04, 1.08)
                ax_sq.set_yticks([0.0, 0.4, 1.0])
                ax_sq.set_ylabel("SQI", fontsize=8.5, color="#0284c7")
                ax_sq.tick_params(labelsize=7.8, colors="#0284c7")
                ax_sq.spines["top"].set_visible(False)
            f_hi_w = float(np.max(src_sqc.stft_freq_hz))
            ax_sp.set_yscale("log")
            ax_sp.set_ylim(0.05, max(1.0, f_hi_w))
            yticks = [h for h in (0.05, 0.1, 0.2, 0.3, 0.5, 1.0, 1.5, 2.5) if h <= max(1.0, f_hi_w) + 1e-6]
            ax_sp.set_yticks(yticks)
            ax_sp.yaxis.set_minor_locator(mticker.NullLocator())
            ax_sp.set_yticklabels([f"{h:g}" for h in yticks], fontsize=8.0, color=_SLATE)
        ax_sp.set_ylabel("Freq (Hz, log)", fontsize=8.5, color=_SLATE)
        ax_sp.set_xlabel("Time (s)", fontsize=9, color=_SLATE)
        ax_sp.set_xlim(start_s, end_s)
        ax_sp.tick_params(labelsize=8.2, colors=_SLATE)

    out = WindowInspection(float(start_s), float(end_s), stats, b_win, ev_win, fig)
    if output_path is not None:
        out.save(output_path)
    return out

