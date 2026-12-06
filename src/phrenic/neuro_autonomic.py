"""Electrodermal, respiratory muscle and electrophysiology forward sensors."""

import numpy as np
from scipy.signal import lfilter

from .sensors import _blink_onsets, _clock
from .types import Hardware, PhysiologicalState


def _setting(hw, name, default):
    value = getattr(hw, name, default)
    if not 0 <= value < np.inf:
        raise ValueError(f"{name} must be finite and nonnegative")
    return value


def _sample_rate(hw, name, default, minimum):
    fs = _setting(hw, name, default)
    if fs <= minimum:
        raise ValueError(f"{name} must exceed {minimum} Hz")
    return fs


def _qrs(t, beats):
    """Unit R peak with the Q and S deflections of the phrenic ECG template."""
    qrs = np.zeros_like(t)
    for beat in beats:
        lo, hi = t.searchsorted([beat - 0.08, beat + 0.09])
        age = t[lo:hi] - beat
        qrs[lo:hi] += (np.exp(-0.5 * (age / 0.012) ** 2)
                       - 0.17 * np.exp(-0.5 * ((age + 0.025) / 0.009) ** 2)
                       - 0.25 * np.exp(-0.5 * ((age - 0.028) / 0.012) ** 2))
    return qrs


def eda_from_state(
    state: PhysiologicalState, hardware: Hardware, rng: np.random.Generator,
) -> dict[str, np.ndarray]:
    """Skin conductance in µS, with event-locked SCRs and a slow tonic level."""
    fs = _sample_rate(hardware, "eda_fs_hz", 10.0, 0)
    t = _clock(state.protocol.duration_s, fs)
    baseline = _setting(hardware, "eda_tonic_us", 4.0)
    drift_gain = _setting(hardware, "eda_drift_us", 0.5)

    # Smooth the same breathwise arousal/depth drive used by the pupil.
    if state.depth_drift is None or not len(state.depth_drift):
        drift = np.sin(2 * np.pi * 0.025 * t + rng.uniform(0, 2 * np.pi))
    else:
        idx = np.searchsorted(state.depth_drift[:, 0], t, side="right") - 1
        drive = state.depth_drift[np.maximum(idx, 0), 1]
        decay = np.exp(-2 * np.pi * 0.035 / fs)
        drift, _ = lfilter([1 - decay], [1, -decay], drive, zi=[decay * drive[0]])
    tonic = np.maximum(0, baseline + drift_gain * drift)

    # The realised onset can precede the scheduled sigh cue by part of a breath.
    # The mechanics windows also retain a partial final sigh omitted from truth.
    if state.sigh_windows_s:
        sighs = [start for start, _ in state.sigh_windows_s]
    elif "is_sigh" in state.truth:
        sighs = state.truth.loc[state.truth["is_sigh"], "start_s"]
    else:
        sighs = state.protocol.sigh_times_s
    holds = [start for start, _ in state.protocol.hold_intervals_s]
    events = (
        (sighs, _setting(hardware, "eda_sigh_scr_us", 0.45)),
        (holds, _setting(hardware, "eda_hold_scr_us", 0.35)),
        (state.protocol.cue_times_s, _setting(hardware, "eda_cue_scr_us", 0.25)),
    )
    rise, decay = 1.5, 8.0
    peak_s = np.log(decay / rise) / (1 / rise - 1 / decay)
    peak = np.exp(-peak_s / decay) - np.exp(-peak_s / rise)
    phasic = np.zeros_like(t)
    for onsets, amplitude in events:
        for onset in onsets:
            lo, hi = t.searchsorted([onset, onset + 16 * decay])
            age = t[lo:hi] - onset
            phasic[lo:hi] += amplitude / peak * (np.exp(-age / decay) - np.exp(-age / rise))

    return {
        "eda_time_s": t,
        "eda_us": tonic + phasic + rng.normal(0, 0.01, len(t)),
        "eda_tonic_us": tonic,
        "eda_phasic_us": phasic,
    }


def _unit_band(spectrum, mask, n):
    """Realise a band of a noise spectrum at unit RMS on the synthesis grid."""
    band = np.fft.irfft(np.where(mask, spectrum, 0), n=n)
    rms = np.sqrt(np.mean(band ** 2))
    return band / rms if rms else band


def resp_emg_from_state(
    state: PhysiologicalState, hardware: Hardware, rng: np.random.Generator,
) -> dict[str, np.ndarray]:
    """Surface EMG in µV. Muscular effort persists against an occluded airway."""
    fs = _sample_rate(hardware, "emg_fs_hz", 250.0, 40)
    gain = _setting(hardware, "emg_gain_uv_per_cmh2o", 6.0)
    bleed = _setting(hardware, "emg_ecg_bleed_uv", 40.0)
    t = _clock(state.protocol.duration_s, fs)
    pressure = np.interp(t, state.latent_time_s, state.pmus)
    envelope = gain * np.sqrt(np.maximum(pressure, 0))

    # Draw the carrier on the electrode clock so the respiratory state's
    # lower sampling rate never limits the motor-unit bandwidth.
    n = max(len(t), int(np.ceil(2 * fs)))
    f = np.fft.rfftfreq(n, 1 / fs)
    spectrum = np.fft.rfft(rng.standard_normal(n))
    carrier = _unit_band(spectrum, (f >= 20) & (f <= 100), n)
    raw = envelope * carrier[:len(t)] + rng.normal(0, 0.5, len(t))
    if bleed:
        raw += bleed * _qrs(t, state.beats_s)
    return {"emg_time_s": t, "resp_emg_uv": raw, "resp_emg_env_uv": envelope}


def eeg_from_state(
    state: PhysiologicalState, hardware: Hardware, rng: np.random.Generator,
) -> dict[str, np.ndarray]:
    """Scalp EEG, EOG and phenomenological limbic iEEG in µV.

    HARP wake targets describe the clean 0.5–35 Hz scalp signal. Alpha and
    beta targets include the aperiodic power within their respective bands.
    Cardiac and ocular contamination are added on the observation clock.
    """
    fs = _sample_rate(hardware, "eeg_fs_hz", 250.0, 70)
    broad = _setting(hardware, "eeg_broadband_uv", 10.0)
    alpha = _setting(hardware, "eeg_alpha_uv", 3.3)
    beta = _setting(hardware, "eeg_beta_uv", 3.4)
    alpha_hz = _setting(hardware, "eeg_alpha_hz", 10.1)
    exponent = _setting(hardware, "eeg_1f_exponent", 1.1)
    scalp_depth = _setting(hardware, "eeg_nasal_pac_depth", 0.0)
    limbic_depth = _setting(hardware, "ieeg_nasal_pac_depth", 0.0)
    qrs_gain = _setting(hardware, "eeg_qrs_bleed_uv", 18.0)
    blink_gain = _setting(hardware, "eeg_blink_uv", 32.0)
    blink_rate = _setting(hardware, "pupil_blink_rate_per_min", 15.0)
    shift = getattr(hardware, "eeg_co2_alpha_shift_hz_per_mmhg", -0.08)
    if not np.isfinite(shift):
        raise ValueError("eeg_co2_alpha_shift_hz_per_mmhg must be finite")

    t = _clock(state.protocol.duration_s, fs)
    p = state.physiology
    co2 = np.interp(t, state.time_s, state.paco2_mmhg)
    hz = np.clip(alpha_hz + shift * (co2 - p.etco2_mmhg), 0, fs / 2)
    phase = rng.uniform(0, 2 * np.pi) + 2 * np.pi * np.cumsum(hz) / fs

    # Normalise flow by a nominal inspiratory flow, preserving oral bypass
    # and periods of occlusion at exactly zero nasal drive.
    flow = np.interp(t, state.latent_time_s, state.flow)
    mean_insp_flow = p.vt_l * p.rate_bpm / (60 * p.duty_cycle)
    nasal = (1 - p.oral_leak_frac) * np.clip(flow / mean_insp_flow, -1, 1)

    # Keep frequency resolution even when rendering only a few samples.
    n = max(len(t), int(np.ceil(4 * fs)))
    f = np.fft.rfftfreq(n, 1 / fs)
    spectrum = np.fft.rfft(rng.standard_normal(n))
    spectrum *= np.maximum(f, 0.5) ** (-0.5 * exponent)
    alpha_band = (f >= 8) & (f <= 12)
    beta_band = (f >= 13) & (f <= 30)
    other = (f >= 0.5) & (f <= 35) & ~(alpha_band | beta_band)
    # Low-frequency wake power contributes to total RMS, outside the 2–30 Hz
    # range used for the empirical aperiodic exponent fit.
    spectrum *= np.sqrt(1 + np.clip((2 - f) / 1.5, 0, 1) * 2)
    rest_uv = np.sqrt(max(0, broad ** 2 - alpha ** 2 - beta ** 2))
    scalp = rest_uv * _unit_band(spectrum, other, n)[:len(t)]
    # Split alpha power between its local peak and underlying noise floor.
    alpha_wave = np.sin(phase) + _unit_band(spectrum, alpha_band, n)[:len(t)] / np.sqrt(2)
    beta_wave = _unit_band(spectrum, beta_band, n)[:len(t)]
    scalp += np.maximum(0, 1 + scalp_depth * nasal) * (alpha * alpha_wave + beta * beta_wave)

    # The limbic channel models nasal amplitude modulation of theta and
    # gamma. These absolute amplitudes are illustrative, independent of HARP.
    limbic_spectrum = np.fft.rfft(rng.standard_normal(n))
    theta = _unit_band(limbic_spectrum, (f >= 4) & (f <= 8), n)[:len(t)]
    gamma = _unit_band(limbic_spectrum, (f > 35) & (f <= 75), n)[:len(t)]
    limbic = (8 * theta + 4 * gamma) * np.maximum(0, 1 + limbic_depth * nasal)

    if qrs_gain:
        scalp += qrs_gain * _qrs(t, state.beats_s)
    eog = rng.normal(0, 1, len(t))
    # EEG, EOG, and pupil share ocular blink onsets whenever rendered together
    # (centring the EOG peak near the midpoint of the ~0.15 s closed-lid gap).
    shared_onsets = getattr(state, "blink_onsets_s", None)
    if blink_rate == 0:
        centres = np.empty(0, dtype=float)
    elif shared_onsets is not None:
        centres = np.asarray(shared_onsets, dtype=float) + 0.075
    else:
        centres = _blink_onsets(state.protocol.duration_s, blink_rate, rng) + 0.075
    blink = np.zeros_like(t)
    for centre in centres:
        lo, hi = t.searchsorted([centre - 0.25, centre + 0.25])
        blink[lo:hi] += np.exp(-0.5 * ((t[lo:hi] - centre) / 0.055) ** 2)
    eog += 51 * blink
    scalp += blink_gain * blink
    return {"eeg_time_s": t, "eeg_uv": scalp, "eog_uv": eog,
            "ieeg_uv": limbic, "eeg_alpha_hz_inst": hz}
