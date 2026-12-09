"""Two-timescale autonomic pupil model with Watson-Yellott scaling and PLR.

A fast parasympathetic pathway (gamma kernel) models respiratory modulation and
an asymmetric pupillary light reflex models light-evoked sphincter recruitment
and slower dark redilation; a slow sympathetic/arousal pathway (Hoeks-Levelt
kernel) models vasomotor ~0.10 Hz fluctuations, slow arousal drift, sighs, and
task or movie arousal. Excursions saturate smoothly inside anatomical limits.
"""

import numpy as np
from scipy.signal import convolve, lfilter

from .sensors import _blink_onsets, _clock
from .types import Hardware, PhysiologicalState

_ANATOMICAL_MIN_MM = 1.8
_ANATOMICAL_MAX_MM = 8.5
_DARK_HEADROOM_MM = 0.55


def watson_yellott_diameter_mm(
    luminance_cd_m2,
    *,
    field_area_deg2: float = 1000.0,
    age_years: float = 28.58,
    binocular: bool = True,
):
    """Steady-state pupil diameter (mm) from Watson & Yellott (2012).

    Combines luminance (cd/m^2), illuminated field area (deg^2), participant
    age (years, reference 28.58 y), and binocular vs monocular viewing.
    The adult linear age slope applies from age 20 upward (clamped at 20 y for
    younger ages; extrapolated above 83 y).
    """
    if not (0 < field_area_deg2 < np.inf):
        raise ValueError("field_area_deg2 must be finite and positive")
    if not (5.0 <= age_years <= 100.0):
        raise ValueError("age_years must be between 5 and 100")
    lum = np.asarray(luminance_cd_m2, dtype=float)
    if np.any(~np.isfinite(lum)) or np.any(lum < 0):
        raise ValueError("luminance_cd_m2 must be finite and nonnegative")
    eyes = 1.0 if binocular else 0.1
    flux = lum * field_area_deg2 * eyes
    x = np.power(flux / 846.0, 0.41)
    d_sd = 7.75 - 5.75 * (x / (x + 2.0))
    age_slope_y = max(float(age_years), 20.0)
    slope = 0.021323 - 0.0095623 * d_sd
    diameter = np.clip(d_sd + (age_slope_y - 28.58) * slope, _ANATOMICAL_MIN_MM, _ANATOMICAL_MAX_MM)
    return float(diameter) if np.ndim(luminance_cd_m2) == 0 else diameter


def luma_to_cd_m2(
    luma,
    *,
    ambient_cd_m2: float = 8.0,
    peak_cd_m2: float = 80.0,
    gamma: float = 2.2,
):
    """Map normalised video/screen luma in [0, 1] to display luminance in cd/m^2.

    Uses an sRGB-like power-law electro-optical transfer function plus an
    ambient room floor (ambient_cd_m2 + peak_cd_m2 * clip(luma, 0, 1)^gamma).
    """
    if not (0.0 <= ambient_cd_m2 < np.inf) or not (0.0 <= peak_cd_m2 < np.inf):
        raise ValueError("ambient_cd_m2 and peak_cd_m2 must be finite and nonnegative")
    if not (0.0 < gamma < np.inf):
        raise ValueError("gamma must be finite and positive")
    arr = np.asarray(luma, dtype=float)
    if np.any(~np.isfinite(arr)):
        raise ValueError("luma must be finite")
    lum = ambient_cd_m2 + peak_cd_m2 * np.power(np.clip(arr, 0.0, 1.0), gamma)
    return float(lum) if np.ndim(luma) == 0 else lum


def pupil_from_state(
    state: PhysiologicalState,
    hardware: Hardware,
    rng: np.random.Generator,
    *,
    luminance_cd_m2=None,
    luminance_mode: str = "linear",
    arousal_drive=None,
) -> dict[str, np.ndarray]:
    """Render clean and observed pupil diameter (mm) on the eye tracker's clock.

    Optional luminance_cd_m2 (cd/m^2) and arousal_drive (fractional sympathetic
    dilation drive) accept a scalar, a finite 1D array aligned to pupil_time_s
    or latent_time_s, or a (time_s, values) pair with strictly increasing
    timestamps. Set luminance_mode='step' for frame-held movie scene cuts.
    """
    return _render_pupil(
        hardware, rng, state.protocol.duration_s, state.fs, state.latent_time_s,
        state.volume, state.flow, state.physiology.vt_l, state.v_floor,
        state.ecg_time_s, state.mayer, state.depth_drift, state.sigh_windows_s,
        pmus=state.pmus,
        cue_times_s=state.protocol.cue_times_s,
        blink_onsets_s=getattr(state, "blink_onsets_s", None),
        luminance_cd_m2=luminance_cd_m2,
        luminance_mode=luminance_mode,
        arousal_drive=arousal_drive,
    )


def _gamma_shape(age, peak_s: float, order: float):
    """Unit-peak gamma impulse response peaking at peak_s seconds."""
    age_arr = np.asarray(age, dtype=float)
    u = np.maximum(age_arr, 0.0) / peak_s
    return np.where(age_arr > 0.0, (u ** order) * np.exp(order * (1.0 - u)), 0.0)


def _gamma_kernel(fs: float, peak_s: float, order: float) -> np.ndarray:
    horizon_s = max(4.0, 5.0 * peak_s)
    age = np.arange(1 + int(np.ceil(horizon_s * fs))) / fs
    kernel = _gamma_shape(age, peak_s, order)
    total = float(kernel.sum())
    return kernel / total if total > 0 else kernel


def _convolve_steady(signal: np.ndarray, kernel: np.ndarray) -> np.ndarray:
    # Constant prehistory avoids an artificial transient at recording onset.
    return convolve(signal - signal[0], kernel, mode="full")[:signal.size] + signal[0]


def _wander_wave(n: int, fs: float, rms_frac: float, exponent: float, rng: np.random.Generator) -> np.ndarray:
    """Band-limited 1/f^exponent spontaneous pupillary wander normalised to rms_frac."""
    if n < 2 or rms_frac <= 0.0:
        return np.zeros(n, dtype=float)
    f = np.fft.rfftfreq(n, 1.0 / fs)
    shape = 1.0 / (np.power(0.03 + f, exponent) * (1.0 + np.power(f / 3.0, 4.0)))
    shape[0] = 0.0
    norm = 2.0 * float(shape.sum()) - (float(shape[-1]) if n % 2 == 0 else 0.0)
    if norm <= 0.0:
        return np.zeros(n, dtype=float)
    spec = np.fft.rfft(rng.standard_normal(n)) * np.sqrt((rms_frac ** 2) * n * shape / norm)
    return np.fft.irfft(spec, n=n)


def _interp_validated(target_time: np.ndarray, t_in: np.ndarray, y_in: np.ndarray,
                      name: str, mode: str) -> np.ndarray:
    if t_in.ndim != 1 or y_in.ndim != 1 or t_in.size != y_in.size or t_in.size < 2:
        raise ValueError(f"{name} (time_s, values) pair must have matching 1D arrays of length >= 2")
    if not (np.all(np.isfinite(t_in)) and np.all(np.isfinite(y_in))):
        raise ValueError(f"{name} timestamps and values must be finite")
    if not np.all(np.diff(t_in) > 0):
        raise ValueError(f"{name} timestamps must be strictly increasing")
    if mode == "linear":
        return np.interp(target_time, t_in, y_in)
    if mode == "step":
        idx = np.clip(np.searchsorted(t_in, target_time, side="right") - 1, 0, y_in.size - 1)
        return y_in[idx]
    raise ValueError(f"Unknown interpolation mode {mode!r}; expected 'linear' or 'step'")


def _resolve_series(values, latent_time: np.ndarray, pupil_time: np.ndarray,
                    name: str, *, mode: str = "linear"):
    """Map a scalar, 1D array, or strictly increasing (time_s, values) pair onto latent_time."""
    if values is None:
        return None
    if mode not in ("linear", "step"):
        raise ValueError(f"Unknown mode {mode!r} for {name}; expected 'linear' or 'step'")
    if np.ndim(values) == 0:
        val = float(values)
        if not np.isfinite(val):
            raise ValueError(f"{name} must be finite")
        return np.full(latent_time.size, val, dtype=float)
    if isinstance(values, tuple) and len(values) == 2:
        t_in = np.asarray(values[0], dtype=float)
        y_in = np.asarray(values[1], dtype=float)
        return _interp_validated(latent_time, t_in, y_in, name, mode)
    arr = np.asarray(values, dtype=float)
    if arr.ndim == 2 and arr.shape[1] == 2 and arr.shape[0] >= 2:
        return _interp_validated(latent_time, arr[:, 0], arr[:, 1], name, mode)
    if arr.ndim == 1:
        if not np.all(np.isfinite(arr)):
            raise ValueError(f"{name} values must be finite")
        if arr.size == pupil_time.size:
            return _interp_validated(latent_time, pupil_time, arr, name, mode)
        if arr.size == latent_time.size:
            return arr.copy()
    raise ValueError(f"{name} must be a scalar, 1D array matching pupil/latent clock, or (time_s, values) pair")


def _plr_dynamics(
    target_mm: np.ndarray,
    fs: float,
    *,
    delay_s: float = 0.20,
    tau_constrict_s: float = 0.22,
    tau_redilate_s: float = 0.65,
) -> np.ndarray:
    """Asymmetric pupillary light reflex: fast constriction, slower redilation (Loewenfeld, 1993)."""
    n = target_mm.size
    shift = round(delay_s * fs)
    if shift > 0:
        delayed = np.empty_like(target_mm)
        delayed[:shift] = target_mm[0]
        delayed[shift:] = target_mm[:-shift]
    else:
        delayed = target_mm
    dt = 1.0 / fs
    a_c = 1.0 - float(np.exp(-dt / tau_constrict_s))
    a_r = 1.0 - float(np.exp(-dt / tau_redilate_s))
    out = np.empty(n, dtype=float)
    y = float(delayed[0])
    out[0] = y
    for i in range(1, n):
        diff = float(delayed[i]) - y
        y += (a_c if diff < 0.0 else a_r) * diff
        out[i] = y
    return out


def _soft_iris_bounds(
    d_eq: np.ndarray,
    delta_mm: np.ndarray,
    d_min: float,
    d_max: float,
) -> np.ndarray:
    """Smoothly saturate diameter changes strictly inside anatomical stops [d_min, d_max]."""
    d_base = np.clip(d_eq, d_min, d_max)
    h_up = np.maximum(0.0, d_max - d_base)
    h_dn = np.maximum(0.0, d_base - d_min)
    h = np.where(delta_mm >= 0.0, h_up, h_dn)
    safe_h = np.where(h > 0.0, h, 1.0)
    ratio = delta_mm / safe_h
    sat = np.where(h > 0.0, delta_mm / np.power(1.0 + ratio ** 4, 0.25), 0.0)
    return np.clip(d_base + sat, d_min, d_max)


def _respiratory_drive(drive_mode: str, volume: np.ndarray, flow: np.ndarray,
                       vt: float, floor: float, pmus: np.ndarray | None) -> np.ndarray:
    expansion = 2.0 * (volume - floor) / vt - 1.0
    if drive_mode == "volume":
        # Quiet-rest 14-15 bpm first-harmonic gain of the 0.50 s fast kernel is ~0.91.
        return expansion / 0.91
    if drive_mode == "volume_flow":
        # Legacy expansion + flow-lead input (pair with pupil_symp_resp_share=1.0 for pre-0.6 behaviour).
        return (expansion + 0.55 * 2.0 * flow / vt) / 1.10
    if drive_mode == "pmus":
        if pmus is None:
            raise ValueError("pupil_resp_drive='pmus' requires mechanics state with pmus")
        centered = pmus - float(np.median(pmus))
        half_span = 0.5 * float(np.quantile(centered, 0.95) - np.quantile(centered, 0.05))
        return centered / max(half_span, 1e-6)
    if drive_mode == "flow":
        scale = float(np.quantile(np.abs(flow), 0.95))
        return flow / max(scale, 1e-6)
    raise ValueError(f"Unknown pupil_resp_drive {drive_mode!r}; expected 'volume', 'pmus', 'flow', or 'volume_flow'")


def _render_pupil(hw, rng, duration, fs, latent_time, volume, flow, vt, floor,
                  ecg_time, mayer, depth_drift, sigh_windows, *,
                  pmus=None, cue_times_s=(), blink_onsets_s=None,
                  luminance_cd_m2=None, luminance_mode: str = "linear",
                  arousal_drive=None):
    if not (0 < hw.pupil_fs_hz < np.inf):
        raise ValueError("Pupil sampling frequency must be finite and positive")
    if not (_ANATOMICAL_MIN_MM <= hw.pupil_baseline_mm <= _ANATOMICAL_MAX_MM):
        raise ValueError(f"pupil_baseline_mm must lie in [{_ANATOMICAL_MIN_MM}, {_ANATOMICAL_MAX_MM}] mm")
    for name in ("pupil_resp_frac", "pupil_hippus_frac", "pupil_drift_frac",
                 "pupil_sigh_frac", "pupil_cue_frac", "pupil_wander_frac",
                 "pupil_wander_exponent", "pupil_blink_rate_per_min"):
        if not 0 <= getattr(hw, name) < np.inf:
            raise ValueError(f"{name} must be finite and nonnegative")
    for name in ("pupil_para_peak_s", "pupil_para_order", "pupil_symp_peak_s", "pupil_symp_order"):
        if not 0 < getattr(hw, name) < np.inf:
            raise ValueError(f"{name} must be finite and positive")
    if not 0.0 <= hw.pupil_symp_resp_share <= 1.0:
        raise ValueError("pupil_symp_resp_share must lie in [0, 1]")

    t = _clock(duration, hw.pupil_fs_hz)
    age_eff = 28.58 if hw.pupil_age_years is None else float(hw.pupil_age_years)
    d_min = _ANATOMICAL_MIN_MM
    # Separate mean dark-adapted equilibrium from individual anatomical ceiling so
    # dark-room arousal dilation retains realistic headroom while staying bounded.
    d_dark_mean = float(watson_yellott_diameter_mm(
        0.0, field_area_deg2=hw.pupil_field_area_deg2,
        age_years=age_eff, binocular=hw.pupil_binocular,
    ))
    d_max = min(_ANATOMICAL_MAX_MM, d_dark_mean + _DARK_HEADROOM_MM)

    lum_trace = _resolve_series(luminance_cd_m2, latent_time, t, "luminance_cd_m2", mode=luminance_mode)
    if lum_trace is not None:
        d_target = watson_yellott_diameter_mm(
            lum_trace, field_area_deg2=hw.pupil_field_area_deg2,
            age_years=age_eff, binocular=hw.pupil_binocular,
        )
        d_eq_lat = _plr_dynamics(d_target, fs)
        d_eq = np.interp(t, latent_time, d_eq_lat)
    elif hw.pupil_luminance_cd_m2 is not None:
        d0 = float(watson_yellott_diameter_mm(
            hw.pupil_luminance_cd_m2, field_area_deg2=hw.pupil_field_area_deg2,
            age_years=age_eff, binocular=hw.pupil_binocular,
        ))
        d_eq = np.full(t.size, d0, dtype=float)
    elif hw.pupil_age_years is not None:
        age_slope_y = max(age_eff, 20.0)
        slope = 0.021323 - 0.0095623 * hw.pupil_baseline_mm
        d0 = float(np.clip(hw.pupil_baseline_mm + (age_slope_y - 28.58) * slope, d_min, d_max))
        d_eq = np.full(t.size, d0, dtype=float)
    else:
        d_eq = np.full(t.size, hw.pupil_baseline_mm, dtype=float)

    resp_norm = _respiratory_drive(hw.pupil_resp_drive, volume, flow, vt, floor, pmus)
    resp_drive = hw.pupil_resp_frac * resp_norm
    para_drive = (1.0 - hw.pupil_symp_resp_share) * resp_drive
    symp_drive = hw.pupil_symp_resp_share * resp_drive
    symp_drive = symp_drive + hw.pupil_hippus_frac * np.interp(latent_time, ecg_time, mayer)

    if depth_drift is None:
        # The analytic breath engine has no slow depth drive. Give its tonic pupil a 0.025 Hz wave.
        drift = np.sin(2 * np.pi * 0.025 * latent_time + rng.uniform(0, 2 * np.pi))
    else:
        idx = np.searchsorted(depth_drift[:, 0], latent_time, side="right") - 1
        drift = depth_drift[idx, 1]
        decay = np.exp(-2 * np.pi * 0.035 / fs)
        drift, _ = lfilter([1 - decay], [1, -decay], drift, zi=[decay * drift[0]])
    symp_drive = symp_drive + hw.pupil_drift_frac * drift

    arousal_lat = _resolve_series(arousal_drive, latent_time, t, "arousal_drive", mode="linear")
    if arousal_lat is not None:
        symp_drive = symp_drive + arousal_lat

    para_kernel = _gamma_kernel(fs, hw.pupil_para_peak_s, hw.pupil_para_order)
    symp_kernel = _gamma_kernel(fs, hw.pupil_symp_peak_s, hw.pupil_symp_order)
    para_resp = _convolve_steady(para_drive, para_kernel) if np.any(para_drive) else np.zeros_like(para_drive)
    symp_resp = _convolve_steady(symp_drive, symp_kernel) if np.any(symp_drive) else np.zeros_like(symp_drive)

    fraction = np.interp(t, latent_time, para_resp + symp_resp)
    if hw.pupil_wander_frac:
        fraction = fraction + _wander_wave(
            t.size, hw.pupil_fs_hz, hw.pupil_wander_frac, hw.pupil_wander_exponent, rng
        )
    if hw.pupil_sigh_frac:
        pulse_horizon = max(5.0, 5.0 * hw.pupil_symp_peak_s)
        for start, _ in sigh_windows:
            onset = start + 0.15
            lo, hi = t.searchsorted([onset, onset + pulse_horizon])
            fraction[lo:hi] += hw.pupil_sigh_frac * _gamma_shape(
                t[lo:hi] - onset, hw.pupil_symp_peak_s, hw.pupil_symp_order
            )
    if hw.pupil_cue_frac and cue_times_s:
        pulse_horizon = max(5.0, 5.0 * hw.pupil_symp_peak_s)
        for cue in cue_times_s:
            onset = float(cue) + 0.15
            lo, hi = t.searchsorted([onset, onset + pulse_horizon])
            fraction[lo:hi] += hw.pupil_cue_frac * _gamma_shape(
                t[lo:hi] - onset, hw.pupil_symp_peak_s, hw.pupil_symp_order
            )

    clean = _soft_iris_bounds(d_eq, d_eq * fraction, d_min, d_max)
    measured = clean.copy()
    mask = np.zeros(t.size, dtype=bool)
    # Homogeneous Poisson onsets (or shared onsets from state when paired with EOG/EEG).
    # Missing frames and the small post-blink rebound have separate support.
    if hw.pupil_blink_rate_per_min == 0:
        onsets = np.empty(0, dtype=float)
    elif blink_onsets_s is not None:
        onsets = np.asarray(blink_onsets_s, dtype=float)
    else:
        onsets = _blink_onsets(duration, hw.pupil_blink_rate_per_min, rng)
    for onset in onsets:
        width = np.clip(rng.normal(0.15, 0.03), 0.08, 0.24)
        lo, opens, hi = t.searchsorted([onset, onset + width, onset + 2.75])
        mask[lo:opens] = True
        age = t[opens:hi] - onset
        rebound = (0.009 * np.exp(-0.5 * ((age - 0.75) / 0.18) ** 2)
                   - 0.010 * np.exp(-0.5 * ((age - 1.25) / 0.30) ** 2))
        measured[opens:hi] = _soft_iris_bounds(measured[opens:hi], d_eq[opens:hi] * rebound, d_min, d_max)
    measured[mask] = np.nan
    return {
        "pupil_time_s": t,
        "pupil_diameter_mm": measured,
        "pupil_true_mm": clean,
        "pupil_blink_mask": mask,
    }

