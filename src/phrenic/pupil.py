"""Pupil diameter from respiratory expansion, vasomotor tone and slow arousal."""

import numpy as np
from scipy.signal import convolve, lfilter

from .sensors import _blink_onsets, _clock
from .types import Hardware, PhysiologicalState


def pupil_from_state(
    state: PhysiologicalState,
    hardware: Hardware,
    rng: np.random.Generator,
) -> dict[str, np.ndarray]:
    """Render clean and observed pupil diameter (mm) on the eye tracker's clock.

    The respiratory fraction sets the harmonic amplitude for a typical resting
    breath. Sigh onsets follow the realised breath windows, including a partial
    final breath. Holds enter through the underlying volume and flow.
    """
    return _render_pupil(
        hardware, rng, state.protocol.duration_s, state.fs, state.latent_time_s,
        state.volume, state.flow, state.physiology.vt_l, state.v_floor,
        state.ecg_time_s, state.mayer, state.depth_drift, state.sigh_windows_s,
        blink_onsets_s=getattr(state, "blink_onsets_s", None),
    )


def _iris_response(age):
    # Hoeks–Levelt gamma shape, scaled to unit peak at 1.1 s.
    u = age / 1.1
    return u ** 10.1 * np.exp(10.1 * (1 - u))


def _render_pupil(hw, rng, duration, fs, latent_time, volume, flow, vt, floor,
                  ecg_time, mayer, depth_drift, sigh_windows, *,
                  blink_onsets_s=None):
    if not (0 < hw.pupil_fs_hz < np.inf and 0 < hw.pupil_baseline_mm < np.inf):
        raise ValueError("Pupil sampling frequency and baseline diameter must be finite and positive")
    for name in ("pupil_resp_frac", "pupil_hippus_frac", "pupil_drift_frac",
                 "pupil_sigh_frac", "pupil_blink_rate_per_min"):
        if not 0 <= getattr(hw, name) < np.inf:
            raise ValueError(f"{name} must be finite and nonnegative")

    t = _clock(duration, hw.pupil_fs_hz)
    # Drive the iris from expansion and its rate of change. The flow term
    # advances the drive by part of a second, so the delayed diameter peak
    # falls in early expiration. Both inputs preserve sigh depth and holds.
    expansion = 2 * (volume - floor) / vt - 1
    respiratory = expansion + 0.55 * 2 * flow / vt
    # At quiet rest the first harmonic of this drive, after iris filtering,
    # has amplitude 1.10 per nominal tidal excursion.
    drive = (hw.pupil_resp_frac / 1.10) * respiratory
    drive += hw.pupil_hippus_frac * np.interp(latent_time, ecg_time, mayer)

    if depth_drift is None:
        # The analytic breath engine has no slow depth drive. Give its tonic
        # pupil a 0.025 Hz fluctuation on the same clock.
        drift = np.sin(2 * np.pi * 0.025 * latent_time + rng.uniform(0, 2 * np.pi))
    else:
        # Hold the current breath's slow drive until the next breath starts.
        idx = np.searchsorted(depth_drift[:, 0], latent_time, side="right") - 1
        drift = depth_drift[idx, 1]
        decay = np.exp(-2 * np.pi * 0.035 / fs)
        drift, _ = lfilter([1 - decay], [1, -decay], drift, zi=[decay * drift[0]])
    drive += hw.pupil_drift_frac * drift

    # Integrate on the physiology clock before sampling the camera. Constant
    # prehistory avoids an artificial pupil response to the recording onset.
    kernel = _iris_response(np.arange(1 + int(np.ceil(5 * fs))) / fs)
    kernel /= kernel.sum()
    response = convolve(drive - drive[0], kernel, mode="full")[:drive.size] + drive[0]
    fraction = np.interp(t, latent_time, response)
    if hw.pupil_sigh_frac:
        for start, _ in sigh_windows:
            onset = start + 0.15
            lo, hi = t.searchsorted([onset, onset + 5])
            fraction[lo:hi] += hw.pupil_sigh_frac * _iris_response(t[lo:hi] - onset)

    clean = hw.pupil_baseline_mm * (1 + fraction)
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
        measured[opens:hi] += hw.pupil_baseline_mm * rebound
    measured[mask] = np.nan
    return {
        "pupil_time_s": t,
        "pupil_diameter_mm": measured,
        "pupil_true_mm": clean,
        "pupil_blink_mask": mask,
    }
