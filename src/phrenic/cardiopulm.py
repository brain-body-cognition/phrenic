"""Arterial line, pulse oximeter and head IMU observations of shared physiology."""

import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq
from scipy.signal import lfilter

from .gas import _fresh_alveolar_flow
from .sensors import _clock, motion_artifact_wave
from .types import Hardware, PhysiologicalState


def _sensor_clock(state, rate):
    if not 0 < rate < np.inf:
        raise ValueError("Sensor sampling frequency must be finite and positive")
    return _clock(state.protocol.duration_s, rate)


# Fraction of the beat interval vs fraction of pulse pressure. The rebound
# after aortic valve closure gives a dicrotic notch on the descending limb.
_PULSE = PchipInterpolator(
    [0, 0.045, 0.13, 0.23, 0.36, 0.40, 0.47, 0.63, 0.82, 1],
    [0, 0.20, 1, 0.80, 0.49, 0.34, 0.44, 0.28, 0.12, 0],
)
_PULSE_MEAN = _PULSE.integrate(0, 1)


def bp_from_state(state: PhysiologicalState, hardware: Hardware,
                  rng: np.random.Generator) -> dict[str, np.ndarray]:
    """Render arterial pressure and interpolated beat envelopes, all in mmHg."""
    t = _sensor_clock(state, getattr(hardware, "bp_fs_hz", 100.0))
    sbp = getattr(hardware, "bp_sbp_mmhg", 119.0)
    dbp = getattr(hardware, "bp_dbp_mmhg", 61.0)
    mayer = getattr(hardware, "bp_mayer_mmhg", 0.67)
    dip = getattr(hardware, "bp_resp_dip_mmhg", 3.3)
    if not (0 < dbp < sbp < np.inf and 0 <= mayer < np.inf and 0 <= dip < np.inf):
        raise ValueError("Expected systolic > diastolic > 0 and nonnegative pressure amplitudes")

    beats = state.beats_s
    rr = 60 / state.physiology.heart_rate_bpm
    # Add flanking cycles to render the partial beats at recording boundaries.
    first_rr = beats[1] - beats[0] if beats.size >= 2 else rr
    last_rr = beats[-1] - beats[-2] if beats.size >= 2 else rr
    if beats.size:
        anchors = np.r_[beats[0] - first_rr, beats, beats[-1] + last_rr]
    else:
        anchors = np.array([-rr / 2, rr / 2])
    cycles = np.interp(t, anchors, np.arange(anchors.size))
    shape = _PULSE(cycles % 1) if beats.size else np.zeros_like(t)

    # bp_mayer_mmhg specifies SBP SD in the calibration band (0.07–0.13 Hz).
    # Roughly two-thirds of broadband driver RMS survives bandpass and beat sampling.
    slow = (mayer / 0.67) * np.interp(anchors, state.ecg_time_s, state.mayer)
    diastolic_gain = (0.37 / 0.67 - _PULSE_MEAN) / (1 - _PULSE_MEAN)
    expansion = np.interp(anchors, state.ecg_time_s, state.expansion)
    # Beat sampling misses part of the inspiratory extremum at resting HR.
    systolic_dip = -0.57 * dip * expansion
    pulse_pressure = (sbp - dbp) * (1 + 0.12 * max(0, state.physiology.arterial_stiffness - 1))
    high = dbp + pulse_pressure + slow + systolic_dip
    low = dbp + diastolic_gain * slow + 0.2 * systolic_dip
    systolic = np.interp(t, anchors, high)
    diastolic = np.interp(t, anchors, low)
    pressure = diastolic + (systolic - diastolic) * shape
    pressure += rng.normal(0, 10 * getattr(hardware, "noise_level", 0.01), t.size)
    return {
        "bp_time_s": t, "bp_mmhg": pressure, "bp_sbp_mmhg": systolic,
        "bp_dbp_mmhg": diastolic,
        "bp_map_mmhg": diastolic + (systolic - diastolic) * _PULSE_MEAN,
    }


def _saturation(pressure):
    """Severinghaus standard O2 dissociation curve (pressure in mmHg)."""
    binding = pressure ** 3 + 150 * pressure
    return 100 * binding / (binding + 23400)


def spo2_from_state(state: PhysiologicalState, hardware: Hardware,
                    rng: np.random.Generator) -> dict[str, np.ndarray]:
    """Render arterial PO2 and delayed, probe-averaged oxygen saturation.

    Arterial pressure is on the lung clock. Both saturation channels describe
    the peripheral probe, with noise and rounding applied only to its display.
    """
    t = _sensor_clock(state, getattr(hardware, "spo2_fs_hz", 1.0))
    baseline = getattr(hardware, "spo2_baseline_pct", 97.0)
    delay = getattr(hardware, "spo2_delay_s", 12.0)
    step = getattr(hardware, "spo2_quantize_pct", 1.0)
    if not (50 <= baseline < 100 and 0 <= delay < np.inf and 0 <= step < np.inf):
        raise ValueError("Expected baseline in [50, 100) and nonnegative probe delay and increment")
    # Invert the standard curve to personalise the resting oxygen tension.
    rest = brentq(lambda p: _saturation(p) - baseline, 0, 1e7)
    physiology = state.physiology
    fs = state.fs
    # Holds, obstructive efforts and periodic apnoeas all act through the
    # realised flow. An attempted breath behind a closed airway adds no O2.
    fresh = _fresh_alveolar_flow(state.flow, fs, physiology.dead_space_l)
    # Reference metabolic demand corresponds to 4.9 L/min fresh ventilation
    # at quiet rest. Shallow breaths or enlarged dead space reduce O2 delivery.
    quiet_vent = (0.50 - 0.15) * 14 / 60

    # A well-mixed lung oxygen store. Fresh air replenishes it towards an
    # inspired tension ~55 mmHg above the resting arterial value. Metabolic
    # uptake continues through apnoea. Integrate exactly for each flow sample.
    volume = physiology.v_alv_l
    gradient = 55.0
    uptake = gradient * quiet_vent / volume
    # Exchange with oxygenated blood buffers short changes in lung PO2.
    # A 60 s store time constant leaves a sustained ventilation deficit visible.
    wash_in = fresh / volume
    exchange = wash_in + 1 / 60
    fraction = -np.expm1(-exchange / fs)
    net_supply = (gradient * wash_in - uptake) * fraction / exchange
    oxygen = np.empty_like(fresh)
    p = rest
    for i, (gain, supply) in enumerate(zip(fraction, net_supply)):
        p = max(1.0, p + gain * (rest - p) + supply)
        oxygen[i] = p

    # Pulmonary mixing and probe averaging each smooth the individual breath.
    art_decay = np.exp(-1 / (0.8 * fs))
    arterial = rest + lfilter([1 - art_decay], [1, -art_decay], oxygen - rest)
    probe_tau_s = 4.0
    probe_decay = np.exp(-1 / (probe_tau_s * fs))
    averaged = baseline + lfilter([1 - probe_decay], [1, -probe_decay],
                                  _saturation(arterial) - baseline)
    clean = np.interp(t - delay, state.latent_time_s, averaged, left=baseline)
    # Optical measurement noise enters upstream of display averaging and rounding.
    noise = rng.normal(0, 20 * getattr(hardware, "noise_level", 0.01), t.size)
    display_decay = np.exp(-1 / (probe_tau_s * getattr(hardware, "spo2_fs_hz", 1.0)))
    measured = clean + lfilter([1 - display_decay], [1, -display_decay], noise)
    if step:
        measured = step * np.round(measured / step)
    return {
        "spo2_time_s": t, "spo2_pct": np.clip(measured, 50, 100), "spo2_true_pct": clean,
        "pao2_mmhg": np.interp(t, state.latent_time_s, arterial),
    }


def imu_from_state(state: PhysiologicalState, hardware: Hardware,
                   rng: np.random.Generator) -> dict[str, np.ndarray]:
    """Render dynamic (gravity-baseline removed) head acceleration and pitch rate."""
    t = _sensor_clock(state, getattr(hardware, "imu_fs_hz", 50.0))
    resp_acc = getattr(hardware, "imu_resp_acc_m_s2", 0.016)
    resp_gyro = getattr(hardware, "imu_resp_gyro_deg_s", 0.16)
    bcg_acc = getattr(hardware, "imu_bcg_acc_m_s2", 0.0074)
    burst_acc = getattr(hardware, "imu_fidget_peak_m_s2", 0.27)
    if not all(0 <= a < np.inf for a in (resp_acc, resp_gyro, bcg_acc, burst_acc)):
        raise ValueError("IMU amplitudes must be finite and nonnegative")

    # Nodding shifts the gravity projection with tidal excursion. Pitch rate
    # follows its derivative. Reference SDs are for a quiet 0.5 L breath.
    volume = np.interp(t, state.latent_time_s, state.volume)
    tilt = (volume - np.median(state.volume)) / 0.17
    rate = np.interp(t, state.latent_time_s, state.flow) / 0.26

    # Ejection and recoil form a biphasic SI-dominant pulse. At 68 bpm the
    # first two cardiac harmonics lie in the MULPA 0.7–2.5 Hz passband.
    # A unit-height pair has ~0.45 RMS there (32-bin ECG-locked template).
    recoil = np.zeros_like(t)
    for beat in state.beats_s:
        lo, hi = t.searchsorted([beat, beat + 0.75])
        age = t[lo:hi] - beat
        recoil[lo:hi] += (np.exp(-0.5 * ((age - 0.21) / 0.075) ** 2)
                          - np.exp(-0.5 * ((age - 0.43) / 0.075) ** 2))
    recoil *= bcg_acc / 0.45

    motion = state.motion_latent
    intervals = getattr(hardware, "motion_intervals_s", ())
    if motion is None and intervals:
        windows = [(round(a * state.fs), round((a + d) * state.fs)) for a, d in intervals]
        motion = motion_artifact_wave(state.latent_time_s, windows, state.fs)
    fidget = 0.0 if motion is None else np.interp(t, state.latent_time_s, motion) / 1.15
    burst = burst_acc * fidget

    # Unit direction vectors preserve the calibration of the two-axis norm.
    noise = getattr(hardware, "noise_level", 0.01)
    ap = 0.96 * resp_acc * tilt + 0.28 * recoil + 0.8 * burst
    si = 0.28 * resp_acc * tilt + 0.96 * recoil + 0.6 * burst
    pitch = resp_gyro * rate + (3.7 / 0.27) * burst
    return {
        "imu_time_s": t, "imu_acc_ap_m_s2": ap + rng.normal(0, 0.1 * noise, t.size),
        "imu_acc_si_m_s2": si + rng.normal(0, 0.1 * noise, t.size),
        "imu_gyro_pitch_deg_s": pitch + rng.normal(0, noise, t.size),
    }
