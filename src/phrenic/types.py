"""Typed configuration and shared physiological state objects for phrenic.

Separating Physiology (latent biological parameters theta), Protocol (task or
perturbation schedule), and Hardware (observable sensor selection and nuisance
parameters nu) gives simulation-based inference a clean latent/nuisance boundary
and lets new sensors plug directly into PhysiologicalState.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass, fields, replace

import numpy as np
import pandas as pd

from .presets import MECHANICS_PRESETS, PRESET_SHARED_DEFAULTS


@dataclass(frozen=True)
class Physiology:
    """Latent biological parameters (theta) of the respiratory-cardiovascular system."""

    # Rhythm, variability, and quiet-rest control
    rate_bpm: float = 14.0
    rate_sd_bpm: float = 1.0
    duty_cycle: float = 0.40
    vt_l: float = 0.50
    vt_cv: float = 0.08
    ar1_phi: float = 0.25
    ar1_phi_depth: float = 0.50
    drift_amp_frac: float = 0.06
    post_sigh_pause_s: float = 0.50
    post_sigh_scale: float = 0.85

    # Lung mechanics, active breath shaping, and chest wall
    resistance_cmh2o_s_l: float = 4.0
    rohrer_k2: float = 1.5
    compliance_l_cmh2o: float = 0.10
    exp_resistance_ratio: float = 1.0
    volume_resistance_slope: float = 0.0
    insp_drive_exp: float = 0.60
    braking_tau_s: float = 0.44
    exp_active_hold_frac: float = 0.0
    ventilation_heterogeneity: float = 0.0
    peak_pmus_cmh2o: float | None = None
    rc_fraction: float = 0.40
    rc_ab_lag_s: float = -0.16

    # Gas exchange & closed-loop CO2 chemoreflex (chemo_gain=0.0 -> open-loop)
    chemo_gain: float = 0.0
    chemo_delay_s: float = 4.0
    chemo_tau_s: float = 18.0
    etco2_mmhg: float = 38.0
    dead_space_l: float = 0.15
    v_alv_l: float = 2.8
    v_store_l: float = 18.0
    cardiac_output_l_min: float = 5.0
    oral_leak_frac: float = 0.0

    # Cardiovascular & neurovascular coupling
    heart_rate_bpm: float = 68.0
    rsa_amp_bpm: float = 3.0
    mayer_amp_bpm: float = 2.5
    ppg_pwa_scale: float = 1.0
    arterial_stiffness: float = 1.0
    cvr_pct_per_mmhg: float = 0.45
    bold_lag_s: float = 5.0
    bold_tau_s: float = 3.5

    # Optional prescribed sleep/periodic regimes
    periodic_cycle_s: float = 0.0
    periodic_apnoea_frac: float = 0.25
    obstructive_period_s: float = 0.0
    obstructive_duration_s: float = 12.0

    # Opt-in autonomic responses: HR fall per mmHg MAP rise, and fractional
    # peripheral resistance rise per mmHg PaCO2 above the resting set point.
    baroreflex_gain_bpm_per_mmhg: float = 0.0
    symp_vasoconstriction_gain: float = 0.0

    @classmethod
    def from_preset(cls, preset: str = "quiet_rest", **overrides: float | None) -> Physiology:
        """Construct Physiology from a named preset plus optional keyword overrides."""
        if preset not in MECHANICS_PRESETS:
            names = ", ".join(MECHANICS_PRESETS)
            raise ValueError(f"Unknown preset {preset!r}; expected one of: {names}")
        valid_names = {f.name for f in fields(cls)}
        merged: dict[str, float | None] = {}
        for src in (MECHANICS_PRESETS[preset], PRESET_SHARED_DEFAULTS.get(preset, {})):
            for k, v in src.items():
                if k in valid_names:
                    merged[k] = float(v)
        for k, v in overrides.items():
            if k not in valid_names:
                raise ValueError(f"Unknown Physiology parameter {k!r}")
            if v is not None:
                merged[k] = float(v)
        if overrides.get("ar1_phi") is not None and overrides.get("ar1_phi_depth") is None:
            merged["ar1_phi_depth"] = float(overrides["ar1_phi"])
        return cls(**merged)

    def with_updates(self, **overrides: float | None) -> Physiology:
        """Return a copy with selected biological parameters updated."""
        valid_names = {f.name for f in fields(self)}
        clean = {}
        for k, v in overrides.items():
            if k not in valid_names:
                raise ValueError(f"Unknown Physiology parameter {k!r}")
            if v is not None:
                clean[k] = float(v)
        return replace(self, **clean)

    def to_dict(self) -> dict[str, float | None]:
        """Return a plain dictionary of biological parameters."""
        return asdict(self)


@dataclass(frozen=True)
class Protocol:
    """Recording window and experimental perturbation schedule."""

    duration_s: float = 180.0
    fs: float = 100.0
    sigh_times_s: tuple[float, ...] = ()
    sigh_scale: float = 2.2
    swallow_times_s: tuple[float, ...] = ()
    hold_intervals_s: tuple[tuple[float, float], ...] = ()
    hold_phase: str = "trough"
    obstructive_intervals_s: tuple[tuple[float, float], ...] = ()
    # Optional inhaled CO2 blocks: (start_s, duration_s, inspired_rise_mmhg)
    inspired_co2_blocks_s: tuple[tuple[float, float, float], ...] = ()
    # Optional task cues for phase-coupled breath-clock entrainment
    cue_times_s: tuple[float, ...] = ()
    cue_strength: float = 0.0
    cue_target_phase: float = 0.40


@dataclass(frozen=True)
class Hardware:
    """Observable sensor selection and measurement/nuisance parameters (nu)."""

    # None renders the default sensor set; pass a tuple (e.g. ("ac_belt", "mri_b0", "ppg"))
    # to render only selected adapters cleanly and cheaply.
    sensors: tuple[str, ...] | None = None
    ac_highpass_hz: float = 0.05
    belt_clip_quantile: float | None = None
    rip_stiction_fraction: float = 0.0
    loose_intervals_s: tuple[tuple[float, float], ...] = ()
    motion_intervals_s: tuple[tuple[float, float], ...] = ()
    mri_tr_s: float = 1.5
    mri_shots_per_tr: int = 8
    mri_pe_scale_mm_per_l: float = 1.2
    mri_polarity: int = 1
    ecg_fs: float = 500.0
    qrs_mod_depth: float = 0.20
    ectopic_rate_per_min: float = 0.0
    capno_delay_s: float = 2.0
    thermistor_tau_s: float = 0.70
    noise_level: float = 0.01
    fnirs_fs_hz: float = 12.5
    fnirs_wavelengths_nm: tuple[float, float] = (760.0, 850.0)
    fnirs_short_mm: float = 8.0
    fnirs_long_mm: float = 35.0
    fnirs_dpf: float = 6.0
    fnirs_short_long_hbr_lag_deg: float = 55.0
    fnirs_mayer_scale: float = 1.0
    pupil_fs_hz: float = 50.0
    pupil_baseline_mm: float = 4.06
    pupil_resp_frac: float = 0.0045
    pupil_hippus_frac: float = 0.015
    pupil_drift_frac: float = 0.04
    pupil_sigh_frac: float = 0.0
    pupil_blink_rate_per_min: float = 15.0
    pupil_para_peak_s: float = 0.50
    pupil_para_order: float = 4.0
    pupil_symp_peak_s: float = 1.1
    pupil_symp_order: float = 10.1
    pupil_resp_drive: str = "volume"
    pupil_symp_resp_share: float = 0.0
    pupil_luminance_cd_m2: float | None = None
    pupil_field_area_deg2: float = 1000.0
    pupil_age_years: float | None = None
    pupil_binocular: bool = True
    pupil_cue_frac: float = 0.0
    pupil_wander_frac: float = 0.0
    pupil_wander_exponent: float = 2.0
    bp_fs_hz: float = 100.0
    bp_sbp_mmhg: float = 119.0
    bp_dbp_mmhg: float = 61.0
    bp_mayer_mmhg: float = 0.67
    bp_resp_dip_mmhg: float = 3.3
    spo2_fs_hz: float = 1.0
    spo2_baseline_pct: float = 97.0
    spo2_delay_s: float = 12.0
    spo2_quantize_pct: float = 1.0
    imu_fs_hz: float = 50.0
    imu_resp_acc_m_s2: float = 0.016
    imu_resp_gyro_deg_s: float = 0.16
    imu_bcg_acc_m_s2: float = 0.0074
    imu_fidget_peak_m_s2: float = 0.27
    eda_fs_hz: float = 10.0
    eda_tonic_us: float = 4.0
    eda_drift_us: float = 0.5
    eda_sigh_scr_us: float = 0.45
    eda_hold_scr_us: float = 0.35
    eda_cue_scr_us: float = 0.25
    emg_fs_hz: float = 250.0
    emg_gain_uv_per_cmh2o: float = 6.0
    emg_ecg_bleed_uv: float = 40.0
    eeg_fs_hz: float = 250.0
    eeg_broadband_uv: float = 10.0
    eeg_alpha_uv: float = 3.3
    eeg_beta_uv: float = 3.4
    eeg_alpha_hz: float = 10.1
    eeg_1f_exponent: float = 1.1
    eeg_nasal_pac_depth: float = 0.0
    ieeg_nasal_pac_depth: float = 0.0
    eeg_qrs_bleed_uv: float = 18.0
    eeg_blink_uv: float = 32.0
    eeg_co2_alpha_shift_hz_per_mmhg: float = -0.08

    # RMS in units of clean signal SD, except absolute MRI head drift (mm).
    postural_drift_scale: float = 0.0
    pink_noise_scale: float = 0.0
    mri_head_drift_mm: float = 0.0
    polarity_flip: bool = False
    dual_rail_clip_quantile: float | None = None  # Upper quantile; lower is 1-q.
    ppg_device_delay_s: float = 0.0  # Extra ECG-to-PPG latency after physiological transit.

    def __post_init__(self):
        if not np.isfinite(self.ppg_device_delay_s) or self.ppg_device_delay_s < 0:
            raise ValueError("ppg_device_delay_s must be finite and nonnegative")
        for scale in (self.postural_drift_scale, self.pink_noise_scale, self.mri_head_drift_mm):
            if not np.isfinite(scale) or scale < 0:
                raise ValueError("Hardware background scales must be finite and nonnegative")
        q = self.dual_rail_clip_quantile
        if q is not None and not 0.5 < q < 1.0:
            raise ValueError("dual_rail_clip_quantile must lie in (0.5, 1)")

    @classmethod
    def sample_stochastic(cls, rng: np.random.Generator, sensors: tuple[str, ...] | None = None,
                          *, duration_s: float = 180.0) -> Hardware:
        """Draw recording-level nuisance parameters for SBI domain randomisation.

        The ranges are simulation priors, not estimated HARP device frequencies.
        Pass the protocol duration to place loose-strap episodes inside the recording.
        """
        if not np.isfinite(duration_s) or duration_s <= 0:
            raise ValueError("duration_s must be finite and positive")
        selected = None if sensors is None else tuple(sensors)
        has_belt = selected is None or bool({"ac_belt", "rip"}.intersection(selected))
        has_impedance = selected is None or "impedance" in selected
        loose = ()
        if has_belt and rng.random() < 0.30:
            length = min(duration_s * 0.25, rng.uniform(2, 12))
            loose = ((float(rng.uniform(0, duration_s - length)), float(length)),)
        return cls(
            sensors=selected, noise_level=10 ** rng.uniform(-2.7, -0.8),
            postural_drift_scale=10 ** rng.uniform(-1.4, -0.25),
            pink_noise_scale=10 ** rng.uniform(-2.0, -0.7),
            mri_head_drift_mm=(10 ** rng.uniform(-1.8, -0.55)
                               if selected is None or "mri_b0" in selected else 0.0),
            polarity_flip=bool(rng.integers(2)), loose_intervals_s=loose,
            belt_clip_quantile=rng.uniform(0.94, 0.995) if has_belt and rng.random() < 0.14 else None,
            dual_rail_clip_quantile=(rng.uniform(0.94, 0.995)
                                     if has_impedance and rng.random() < 0.14 else None),
            ectopic_rate_per_min=rng.uniform(0.3, 4.0) if rng.random() < 0.25 else 0.0,
            bp_mayer_mmhg=(np.exp(rng.uniform(np.log(0.25), np.log(1.1)))
                           if selected is not None and "bp" in selected else cls.bp_mayer_mmhg),
            pupil_wander_frac=(float(np.exp(rng.uniform(np.log(0.04), np.log(0.13))))
                               if selected is None or "pupil" in selected else 0.0),
        )


@dataclass
class PhysiologicalState:
    """Shared internal physical state consumed by pluggable sensor adapters."""

    time_s: np.ndarray
    latent_time_s: np.ndarray
    fs: float
    flow: np.ndarray
    flow_fast: np.ndarray
    flow_slow: np.ndarray
    volume: np.ndarray
    pmus: np.ndarray
    alveolar_pressure: np.ndarray
    rip_chest: np.ndarray
    rip_abdomen: np.ndarray
    glottis_closed: np.ndarray
    paco2_mmhg: np.ndarray
    p_ven_co2_mmhg: np.ndarray
    bold_co2_pct: np.ndarray
    inspired_co2_mmhg: np.ndarray | None
    beats_s: np.ndarray
    ecg_time_s: np.ndarray
    expansion: np.ndarray
    mayer: np.ndarray
    v_floor: float
    mri_vol_time_s: np.ndarray
    mri_subtr_time_s: np.ndarray
    motion_latent: np.ndarray | None
    motion_n: np.ndarray | None
    truth: pd.DataFrame
    sigh_windows_s: list[tuple[float, float]]
    physiology: Physiology
    protocol: Protocol
    # Breath-start time and slow tidal-depth drive (unit-SD OU process).
    depth_drift: np.ndarray | None = None
    # Optional shared blink onset times (s) coordinating pupil and EOG/EEG renders.
    blink_onsets_s: np.ndarray | None = None
    # Active vascular trajectories on time_s. Tone is fractional excess resistance.
    vascular_tone: np.ndarray | None = None
    map_mmhg: np.ndarray | None = None
    pulse_pressure_mmhg: np.ndarray | None = None
