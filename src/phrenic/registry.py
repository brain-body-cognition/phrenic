"""Pluggable forward sensor adapter registry reading PhysiologicalState + Hardware."""

from __future__ import annotations

import math
from collections.abc import Callable, Iterable, Mapping
from dataclasses import dataclass, is_dataclass, replace
from types import SimpleNamespace

import numpy as np
from scipy.signal import lfilter

from .cardiopulm import bp_from_state, imu_from_state, spo2_from_state
from .fnirs import fnirs_from_state
from .neuro_autonomic import eda_from_state, eeg_from_state, resp_emg_from_state
from .pupil import pupil_from_state
from .sensors import (
    _blink_onsets,
    _clock,
    _ecg,
    _measurement_trace,
    _ppg,
    apply_dc_rip_realism,
    bold_rrf_from_volume,
    capnogram_from_flow,
    meg_head_coils_from_volume,
    thermistor_from_flow,
    thoracic_impedance_from_chest,
)
from .types import Hardware, PhysiologicalState

SensorAdapter = Callable[[PhysiologicalState, Hardware, np.random.Generator], dict]
SENSOR_REGISTRY: dict[str, SensorAdapter] = {}

EVIDENCE_TIERS: tuple[str, ...] = (
    "waveform_checked",
    "summary_calibrated",
    "literature_mechanistic",
    "illustrative",
)


@dataclass(frozen=True)
class SensorSpec:
    """Scientific provenance and entry-point metadata for a registered sensor adapter."""

    name: str
    domain: str
    default_in_simulate: bool
    evidence_tier: str
    calibration_setting: str
    known_limits: str


SENSOR_SPECS: dict[str, SensorSpec] = {}


def register_sensor(
    name: str,
    adapter: SensorAdapter,
    *,
    spec: SensorSpec | None = None,
) -> SensorAdapter:
    """Register a forward sensor adapter taking (state, hardware, rng) -> dict."""
    if not name or not isinstance(name, str):
        raise ValueError("Sensor name must be a non-empty string")
    SENSOR_REGISTRY[name] = adapter
    if spec is not None:
        if spec.evidence_tier not in EVIDENCE_TIERS:
            raise ValueError(f"Unknown evidence_tier {spec.evidence_tier!r}; expected one of {EVIDENCE_TIERS}")
        SENSOR_SPECS[name] = spec
    return adapter


def _adapter_airway(state: PhysiologicalState, hw: Hardware, rng: np.random.Generator) -> dict:
    n = len(state.time_s)
    p = state.physiology
    nasal_flow = (1.0 - p.oral_leak_frac) * state.flow[:n]
    pressure = np.sign(nasal_flow) * nasal_flow ** 2 + 0.1
    scale = (p.vt_l * p.rate_bpm / (60.0 * p.duty_cycle)) ** 2
    pressure = pressure + hw.noise_level * scale * rng.standard_normal(n)
    return {"flow_l_s": state.flow[:n], "nasal_pressure": pressure}


def _adapter_rip(state: PhysiologicalState, hw: Hardware, rng: np.random.Generator) -> dict:
    n = len(state.time_s)
    rc_obs, ab_obs, rip_obs = apply_dc_rip_realism(
        state.rip_chest[:n], state.rip_abdomen[:n], state.time_s, state.fs, state.beats_s,
        v_total=state.volume[:n], vt_l=state.physiology.vt_l, noise_level=hw.noise_level, rng=rng,
    )
    if hw.postural_drift_scale or hw.pink_noise_scale or hw.polarity_flip or hw.loose_intervals_s:
        rc_obs = _measurement_trace(rc_obs, state.fs, hw, rng)
        ab_obs = _measurement_trace(ab_obs, state.fs, hw, rng)
        if hw.loose_intervals_s:
            # This strap loses contact; retain the other channel as a paired reference.
            ab_obs = ab_obs.copy()
            for start_s, length_s in hw.loose_intervals_s:
                lo = max(0, round(start_s * state.fs))
                hi = min(n, round((start_s + length_s) * state.fs))
                if hi > lo:
                    ab_obs[lo:hi] = ab_obs[max(0, lo - 1)]
        rip_obs = rc_obs + ab_obs
    return {
        "lung_volume_l": state.volume[:n],
        "rip_volume": rip_obs,
        "rip_chest_volume": rc_obs,
        "rip_abdomen_volume": ab_obs,
    }


def _adapter_ac_belt(state: PhysiologicalState, hw: Hardware, rng: np.random.Generator) -> dict:
    n = len(state.time_s)
    p = state.physiology
    belt_source = state.rip_abdomen[:n] / max(1e-6, 1.0 - p.rc_fraction)
    a = math.exp(-2.0 * math.pi * hw.ac_highpass_hz / state.fs)
    belt = lfilter([a, -a], [1.0, -a], belt_source) + hw.noise_level * p.vt_l * rng.standard_normal(n)
    belt = _measurement_trace(belt, state.fs, hw, rng)
    rail = None if hw.belt_clip_quantile is None else float(np.quantile(belt, hw.belt_clip_quantile))
    clipped = np.zeros(n, dtype=bool) if rail is None else belt >= rail
    if rail is not None:
        belt = np.minimum(belt, rail)
    for a_s, d_s in hw.loose_intervals_s:
        lo, hi = max(0, round(a_s * state.fs)), min(n, round((a_s + d_s) * state.fs))
        if hi > lo:
            belt[lo:hi] = belt[max(0, lo - 1)]
            clipped[lo:hi] = False
    return {"ac_belt": belt, "belt_clip_mask": clipped, "belt_upper_rail": rail}


def _adapter_capnogram(state: PhysiologicalState, hw: Hardware, rng: np.random.Generator) -> dict:
    n = len(state.time_s)
    p = state.physiology
    return {
        "capnogram_mmhg": capnogram_from_flow(
            state.flow[:n], state.fs, flow_fast=state.flow_fast, flow_slow=state.flow_slow,
            heterogeneity=p.ventilation_heterogeneity, dead_space_l=p.dead_space_l,
            delay_s=hw.capno_delay_s, etco2_mmhg=p.etco2_mmhg, paco2_mmhg=state.paco2_mmhg,
            inspired_co2_mmhg=state.inspired_co2_mmhg, noise_level=hw.noise_level, rng=rng,
        ),
    }


def _adapter_thermistor(state: PhysiologicalState, hw: Hardware, rng: np.random.Generator) -> dict:
    n = len(state.time_s)
    therm = thermistor_from_flow(
        state.flow[:n], state.fs, tau_s=hw.thermistor_tau_s, noise_level=hw.noise_level, rng=rng,
    )
    return {"thermistor": _measurement_trace(therm, state.fs, hw, rng)}


def _adapter_impedance(state: PhysiologicalState, hw: Hardware, rng: np.random.Generator) -> dict:
    n = len(state.time_s)
    z = thoracic_impedance_from_chest(
        state.rip_chest[:n], state.time_s, state.beats_s,
        motion=state.motion_n, noise_level=hw.noise_level, rng=rng,
    )
    z = _measurement_trace(z, state.fs, hw, rng)
    q = hw.dual_rail_clip_quantile
    if q is not None:
        z = np.clip(z, *np.quantile(z, [1 - q, q]))
    return {"thoracic_impedance": z}


def _adapter_ecg(state: PhysiologicalState, hw: Hardware, rng: np.random.Generator) -> dict:
    ecg_time_s = _clock(state.protocol.duration_s, hw.ecg_fs)
    if len(ecg_time_s) == len(state.ecg_time_s) and np.allclose(ecg_time_s[:2], state.ecg_time_s[:2]):
        expansion = state.expansion
    else:
        expansion = 2.0 * (np.interp(ecg_time_s, state.latent_time_s, state.volume) - state.v_floor) / max(
            1e-6, state.physiology.vt_l
        ) - 1.0
    return {
        "ecg_time_s": ecg_time_s,
        "ecg": _ecg(ecg_time_s, state.beats_s, expansion, hw.qrs_mod_depth, hw.noise_level, rng),
        "ecg_fs": hw.ecg_fs,
    }


def _adapter_ppg(state: PhysiologicalState, hw: Hardware, rng: np.random.Generator) -> dict:
    p = state.physiology
    return {
        "ppg": _ppg(
            state.latent_time_s, state.volume, state.time_s, state.beats_s, p.vt_l,
            hw.noise_level, rng, pmus=state.pmus, mayer_clock=state.ecg_time_s,
            mayer=state.mayer, mayer_amp_bpm=p.mayer_amp_bpm,
            ppg_pwa_scale=p.ppg_pwa_scale, arterial_stiffness=p.arterial_stiffness,
            ppg_device_delay_s=hw.ppg_device_delay_s,
            motion=state.motion_n, vascular_tone=state.vascular_tone,
        ),
    }


def _adapter_meg(state: PhysiologicalState, hw: Hardware, rng: np.random.Generator) -> dict:
    n = len(state.time_s)
    ap, pitch = meg_head_coils_from_volume(
        state.volume[:n], state.time_s, state.fs, state.beats_s,
        motion=state.motion_n, noise_level=hw.noise_level, rng=rng,
    )
    return {"meg_chpi_ap_mm": ap, "meg_chpi_pitch_deg": pitch}


def _adapter_mri_b0(state: PhysiologicalState, hw: Hardware, rng: np.random.Generator) -> dict:
    shot_rate = hw.mri_shots_per_tr / hw.mri_tr_s
    mri_subtr_time_s = _clock(state.protocol.duration_s, shot_rate)
    mri_vol_time_s = mri_subtr_time_s[:: hw.mri_shots_per_tr]
    pe = state.volume * hw.mri_pe_scale_mm_per_l * hw.mri_polarity
    if state.motion_latent is not None:
        pe = pe + 1.80 * state.motion_latent
    shots = np.interp(mri_subtr_time_s, state.latent_time_s, pe)
    shots = _measurement_trace(shots, shot_rate, hw, rng, head_drift_mm=hw.mri_head_drift_mm)
    if hw.mri_head_drift_mm:
        shots += rng.normal(0, 0.01, len(shots))  # 10 µm registration uncertainty per shot
    return {
        "mri_vol_time_s": mri_vol_time_s,
        "mri_vol_pe_mm": shots[::hw.mri_shots_per_tr],
        "mri_subtr_time_s": mri_subtr_time_s,
        "mri_subtr_pe_mm": shots,
    }


def _adapter_bold(state: PhysiologicalState, hw: Hardware, rng: np.random.Generator) -> dict:
    n = len(state.time_s)
    shot_rate = hw.mri_shots_per_tr / hw.mri_tr_s
    mri_vol_time_s = _clock(state.protocol.duration_s, shot_rate)[:: hw.mri_shots_per_tr]
    if len(mri_vol_time_s) == len(state.mri_vol_time_s) and np.allclose(mri_vol_time_s[:2], state.mri_vol_time_s[:2]):
        bold_co2 = state.bold_co2_pct
    else:
        bold_co2 = np.interp(mri_vol_time_s, state.mri_vol_time_s, state.bold_co2_pct)
    return {
        "mri_vol_time_s": mri_vol_time_s,
        "bold_rv_rrf": bold_rrf_from_volume(
            state.volume[:n], state.time_s, state.fs, mri_vol_time_s,
            noise_level=hw.noise_level, rng=rng,
        ),
        "paco2_mmhg": state.paco2_mmhg,
        "bold_co2_pct": bold_co2,
    }


_BUILTIN_SENSORS: tuple[tuple[str, SensorAdapter, SensorSpec], ...] = (
    ("airway", _adapter_airway, SensorSpec(
        name="airway", domain="airway_and_chest_wall", default_in_simulate=True,
        evidence_tier="waveform_checked",
        calibration_setting="Quiet-rest spirometry (30 CPAP adults; flow contour checked, nasal pressure uncalibrated)",
        known_limits="Expiratory recoil peak sharper than real CPAP; breath-to-breath variability and cannula deadband uncalibrated",
    )),
    ("rip", _adapter_rip, SensorSpec(
        name="rip", domain="airway_and_chest_wall", default_in_simulate=True,
        evidence_tier="waveform_checked",
        calibration_setting="Quiet-rest dual-band RIP (30 CPAP adults; mean Konno-Mead phase checked)",
        known_limits="Omits real strap baseline drift and postural noise; breath-to-breath variability unchecked",
    )),
    ("ac_belt", _adapter_ac_belt, SensorSpec(
        name="ac_belt", domain="airway_and_chest_wall", default_in_simulate=True,
        evidence_tier="literature_mechanistic",
        calibration_setting="First-order high-pass filter, upper-rail clipping, and loose-strap freezes",
        known_limits="Real scanner-belt noise floor, stiction, and postural drift spectra uncalibrated",
    )),
    ("capnogram", _adapter_capnogram, SensorSpec(
        name="capnogram", domain="airway_and_chest_wall", default_in_simulate=True,
        evidence_tier="waveform_checked",
        calibration_setting="Spontaneous and controlled ventilation capnography (42 CapnoBase records; 10-90% upstroke)",
        known_limits="Airway washout and sampling-line delay are not separated without paired flow",
    )),
    ("thermistor", _adapter_thermistor, SensorSpec(
        name="thermistor", domain="airway_and_chest_wall", default_in_simulate=True,
        evidence_tier="literature_mechanistic",
        calibration_setting="Textbook 0.7 s first-order sleep-lab thermal lag",
        known_limits="Thermal lag constant and amplitude distortion not yet checked against paired PSG airflow",
    )),
    ("impedance", _adapter_impedance, SensorSpec(
        name="impedance", domain="airway_and_chest_wall", default_in_simulate=True,
        evidence_tier="summary_calibrated",
        calibration_setting="Bedside ICU thoracic impedance (18 BIDMC records; cardiac-to-respiratory ripple calibrated)",
        known_limits="Relative cardiac ripple only; absolute ohm gain and awake resting background spectrum uncalibrated",
    )),
    ("ecg", _adapter_ecg, SensorSpec(
        name="ecg", domain="cardiovascular", default_in_simulate=True,
        evidence_tier="literature_mechanistic",
        calibration_setting="QRS tilt, RSA, and Mayer-wave beat clock (rate recovery tested with neuroresp)",
        known_limits="Age-stratified QRS modulation depth and realistic baseline wander uncalibrated",
    )),
    ("ppg", _adapter_ppg, SensorSpec(
        name="ppg", domain="cardiovascular", default_in_simulate=True,
        evidence_tier="literature_mechanistic",
        calibration_setting="Systolic/dicrotic pulse template with RSA, pulsus paradoxus, and dynamic PTT",
        known_limits="Pulse rise time, morphology, and resting PWA variance not yet waveform-calibrated",
    )),
    ("meg", _adapter_meg, SensorSpec(
        name="meg", domain="neuroimaging_and_motion", default_in_simulate=True,
        evidence_tier="literature_mechanistic",
        calibration_setting="Volume-coupled AP shift, lagged pitch nodding, and micro-BCG",
        known_limits="Displacement-per-litre gains and fidget spectra not yet calibrated to Elekta cHPI or CTF HLC",
    )),
    ("mri_b0", _adapter_mri_b0, SensorSpec(
        name="mri_b0", domain="neuroimaging_and_motion", default_in_simulate=True,
        evidence_tier="illustrative",
        calibration_setting="Idealised signed B0 phase-encoding shift on volume and sub-TR clocks",
        known_limits="Omits 3D registration noise, head-motion mixing, and scanner-specific shim geometry",
    )),
    ("bold", _adapter_bold, SensorSpec(
        name="bold", domain="neuroimaging_and_motion", default_in_simulate=True,
        evidence_tier="illustrative",
        calibration_setting="Idealised Birn et al. (2008) RRF and two-pool PaCO2 BOLD trace",
        known_limits="Single global curve omitting regional CVR heterogeneity, thermal noise, and neural BOLD",
    )),
    ("fnirs", fnirs_from_state, SensorSpec(
        name="fnirs", domain="neuroimaging_and_motion", default_in_simulate=True,
        evidence_tier="summary_calibrated",
        calibration_setting="Multi-cohort continuous-wave fNIRS (MULPA n=57, von Luehmann n=12-14, DOMRIBrain n=25)",
        known_limits="Short-to-long HbR phase is montage-dependent; 6.5 s slow CO2 lag is parameterised rather than locked",
    )),
    ("pupil", pupil_from_state, SensorSpec(
        name="pupil", domain="eye_autonomic_and_eeg", default_in_simulate=True,
        evidence_tier="summary_calibrated",
        calibration_setting="Direct-belt eye tracking (Synchrony n=27, BBBD n=34) and Tobii ds007537 (n=29 baseline)",
        known_limits="Millimetre baseline from interaction runs; omits light reflex, cognitive responses, and realistic 1/f wander",
    )),
    ("bp", bp_from_state, SensorSpec(
        name="bp", domain="cardiovascular", default_in_simulate=False,
        evidence_tier="summary_calibrated",
        calibration_setting="Perioperative arterial lines (29 VitalDB records; SBP/DBP, Mayer RMS, inspiratory dip)",
        known_limits="Perioperative cohort with unresolved ventilation mode; lacks slow wander and awake resting mmHg standard",
    )),
    ("spo2", spo2_from_state, SensorSpec(
        name="spo2", domain="cardiovascular", default_in_simulate=False,
        evidence_tier="summary_calibrated",
        calibration_setting="Multi-cohort wake and sleep pulse oximetry (BOAS, PSG-IPA, UCDDB, CAP, BIDMC, MULPA)",
        known_limits="Baseline varies by setting (92.6-100%); single lung store omits V/Q shunt and may over-deepen mild apnoea drops",
    )),
    ("imu", imu_from_state, SensorSpec(
        name="imu", domain="neuroimaging_and_motion", default_in_simulate=False,
        evidence_tier="summary_calibrated",
        calibration_setting="Resting head-mounted IMU (40 MULPA adults; respiratory, ECG-locked BCG, and burst targets)",
        known_limits="Head placement only (chest IMU uncalibrated); omits broadband MEMS and non-locked background power",
    )),
    ("eda", eda_from_state, SensorSpec(
        name="eda", domain="eye_autonomic_and_eeg", default_in_simulate=False,
        evidence_tier="literature_mechanistic",
        calibration_setting="Tonic level plus Bateman bi-exponential SCRs (literature)",
        known_limits="Not calibrated from HARP; omits site differences, thermal drift, and spontaneous SCRs",
    )),
    ("resp_emg", resp_emg_from_state, SensorSpec(
        name="resp_emg", domain="eye_autonomic_and_eeg", default_in_simulate=False,
        evidence_tier="literature_mechanistic",
        calibration_setting="Surface effort envelope on 20-100 Hz carrier with QRS bleed (literature)",
        known_limits="Not calibrated from HARP; single scalar channel omits diaphragm vs intercostal timing",
    )),
    ("eeg", eeg_from_state, SensorSpec(
        name="eeg", domain="eye_autonomic_and_eeg", default_in_simulate=False,
        evidence_tier="summary_calibrated",
        calibration_setting="Awake scalp EEG/EOG spectrum and artefacts (BOAS n=40, PSG-IPA n=20); limbic iEEG illustrative",
        known_limits="Single-channel phenomenological model, not a dipole or neural-mass simulator; EOG lacks slow drift; limbic iEEG and CO2 alpha slope are illustrative",
    )),
)

for _sname, _sfn, _sspec in _BUILTIN_SENSORS:
    register_sensor(_sname, _sfn, spec=_sspec)

OPT_IN_SENSORS: tuple[str, ...] = tuple(
    name for name, spec in SENSOR_SPECS.items() if not spec.default_in_simulate
)


def sensor_metadata(names: Iterable[str]) -> dict[str, dict[str, str]]:
    """Return serialisable provenance metadata for a collection of sensor names."""
    info: dict[str, dict[str, str]] = {}
    for name in names:
        spec = SENSOR_SPECS.get(name)
        if spec is None:
            info[name] = {
                "domain": "custom",
                "evidence_tier": "custom",
                "calibration_setting": "User-registered adapter",
                "known_limits": "Defined by custom adapter",
            }
        else:
            info[name] = {
                "domain": spec.domain,
                "evidence_tier": spec.evidence_tier,
                "calibration_setting": spec.calibration_setting,
                "known_limits": spec.known_limits,
            }
    return info


def _with_shared_blinks(state: PhysiologicalState, onsets: np.ndarray):
    if is_dataclass(state):
        return replace(state, blink_onsets_s=onsets)
    attrs = dict(vars(state))
    attrs["blink_onsets_s"] = onsets
    return SimpleNamespace(**attrs)


def render_sensors(
    state: PhysiologicalState,
    hw: Hardware,
    rng: np.random.Generator,
    *,
    registry: Mapping[str, SensorAdapter] | None = None,
) -> dict:
    """Render the requested sensor adapters from a shared PhysiologicalState."""
    reg = SENSOR_REGISTRY if registry is None else registry
    selected = tuple(name for name in reg if name not in OPT_IN_SENSORS) if hw.sensors is None else tuple(hw.sensors)
    need_shared_blinks = (
        "pupil" in selected
        and "eeg" in selected
        and getattr(state, "blink_onsets_s", None) is None
        and hw.pupil_blink_rate_per_min > 0
    )
    render_state = state
    shared_blinks_drawn = False
    out: dict = {}
    for name in selected:
        if name not in reg:
            known = ", ".join(reg)
            raise ValueError(f"Unknown sensor adapter {name!r}; registered: {known}")
        if need_shared_blinks and not shared_blinks_drawn and name in ("pupil", "eeg"):
            onsets = _blink_onsets(state.protocol.duration_s, hw.pupil_blink_rate_per_min, rng)
            render_state = _with_shared_blinks(state, onsets)
            shared_blinks_drawn = True
        out.update(reg[name](render_state if name in ("pupil", "eeg") else state, hw, rng))
    return out
