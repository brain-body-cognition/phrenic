"""Pluggable forward sensor adapter registry reading PhysiologicalState + Hardware."""

from __future__ import annotations

import math
from collections.abc import Callable, Mapping

import numpy as np
from scipy.signal import lfilter

from .cardiopulm import bp_from_state, imu_from_state, spo2_from_state
from .neuro_autonomic import eda_from_state, eeg_from_state, resp_emg_from_state
from .fnirs import fnirs_from_state
from .pupil import pupil_from_state
from .sensors import (
    _clock,
    _ecg,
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


def register_sensor(name: str, adapter: SensorAdapter) -> SensorAdapter:
    """Register a forward sensor adapter taking (state, hardware, rng) -> dict."""
    if not name or not isinstance(name, str):
        raise ValueError("Sensor name must be a non-empty string")
    SENSOR_REGISTRY[name] = adapter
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
    return {
        "thermistor": thermistor_from_flow(
            state.flow[:n], state.fs, tau_s=hw.thermistor_tau_s, noise_level=hw.noise_level, rng=rng,
        ),
    }


def _adapter_impedance(state: PhysiologicalState, hw: Hardware, rng: np.random.Generator) -> dict:
    n = len(state.time_s)
    return {
        "thoracic_impedance": thoracic_impedance_from_chest(
            state.rip_chest[:n], state.time_s, state.beats_s,
            motion=state.motion_n, noise_level=hw.noise_level, rng=rng,
        ),
    }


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
            motion=state.motion_n,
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
    return {
        "mri_vol_time_s": mri_vol_time_s,
        "mri_vol_pe_mm": np.interp(mri_vol_time_s, state.latent_time_s, pe),
        "mri_subtr_time_s": mri_subtr_time_s,
        "mri_subtr_pe_mm": np.interp(mri_subtr_time_s, state.latent_time_s, pe),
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


OPT_IN_SENSORS = ('bp', 'spo2', 'imu', 'eda', 'resp_emg', 'eeg')


for _sname, _sfn in (
    ("airway", _adapter_airway),
    ("rip", _adapter_rip),
    ("ac_belt", _adapter_ac_belt),
    ("capnogram", _adapter_capnogram),
    ("thermistor", _adapter_thermistor),
    ("impedance", _adapter_impedance),
    ("ecg", _adapter_ecg),
    ("ppg", _adapter_ppg),
    ("meg", _adapter_meg),
    ("mri_b0", _adapter_mri_b0),
    ("bold", _adapter_bold),
    ("fnirs", fnirs_from_state),
    ("pupil", pupil_from_state),
    ("bp", bp_from_state),
    ("spo2", spo2_from_state),
    ("imu", imu_from_state),
    ("eda", eda_from_state),
    ("resp_emg", resp_emg_from_state),
    ("eeg", eeg_from_state),
):
    register_sensor(_sname, _sfn)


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
    out: dict = {}
    for name in selected:
        if name not in reg:
            known = ", ".join(reg)
            raise ValueError(f"Unknown sensor adapter {name!r}; registered: {known}")
        out.update(reg[name](state, hw, rng))
    return out
