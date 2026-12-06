"""Unified typed forward simulation pipeline and parallel batch generator for SBI."""

from __future__ import annotations

from collections.abc import Callable, Sequence
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd

from .api import _windows
from .cardiopulm import vascular_response
from .drive import simulate_mechanics_core
from .gas import _inspired_co2_series, simulate_two_pool_co2
from .registry import (
    OPT_IN_SENSORS,
    SENSOR_REGISTRY,
    SensorAdapter,
    render_sensors,
    sensor_metadata,
)
from .sensors import _beat_times, _cardiac_drive, _clock, motion_artifact_wave
from .types import Hardware, PhysiologicalState, Physiology, Protocol


def simulate(
    physiology: Physiology | None = None,
    protocol: Protocol | None = None,
    hardware: Hardware | None = None,
    *,
    seed: int = 0,
) -> dict:
    """Run one unified forward simulation from typed Physiology, Protocol, and Hardware configs."""
    p = Physiology() if physiology is None else physiology
    pr = Protocol() if protocol is None else protocol
    hw = Hardware() if hardware is None else hardware

    if pr.duration_s <= 0 or pr.fs <= 0:
        raise ValueError("Protocol duration_s and fs must be positive")
    if not 0.0 < p.duty_cycle < 1.0 or pr.hold_phase not in ("trough", "peak"):
        raise ValueError("Expected 0 < duty_cycle < 1 and hold_phase of trough or peak")
    if not 0.0 <= p.oral_leak_frac <= 1.0:
        raise ValueError("oral_leak_frac must lie in [0, 1]")
    if not all(0 <= gain < np.inf for gain in (p.baroreflex_gain_bpm_per_mmhg, p.symp_vasoconstriction_gain)):
        raise ValueError("Vascular gains must be finite and nonnegative")
    if hw.belt_clip_quantile is not None and not 0.0 < hw.belt_clip_quantile < 1.0:
        raise ValueError("belt_clip_quantile must lie in (0, 1)")

    rng = np.random.default_rng(seed)
    time_s = _clock(pr.duration_s, pr.fs)
    n = len(time_s)
    latent_time_s = np.arange(n + 1, dtype=float) / pr.fs

    holds = _windows(pr.hold_intervals_s, pr.duration_s, pr.fs, "hold_intervals_s")
    obstructive = _windows(pr.obstructive_intervals_s, pr.duration_s, pr.fs, "obstructive_intervals_s")
    motion_w = _windows(hw.motion_intervals_s, pr.duration_s, pr.fs, "motion_intervals_s")
    sighs = np.asarray(pr.sigh_times_s, dtype=float)
    swallows = np.asarray(pr.swallow_times_s, dtype=float)

    mech = simulate_mechanics_core(
        n=n, fs=pr.fs, duration_s=pr.duration_s,
        rate_bpm=p.rate_bpm, rate_sd_bpm=p.rate_sd_bpm, duty_cycle=p.duty_cycle,
        vt_l=p.vt_l, vt_cv=p.vt_cv, sighs=sighs, sigh_scale=pr.sigh_scale,
        swallows=swallows, holds=holds, hold_phase=pr.hold_phase,
        obstructive_windows=obstructive,
        resistance_cmh2o_s_l=p.resistance_cmh2o_s_l, rohrer_k2=p.rohrer_k2,
        compliance_l_cmh2o=p.compliance_l_cmh2o, exp_resistance_ratio=p.exp_resistance_ratio,
        volume_resistance_slope=p.volume_resistance_slope, insp_drive_exp=p.insp_drive_exp,
        braking_tau_s=p.braking_tau_s, exp_active_hold_frac=p.exp_active_hold_frac,
        ventilation_heterogeneity=p.ventilation_heterogeneity, peak_pmus_cmh2o=p.peak_pmus_cmh2o,
        rc_fraction=p.rc_fraction, rc_ab_lag_s=p.rc_ab_lag_s,
        ar1_phi=p.ar1_phi, ar1_phi_depth=p.ar1_phi_depth, drift_amp_frac=p.drift_amp_frac,
        post_sigh_pause_s=p.post_sigh_pause_s, post_sigh_scale=p.post_sigh_scale,
        periodic_cycle_s=p.periodic_cycle_s, periodic_apnoea_frac=p.periodic_apnoea_frac,
        obstructive_period_s=p.obstructive_period_s, obstructive_duration_s=p.obstructive_duration_s,
        chemo_gain=p.chemo_gain, chemo_delay_s=p.chemo_delay_s, chemo_tau_s=p.chemo_tau_s,
        etco2_mmhg=p.etco2_mmhg, dead_space_l=p.dead_space_l, v_alv_l=p.v_alv_l,
        v_store_l=p.v_store_l, cardiac_output_l_min=p.cardiac_output_l_min,
        inspired_co2_blocks_s=pr.inspired_co2_blocks_s,
        cue_times_s=pr.cue_times_s, cue_strength=pr.cue_strength, cue_target_phase=pr.cue_target_phase,
        rng=rng,
    )

    shot_rate = hw.mri_shots_per_tr / hw.mri_tr_s
    mri_subtr_time_s = _clock(pr.duration_s, shot_rate)
    mri_vol_time_s = mri_subtr_time_s[::hw.mri_shots_per_tr]
    ecg_time_s = _clock(pr.duration_s, hw.ecg_fs)
    motion_latent = motion_artifact_wave(latent_time_s, motion_w, pr.fs) if motion_w else None
    motion_n = None if motion_latent is None else motion_latent[:n]

    v_floor = float(np.percentile(mech["volume"], 5))
    expansion, mayer, intrinsic_hr = _cardiac_drive(
        latent_time_s, mech["volume"], ecg_time_s, p.vt_l,
        p.heart_rate_bpm, p.rsa_amp_bpm, p.mayer_amp_bpm, v_floor, rng,
    )

    pinsp = _inspired_co2_series(time_s, pr.inspired_co2_blocks_s)
    gas = simulate_two_pool_co2(
        mech["flow"][:n], pr.fs,
        v_alv_l=p.v_alv_l, v_store_l=p.v_store_l,
        cardiac_output_l_min=p.cardiac_output_l_min,
        vco2_l_min=mech["vco2_l_min"],
        dead_space_l=p.dead_space_l, paco2_init_mmhg=p.etco2_mmhg,
        inspired_co2_mmhg=pinsp, cvr_pct_per_mmhg=p.cvr_pct_per_mmhg,
        bold_lag_s=p.bold_lag_s, bold_tau_s=p.bold_tau_s, bold_time_s=mri_vol_time_s,
    )
    tone = mean_pressure = pulse_pressure = None
    if p.symp_vasoconstriction_gain or p.baroreflex_gain_bpm_per_mmhg:
        tone, mean_pressure, pulse_pressure, hr_change = vascular_response(
            p, hw, pr.fs, gas["paco2_mmhg"], np.interp(time_s, ecg_time_s, mayer),
            np.interp(time_s, ecg_time_s, expansion), np.interp(time_s, ecg_time_s, intrinsic_hr),
        )
        intrinsic_hr = intrinsic_hr + np.interp(ecg_time_s, time_s, hr_change)
    beats = _beat_times(ecg_time_s, intrinsic_hr, rng, hw.ectopic_rate_per_min)

    state = PhysiologicalState(
        time_s=time_s, latent_time_s=latent_time_s, fs=pr.fs,
        flow=mech["flow"], flow_fast=mech["flow_fast"], flow_slow=mech["flow_slow"],
        volume=mech["volume"], pmus=mech["pmus"], alveolar_pressure=mech["alveolar_pressure"],
        rip_chest=mech["rip_chest"], rip_abdomen=mech["rip_abdomen"],
        glottis_closed=mech["glottis_closed"],
        paco2_mmhg=gas["paco2_mmhg"], p_ven_co2_mmhg=gas["p_ven_co2_mmhg"],
        bold_co2_pct=gas["bold_co2_pct"],
        inspired_co2_mmhg=pinsp,
        beats_s=beats, ecg_time_s=ecg_time_s, expansion=expansion, mayer=mayer,
        v_floor=v_floor,
        mri_vol_time_s=mri_vol_time_s, mri_subtr_time_s=mri_subtr_time_s,
        motion_latent=motion_latent, motion_n=motion_n,
        truth=mech["truth"], sigh_windows_s=mech["sigh_windows_s"],
        depth_drift=mech["depth_drift"],
        physiology=p, protocol=pr,
        vascular_tone=tone, map_mmhg=mean_pressure, pulse_pressure_mmhg=pulse_pressure,
    )
    sensors = render_sensors(state, hw, rng)
    selected = (
        tuple(name for name in SENSOR_REGISTRY if name not in OPT_IN_SENSORS)
        if hw.sensors is None
        else tuple(hw.sensors)
    )
    return {
        "time_s": time_s,
        "fs": pr.fs,
        "truth": mech["truth"],
        "sigh_windows_s": mech["sigh_windows_s"],
        "pmus_cmh2o": mech["pmus"][:n],
        "alveolar_pressure_cmh2o": mech["alveolar_pressure"][:n],
        "state": state,
        "physiology": p,
        "protocol": pr,
        "hardware": hw,
        "sensor_metadata": sensor_metadata(selected),
        **sensors,
    }


def _batch_worker(
    job: tuple[Physiology, Protocol, Hardware, int, Callable[[dict], dict] | None, dict[str, SensorAdapter] | None],
) -> tuple[dict, dict]:
    phys, prot, hw, seed, summarize, custom_adapters = job
    if custom_adapters:
        SENSOR_REGISTRY.update(custom_adapters)
    sim = simulate(phys, prot, hw, seed=seed)
    theta = phys.to_dict()
    if summarize is not None:
        return theta, dict(summarize(sim))
    return theta, sim


def simulate_batch(
    physiologies: Sequence[Physiology],
    protocol: Protocol | None = None,
    hardware: Hardware | Callable[[np.random.Generator], Hardware] | None = None,
    *,
    summarize: Callable[[dict], dict] | None = None,
    n_workers: int = 1,
    seed: int = 0,
) -> tuple[pd.DataFrame, pd.DataFrame | list[dict]]:
    """Generate a batch of forward simulations (optionally summarised in parallel for SBI)."""
    pr = Protocol() if protocol is None else protocol
    rng = np.random.default_rng(seed)
    extra_adapters = dict(SENSOR_REGISTRY) if (n_workers > 1 and len(physiologies) > 1) else None
    jobs = []
    for idx, phys in enumerate(physiologies):
        hw = Hardware() if hardware is None else (hardware(rng) if callable(hardware) else hardware)
        jobs.append((phys, pr, hw, int(seed) + idx, summarize, extra_adapters))
    if n_workers > 1 and len(jobs) > 1:
        with ProcessPoolExecutor(max_workers=int(n_workers)) as ex:
            pairs = list(ex.map(_batch_worker, jobs))
    else:
        pairs = [_batch_worker(j) for j in jobs]
    thetas = pd.DataFrame([p[0] for p in pairs])
    outputs = pd.DataFrame([p[1] for p in pairs]) if summarize is not None else [p[1] for p in pairs]
    return thetas, outputs
