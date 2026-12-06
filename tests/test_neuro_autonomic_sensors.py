import ast
import json
from dataclasses import replace
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
from scipy.signal import butter, hilbert, sosfiltfilt, welch

from phrenic import (
    EVIDENCE_TIERS,
    SENSOR_REGISTRY,
    SENSOR_SPECS,
    Hardware,
    Physiology,
    Protocol,
    simulate,
    simulate_respiration,
)
from phrenic.cli import main
from phrenic.neuro_autonomic import eda_from_state, eeg_from_state, resp_emg_from_state


@pytest.fixture(scope="module")
def state():
    return simulate(
        Physiology(rate_sd_bpm=0, vt_cv=0),
        Protocol(duration_s=180, fs=50, sigh_times_s=(40,), hold_intervals_s=((99, 18),),
                 obstructive_intervals_s=((66, 14),), cue_times_s=(155,)),
        Hardware(sensors=()), seed=2,
    )["state"]


def render(adapter, state, **settings):
    # Exercise the same public defaults both before and after Hardware wiring.
    return adapter(state, SimpleNamespace(**settings), np.random.default_rng(5))


@pytest.mark.parametrize("adapter,clock,fs,channels", [
    (eda_from_state, "eda_time_s", 10, ("eda_us", "eda_tonic_us", "eda_phasic_us")),
    (resp_emg_from_state, "emg_time_s", 250, ("resp_emg_uv", "resp_emg_env_uv")),
    (eeg_from_state, "eeg_time_s", 250, ("eeg_uv", "ieeg_uv", "eog_uv", "eeg_alpha_hz_inst")),
])
def test_defaults_on_hardware_and_own_clock(state, adapter, clock, fs, channels):
    data = adapter(state, Hardware(), np.random.default_rng(5))
    assert set(data) == {clock, *channels}
    np.testing.assert_allclose(data[clock], np.arange(state.protocol.duration_s * fs) / fs)
    defaults = render(adapter, state)
    for name, channel in data.items():
        assert channel.shape == data[clock].shape and np.isfinite(channel).all()
        np.testing.assert_array_equal(channel, defaults[name])


@pytest.mark.parametrize("event,amplitude", [("sigh", 0.45), ("hold", 0.35), ("cue", 0.25)])
def test_bateman_event_timing_and_decay(state, event, amplitude):
    gains = {f"eda_{name}_scr_us": 0 for name in ("sigh", "hold", "cue") if name != event}
    data = render(eda_from_state, state, eda_fs_hz=12, **gains)
    t, scr = data["eda_time_s"], data["eda_phasic_us"]
    onset = {"sigh": state.truth.loc[state.truth.is_sigh, "start_s"].item(),
             "hold": 99, "cue": 155}[event]
    assert np.all(scr[t <= onset] == 0)
    assert t[scr.argmax()] - onset == pytest.approx(3.09, abs=1/12)
    assert scr.max() == pytest.approx(amplitude, rel=0.001)
    assert np.all(np.diff(scr[scr.argmax():]) <= 0)
    assert np.interp(onset + 16, t, scr) / amplitude == pytest.approx(0.245, abs=0.01)


def test_shared_depth_drift_and_observation_noise(state):
    step = replace(state, depth_drift=np.array([[0., 0.], [60., 1.]]))
    data = render(eda_from_state, step)
    t, tonic = data["eda_time_s"], data["eda_tonic_us"]
    np.testing.assert_allclose(tonic[t < 60], 4)
    assert 4 < tonic[t == 61].item() < 4.2
    assert tonic[-1] == pytest.approx(4.5)
    noise = data["eda_us"] - tonic - data["eda_phasic_us"]
    assert np.std(noise) == pytest.approx(0.01, rel=0.1)


def test_emg_mechanical_obstruction_vs_central_apnoea(state):
    central = simulate(
        Physiology.from_preset("cheyne_stokes", rate_bpm=15, rate_sd_bpm=0),
        Protocol(duration_s=50, fs=50), Hardware(sensors=()), seed=2,
    )["state"]
    for recording, start, stop, obstructed in [(state, 67, 79, True), (central, 42, 47, False)]:
        data = render(resp_emg_from_state, recording, emg_ecg_bleed_uv=0)
        t = data["emg_time_s"]
        keep = (t >= start) & (t < stop)
        flow = np.interp(t[keep], recording.latent_time_s, recording.flow)
        assert np.max(np.abs(flow)) < 1e-8
        env, raw = data["resp_emg_env_uv"][keep], data["resp_emg_uv"][keep]
        if obstructed:
            assert env.max() > 12 and raw.std() > 6
            assert raw.std() == pytest.approx(np.sqrt(np.mean(env ** 2)), rel=0.1)
        else:
            np.testing.assert_array_equal(env, 0)
            assert raw.std() == pytest.approx(0.5, rel=0.1)


def test_emg_carrier_and_gain(state):
    const = replace(state, pmus=np.full_like(state.pmus, 4.0))
    data = render(resp_emg_from_state, const, emg_gain_uv_per_cmh2o=3, emg_ecg_bleed_uv=0)
    np.testing.assert_array_equal(data["resp_emg_env_uv"], 6)
    f, power = welch(data["resp_emg_uv"], 250, nperseg=1000)
    assert power[(f >= 20) & (f <= 100)].sum() / power.sum() > 0.98


def test_clean_scalp_harp_spectrum(state):
    data = render(eeg_from_state, state, eeg_qrs_bleed_uv=0, pupil_blink_rate_per_min=0)
    f, power = welch(data["eeg_uv"], 250, nperseg=2000)
    for low, high, rms in [(0.5, 35, 10), (8, 12, 3.3), (13, 30, 3.4)]:
        band = (f >= low) & (f <= high)
        assert np.sqrt(power[band].sum() * f[1]) == pytest.approx(rms, rel=0.08)
    alpha = (f >= 8) & (f <= 12)
    assert f[alpha][power[alpha].argmax()] == pytest.approx(10.1, abs=0.2)
    fit = (f >= 2) & (f <= 30) & ((f < 8) | (f > 13))
    slope, _ = np.polyfit(np.log(f[fit]), np.log(power[fit]), 1)
    assert -slope == pytest.approx(1.1, abs=0.15)


@pytest.mark.parametrize("adapter,setting,channel,clock,peak", [
    (eeg_from_state, "eeg_qrs_bleed_uv", "eeg_uv", "eeg_time_s", 18),
    (resp_emg_from_state, "emg_ecg_bleed_uv", "resp_emg_uv", "emg_time_s", 40),
])
def test_beat_locked_bleed(state, adapter, setting, channel, clock, peak):
    base = render(adapter, state, **{setting: 0})
    full = render(adapter, state)
    half = render(adapter, state, **{setting: peak / 2})
    bleed = full[channel] - base[channel]
    np.testing.assert_allclose(half[channel] - base[channel], bleed / 2, atol=1e-13)
    at_beats = np.interp(state.beats_s, full[clock], bleed)
    np.testing.assert_allclose(at_beats, peak, rtol=0.05)
    for name in base.keys() - {channel}:
        np.testing.assert_array_equal(base[name], full[name])


def test_blinks_synchronised_across_eog_and_scalp(state):
    data = render(eeg_from_state, state, pupil_blink_rate_per_min=10)
    clear = render(eeg_from_state, state, pupil_blink_rate_per_min=0)
    ocular = data["eog_uv"] - clear["eog_uv"]
    scalp = data["eeg_uv"] - clear["eeg_uv"]
    np.testing.assert_allclose(scalp, ocular * (32 / 51), atol=1e-13)
    assert np.count_nonzero(np.diff((ocular > 25).astype(int)) == 1) > 10
    assert np.percentile(ocular[ocular > 25], 95) == pytest.approx(51, rel=0.08)
    np.testing.assert_array_equal(data["ieeg_uv"], clear["ieeg_uv"])


def test_nasal_pac_and_oral_null(state):
    oral = replace(state, physiology=replace(state.physiology, oral_leak_frac=1))
    base = render(eeg_from_state, state)
    nasal = render(eeg_from_state, state, eeg_nasal_pac_depth=0.6, ieeg_nasal_pac_depth=0.35)
    bypass = render(eeg_from_state, oral, eeg_nasal_pac_depth=0.6, ieeg_nasal_pac_depth=0.35)
    null = render(eeg_from_state, state, ieeg_nasal_pac_depth=0)
    # Both scalp and limbic iEEG default to a strict zero-coupling null.
    assert Hardware().ieeg_nasal_pac_depth == 0.0
    for key in ("eeg_uv", "ieeg_uv"):
        np.testing.assert_array_equal(base[key], null[key])
        np.testing.assert_array_equal(bypass[key], null[key])

    # Compare observed band envelopes in high-inflow and expiratory samples.
    t = nasal["eeg_time_s"]
    flow = np.interp(t, state.latent_time_s, state.flow)
    for key, band in [("eeg_uv", (8, 12)), ("ieeg_uv", (4, 8)), ("ieeg_uv", (40, 70))]:
        sos = butter(4, band, btype="bandpass", fs=250, output="sos")
        mod = np.abs(hilbert(sosfiltfilt(sos, nasal[key])))
        unmod = np.abs(hilbert(sosfiltfilt(sos, null[key])))
        assert mod[flow > 0.3].mean() > 1.15 * unmod[flow > 0.3].mean()
        assert mod[flow < -0.2].mean() < 0.9 * unmod[flow < -0.2].mean()


def test_shared_blinks_align_pupil_and_eog():
    joint = simulate(
        Physiology(rate_sd_bpm=0, vt_cv=0),
        Protocol(duration_s=90, fs=50),
        Hardware(sensors=("pupil", "eeg"), pupil_blink_rate_per_min=15.0),
        seed=11,
    )
    mask = joint["pupil_blink_mask"]
    t_p, t_e, eog = joint["pupil_time_s"], joint["eeg_time_s"], joint["eog_uv"]
    edges = np.flatnonzero(np.diff(mask, prepend=False, append=False))
    starts, stops = edges[::2], edges[1::2]
    assert len(starts) >= 8
    # Every pupil closed-lid blink window coincides with a strong EOG blink deflection.
    for s_idx, e_idx in zip(starts, stops):
        mid_s = 0.5 * (t_p[s_idx] + t_p[e_idx - 1])
        win = (t_e >= mid_s - 0.15) & (t_e <= mid_s + 0.15)
        assert float(np.max(eog[win])) > 30.0

    # Convenience API shares blinks too while leaving core sensors unaffected.
    quick = simulate_respiration(duration_s=60, preset="quiet_rest", pupil=True, eeg=True, seed=3)
    q_edges = np.flatnonzero(np.diff(quick["pupil_blink_mask"], prepend=False, append=False))
    assert len(q_edges[::2]) >= 4
    for s_idx, e_idx in zip(q_edges[::2], q_edges[1::2]):
        mid_s = 0.5 * (quick["pupil_time_s"][s_idx] + quick["pupil_time_s"][e_idx - 1])
        win = (quick["eeg_time_s"] >= mid_s - 0.15) & (quick["eeg_time_s"] <= mid_s + 0.15)
        assert float(np.max(quick["eog_uv"][win])) > 30.0


def test_sensor_specs_and_cli_metadata(tmp_path):
    assert set(SENSOR_SPECS) == set(SENSOR_REGISTRY)
    for name, spec in SENSOR_SPECS.items():
        assert spec.name == name
        assert spec.evidence_tier in EVIDENCE_TIERS
        assert spec.calibration_setting and spec.known_limits

    sim = simulate(Physiology(), Protocol(duration_s=20, fs=50), Hardware(sensors=("airway", "bp", "mri_b0")), seed=1)
    assert set(sim["sensor_metadata"]) == {"airway", "bp", "mri_b0"}
    assert sim["sensor_metadata"]["airway"]["evidence_tier"] == "waveform_checked"
    assert sim["sensor_metadata"]["bp"]["evidence_tier"] == "summary_calibrated"
    assert sim["sensor_metadata"]["mri_b0"]["evidence_tier"] == "illustrative"

    assert main(["simulate", "--preset", "quiet_rest", "--duration-s", "20", "--bp", "--eeg",
                 "--out", str(tmp_path), "--no-plot"]) == 0
    meta = json.loads((tmp_path / "metadata.json").read_text())
    assert "sensors" in meta
    assert {"airway", "rip", "capnogram", "bp", "eeg"} <= set(meta["sensors"])
    assert "spo2" not in meta["sensors"]
    assert meta["sensors"]["bp"]["evidence_tier"] == "summary_calibrated"


def test_alpha_slows_during_hypercapnic_hold(state):
    data = render(eeg_from_state, state)
    before, late = 99, 116
    co2 = np.interp([before, late], state.time_s, state.paco2_mmhg)
    hz = np.interp([before, late], data["eeg_time_s"], data["eeg_alpha_hz_inst"])
    assert co2[1] - co2[0] > 5
    assert hz[1] - hz[0] == pytest.approx(-0.08 * (co2[1] - co2[0]))
    fixed = render(eeg_from_state, state, eeg_co2_alpha_shift_hz_per_mmhg=0)
    np.testing.assert_array_equal(fixed["eeg_alpha_hz_inst"], 10.1)


def test_imports():
    path = Path(__file__).resolve().parents[1] / "src/phrenic/neuro_autonomic.py"
    for node in ast.walk(ast.parse(path.read_text())):
        if isinstance(node, ast.Import):
            assert all(alias.name.split(".")[0] in {"numpy", "scipy"} for alias in node.names)
        if isinstance(node, ast.ImportFrom):
            allowed = {"types", "sensors"} if node.level else {"numpy", "scipy"}
            assert node.module.split(".")[0] in allowed
