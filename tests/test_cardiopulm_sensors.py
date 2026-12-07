import ast
import itertools
from dataclasses import replace
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
from scipy.signal import butter, find_peaks, sosfiltfilt, welch

from phrenic import Hardware, Physiology, Protocol, render_sensors, simulate
from phrenic.cardiopulm import bp_from_state, imu_from_state, spo2_from_state


@pytest.fixture(scope="module")
def resting():
    return simulate(Physiology(), Protocol(duration_s=180),
                    Hardware(sensors=()), seed=14)["state"]


def render(adapter, state, **settings):
    hw = SimpleNamespace(noise_level=0, **settings) if settings else Hardware(noise_level=0)
    return adapter(state, hw, np.random.default_rng(7))


def band(wave, fs, low, high):
    filt = butter(3, [low, high], btype="bandpass", fs=fs, output="sos")
    return sosfiltfilt(filt, wave, axis=0)


@pytest.fixture
def isolated_ppg_beat(resting):
    # Flat volume and vascular tone isolate the cardiac pulse on a 1 ms grid.
    clock = np.arange(1500) / 1000
    return replace(resting, time_s=clock, latent_time_s=clock, ecg_time_s=clock,
                   beats_s=np.array([0.1005]), volume=np.zeros_like(clock),
                   pmus=np.zeros_like(clock), mayer=np.zeros_like(clock),
                   vascular_tone=None, motion_n=None)


def test_default_ppg_and_delayed_pulse_window(isolated_ppg_beat):
    state = isolated_ppg_beat
    hw = Hardware(sensors=("ppg",), noise_level=0)
    beat, = state.beats_s
    lo, hi = state.time_s.searchsorted([beat + .02, beat + .75])
    t = state.time_s[lo:hi] - beat
    reference = np.zeros_like(state.time_s)
    reference[lo:hi] = (np.exp(-.5 * ((t - .20) / .065) ** 2)
                        + .38 * np.exp(-.5 * ((t - (.20 + .22)) / .10) ** 2))
    default = render_sensors(state, hw, np.random.default_rng(1))["ppg"]
    np.testing.assert_array_equal(default, reference)

    delayed = render_sensors(state, replace(hw, ppg_device_delay_s=.30), np.random.default_rng(1))["ppg"]
    np.testing.assert_allclose(delayed, np.roll(reference, 300), rtol=0, atol=2e-15)


def test_ppg_stiffness_changes_shape_with_device_delay(isolated_ppg_beat):
    state = isolated_ppg_beat

    def pulse_features(stiffness, delay):
        subject = replace(state, physiology=replace(state.physiology, arterial_stiffness=stiffness))
        hw = Hardware(sensors=("ppg",), noise_level=0, ppg_device_delay_s=delay)
        pulse = render_sensors(subject, hw, np.random.default_rng(1))["ppg"]
        systolic, reflected = find_peaks(pulse)[0]
        half_height = np.flatnonzero(pulse >= pulse[systolic] / 2)[0]
        return (state.time_s[reflected] - state.time_s[systolic],
                state.time_s[systolic] - state.time_s[half_height],
                pulse[reflected] / pulse[systolic])

    soft = pulse_features(.7, 0)
    stiff = pulse_features(1.1, .30)
    np.testing.assert_allclose(stiff, pulse_features(1.1, 0), atol=1e-14, rtol=0)
    assert soft[0] - stiff[0] > .06  # Earlier reflected peak relative to systole (s).
    assert stiff[1] - soft[1] > .005  # Broader half-height-to-peak rise (s).
    assert stiff[2] - soft[2] > .025  # Greater reflected-to-systolic peak ratio.


@pytest.mark.parametrize("delay", [-.01, np.nan, np.inf, -np.inf])
def test_ppg_device_delay_requires_finite_nonnegative_value(delay):
    with pytest.raises(ValueError, match="ppg_device_delay_s"):
        Hardware(ppg_device_delay_s=delay)


def test_arterial_pulse_and_pressure_envelopes(resting):
    out = render(bp_from_state, resting)
    t, pressure = out["bp_time_s"], out["bp_mmhg"]
    np.testing.assert_allclose(np.diff(t), 0.01)
    extrema = []
    for a, b in zip(resting.beats_s[:-1], resting.beats_s[1:]):
        inside = (t >= a) & (t < b)
        pulse = pressure[inside]
        extrema.append([pulse.max(), pulse.min(), pulse.mean()])
        assert 0.10 < pulse.argmax() / pulse.size < 0.17
        notch, rebound = np.interp(a + (b - a) * np.array([0.4, 0.47]), t, pressure)
        assert rebound - notch > 3
    expected = [119, 61, 84]
    np.testing.assert_allclose(np.median(extrema, axis=0), expected, atol=1.2)
    for key, target in zip(["bp_sbp_mmhg", "bp_dbp_mmhg", "bp_map_mmhg"], expected):
        assert np.median(out[key]) == pytest.approx(target, abs=1)
    stiff = replace(resting, physiology=replace(resting.physiology, arterial_stiffness=1.5))
    stiffer = render(bp_from_state, stiff)
    np.testing.assert_allclose(stiffer["bp_dbp_mmhg"], out["bp_dbp_mmhg"])
    assert 2 < np.mean(stiffer["bp_sbp_mmhg"] - out["bp_sbp_mmhg"]) < 5


def test_mayer_band_and_inspiratory_dip(resting):
    out = render(bp_from_state, resting)
    for key, target in [("bp_sbp_mmhg", 0.67), ("bp_map_mmhg", 0.37)]:
        filtered = band(out[key], 100, 0.07, 0.13)[1500:-1500]
        assert np.std(filtered) == pytest.approx(target, rel=0.15)
    # Reconstruct each beat's SBP from the waveform, then measure the same
    # expiratory maximum minus inspiratory minimum as the arterial calibration.
    t, pressure = out["bp_time_s"], out["bp_mmhg"]
    peaks = [t[np.argmax(pressure[i:j]) + i] for i, j in
             zip(t.searchsorted(resting.beats_s[:-1]), t.searchsorted(resting.beats_s[1:]))]
    envelope = np.interp(t, peaks, np.interp(peaks, t, pressure))
    dips = []
    for b in resting.truth.itertuples():
        if 10 < b.start_s < b.insp_end_s < b.end_s < 170:
            inspiration = (t >= b.start_s) & (t < b.insp_end_s)
            expiration = (t >= b.insp_end_s) & (t < b.end_s)
            dips.append(envelope[expiration].max() - envelope[inspiration].min())
    assert np.median(dips) == pytest.approx(3.3, abs=0.75)


def test_resting_vasomotor_spectra_and_pulse_heights():
    hw = Hardware(sensors=("ppg", "bp"), noise_level=0)
    out = simulate(Physiology.from_preset("quiet_rest"), Protocol(duration_s=180, fs=50), hw, seed=5)
    resting = out["state"]
    t = resting.time_s
    assert 0.45 < resting.truth.duration_s.iloc[:-1].std() < 0.8
    # Same 64 s Welch window and unit-variance scaling as the HARP atlas.
    f, ppg = welch(out["ppg"] / out["ppg"].std(), resting.fs, nperseg=round(64 * resting.fs))
    assert 0.005 < np.interp(0.10, f, ppg) < 0.13  # awake-rest AABC envelope
    beats = resting.beats_s
    edges = t.searchsorted(beats)
    heights = [np.ptp(out["ppg"][i:j]) for i, j in itertools.pairwise(edges)]
    tone = np.interp(beats[:-1], resting.ecg_time_s, resting.mayer)
    assert np.corrcoef(heights, tone)[0, 1] < -0.7

    f, bp = welch(out["bp_mmhg"] / out["bp_mmhg"].std(), hw.bp_fs_hz, nperseg=round(64 * hw.bp_fs_hz))
    slow = (f >= 0.02) & (f < 0.10)
    assert 0.1 < bp[slow].mean() < 1.7  # healthy resting slow-wave power density


@pytest.mark.parametrize("event", ["hold_intervals_s", "obstructive_intervals_s"])
@pytest.mark.parametrize("duration", [15, 20])
def test_apnoea_desaturation(event, duration):
    pr = Protocol(duration_s=155, **{event: ((60, duration),)})
    state = simulate(Physiology(), pr, Hardware(sensors=()), seed=14)["state"]
    out = render(spo2_from_state, state)
    t, clean = out["spo2_time_s"], out["spo2_true_pct"]
    np.testing.assert_allclose(np.diff(t), 1)
    baseline = np.median(clean[(50 <= t) & (t < 60)])
    assert baseline == pytest.approx(97, abs=0.55)
    end = 60 + duration
    nadir = end + np.argmin(clean[end:end + 30])
    assert 2 < baseline - clean[nadir] < 6
    assert 10 <= nadir - end <= 16
    assert clean[-10:].mean() > clean[nadir] + 1.5
    assert out["pao2_mmhg"][end] < out["pao2_mmhg"][55] - 12
    np.testing.assert_array_equal(out["spo2_pct"], np.round(clean))


def test_oximeter_resolution_delay_and_dead_space(resting):
    out = render(spo2_from_state, resting, spo2_quantize_pct=0.0)
    np.testing.assert_array_equal(out["spo2_true_pct"], out["spo2_pct"])
    assert np.any(out["spo2_pct"] != np.round(out["spo2_pct"]))
    delayed = render(spo2_from_state, resting, spo2_delay_s=17, spo2_quantize_pct=0.5)
    np.testing.assert_allclose(delayed["spo2_true_pct"][5:], out["spo2_true_pct"][:-5])
    np.testing.assert_array_equal(delayed["spo2_pct"] * 2, np.round(delayed["spo2_true_pct"] * 2))
    np.testing.assert_array_equal(delayed["pao2_mmhg"], out["pao2_mmhg"])
    blocked = replace(resting, physiology=replace(resting.physiology, dead_space_l=1.0))
    low = render(spo2_from_state, blocked)
    assert low["spo2_pct"][-1] == 50
    assert np.all((low["spo2_pct"] >= 50) & (low["spo2_pct"] <= 100))


def test_periodic_apnoea():
    physiology = Physiology(periodic_cycle_s=60, periodic_apnoea_frac=0.3)
    state = simulate(physiology, Protocol(duration_s=190), Hardware(sensors=()), seed=7)["state"]
    clean = render(spo2_from_state, state)["spo2_true_pct"]
    for start in (60, 120):
        # Periodic drive wanes at the end of one cycle and resumes in the next.
        assert clean[start + 8:start + 25].min() < clean[start - 25:start - 10].max() - 2


def test_head_motion_bands_and_beat_locking(resting):
    out = render(imu_from_state, resting)
    t = out["imu_time_s"]
    np.testing.assert_allclose(np.diff(t), 1 / 50)
    axes = np.column_stack([out["imu_acc_ap_m_s2"], out["imu_acc_si_m_s2"]])
    respiratory = band(axes, 50, 0.12, 0.5)[500:-500]
    gyro = band(out["imu_gyro_pitch_deg_s"], 50, 0.12, 0.5)[500:-500]
    assert np.sqrt(np.mean(np.sum(respiratory**2, axis=1))) == pytest.approx(0.016, rel=0.15)
    assert gyro.std() == pytest.approx(0.16, rel=0.15)
    cardiac = band(axes, 50, 0.7, 2.5)
    cycles = []
    for a, b in zip(resting.beats_s[:-1], resting.beats_s[1:]):
        if 8 < a < b < 172:
            clock = np.linspace(a, b, 32, endpoint=False)
            cycles.append(np.column_stack([np.interp(clock, t, axis) for axis in cardiac.T]))
    template = np.median(cycles - np.mean(cycles, axis=1, keepdims=True), axis=0)
    assert np.sqrt(np.sum(template**2, axis=1).mean()) == pytest.approx(0.0074, rel=0.15)
    assert 3 <= template[:, 1].argmax() <= 10
    assert 12 <= template[:, 1].argmin() <= 20


def test_fidget_shares_motion_latent_and_window(resting):
    quiet = render(imu_from_state, resting)
    intervals = ((20, 6),)
    hw = Hardware(sensors=(), motion_intervals_s=intervals)
    state = simulate(resting.physiology, resting.protocol, hw, seed=14)["state"]
    shared = render(imu_from_state, state)
    rerendered = render(imu_from_state, resting, motion_intervals_s=intervals)
    for k in quiet:
        np.testing.assert_array_equal(rerendered[k], shared[k])
    motion = np.hypot(shared["imu_acc_ap_m_s2"] - quiet["imu_acc_ap_m_s2"],
                      shared["imu_acc_si_m_s2"] - quiet["imu_acc_si_m_s2"])
    t = quiet["imu_time_s"]
    np.testing.assert_array_equal(motion[(t < 20) | (t >= 26)], 0)
    assert motion.max() == pytest.approx(0.27, rel=0.15)


@pytest.mark.parametrize(("adapter", "prefix", "rate"),
                         [(bp_from_state, "bp", 75), (spo2_from_state, "spo2", 2),
                          (imu_from_state, "imu", 101)])
def test_sensor_clocks(resting, adapter, prefix, rate):
    data = render(adapter, resting, **{prefix + "_fs_hz": rate})
    clock = data[prefix + "_time_s"]
    assert clock.size == rate * resting.protocol.duration_s
    assert all(x.shape == clock.shape and np.isfinite(x).all() for x in data.values())
    with pytest.raises(ValueError, match="sampling frequency"):
        render(adapter, resting, **{prefix + "_fs_hz": 0})


def test_cardiopulm_imports():
    path = Path(__file__).resolve().parents[1] / "src/phrenic/cardiopulm.py"
    for node in ast.walk(ast.parse(path.read_text())):
        if isinstance(node, ast.Import):
            assert all(a.name.split(".")[0] in {"numpy", "scipy"} for a in node.names)
        if isinstance(node, ast.ImportFrom):
            allowed = {"gas", "sensors", "types"} if node.level else {"numpy", "scipy"}
            assert node.module.split(".")[0] in allowed


def test_optional_sensor_api_and_cli(tmp_path, capsys):
    import json

    import pandas as pd

    from phrenic import simulate_respiration
    from phrenic.cli import main

    channels = {"bp": "bp_mmhg", "spo2": "spo2_pct", "imu": "imu_acc_ap_m_s2",
                "eda": "eda_us", "resp_emg": "resp_emg_uv", "eeg": "eeg_uv"}
    names = tuple(channels)
    protocol = Protocol(duration_s=12)
    typed = simulate(protocol=protocol, hardware=Hardware(sensors=names))
    default = simulate(protocol=protocol)
    standard = simulate_respiration(duration_s=12)
    enabled = simulate_respiration(duration_s=12, **dict.fromkeys(names, True))
    for key in channels.values():
        assert key in typed and key in enabled
        assert key not in default and key not in standard

    flags = ["--" + name.replace("_", "-") for name in names]
    for args in (["--help"], ["simulate", "--help"]):
        with pytest.raises(SystemExit) as exc:
            main(args)
        assert exc.value.code == 0
    help_text = capsys.readouterr().out
    assert all(flag in help_text for flag in flags)
    assert main(["simulate", "--out", str(tmp_path), "--duration-s", "12", "--no-plot", *flags]) == 0
    units = json.loads((tmp_path / "metadata.json").read_text())["units"]
    for name, signal in channels.items():
        frame = pd.read_csv(tmp_path / f"{name}.csv")
        assert signal in frame and set(frame) <= units.keys()
        for column in frame:
            np.testing.assert_allclose(frame[column], enabled[column], atol=1e-12)
