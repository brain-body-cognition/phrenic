import ast
import json
from dataclasses import replace
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from scipy.signal import butter, find_peaks, sosfiltfilt

from phrenic import Hardware, Physiology, Protocol, fnirs_from_state, simulate
from phrenic.cli import main


@pytest.fixture(scope="module")
def recording():
    return simulate(Physiology(rsa_amp_bpm=7), Protocol(duration_s=120),
                    Hardware(sensors=("fnirs", "ecg"), noise_level=0), seed=11)


@pytest.mark.parametrize("lag", [0, 55, 90])
def test_compartment_phases(recording, lag):
    state = recording["state"]
    # Isolate three known frequencies on the native clocks to measure transfer phase.
    volume = 0.25 * np.cos(2 * np.pi * 0.25 * state.latent_time_s)
    gas = 40 + np.cos(2 * np.pi * 0.025 * state.time_s)
    controlled = replace(state, volume=volume, paco2_mmhg=gas, beats_s=np.array([]),
                         mayer=np.cos(2 * np.pi * 0.1 * state.ecg_time_s))
    hw = replace(recording["hardware"], fnirs_short_long_hbr_lag_deg=lag)
    out = fnirs_from_state(controlled, hw, np.random.default_rng(1))
    t = out["fnirs_time_s"]
    window = np.hanning(t.size)

    def component(channel, hz):
        signal = out["fnirs_" + channel + "_um"]
        return np.sum(window * signal * np.exp(-2j * np.pi * hz * t))

    def phase(a, b, hz):
        return np.angle(component(a, hz) / component(b, hz), deg=True)
    rms_hbo = np.sqrt(2) * abs(component("short_hbo", 0.25)) / window.sum()
    assert rms_hbo == pytest.approx(0.055, abs=0.001)
    delay = -np.angle(component("long_hbo", 0.025)) / (2 * np.pi * 0.025)
    assert delay == pytest.approx(6.5, abs=0.15)
    assert phase("short_hbo", "short_hbr", 0.25) == pytest.approx(-9, abs=1)
    assert phase("long_hbr", "short_hbr", 0.25) == pytest.approx(lag, abs=1)
    assert phase("long_hbo", "long_hbr", 0.25) == pytest.approx(-9-lag, abs=1)
    assert phase("short_hbo", "short_hbr", 0.1) == pytest.approx(-40, abs=1)
    assert phase("long_hbo", "long_hbr", 0.1) == pytest.approx(-100, abs=1)
    assert phase("long_hbo", "long_hbr", 0.025) == pytest.approx(-135, abs=1)


@pytest.mark.parametrize("distance,mm", [("short", 8), ("long", 35)])
def test_modified_beer_lambert(recording, distance, mm):
    # Independently tabulated Prahl decadic coefficients, M^-1 cm^-1.
    epsilon = np.array([[586, 1548.52], [1058, 691.32]])
    prefix = f"fnirs_{distance}_"
    raw = np.column_stack([recording[prefix + f"raw_{wl}"] for wl in (760, 850)])
    od = np.column_stack([recording[prefix + f"od_{wl}"] for wl in (760, 850)])
    hb = np.column_stack([recording[prefix + name] for name in ("hbo_um", "hbr_um")])
    assert (raw > 0).all()
    measured = -np.log(raw)
    np.testing.assert_allclose(measured, od, atol=2e-16)
    recovered = np.linalg.solve(epsilon * np.log(10) * 1e-6 * 6 * mm / 10, measured.T).T
    np.testing.assert_allclose(recovered, hb, atol=5e-14)


def test_optical_beats_recover_rsa_and_amplitude(recording):
    t = recording["fnirs_time_s"]
    absorption = -np.log(recording["fnirs_short_raw_850"])
    cardiac = sosfiltfilt(butter(3, [0.65, 4], fs=12.5, btype="bandpass", output="sos"),
                          absorption)
    peaks, _ = find_peaks(cardiac, distance=7, prominence=0.001)
    state = recording["state"]
    # Sub-sample peak timing from local curvature at the optical maximum.
    y0, y1, y2 = cardiac[peaks-1], cardiac[peaks], cardiac[peaks+1]
    offset = 0.5 * (y0-y2) / (y0-2*y1+y2)
    times = (peaks+offset) / 12.5
    valid = (times > 2) & (times < t[-1]-2)
    times = times[valid]
    heights = (y1 - 0.25*(y0-y2)*offset)[valid]
    beat = state.beats_s[(state.beats_s+0.19 > 2) & (state.beats_s+0.19 < t[-1]-2)]
    np.testing.assert_allclose(times, beat+0.19, atol=0.03)
    assert np.corrcoef(np.diff(times), np.diff(beat))[0, 1] > 0.95
    midpoint_volume = np.interp((times[1:]+times[:-1])/2-0.19, state.latent_time_s, state.volume)
    assert np.corrcoef(np.diff(times), midpoint_volume)[0, 1] < -0.6
    assert np.corrcoef(heights, np.interp(beat, state.latent_time_s, state.volume))[0, 1] < -0.65
    assert 0.001 < np.std(cardiac) < 0.002


def test_cli_export(tmp_path):
    assert main(["simulate", "--fnirs", "--out", str(tmp_path), "--duration-s", "20",
                 "--no-plot"]) == 0
    data = pd.read_csv(tmp_path / "fnirs.csv")
    units = json.loads((tmp_path / "metadata.json").read_text())["units"]
    assert data.shape == (250, 13)
    assert set(data.columns) <= units.keys()


def test_no_neuroimaging_imports():
    forbidden = {"h5py", "neuroresp", "mne", "nibabel", "nilearn", "mne_nirs", "snirf"}
    for path in (Path(__file__).resolve().parents[1] / "src/phrenic").rglob("*.py"):
        for node in ast.walk(ast.parse(path.read_text())):
            if isinstance(node, ast.Import):
                assert all(a.name.split(".")[0] not in forbidden for a in node.names)
            elif isinstance(node, ast.ImportFrom) and node.module:
                assert node.module.split(".")[0] not in forbidden


def test_alternate_optodes_and_clock(recording):
    state = recording["state"]
    hw = Hardware(sensors=("fnirs",), fnirs_wavelengths_nm=(785, 830),
                  fnirs_short_mm=10, fnirs_long_mm=30, fnirs_fs_hz=10,
                  fnirs_dpf=5, fnirs_mayer_scale=0, noise_level=0)
    out = fnirs_from_state(state, hw, np.random.default_rng(2))
    assert len(out["fnirs_time_s"]) == 1200
    np.testing.assert_allclose(np.diff(out["fnirs_time_s"]), 0.1)
    assert "fnirs_short_raw_760" not in out
    for name, mm in (("short", 10), ("long", 30)):
        hb = np.stack([out[f"fnirs_{name}_{species}_um"] for species in ("hbo", "hbr")])
        for wavelength, epsilon in [(785, [733, 983.12]), (830, [974, 693.04])]:
            expected = epsilon @ hb * (mm / 10 * 5 * np.log(10) * 1e-6)
            np.testing.assert_allclose(-np.log(out[f"fnirs_{name}_raw_{wavelength}"]),
                                       expected, atol=2e-16)
