import ast
import json
from dataclasses import replace
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from phrenic import (
    Hardware,
    Physiology,
    Protocol,
    pupil_from_state,
    simulate,
    simulate_respiration,
)
from phrenic.cli import main


@pytest.fixture(scope="module")
def recording():
    return simulate(Physiology(rate_sd_bpm=0, vt_cv=0),
                    Protocol(duration_s=120, sigh_times_s=(65,), hold_intervals_s=((93, 6),)),
                    Hardware(sensors=("pupil", "rip")), seed=14)


def render(recording, **settings):
    hw = replace(recording["hardware"], **settings)
    return pupil_from_state(recording["state"], hw, np.random.default_rng(7))


def test_baseline_and_expiratory_harmonic(recording):
    assert "rip_volume" in recording
    isolated = render(recording, pupil_hippus_frac=0, pupil_drift_frac=0)
    t = isolated["pupil_time_s"]
    assert np.median(isolated["pupil_true_mm"]) == pytest.approx(4.06, abs=0.01)
    relative = isolated["pupil_true_mm"] / 4.06 - 1
    np.testing.assert_allclose(np.diff(t), 1 / 50)
    # Use the cohorts' onset, peak expansion, next onset phase convention.
    phases, values = [], []
    for b in recording["truth"].itertuples():
        if 8 < b.start_s and b.end_s < 60:
            ix = (t >= b.start_s) & (t < b.end_s)
            phases.extend(np.interp(t[ix], [b.start_s, b.insp_end_s, b.end_s], [0, np.pi, 2*np.pi]))
            values.extend(relative[ix])
    design = np.column_stack([np.cos(phases), np.sin(phases), np.ones(len(phases))])
    cosine, sine, _ = np.linalg.lstsq(design, values, rcond=None)[0]
    assert 0.004 < np.hypot(cosine, sine) < 0.005
    assert 210 < np.degrees(np.arctan2(sine, cosine)) % 360 < 240
    # The closed-airway plateau outlasts the iris response.
    assert np.ptp(relative[(t > 97.8) & (t < 99)]) < 1e-5


def test_sigh_response(recording):
    quiet = render(recording, pupil_resp_frac=0, pupil_hippus_frac=0, pupil_drift_frac=0)
    np.testing.assert_array_equal(quiet["pupil_true_mm"], 4.06)
    pulse = render(recording, pupil_resp_frac=0, pupil_hippus_frac=0, pupil_drift_frac=0,
                   pupil_sigh_frac=0.024)
    delta = pulse["pupil_true_mm"] / quiet["pupil_true_mm"] - 1
    t = pulse["pupil_time_s"]
    onset, = recording["truth"].loc[recording["truth"].is_sigh, "start_s"]
    assert np.all(delta[t < onset] == 0)
    assert t[delta.argmax()] - onset == pytest.approx(1.25, abs=0.06)
    assert delta.max() == pytest.approx(0.024, abs=1e-5)


def test_blinks_and_custom_clock(recording):
    data = render(recording, pupil_fs_hz=40)
    clear = render(recording, pupil_fs_hz=40, pupil_blink_rate_per_min=0)
    mask = data["pupil_blink_mask"]
    assert mask.dtype == bool and mask.any()
    np.testing.assert_array_equal(np.isnan(data["pupil_diameter_mm"]), mask)
    np.testing.assert_allclose(data["pupil_true_mm"], clear["pupil_true_mm"])
    assert not clear["pupil_blink_mask"].any()
    np.testing.assert_array_equal(clear["pupil_true_mm"], clear["pupil_diameter_mm"])
    np.testing.assert_allclose(np.diff(clear["pupil_time_s"]), 1 / 40)
    edges = np.flatnonzero(np.diff(mask, prepend=False, append=False))
    widths = (edges[1::2] - edges[::2]) / 40
    assert np.median(widths) == pytest.approx(0.15, abs=0.035)
    residual = data["pupil_diameter_mm"] - data["pupil_true_mm"]
    assert np.nanmin(residual) < -0.02 and np.nanmax(residual) > 0.02


def test_shared_autonomic_inputs(recording):
    state = recording["state"]
    hw = Hardware(sensors=("pupil",), pupil_resp_frac=0, pupil_blink_rate_per_min=0)
    quiet = replace(state, mayer=np.zeros_like(state.mayer),
                    depth_drift=np.array([[0., 0.], [60., 1.]]))
    data = pupil_from_state(quiet, hw, np.random.default_rng(7))
    t = data["pupil_time_s"]
    np.testing.assert_allclose(data["pupil_true_mm"][t < 60], 4.06)
    assert data["pupil_true_mm"][-1] == pytest.approx(4.06 * 1.04, abs=1e-4)
    wave = np.sin(2*np.pi*0.10*state.ecg_time_s)
    data = pupil_from_state(replace(quiet, mayer=wave), replace(hw, pupil_drift_frac=0),
                            np.random.default_rng(7))
    ix = t > 10
    lagged = np.sin(2*np.pi*0.10*(t[ix] - 1.2))
    assert np.corrcoef(lagged, data["pupil_true_mm"][ix])[0, 1] > 0.99
    assert np.ptp(data["pupil_true_mm"][ix]) / (2 * 4.06) == pytest.approx(0.015, rel=0.05)


@pytest.mark.parametrize("model", ["analytic", "mechanics"])
def test_optional_api_preserves_recording(model):
    base = simulate_respiration(duration_s=15, model=model)
    observed = simulate_respiration(duration_s=15, model=model, pupil=True)
    assert "pupil_true_mm" not in base and len(observed["pupil_true_mm"]) == 750
    np.testing.assert_array_equal(base["ecg"], observed["ecg"])
    np.testing.assert_array_equal(base["rip_volume"], observed["rip_volume"])


def test_cli_pupil(tmp_path, capsys):
    with pytest.raises(SystemExit) as help_exit:
        main(["simulate", "--help"])
    assert help_exit.value.code == 0 and "--pupil" in capsys.readouterr().out
    assert main(["simulate", "--pupil", "--duration-s", "20", "--out", str(tmp_path), "--no-plot"]) == 0
    frame = pd.read_csv(tmp_path / "pupil.csv")
    units = json.loads((tmp_path / "metadata.json").read_text())["units"]
    assert frame.shape == (1000, 4)
    assert {key: units[key] for key in frame} == {
        "pupil_time_s": "s", "pupil_diameter_mm": "mm", "pupil_true_mm": "mm", "pupil_blink_mask": "boolean"}
    np.testing.assert_array_equal(frame.pupil_diameter_mm.isna(), frame.pupil_blink_mask)


def test_pupil_imports():
    path = Path(__file__).resolve().parents[1] / "src/phrenic/pupil.py"
    for node in ast.walk(ast.parse(path.read_text())):
        if isinstance(node, ast.Import):
            assert all(alias.name.split(".")[0] in {"numpy", "scipy"} for alias in node.names)
        if isinstance(node, ast.ImportFrom):
            allowed = {"sensors", "types"} if node.level else {"numpy", "scipy"}
            assert node.module.split(".")[0] in allowed
