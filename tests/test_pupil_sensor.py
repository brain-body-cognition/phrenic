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
    luma_to_cd_m2,
    pupil_from_state,
    simulate,
    simulate_respiration,
    watson_yellott_diameter_mm,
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


def _measure_resp_timing(rec, **hw_overrides):
    hw = replace(
        rec["hardware"],
        pupil_hippus_frac=0.0,
        pupil_drift_frac=0.0,
        pupil_blink_rate_per_min=0.0,
        **hw_overrides,
    )
    out = pupil_from_state(rec["state"], hw, np.random.default_rng(7))
    t = out["pupil_time_s"]
    y = out["pupil_true_mm"]
    phases, vals, lag_vol, lag_ons = [], [], [], []
    for b in rec["truth"].itertuples():
        if 12.0 < b.start_s and b.end_s < 110.0:
            ix = (t >= b.start_s) & (t < b.end_s)
            phases.extend(np.interp(t[ix], [b.start_s, b.insp_end_s, b.end_s], [0.0, np.pi, 2 * np.pi]))
            vals.extend(y[ix] - float(np.mean(y)))
            win = (t >= b.insp_end_s - 0.5) & (t <= b.insp_end_s + 2.2)
            t_pk = t[win][int(np.argmax(y[win]))]
            lag_vol.append(t_pk - b.insp_end_s)
            lag_ons.append(t_pk - b.start_s)
    design = np.column_stack([np.cos(phases), np.sin(phases), np.ones(len(phases))])
    c, s, _ = np.linalg.lstsq(design, vals, rcond=None)[0]
    deg = float(np.degrees(np.arctan2(s, c)) % 360.0)
    return deg, float(np.median(lag_vol)), float(np.median(lag_ons))


def test_two_muscle_pathways_and_rate_sweep_rotation():
    slow = simulate(Physiology(rate_bpm=8.0, rate_sd_bpm=0.0, vt_cv=0.0),
                    Protocol(duration_s=120.0), Hardware(sensors=("pupil", "rip")), seed=14)
    fast = simulate(Physiology(rate_bpm=18.0, rate_sd_bpm=0.0, vt_cv=0.0),
                    Protocol(duration_s=120.0), Hardware(sensors=("pupil", "rip")), seed=14)
    deg_slow, lv_slow, lo_slow = _measure_resp_timing(slow, pupil_symp_resp_share=0.0)
    deg_fast, lv_fast, lo_fast = _measure_resp_timing(fast, pupil_symp_resp_share=0.0)
    # Fast parasympathetic sphincter keeps lag behind peak volume near ~0.55 s across 8->18 bpm,
    # rotating peak cycle phase forward while onset-anchored lag shrinks with shorter inspiration.
    assert 0.45 <= lv_slow <= 0.62
    assert 0.48 <= lv_fast <= 0.65
    assert abs(lv_fast - lv_slow) < 0.12
    assert deg_fast - deg_slow > 45.0
    assert lo_slow - lo_fast > 1.2
    # Pure slow sympathetic dilator (Schaefer model) lags peak volume by ~1.1 s.
    _, lv_symp, _ = _measure_resp_timing(fast, pupil_symp_resp_share=1.0)
    assert 1.00 <= lv_symp <= 1.25
    assert lv_symp - lv_fast > 0.45
    # Inspiratory motor drive (pmus) peaks earlier than lung expansion at slow rates.
    _, lv_pmus, _ = _measure_resp_timing(slow, pupil_resp_drive="pmus", pupil_symp_resp_share=0.0)
    assert lv_pmus < lv_slow - 0.15


def test_watson_yellott_luminance_age_and_mechanical_bounds(recording):
    d_dark = watson_yellott_diameter_mm(0.0, age_years=28.58)
    d_mid = watson_yellott_diameter_mm(10.0, age_years=28.58)
    d_bright = watson_yellott_diameter_mm(100.0, age_years=28.58)
    d_old = watson_yellott_diameter_mm(10.0, age_years=75.0)
    assert d_dark == pytest.approx(7.75, abs=0.02)
    assert d_dark > d_mid > d_bright > 2.0
    assert d_old < d_mid - 0.7
    # Scalar luminance and age on Hardware lower baseline diameter and dark ceiling.
    young = render(recording, pupil_resp_frac=0, pupil_hippus_frac=0, pupil_drift_frac=0,
                   pupil_blink_rate_per_min=0, pupil_luminance_cd_m2=10.0, pupil_age_years=25.0)
    older = render(recording, pupil_resp_frac=0, pupil_hippus_frac=0, pupil_drift_frac=0,
                   pupil_blink_rate_per_min=0, pupil_luminance_cd_m2=10.0, pupil_age_years=75.0)
    assert float(older["pupil_true_mm"][0]) < float(young["pupil_true_mm"][0]) - 0.7
    # Huge arousal drive smoothly saturates inside physical iris limits [2.0, d_max(age)].
    d_max_old = min(8.5, watson_yellott_diameter_mm(0.0, age_years=75.0) + 0.55)
    extreme = pupil_from_state(
        recording["state"],
        replace(recording["hardware"], pupil_luminance_cd_m2=10.0, pupil_age_years=75.0,
                pupil_blink_rate_per_min=0),
        np.random.default_rng(7),
        arousal_drive=2.0,
    )
    assert np.all(extreme["pupil_true_mm"] >= 1.8)
    assert np.all(extreme["pupil_true_mm"] <= d_max_old)
    # Zero luminance still allows dark-room arousal dilation without exceeding anatomical ceiling.
    dark_ref = watson_yellott_diameter_mm(0.0, age_years=28.58)
    dark_ceil = min(8.5, dark_ref + 0.55)
    dark_dil = pupil_from_state(
        recording["state"],
        replace(recording["hardware"], pupil_resp_frac=0, pupil_hippus_frac=0, pupil_drift_frac=0,
                pupil_luminance_cd_m2=0.0, pupil_age_years=28.58, pupil_blink_rate_per_min=0),
        np.random.default_rng(7),
        arousal_drive=0.10,
    )
    assert float(dark_dil["pupil_true_mm"][-1]) > dark_ref
    assert np.all(dark_dil["pupil_true_mm"] <= dark_ceil)
    # Reject unphysical baseline outside anatomical stops.
    with pytest.raises(ValueError, match="pupil_baseline_mm"):
        render(recording, pupil_baseline_mm=9.0)


def test_movie_luminance_plr_asymmetry_and_task_cues():
    rec = simulate(
        Physiology(rate_sd_bpm=0, vt_cv=0),
        Protocol(duration_s=30.0, cue_times_s=(10.0, 20.0)),
        Hardware(sensors=("pupil",), pupil_resp_frac=0, pupil_hippus_frac=0,
                 pupil_drift_frac=0, pupil_blink_rate_per_min=0),
        seed=4,
    )
    # Step luminance: dim (0.5 cd/m^2) -> bright (80 cd/m^2) at 8 s -> dim (0.5 cd/m^2) at 18 s.
    t_lum = np.linspace(0.0, 30.0, 301)
    lum = np.where((t_lum >= 8.0) & (t_lum < 18.0), 80.0, 0.5)
    plr = pupil_from_state(rec["state"], rec["hardware"], np.random.default_rng(1),
                           luminance_cd_m2=(t_lum, lum))
    t, y = plr["pupil_time_s"], plr["pupil_true_mm"]
    d_dim = float(y[t < 7.5][-1])
    d_bright = float(y[(t > 16.0) & (t < 17.5)].mean())
    assert d_dim - d_bright > 2.0
    # Constriction reaches halfway faster than dark redilation (asymmetric PLR).
    mid = 0.5 * (d_dim + d_bright)
    t_constrict = float(t[(t >= 8.0) & (y <= mid)][0] - 8.0)
    t_redilate = float(t[(t >= 18.0) & (y >= mid)][0] - 18.0)
    assert 0.25 < t_constrict < t_redilate
    # Cue-evoked sympathetic dilation pulses peak ~1.25 s after cue times.
    cued = pupil_from_state(
        rec["state"],
        replace(rec["hardware"], pupil_cue_frac=0.04),
        np.random.default_rng(1),
    )
    rel = cued["pupil_true_mm"] / 4.06 - 1.0
    win1 = (t >= 10.0) & (t <= 15.0)
    assert float(t[win1][int(np.argmax(rel[win1]))] - 10.0) == pytest.approx(1.25, abs=0.06)
    assert float(rel[win1].max()) == pytest.approx(0.04, abs=1e-4)


def test_stimulus_validation_step_luminance_and_shared_blink_replay():
    rec = simulate(
        Physiology(rate_sd_bpm=0, vt_cv=0),
        Protocol(duration_s=20.0),
        Hardware(sensors=("pupil", "eeg"), pupil_resp_frac=0, pupil_hippus_frac=0,
                 pupil_drift_frac=0, pupil_blink_rate_per_min=20.0),
        seed=9,
    )
    # Shared blink onsets are preserved on returned state for re-rendering with luminance.
    assert rec["state"].blink_onsets_s is not None and len(rec["state"].blink_onsets_s) > 0
    # Frame-held step luminance does not start constricting before the cut + 0.20 s PLR delay.
    t_cut = np.array([0.0, 8.0, 14.0, 20.0])
    lum_cut = np.array([1.0, 80.0, 1.0, 1.0])
    step_out = pupil_from_state(
        rec["state"], replace(rec["hardware"], pupil_blink_rate_per_min=0.0),
        np.random.default_rng(1), luminance_cd_m2=(t_cut, lum_cut), luminance_mode="step",
    )
    t, y = step_out["pupil_time_s"], step_out["pupil_true_mm"]
    np.testing.assert_allclose(y[t < 8.18], y[0], atol=1e-12)
    assert float(y[t > 9.0][0]) < float(y[0]) - 1.0
    # Re-rendering on rec["state"] replays the same blink gap timestamps as the original render.
    replayed = pupil_from_state(
        rec["state"], rec["hardware"], np.random.default_rng(99),
        luminance_cd_m2=(t_cut, lum_cut), luminance_mode="step",
    )
    orig_edges = np.flatnonzero(np.diff(rec["pupil_blink_mask"], prepend=False, append=False))[::2]
    rep_edges = np.flatnonzero(np.diff(replayed["pupil_blink_mask"], prepend=False, append=False))[::2]
    np.testing.assert_array_equal(orig_edges, rep_edges)
    # Invalid timestamps or NaNs raise cleanly instead of poisoning output.
    with pytest.raises(ValueError, match="strictly increasing"):
        pupil_from_state(rec["state"], rec["hardware"], np.random.default_rng(1),
                         luminance_cd_m2=(np.array([0.0, 10.0, 10.0]), np.array([1.0, 5.0, 10.0])))
    with pytest.raises(ValueError, match="strictly increasing"):
        pupil_from_state(rec["state"], rec["hardware"], np.random.default_rng(1),
                         arousal_drive=(np.array([10.0, 5.0, 0.0]), np.array([0.0, 0.1, 0.0])))
    bad_arousal = np.zeros(rec["pupil_time_s"].size)
    bad_arousal[50] = np.nan
    with pytest.raises(ValueError, match="finite"):
        pupil_from_state(rec["state"], rec["hardware"], np.random.default_rng(1),
                         arousal_drive=bad_arousal)


def test_broadband_1f_spontaneous_wander(recording):
    quiet = render(recording, pupil_resp_frac=0, pupil_hippus_frac=0, pupil_drift_frac=0,
                   pupil_blink_rate_per_min=0, pupil_wander_frac=0.0)
    wander = render(recording, pupil_resp_frac=0, pupil_hippus_frac=0, pupil_drift_frac=0,
                    pupil_blink_rate_per_min=0, pupil_wander_frac=0.08, pupil_wander_exponent=2.0)
    np.testing.assert_array_equal(quiet["pupil_true_mm"], 4.06)
    rel = wander["pupil_true_mm"] / 4.06 - 1.0
    assert 0.05 < float(np.std(rel)) < 0.12
    # Power decreases with frequency (true 1/f roll-off across 0.03-1.0 Hz) and stays bounded.
    freqs = np.fft.rfftfreq(rel.size, 1.0 / 50.0)
    psd = np.abs(np.fft.rfft(rel)) ** 2
    low_p = float(np.mean(psd[(freqs >= 0.03) & (freqs <= 0.15)]))
    mid_p = float(np.mean(psd[(freqs >= 0.20) & (freqs <= 0.50)]))
    high_p = float(np.mean(psd[(freqs >= 0.80) & (freqs <= 1.50)]))
    assert low_p > mid_p > high_p
    assert np.all(wander["pupil_true_mm"] >= 1.8)
    assert np.all(wander["pupil_true_mm"] <= 8.5)


def test_luma_to_cd_m2_mapping_and_validation():
    assert luma_to_cd_m2(0.0) == pytest.approx(8.0)
    assert luma_to_cd_m2(1.0) == pytest.approx(88.0)
    arr = luma_to_cd_m2(np.array([0.0, 0.5, 1.0]), ambient_cd_m2=4.0, peak_cd_m2=100.0, gamma=2.0)
    np.testing.assert_allclose(arr, [4.0, 29.0, 104.0])
    with pytest.raises(ValueError, match="finite"):
        luma_to_cd_m2(np.array([0.5, np.nan]))
