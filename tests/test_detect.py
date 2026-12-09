"""Native respiratory annotation contracts and independent waveform plants."""

import ast
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from phrenic import (
    EVENT_COLUMNS,
    LANDMARK_COLUMNS,
    FusionResult,
    Hardware,
    Physiology,
    Protocol,
    annotate_respiration,
    extract_landmarks,
    fuse_rip_straps,
    infer_polarity,
    simulate,
    simulate_respiration,
    simulate_sensors_from_flow,
    to_harp_event_tables,
)


def test_import_boundary():
    for module in ("detect", "landmarks", "fusion"):
        tree = ast.parse((Path(__file__).parents[1] / "src" / "phrenic" / f"{module}.py").read_text())
        for node in ast.walk(tree):
            if isinstance(node, ast.ImportFrom) and node.level:
                assert module != "fusion" and node.level == 1 and node.module in {None, "types", "landmarks", "fusion"}
                continue
            names = (
                [node.module]
                if isinstance(node, ast.ImportFrom)
                else [a.name for a in node.names]
                if isinstance(node, ast.Import)
                else []
            )
            assert all(
                s.split(".")[0] in sys.stdlib_module_names | {"numpy", "scipy", "pandas", "phrenic"}
                for s in names
            )


@pytest.mark.parametrize("offset", [0, 7])
def test_flow_landmarks_and_volume(offset):
    fs = 50
    s = simulate_respiration(duration_s=100, fs=fs, seed=12)
    t, q = s["time_s"], s["flow_l_s"]
    r = extract_landmarks(q + offset + 0.035 * np.sin(t / 25), fs, sensor="airflow")
    assert tuple(r.breaths) == LANDMARK_COLUMNS
    assert abs(len(r.breaths) - len(s["truth"])) <= 2
    pairs = pd.merge_asof(
        r.breaths, s["truth"], on="start_s", direction="nearest", tolerance=0.4, suffixes=("", "_ref")
    )
    assert pairs.vt_l_ref.notna().all()
    np.testing.assert_allclose(pairs.vt_l, pairs.vt_l_ref, atol=0.015)
    for col in ("insp_end_s", "exp_start_s", "exp_end_s", "end_s"):
        assert (pairs[col] - pairs[col + "_ref"]).abs().mean() < 0.22
    for b in r.breaths.itertuples():
        ref = s["truth"].iloc[np.argmin(abs(s["truth"].start_s - b.start_s))]
        i, l, n = np.rint(fs * ref[["start_s", "exp_start_s", "end_s"]].to_numpy(float)).astype(int)
        assert abs(b.start_s - ref.start_s) < 0.2
        assert abs(b.insp_peak_s - t[i + np.argmax(q[i:l])]) < 0.09
        assert abs(b.exp_peak_s - t[l + np.argmin(q[l:n])]) < 0.09


def test_capno_transition_clock():
    fs = 40
    t = np.arange(4000) / fs
    co2 = np.interp(t % 4, [0, 0.3, 1.6, 2, 3.975], [37, 0, 0, 37, 37])
    raw = extract_landmarks(co2, fs, sensor="capnogram", time_s=t + 10)
    comp = extract_landmarks(co2, fs, sensor="capnogram", time_s=t + 10, compensate_lag=True)
    origin = 4 * np.round((raw.breaths.start_s - 10) / 4) + 10
    assert len(origin) >= 22
    assert abs(raw.breaths.insp_start_s - origin).max() < 0.13
    assert abs(raw.breaths.exp_start_s - origin - 1.6).max() < 0.13
    np.testing.assert_allclose(raw.breaths.start_s - comp.breaths.start_s, 2)
    assert comp.breaths.vt_l.isna().all()


@pytest.mark.parametrize("sign", [1, -1])
def test_polarity_and_chest_wall_dwells(sign):
    fs = 25
    s = simulate_respiration(duration_s=100, fs=fs, duty_cycle=0.32, exp_pause_s=0.85, seed=5)
    r = extract_landmarks(sign * s["rip_volume"], fs, sensor="rip")
    assert (r.polarity.polarity, r.polarity.status) == (sign, "inferred")
    assert set(r.states) == {1, -1, 0, 2, 999}
    assert r.breaths.trough_dwell_s.median() > r.breaths.peak_dwell_s.median() + 0.35
    assert r.breaths.polarity_known.eq("inferred").all()
    assert r.breaths.vt_l.isna().all()


@pytest.mark.parametrize("cue", ["ecg", "ppg"])
def test_rsa_on_inverted_ac(cue):
    fs = 25
    s = simulate_respiration(duration_s=120, fs=fs, rate_bpm=13, seed=9)
    replay = simulate_sensors_from_flow(s["flow_l_s"], fs, noise_level=0.002, ecg_fs=100, rsa_amp_bpm=8)
    for sign in (-1, 1):
        p = infer_polarity(
            sign * replay["ac_belt"],
            fs,
            sensor="ac_belt",
            **{cue: replay[cue], cue + "_fs": 100 if cue == "ecg" else fs},
        )
        assert p.status == "inferred" and p.polarity == sign
    p = infer_polarity(np.cos(np.arange(3000) * 2 * np.pi / 100), fs, sensor="ac_belt")
    assert p.status == "unknown" and p.polarity is None


@pytest.mark.parametrize("phase,prefix", [("peak", "insp"), ("trough", "exp")])
@pytest.mark.parametrize("seconds", [4, 8, 14])
def test_planted_holds_and_short_pauses(phase, prefix, seconds):
    s = simulate_respiration(
        duration_s=100, fs=25, hold_intervals_s=((42, seconds),), hold_phase=phase, seed=9
    )
    for sensor, key in (("airflow", "flow_l_s"), ("rip", "rip_volume"), ("ac_belt", "ac_belt")):
        r = annotate_respiration(s[key], 25, sensor=sensor, polarity=1)
        holds = r.events.query("event_type=='pause_or_hold' and onset_s < 46 and end_s > 42")
        sub = prefix + ("_pause" if seconds == 4 else "_hold")
        if sensor == "ac_belt" and seconds >= 8:
            sub = "flat_belt_" + sub
        assert holds.subtype.tolist() == [sub], (sensor, holds)
        assert not r.landmarks.loose_mask[43 * 25 : 45 * 25].any()


@pytest.mark.parametrize("rail_sign", [1, -1], ids=["upper_rail", "lower_rail"])
def test_rail_timing_rescue_and_dropout(rail_sign):
    fs = 25
    t = np.arange(3000) / fs
    phase = (t - (2.5 / 6.5) * np.clip(t - 40, 0, 6.5)) / 4
    deep = (t >= 40) & (t < 46.5)
    x = np.minimum((1 + deep) * (1 - np.cos(2 * np.pi * phase)) - 1, 0.75)
    x[75 * fs : 84 * fs] = 0.12
    r = annotate_respiration(rail_sign * x, fs, sensor="ac_belt", polarity=1)
    assert r.breaths.is_sigh.sum() == 1
    event = r.events.query("event_type=='sigh' and onset_s < 46 and end_s>40")
    assert event.evidence_tier.tolist() == ["clipped_timing_only"]
    assert event.subtype.tolist() == ["clipped_deep_breath"]
    assert r.scores["sigh_score"] > 0 and r.scores["depth_censored"]
    assert r.landmarks.loose_mask[76 * fs : 83 * fs].all()
    assert not r.events.eval("onset_s < 83 and end_s > 76").any()


def test_taper_versus_symmetric_modulation():
    fs = 25
    # Leave three complete peak-to-peak cycles after the modulation starts.
    t = np.arange(300 * fs) / fs
    amp = np.ones(len(t))
    for k, gain in enumerate([2.15, 1.8, 1.5, 1.28, 1.1]):
        amp[(t >= 60 + 4 * k) & (t < 64 + 4 * k)] = gain
    amp += 0.5 * np.sin(2 * np.pi * (t - 120) / 45) * (t >= 120)
    r = annotate_respiration(amp * np.sin(2 * np.pi * t / 4), fs, sensor="airflow")
    burst = r.events.query("event_type=='tapering_burst'")
    assert len(burst) == 1 and abs(burst.onset_s.iloc[0] - 60) < 1
    assert r.traces["burst_prob"][(t > 60) & (t < 75)].max() > 0.6
    assert r.scores["burst_score"] > 0
    assert r.events.query("event_type=='periodic_breathing' and end_s>200").shape[0] == 1


@pytest.mark.parametrize("effort", ["central", "obstructive", "mixed"])
def test_dual_rip_effort_and_delayed_desaturation(effort):
    fs = 25
    t = np.arange(240 * fs) / fs
    low = (t >= 152) & (t < 168)
    flow = np.sin(2 * np.pi * t / 4)
    chest = np.cos(2 * np.pi * t / 4)
    abdomen = chest.copy()
    if effort == "central":
        chest[low] = abdomen[low] = 0
    else:
        abdomen[low] = -chest[low]
        if effort == "mixed":
            chest[low & (t < 160)] = abdomen[low & (t < 160)] = 0
    flow[low] = 0
    sat = np.full(240, 97.0)
    sat[177:185] = 93.0
    r = annotate_respiration(
        flow, fs, sensor="airflow", spo2=sat, spo2_fs=1, rip_chest=chest, rip_abdomen=abdomen
    )
    ap = r.events.query("event_type=='apnoea_hypopnoea' and onset_s<160 and end_s>160")
    assert ap.subtype.tolist() == [effort + "_apnoea"]
    assert ap.evidence_tier.tolist() == ["confirmed_spo2"]


def test_pre_event_baseline_and_spo2_at_borderline_depth():
    fs = 25
    t = np.arange(440 * fs) / fs
    gain = np.interp(t, [0, 80, 180, 440], [2, 2, 0.65, 0.65])
    flow = gain * np.sin(2 * np.pi * t / 4)
    flow[(t >= 360) & (t < 380)] *= 0.68
    sat = np.full(440, 97.0)
    sat[382:387] = 93.0
    for kwargs, count in [({}, 0), ({"spo2": sat, "spo2_fs": 1}, 1)]:
        r = annotate_respiration(flow, fs, sensor="airflow", **kwargs)
        hit = r.events.query("event_type=='apnoea_hypopnoea' and onset_s<375 and end_s>365")
        assert len(hit) == count
        if count:
            assert hit.evidence_tier.iloc[0] == "confirmed_spo2"


def test_transients_and_harp_tables():
    fs = 25
    t = np.arange(120 * fs) / fs
    x = np.sin(2 * np.pi * t / 4)
    x[(t > 40.8) & (t < 41.2)] = 0
    motion = (t >= 78) & (t < 79)
    x[motion] += 4 * np.sin(2 * np.pi * 4 * t[motion])
    r = annotate_respiration(x, fs, sensor="airflow", run_id="pilot", source_channel="q", motion=motion)
    assert tuple(r.events) == EVENT_COLUMNS
    assert "swallow" in set(r.resp_events.kind)
    assert "motion_spike" in set(r.sensor_events.kind)
    assert to_harp_event_tables(r, "pilot", source_channel="q")[0].equals(r.resp_events)
    resp, sensor = to_harp_event_tables(
        r,
        "trial",
        source_channel="flow",
        evidence_channels=["flow", "sat"],
        source_clock_id="clock",
        time_reference_id="start",
    )
    assert tuple(resp) == (
        "run_id",
        "event_number",
        "kind",
        "onset_s",
        "duration_s",
        "onset_sd_s",
        "score",
        "evidence_channels",
        "detector",
        "detector_version",
        "time_reference_id",
        "details",
    )
    assert tuple(sensor) == (
        "run_id",
        "event_number",
        "source_channel",
        "kind",
        "onset_s",
        "duration_s",
        "severity",
        "detector",
        "detector_version",
        "source_clock_id",
        "time_reference_id",
        "details",
    )
    assert resp.evidence_channels.eq("flow,sat").all() and sensor.source_clock_id.eq("clock").all()
    assert not r.breaths.query("event_censored").is_sigh.any()


def test_faults_clock_gaps_and_empty_result():
    fs = 25
    t = np.arange(1500) / fs
    x = np.sin(t)
    x[300:400] = np.nan
    t[700:] += 120
    r = annotate_respiration(x, fs, time_s=t, sensor="belt")
    assert (r.landmarks.states[300:400] == 999).all()
    assert not r.breaths.eval("start_s < 28 and end_s > 147").any()
    assert np.isnan(r.traces["pause_prob"][300:400]).all()
    empty = annotate_respiration(np.full(100, np.nan), fs)
    assert empty.events.empty and empty.breaths.empty
    assert empty.scores["sigh_score"] is None
    assert tuple(empty.events) == EVENT_COLUMNS


def test_capno_hold_level_and_ac_abstention():
    from phrenic import capnogram_from_flow

    for phase, expected in (("peak", "insp_hold"), ("trough", "exp_hold")):
        sim = simulate_respiration(
            duration_s=100, fs=25, seed=3, hold_phase=phase, hold_intervals_s=((42, 12),)
        )
        gas = capnogram_from_flow(sim["flow_l_s"], 25, noise_level=0)
        cap = annotate_respiration(gas, 25, sensor="capnogram", compensate_lag=True)
        assert cap.events.query("event_type=='pause_or_hold'").subtype.tolist() == [expected]
        belt = annotate_respiration(sim["ac_belt"], 25, sensor="ac_belt", polarity="unknown")
        assert belt.events.query("event_type=='pause_or_hold'").subtype.tolist() == ["flat_belt_candidate"]


def test_burst_score_is_stable_on_different_sample_clocks():
    scores, peaks = [], []
    for fs in (20, 80):
        t = np.arange(180 * fs) / fs
        gain = np.ones(len(t))
        for k, amplitude in enumerate((2.15, 1.8, 1.5, 1.28, 1.1)):
            gain[(t >= 60 + 4 * k) & (t < 64 + 4 * k)] = amplitude
        r = annotate_respiration(gain * np.sin(2 * np.pi * t / 4), fs, sensor="airflow")
        scores.append(r.scores["burst_score"])
        peaks.append(r.traces["burst_prob"].max())
        assert len(r.events.query("event_type=='tapering_burst'")) == 1
    np.testing.assert_allclose(scores[0], scores[1], rtol=0.1)
    np.testing.assert_allclose(peaks[0], peaks[1], rtol=0.1)


@pytest.mark.parametrize("extra,gain,expected", [(1.7, 1.8, True), (0, 2.2, False), (2, 1, False)])
def test_belt_sigh_requires_lengthening_and_expansion(extra, gain, expected):
    fs = 25
    t = np.arange(140 * fs) / fs
    # An otherwise identical seven-second cycle, lengthened in absolute time.
    inside = (t >= 56) & (t < 63 + extra)
    phase = (t - extra / (7 + extra) * np.clip(t - 56, 0, 7 + extra)) / 7
    belt = (1 + (gain - 1) * inside) * (1 - np.cos(2 * np.pi * phase)) - 1
    result = annotate_respiration(belt, fs, sensor="belt", polarity=1)
    assert result.breaths.is_sigh.sum() == int(expected)
    assert (result.scores["sigh_score"] > 0) == expected
    assert not result.breaths.in_burst.any()
    assert result.breaths.loc[~result.breaths.is_sigh, "sigh_strength"].eq(0).all()


@pytest.mark.parametrize("sensor,tag", [
    ("airflow", "expiratory"), ("thermistor", "expiratory"),
    ("airflow", "inspiratory"), ("airflow", "external_motion"), ("airflow", "unknown_polarity"),
    ("belt", "expiratory"), ("ac_belt", "expiratory"), ("rip", "expiratory"),
])
def test_cough_candidate_requires_airway_direction_and_clean_flanks(sensor, tag):
    fs = 50
    t = np.arange(100 * fs) / fs
    spike = 8 * np.exp(-(((t - 52) / 0.07) ** 2))
    flow = np.sin(np.pi * t / 2) + (spike if tag == "inspiratory" else -spike)
    result = annotate_respiration(
        flow,
        fs,
        sensor=sensor,
        polarity="unknown" if tag == "unknown_polarity" else 1,
        motion=abs(t - 52) < 1 if tag == "external_motion" else None,
    )
    transient = result.events.query("event_type == 'swallow_or_motion'")
    if tag == "expiratory" and sensor in {"airflow", "thermistor"}:
        assert transient.evidence_tier.tolist() == ["unvalidated_exploratory"]
        assert transient.subtype.tolist() == ["cough"]
        assert result.resp_events.kind.tolist() == ["cough"]
        assert "motion_spike" not in set(result.sensor_events.kind)
    else:
        assert "cough" not in set(result.resp_events.kind)
        assert "motion_spike" in set(result.sensor_events.kind)
    assert not (result.breaths.is_sigh | result.breaths.in_burst).any()


def test_zero_dip_taper_intensity_and_bounded_trace():
    fs = 25
    t = np.arange(160 * fs) / fs
    time = np.maximum(0, t - 60)
    envelope = -np.expm1(-time / 2) * np.exp(-time / 12)
    carrier = np.sin(np.pi * t / 2)
    scores = []
    for amplitude in (2, 4):
        result = annotate_respiration(carrier * (1 + amplitude * envelope), fs, sensor="airflow")
        assert "tapering_burst" in set(result.events.event_type)
        assert np.all((0 <= result.traces["burst_prob"]) & (result.traces["burst_prob"] <= 1))
        scores.append(result.scores["burst_score"])
    assert scores[1] > scores[0]


def test_calibrated_volume_sigh_keeps_amplitude_order_without_lengthening():
    fs = 25
    t = np.arange(160 * fs) / fs
    scores = []
    for gain in (2, 4):
        flow = np.sin(t * np.pi / 2) * np.where((t >= 60) & (t < 64), gain, 1)
        result = annotate_respiration(flow, fs, sensor="airflow")
        assert result.breaths.is_sigh.sum() == 1
        assert not result.breaths.in_burst.any()
        scores.append(result.scores["sigh_score"])
    assert scores[1] > scores[0]


@pytest.mark.parametrize("fine_row", ["missing", "post_sigh_pause"])
def test_coarse_sigh_survives_missing_or_paused_fine_breath(monkeypatch, fine_row):
    from phrenic import detect

    fs = 25
    t = np.arange(120 * fs) / fs
    phase = (t - (2.5 / 6.5) * np.clip(t - 40, 0, 6.5)) / 4
    deep = (t >= 40) & (t < 46.5)
    belt = np.minimum((1 + deep) * (1 - np.cos(2 * np.pi * phase)) - 1, 0.75)

    def fine_landmarks(*args, **kwargs):
        land = extract_landmarks(*args, **kwargs)
        owner = (land.breaths.start_s <= 43) & (land.breaths.end_s > 43)
        assert owner.any()
        if fine_row == "missing":
            land.breaths = land.breaths.loc[~owner].reset_index(drop=True)
        else:
            land.breaths.loc[owner, "trough_dwell_s"] = 5.0
        return land

    monkeypatch.setattr(detect, "extract_landmarks", fine_landmarks)
    result = annotate_respiration(belt, fs, sensor="belt", polarity=1)
    sigh = result.events.query("event_type == 'sigh'")
    assert sigh.subtype.tolist() == ["clipped_deep_breath"]
    assert sigh.peak_ratio.isna().all()
    assert result.breaths.is_sigh.sum() == int(fine_row == "post_sigh_pause")
    assert result.scores["sigh_score"] > 0
    assert result.traces["sigh_prob"].any()


@pytest.mark.parametrize("phase,subtype", [("peak", "flat_belt_insp_hold"), ("trough", "flat_belt_exp_hold")])
def test_scanner_belt_hold_phase_with_reversed_wiring(phase, subtype):
    sim = simulate_respiration(duration_s=100, fs=25, hold_intervals_s=((42, 14),), hold_phase=phase, seed=9)
    for sign in (-1, 1):
        result = annotate_respiration(sign * sim["ac_belt"], 25, sensor="belt", polarity=sign)
        holds = result.events.query("event_type == 'pause_or_hold' and onset_s < 50 < end_s")
        assert holds.subtype.tolist() == [subtype]
        sighs = result.events.query("event_type == 'sigh'")
        assert not ((sighs.onset_s < holds.end_s.iat[0]) & (sighs.end_s > holds.onset_s.iat[0])).any()


@pytest.mark.parametrize("sign", [1, -1])
def test_forward_breath_censoring_symmetry_and_clock(sign):
    from phrenic import score_clipped_breath

    fs = 20
    t = np.arange(80 * fs) / fs
    x = np.minimum(-np.cos(2*np.pi*t/4), 0.8)
    mask = x == 0.8
    direct = score_clipped_breath(x, fs, 32, 36, clip_mask=mask)
    reflected = score_clipped_breath(sign*x, fs, 132, 136, time_s=t+100, clip_mask=mask)
    assert set(direct.posteriors) == {"normal_breath", "deep_breath"}
    assert direct.winning_hypothesis == max(direct.posteriors, key=direct.posteriors.get)
    assert sum(direct.posteriors.values()) == pytest.approx(1)
    assert reflected.log_bf == pytest.approx(direct.log_bf)
    assert reflected.estimates == pytest.approx(direct.estimates)
    assert 1 <= direct.estimates["reconstructed_depth_ratio"] <= 3.3


def test_forward_hold_phase_marginalisation():
    from phrenic import score_flat_belt

    fs = 20
    t = np.arange(80 * fs) / fs
    x = np.cos(2*np.pi*t/4)
    inside = (t >= 32) & (t < 44)
    x[inside] = np.exp(-(t[inside]-32)/3.2)
    positive, negative, unknown = (score_flat_belt(x, fs, 32, 44, polarity=sign) for sign in (1, -1, None))
    assert positive.posteriors["insp_hold"] == pytest.approx(negative.posteriors["exp_hold"])
    assert positive.log_bf == pytest.approx(unknown.log_bf)
    assert unknown.posteriors["insp_hold"] == unknown.posteriors["exp_hold"]
    assert set(unknown.posteriors) == {"insp_hold", "exp_hold", "post_sigh_ac_decay", "strap_loose"}
    assert sum(unknown.posteriors.values()) == pytest.approx(1)
    assert 1.5 <= unknown.estimates["estimated_tau_ac_s"] <= 6


def test_forward_envelope_gain_invariance_and_gaps():
    from phrenic import score_burst_window

    fs = 20
    t = np.arange(100 * fs) / fs
    x = (1 + 0.5*np.cos(2*np.pi*t/40)) * np.cos(2*np.pi*t/4)
    h = score_burst_window(x, fs, 40, 65)
    scaled = score_burst_window(3*x + 8, fs, 40, 65)
    assert set(h.posteriors) == {"tapering_burst", "slow_depth_wave", "isolated_or_motion"}
    assert scaled.posteriors == pytest.approx(h.posteriors)
    assert sum(h.posteriors.values()) == pytest.approx(1)
    assert np.isfinite(h.log_bf)
    x[(t > 42) & (t < 46)] = np.nan
    with pytest.raises(ValueError, match="fault or clock gap"):
        score_burst_window(x, fs, 40, 65)


def test_forward_refinement_is_independent_and_preserves_export_clock():
    from copy import deepcopy

    from phrenic import refine_with_forward_model

    fs = 20
    sim = simulate_respiration(duration_s=100, fs=fs, hold_intervals_s=((42, 12),), seed=7)
    t, x = sim["time_s"] + 5, sim["ac_belt"]
    original = annotate_respiration(x, fs, time_s=t, sensor="ac_belt", run_id="test", source_channel="strap")
    before = deepcopy(original)
    refined = refine_with_forward_model(original, x, fs, time_s=t)
    assert "tier2_hypotheses" not in original.summary
    assert original.scores == before.scores
    for key in ("events", "breaths", "resp_events", "sensor_events"):
        pd.testing.assert_frame_equal(getattr(original, key), getattr(before, key))
    for key in original.traces:
        np.testing.assert_equal(original.traces[key], before.traces[key])
        assert not np.shares_memory(refined.traces[key], original.traces[key])
    assert set(refined.summary["tier2_hypotheses"]) == {"sigh", "tapering_burst", "pause_or_hold"}
    assert set(refined.resp_events.run_id).issubset({"test"})
    for kind, key in [("sigh", "sigh"), ("tapering_burst", "burst"), ("pause_or_hold", "pause")]:
        count = refined.events.event_type.eq(kind).sum()
        assert refined.scores[key + "_rate_per_min"] == pytest.approx(60*count/refined.summary["observed_s"])
    with pytest.raises(ValueError, match="sample clock"):
        refine_with_forward_model(original, x, fs, time_s=t+1)


def test_cli_detect_roundtrip_and_tier2(tmp_path):
    import json

    from phrenic.cli import main

    sim_dir = tmp_path / "sim"
    assert main([
        "simulate", "--out", str(sim_dir), "--preset", "quiet_rest",
        "--duration-s", "90", "--fs", "20", "--sigh-times", "25",
        "--hold", "55:10", "--hold-phase", "peak", "--no-plot",
    ]) == 0

    det_dir = tmp_path / "detect_belt"
    belt_path = sim_dir / "sub-sim_task-rest_desc-acbelt_physio.tsv.gz"
    assert main([
        "detect", str(belt_path), "--sensor", "ac_belt",
        "--ecg", str(sim_dir / "ecg.npz"), "--out", str(det_dir),
        "--run-id", "sim_acbelt",
    ]) == 0
    for name in ("breaths.tsv", "events.tsv", "resp_events.tsv", "sensor_events.tsv", "metadata.json"):
        assert (det_dir / name).is_file()
    meta = json.loads((det_dir / "metadata.json").read_text())
    assert meta["phrenic_version"] == "0.7.0"
    assert meta["run_id"] == "sim_acbelt"
    assert meta["sensor"] == "ac_belt"
    assert meta["tier2"] is False
    assert meta["n_breaths"] >= 10
    events = pd.read_csv(det_dir / "events.tsv", sep="\t")
    assert "pause_or_hold" in set(events["event_type"])

    t2_dir = tmp_path / "detect_tier2"
    assert main([
        "detect", str(belt_path), "--sensor", "ac_belt", "--tier2",
        "--ac-highpass-hz", "0.05", "--out", str(t2_dir),
    ]) == 0
    t2_meta = json.loads((t2_dir / "metadata.json").read_text())
    assert t2_meta["tier2"] is True
    assert "tier2_hypotheses" in t2_meta["summary"]

    flow_dir = tmp_path / "detect_flow"
    assert main([
        "detect", str(sim_dir / "flow.csv"), "--sensor", "airflow",
        "--fs", "20", "--column", "flow_l_s", "--out", str(flow_dir),
    ]) == 0
    flow_breaths = pd.read_csv(flow_dir / "breaths.tsv", sep="\t")
    assert len(flow_breaths) >= 10

    with pytest.raises(SystemExit) as err:
        main([
            "detect", str(sim_dir / "flow.csv"), "--sensor", "airflow",
            "--fs", "20", "--tier2", "--out", str(tmp_path / "bad"),
        ])
    assert err.value.code == 2


@pytest.mark.parametrize("bad", ["flat", "noise", "missing"])
@pytest.mark.parametrize("live", ["chest", "abdomen"])
def test_single_strap_fallback(live, bad):
    fs = 25
    t = 7 + np.arange(2000) / fs
    wave = np.sin(2 * np.pi * t / 4)
    fault = {
        "flat": np.full_like(t, 300),
        "noise": np.random.default_rng(9).normal(size=len(t)),
        "missing": np.full_like(t, np.nan),
    }[bad]
    straps = (wave, fault) if live == "chest" else (fault, wave)
    out = fuse_rip_straps(*straps, fs, time_s=t)
    assert isinstance(out, FusionResult)
    assert out.used_channels == (live,)
    assert out.chest_weight == int(live == "chest")
    np.testing.assert_array_equal(out.signal, wave)
    np.testing.assert_array_equal(out.time_s, t)


def test_konno_mead_clock_weight_and_gaps():
    fs = 25
    t = np.arange(2500) / fs
    chest = np.sin(t * np.pi / 2)
    abdomen = 8 + 2 * np.sin((t - 0.4) * np.pi / 2)
    chest[700:800] = np.nan
    abdomen[700:800] = np.nan
    no_shift = fuse_rip_straps(chest, abdomen, fs, weight=0.3, calibrated=True, align_phase=False)
    np.testing.assert_allclose(no_shift.signal, 0.3 * chest + 0.7 * abdomen)
    shifted = fuse_rip_straps(chest, abdomen, fs)
    assert shifted.phase_lag_s > 0
    assert 0 <= shifted.coherence <= 1
    assert shifted.used_channels == ("chest", "abdomen")
    assert np.isnan(shifted.signal[700:800]).all()
    direct = annotate_respiration(shifted, fs, sensor="rip", polarity=1)
    automatic = annotate_respiration(
        chest, fs, sensor="rip", polarity=1, rip_chest=chest, rip_abdomen=abdomen
    )
    pd.testing.assert_frame_equal(direct.landmarks.breaths, automatic.landmarks.breaths)
    assert direct.summary["rip_fusion"] == automatic.summary["rip_fusion"]
    dead = fuse_rip_straps(np.zeros_like(t), np.zeros_like(t), fs)
    assert not dead.used_channels and np.isnan(dead.signal).all()


def test_fused_rip_retains_raw_paradox():
    fs = 25
    t = np.arange(120 * fs) / fs
    chest = np.sin(t * np.pi / 2)
    abdomen = np.where((t >= 48) & (t < 68), -chest, chest)
    fused = fuse_rip_straps(chest, abdomen, fs, calibrated=True, weight=0.5, align_phase=False)
    result = annotate_respiration(fused, fs, sensor="rip", polarity=1)
    assert any(
        half["paradoxical_effort"] for halves in result.summary["effort_evidence"].values() for half in halves
    )


@pytest.mark.parametrize("sign", [-1, 1])
def test_b0_rail_provenance_and_abstention(sign):
    from phrenic.fusion import _rescue_b0

    fs = 25
    t = 11 + np.arange(120 * fs) / fs
    phase = (t - t[0] - 2.5 / 6.5 * np.clip(t - 51, 0, 6.5)) / 4
    donor = (1 + ((t >= 51) & (t < 57.5))) * (1 - np.cos(2 * np.pi * phase)) - 1
    belt = np.minimum(donor, 1.2)
    rail = belt != donor
    aux = {"sensor": "ac_belt", "time_s": t, "clip_mask": rail, "polarity": 1}
    base = annotate_respiration(belt, fs, **aux)
    native = sign * donor[10::5] + 70
    b0 = {"mri_b0": native, "b0_fs": fs / 5, "b0_start_s": t[10]}
    fused = annotate_respiration(belt, fs, **aux, **b0)
    wave, repaired = _rescue_b0(belt, t, fs, rail, ~base.landmarks.loose_mask, **b0)
    assert repaired.any() and np.all(rail[repaired])
    np.testing.assert_array_equal(wave[~repaired], belt[~repaired])
    np.testing.assert_array_equal(fused.landmarks.clip_mask, base.landmarks.clip_mask)
    sighs = fused.events.query("evidence_tier == 'mri_b0_rescued' and event_type == 'sigh'")
    assert len(sighs) and sighs.peak_ratio.notna().all()
    exported = fused.resp_events[fused.resp_events.onset_s.isin(sighs.onset_s)]
    assert exported.evidence_channels.str.contains("mri_b0").all()
    # A gap across the event or a different respiratory rhythm cannot rescue it.
    gapped = donor.copy()
    gapped[rail] = np.nan
    for unrelated in (gapped, np.sin(2 * np.pi * t / 2.6), np.ones_like(t)):
        rejected = annotate_respiration(belt, fs, **aux, mri_b0=unrelated)
        assert rejected.summary["b0_rescued_samples"] == 0
        pd.testing.assert_frame_equal(base.breaths, rejected.breaths)
        pd.testing.assert_frame_equal(base.events, rejected.events)
        assert base.scores == rejected.scores


def test_rail_between_native_b0_samples_abstains():
    from phrenic.fusion import _rescue_b0

    fs = 20
    t = np.arange(60 * fs) / fs
    proxy = np.cos((t - 30.25) * np.pi / 2)
    rail = (t >= 30.2) & (t <= 30.3)
    belt = np.where(rail, proxy[rail].min(), proxy)
    repaired, mask = _rescue_b0(belt, t, fs, rail, np.ones_like(rail), proxy[::10], 2)
    assert not mask.any()
    np.testing.assert_array_equal(repaired, belt)


def test_belt_cardiogenic_ripples_do_not_split_breaths_while_fast_breathing_survives():
    # Cardiogenic ~1.15 Hz ripple on a piezo/AC belt must not split ~4 s breaths or hide sighs/holds.
    sim = simulate(
        Physiology.from_preset("quiet_rest"),
        Protocol(duration_s=120.0, sigh_times_s=(30.0,), hold_intervals_s=((70.0, 10.0),), hold_phase="trough"),
        Hardware(sensors=("ac_belt", "rip")),
        seed=1,
    )
    t = sim["time_s"]
    amp = float(np.ptp(np.quantile(sim["ac_belt"], [0.05, 0.95])))
    noisy = sim["ac_belt"] + 0.07 * amp * np.sin(2.0 * np.pi * 1.15 * t)
    clean_ann = annotate_respiration(sim["ac_belt"], sim["fs"], sensor="ac_belt", polarity=1, run_id="clean")
    ann = annotate_respiration(noisy, sim["fs"], sensor="ac_belt", polarity=1, run_id="cardio_ripple")
    assert int((ann.breaths["duration_s"] < 1.5).sum()) == 0
    assert abs(len(ann.breaths) - len(clean_ann.breaths)) <= 1
    assert float(ann.breaths["duration_s"].median()) == pytest.approx(float(clean_ann.breaths["duration_s"].median()), abs=0.15)
    event_types = set(ann.events["event_type"])
    assert "sigh" in event_types and "pause_or_hold" in event_types
    # Genuine fast breathing (42 bpm, ~1.43 s cycles) with real excursion must not be filtered out.
    fast = simulate(
        Physiology(rate_bpm=42.0, rate_sd_bpm=0.0, vt_cv=0.0),
        Protocol(duration_s=60.0),
        Hardware(sensors=("rip",)),
        seed=3,
    )
    fast_land = extract_landmarks(fast["rip_volume"], fast["fs"], sensor="rip", polarity=1)
    assert len(fast_land.breaths) >= 35
    assert 40.0 <= 60.0 / float(fast_land.breaths["duration_s"].median()) <= 44.0
    # Thoracic impedance with cardiogenic pulsation also stays free of split cycles.
    imp_sim = simulate(
        Physiology(rate_bpm=14.0, rate_sd_bpm=0.0, vt_cv=0.0),
        Protocol(duration_s=90.0),
        Hardware(sensors=("impedance",)),
        seed=4,
    )
    imp = imp_sim["thoracic_impedance"]
    imp_amp = float(np.ptp(np.quantile(imp, [0.05, 0.95])))
    imp_noisy = imp + 0.07 * imp_amp * np.sin(2.0 * np.pi * 1.2 * imp_sim["time_s"])
    imp_land = extract_landmarks(imp_noisy, imp_sim["fs"], sensor="impedance", polarity=1)
    assert int((imp_land.breaths["duration_s"] < 1.5).sum()) == 0
    assert 13.0 <= 60.0 / float(imp_land.breaths["duration_s"].median()) <= 15.0


def test_fuse_rip_straps_excludes_inverted_second_strap():
    fs = 25.0
    t = np.arange(120 * fs) / fs
    chest = np.sin(2.0 * np.pi * 0.25 * t)
    abdomen_inv = -0.85 * np.sin(2.0 * np.pi * 0.25 * (t - 0.1))
    fused = fuse_rip_straps(chest, abdomen_inv, fs, time_s=t)
    assert len(fused.used_channels) == 1
    assert fused.inverted_strap in {"chest", "abdomen"}
    assert fused.strap_correlation is not None and fused.strap_correlation < -0.5
    assert fused.raw_straps is not None
    assert any("opposed" in n.lower() for n in fused.notes)
    # Signal must NOT be cancelled.
    assert float(np.std(fused.signal)) > 0.5


def test_rip_cardiogenic_ripple_does_not_trigger_false_swallows():
    sim = simulate_respiration(duration_s=120.0, fs=50.0, seed=4)
    t = sim["time_s"]
    amp = float(np.ptp(np.quantile(sim["rip_volume"], [0.05, 0.95])))
    cardio_rip = sim["rip_volume"] + 0.08 * amp * np.sin(2.0 * np.pi * 1.15 * t)
    ann = annotate_respiration(cardio_rip, 50.0, sensor="rip", polarity=1)
    assert len(ann.events.query("subtype == 'swallow'")) == 0


def test_timing_hdis_reflect_signal_physics_and_rail_censoring():
    sim = simulate_respiration(duration_s=120.0, fs=50.0, sigh_times_s=(55.0,), seed=11)
    af = extract_landmarks(sim["flow_l_s"], 50.0, sensor="airflow", polarity=1)
    b_af = af.breaths
    assert np.all(b_af["start_s_hdi_lo"] <= b_af["start_s"])
    assert np.all(b_af["start_s"] <= b_af["start_s_hdi_hi"])
    af_hw = float(np.median(0.5 * (b_af["start_s_hdi_hi"] - b_af["start_s_hdi_lo"])))
    assert af_hw < 0.08

    # Slow-TR MRI B0 must have much wider timing HDIs than 50 Hz airflow.
    mri = extract_landmarks(
        sim["mri_vol_pe_mm"],
        1.0 / float(np.median(np.diff(sim["mri_vol_time_s"]))),
        sensor="mri_b0",
        time_s=sim["mri_vol_time_s"],
        polarity=1,
    )
    mri_hw = float(np.median(0.5 * (mri.breaths["start_s_hdi_hi"] - mri.breaths["start_s_hdi_lo"])))
    assert mri_hw > 4.0 * af_hw

    # Rail-clipped peak must produce a timing HDI spanning the clipped plateau and Tobit depth HDI.
    from phrenic import score_clipped_breath

    belt = sim["ac_belt"].copy()
    clip_level = float(np.quantile(belt, 0.88))
    belt_clipped = np.minimum(belt, clip_level)
    clip_mask = belt_clipped >= clip_level - 1e-12
    l_clip = extract_landmarks(belt_clipped, 50.0, sensor="ac_belt", clip_mask=clip_mask, polarity=1)
    clipped_rows = l_clip.breaths[l_clip.breaths["clipped"].astype(bool)]
    assert len(clipped_rows) >= 1
    row = clipped_rows.iloc[0]
    assert row["insp_end_s_hdi_hi"] > row["insp_end_s_hdi_lo"]
    h = score_clipped_breath(
        belt_clipped, 50.0, float(row["start_s"]), float(row["end_s"]), clip_mask=clip_mask
    )
    assert h.estimates["reconstructed_depth_hdi_lo"] <= h.estimates["reconstructed_depth_ratio"]
    assert h.estimates["reconstructed_depth_ratio"] <= h.estimates["reconstructed_depth_hdi_hi"]


def test_standalone_cardiac_respiration_and_honest_abstention():
    from phrenic import detect_respiration, extract_cardiac_respiration

    sim = simulate_respiration(duration_s=120.0, fs=50.0, rate_bpm=14.0, seed=5)
    ecg_fs = float(1.0 / np.median(np.diff(sim["ecg_time_s"])))
    cr = extract_cardiac_respiration(sim["ecg"], ecg_fs, sensor="ecg", time_s=sim["ecg_time_s"], allow_timing=True)
    assert cr.status == "timing_and_rate"
    assert not cr.timing_abstained
    assert cr.rate_bpm is not None and 11.0 <= cr.rate_bpm <= 17.0
    assert cr.rate_bpm_hdi_lo <= cr.rate_bpm <= cr.rate_bpm_hdi_hi
    assert len(cr.landmarks.breaths) >= 15

    # Pure white noise ECG must honestly abstain.
    rng = np.random.default_rng(19)
    bad = extract_cardiac_respiration(rng.normal(size=120 * 100), 100.0, sensor="ecg")
    assert bad.timing_abstained
    assert bad.status == "abstained"
    assert bad.landmarks.breaths.empty
    assert bad.abstention_reason is not None

    # Unified detect_respiration falls back cleanly to standalone ECG.
    ures = detect_respiration({"ecg": (sim["ecg"], ecg_fs, sim["ecg_time_s"])}, allow_cardiac_derived=True)
    assert ures.primary_channel == "ecg (derived)"
    assert ures.cardiac_resp is not None
    assert any("tidal volume" in a.lower() for a in ures.abstentions)


def test_detect_respiration_multichannel_and_qc_report(tmp_path):
    import time

    from phrenic import detect_respiration, save_detection_report
    from phrenic.cli import main

    sim = simulate_respiration(
        duration_s=120.0, fs=50.0, sigh_times_s=(40.0,), hold_intervals_s=((80.0, 10.0),), seed=8
    )
    ecg_fs = float(1.0 / np.median(np.diff(sim["ecg_time_s"])))
    # Supply inverted abdomen strap alongside chest strap + ECG.
    res = detect_respiration(
        {
            "rip_chest": (sim["rip_volume"], 50.0),
            "rip_abdomen": (-0.85 * sim["rip_volume"], 50.0),
            "ecg": (sim["ecg"], ecg_fs, sim["ecg_time_s"]),
        },
        run_id="dual_inv",
    )
    assert res.fusion is not None and res.fusion.inverted_strap is not None
    assert any("opposed" in w.lower() for w in res.warnings)
    assert any("tidal volume" in a.lower() for a in res.abstentions)
    assert len(res.breaths) >= 15

    # Routine HTML QC report renders fast and self-contained.
    t0 = time.perf_counter()
    report_path = save_detection_report(res, tmp_path / "qc.html")
    elapsed = time.perf_counter() - t0
    assert report_path.is_file()
    html_text = report_path.read_text(encoding="utf-8")
    assert "data:image/png;base64," in html_text
    assert "opposed" in html_text.lower()
    assert "90% timing interval" in html_text.lower()
    assert elapsed < 5.0

    # CLI --report flag writes qc_report.html alongside TSV outputs.
    sim_dir = tmp_path / "sim_cli"
    assert main(["simulate", "--out", str(sim_dir), "--duration-s", "60", "--fs", "20", "--no-plot"]) == 0
    det_dir = tmp_path / "det_cli"
    assert main([
        "detect", str(sim_dir / "flow.csv"), "--sensor", "airflow",
        "--fs", "20", "--column", "flow_l_s", "--out", str(det_dir), "--report",
    ]) == 0
    assert (det_dir / "qc_report.html").is_file()


@pytest.mark.parametrize("sensor", ["airflow", "capnogram"])
def test_secondary_straps_and_helpers_use_acquisition_clocks(sensor, monkeypatch):
    from phrenic import unified

    t = 100 + np.arange(750) / 12.5
    ct = 99 + np.arange(1500) / 25
    at = 103 + np.arange(1500) / 25
    def wave(clock):
        return np.sin(2 * np.pi * clock / 4)
    chest, abdomen = wave(ct), wave(at)
    chest[500:550] = np.nan
    actual = unified.annotate_respiration
    seen = {}

    def capture(*args, **kwargs):
        seen.update(kwargs)
        return actual(*args, **kwargs)

    monkeypatch.setattr(unified, "annotate_respiration", capture)
    result = unified.detect_respiration({
        sensor: (wave(t), 12.5, t),
        "rip_chest": (chest, 25, ct), "rip_abdomen": (abdomen, 25, at),
        "ecg": (wave(ct), 25, ct), "ppg": (wave(at), 25, at),
        "spo2": (96 + wave(at), 25, at),
    })
    assert result.primary_channel == sensor and len(result.breaths) > 5
    assert np.isnan(seen["rip_chest"][(t >= ct[500]) & (t <= ct[549])]).all()
    assert np.isnan(seen["rip_abdomen"][t < at[0]]).all()
    assert np.allclose(seen["rip_chest"][:50], wave(t[:50]))
    for key, clock in (("ecg", ct), ("ppg", at), ("spo2", at)):
        np.testing.assert_array_equal(seen[key + "_time_s"], clock)


def test_secondary_clock_gaps_are_missing_even_with_finite_values():
    from phrenic.unified import _resample_to_grid

    t = np.r_[np.arange(6), np.arange(10, 15)]
    aligned = _resample_to_grid(t, t, np.arange(15), 1)
    assert np.isnan(aligned[6:10]).all()
    np.testing.assert_array_equal(aligned[t], t)


def test_constant_pulse_train_never_supplies_a_respiratory_rate():
    from phrenic import extract_cardiac_respiration

    fs = 125
    phase = (np.arange(120 * fs) / fs * 1.25) % 1
    pulses = (phase / 0.12) ** 2 * np.exp(-phase / 0.065)
    result = extract_cardiac_respiration(pulses, fs, sensor="ppg", allow_timing=True)
    assert result.status == "abstained"
    assert result.rate_bpm is None and result.landmarks.breaths.empty


def test_derived_timing_requires_explicit_opt_in():
    from phrenic import detect_respiration, extract_cardiac_respiration

    sim = simulate_respiration(duration_s=90, seed=5)
    ecg, t = sim["ecg"], sim["ecg_time_s"]
    fs = 1 / np.median(np.diff(t))
    result = extract_cardiac_respiration(ecg, fs, time_s=t)
    assert result.status == "rate_only" and result.rate_bpm is not None
    assert detect_respiration({"ecg": (ecg, fs, t)}).breaths.empty


def test_nasal_pressure_interval_invariant_to_pressure_units():
    fs = 25
    flow = np.sin(2 * np.pi * np.arange(60 * fs) / fs / 4)
    pressure = flow * abs(flow)
    widths = []
    for gain in (0.01, 1, 100):
        b = extract_landmarks(gain * pressure, fs, sensor="nasal_pressure").breaths
        widths.append(np.median(b.start_s_hdi_hi - b.start_s_hdi_lo))
    np.testing.assert_allclose(widths, widths[1], rtol=1e-5)


def test_fast_opposed_straps_preserve_evidence_without_half_cycle_alignment():
    fs = 25
    x = np.sin(2 * np.pi * 0.6 * np.arange(60 * fs) / fs)
    result = fuse_rip_straps(x, -x, fs)
    assert result.opposed_straps and len(result.used_channels) == 1
    assert result.phase_lag_s is None
    np.testing.assert_array_equal(result.raw_straps, [x, -x])


def test_long_airflow_swallow_still_detected():
    from phrenic.detect import _transients

    fs = 50
    x = np.sin(2 * np.pi * np.arange(3000) / fs / 4)
    x[975:1025] = 0.8
    x[1025:1140] = 0
    x[1140:1190] = 0.8
    swallow, _ = _transients(x, fs, "airflow", np.zeros(x.size, bool))
    assert swallow[1080]


def test_shallow_enclosed_cycles_veto_hold_but_retain_reduced_ventilation(monkeypatch):
    from phrenic import detect

    fs = 25
    t = np.arange(100 * fs) / fs
    x = np.sin(2 * np.pi * t / 4)
    x *= np.interp(t, [0, 38, 42, 60, 64, 100], [1, 1, 0.30, 0.30, 1, 1])
    # Isolate the downstream decision when flatness and cycle detection disagree.
    monkeypatch.setattr(detect, "_low_intervals", lambda *args: [(43 * fs, 59 * fs, True)])
    ann = annotate_respiration(x, fs, sensor="airflow", polarity=1)
    assert ((ann.breaths.start_s >= 43.3) & (ann.breaths.end_s <= 58.7)).any()
    events = ann.events[ann.events.onset_s == 43]
    assert "pause_or_hold" not in events.event_type.values
    assert "apnoea_hypopnoea" in events.event_type.values


def test_qc_overview_includes_final_sample_and_zoom_is_fault_free():
    from phrenic.report import _downsample_minmax, _select_zoom_windows

    t = np.arange(5399) / 50
    y = np.zeros(len(t))
    y[-2] = 10
    td, yd = _downsample_minmax(t, y)
    assert td[-1] == t[-1] and yd.max() == 10
    clip, loose = t < 30, (t >= 30) & (t < 45)
    label, a, b = _select_zoom_windows(t, pd.DataFrame(), pd.DataFrame(), clip, loose, 50)[0]
    assert "fault-free" in label
    assert not ((clip | loose) & (t >= a) & (t <= b)).any()


def test_cli_plots_the_fused_rip_input(tmp_path, monkeypatch):
    from phrenic import report
    from phrenic.cli import main

    fs = 25
    t = np.arange(60 * fs) / fs
    chest = np.sin(t * np.pi / 2)
    abdomen = 2 * np.sin((t - 0.2) * np.pi / 2)
    source = tmp_path / "channels.csv"
    pd.DataFrame({"display": np.ones(len(t)), "chest": chest, "abd": abdomen}).to_csv(source, index=False)
    plotted = []
    monkeypatch.setattr(report, "save_detection_report", lambda *a, **kw: plotted.append(kw["signal"]))
    assert main(["detect", str(source), "--sensor", "rip", "--fs", "25", "--column", "display",
                 "--rip-chest", "chest", "--rip-abdomen", "abd", "--report", "--out", str(tmp_path)]) == 0
    np.testing.assert_allclose(plotted[0], fuse_rip_straps(chest, abdomen, fs).signal, atol=1e-10)


def test_fast_panting_short_clip_coherence_and_landmarks():
    # 33 s dual-strap 110 bpm (~1.83 Hz) panting clip must yield finite coherence and full breath counts.
    fs = 100.0
    t = np.arange(int(33 * fs)) / fs
    freq = 110.0 / 60.0
    flow = np.sin(2.0 * np.pi * freq * t)
    chest = -np.cos(2.0 * np.pi * freq * t) + 0.4 * np.sin(2.0 * np.pi * 0.07 * t)
    abd = -np.cos(2.0 * np.pi * freq * (t - 0.03)) + 0.3 * np.cos(2.0 * np.pi * 0.06 * t)
    fus = fuse_rip_straps(chest, abd, fs, time_s=t)
    assert fus.coherence is not None and fus.coherence >= 0.70
    assert fus.used_channels == ("chest", "abdomen")
    af_b = extract_landmarks(flow, fs, sensor="airflow", time_s=t, polarity=1).breaths
    rip_b = extract_landmarks(fus.signal, fs, sensor="rip", time_s=t, polarity=1).breaths
    assert len(af_b) >= 54
    assert len(rip_b) >= 50
    assert 100.0 <= 60.0 / float(rip_b["duration_s"].median()) <= 120.0


def test_low_fs_continuous_troughs_and_clipped_peak_midpoint():
    # 10 Hz continuous belt turns should not be pushed +200 ms up the rising flank by false dwells.
    fs = 10.0
    t = np.arange(int(80 * fs)) / fs
    y = -np.cos(2.0 * np.pi * t / 4.0)
    land = extract_landmarks(y, fs, sensor="belt", time_s=t, polarity=1)
    assert len(land.breaths) >= 16
    expected = 4.0 * np.round(land.breaths["start_s"].to_numpy(float) / 4.0)
    assert float(np.median(np.abs(land.breaths["start_s"].to_numpy(float) - expected))) < 0.08

    # Clipped thoracic impedance peaks should centre at the plateau midpoint rather than the left edge.
    fs_imp = 50.0
    t_imp = np.arange(int(60 * fs_imp)) / fs_imp
    imp = np.minimum(-np.cos(2.0 * np.pi * t_imp / 4.0), 0.70)
    imp_land = extract_landmarks(imp, fs_imp, sensor="impedance", time_s=t_imp, polarity=1)
    peaks = imp_land.breaths["insp_end_s"].to_numpy(float)
    expected_pk = 4.0 * np.round((peaks - 2.0) / 4.0) + 2.0
    assert abs(float(np.median(peaks - expected_pk))) < 0.06


def test_voluntary_peak_holds_do_not_invert_auto_polarity():
    # Repeated >2.5 s peak holds without cardiac RSA should abstain rather than flip polarity to -1.
    sim = simulate_respiration(
        duration_s=120.0,
        fs=10.0,
        hold_intervals_s=((20.0, 4.0), (55.0, 4.0), (90.0, 4.0)),
        hold_phase="peak",
        seed=7,
    )
    pol = infer_polarity(sim["rip_volume"], 10.0, sensor="belt", time_s=sim["time_s"])
    assert pol.polarity != -1
    assert pol.status == "unknown"


def test_dual_strap_timing_interval_avoids_double_folding():
    from phrenic import detect_respiration

    fs = 50.0
    t = np.arange(int(80 * fs)) / fs
    chest = -np.cos(2.0 * np.pi * t / 4.0)
    abd = -np.cos(2.0 * np.pi * (t - 0.15) / 4.0)
    res = detect_respiration({"rip_chest": (chest, fs, t), "rip_abdomen": (abd, fs, t)}, polarity=1)
    med_hw = float(np.median(0.5 * (res.breaths["start_s_hdi_hi"] - res.breaths["start_s_hdi_lo"])))
    assert med_hw < 0.25


def test_cardiac_timing_reports_unknown_polarity_and_phase_uncertainty():
    from phrenic import extract_cardiac_respiration

    sim = simulate_respiration(duration_s=120.0, fs=50.0, rate_bpm=14.0, seed=5)
    ecg_fs = float(1.0 / np.median(np.diff(sim["ecg_time_s"])))
    cr = extract_cardiac_respiration(sim["ecg"], ecg_fs, sensor="ecg", time_s=sim["ecg_time_s"], allow_timing=True)
    assert cr.status == "timing_and_rate"
    assert cr.landmarks.polarity.status == "unknown"
    med_hw = float(np.median(0.5 * (cr.landmarks.breaths["start_s_hdi_hi"] - cr.landmarks.breaths["start_s_hdi_lo"])))
    assert med_hw >= 0.8


def test_stiction_backlash_operator_and_hardware_opt_in():
    from phrenic import apply_stiction_backlash

    t = np.arange(1000) / 50.0
    x = np.sin(2.0 * np.pi * t / 4.0)
    y = apply_stiction_backlash(x, 0.15)
    assert float(np.mean(np.diff(y) == 0.0)) > 0.25
    np.testing.assert_array_equal(apply_stiction_backlash(x, 0.0), x)

    base = simulate(Physiology.from_preset("quiet_rest"), Protocol(duration_s=30.0), Hardware(sensors=("rip",)), seed=2)
    same = simulate(
        Physiology.from_preset("quiet_rest"),
        Protocol(duration_s=30.0),
        Hardware(sensors=("rip",), rip_stiction_fraction=0.0),
        seed=2,
    )
    sticky = simulate(
        Physiology.from_preset("quiet_rest"),
        Protocol(duration_s=30.0),
        Hardware(sensors=("rip",), rip_stiction_fraction=0.06),
        seed=2,
    )
    np.testing.assert_array_equal(base["rip_volume"], same["rip_volume"])
    assert float(np.mean(np.diff(sticky["rip_chest_volume"]) == 0.0)) > 0.20


def test_rsa_phase_lag_flags_ac_belt_lead_and_respects_boundaries(tmp_path):
    from phrenic import detect_respiration, save_detection_report

    # 1. Clean DC RIP belt: near-zero RSA phase lag and no AC phase-lead warning.
    dc_sim = simulate(
        Physiology(rate_bpm=15.0, rsa_amp_bpm=4.0),
        Protocol(duration_s=160.0, fs=50.0),
        Hardware(sensors=("rip", "ecg")),
        seed=7,
    )
    ecg_fs = float(1.0 / np.median(np.diff(dc_sim["ecg_time_s"])))
    dc_res = detect_respiration(
        {"rip": (dc_sim["rip_volume"], 50.0), "ecg": (dc_sim["ecg"], ecg_fs, dc_sim["ecg_time_s"])}
    )
    assert "rsa_phase_lag_s" in dc_res.summary
    assert abs(dc_res.summary["rsa_phase_lag_s"]) < 0.08
    assert not any("ac-coupled belt phase lead" in w.lower() for w in dc_res.warnings)

    # 2. Heavily AC-coupled belt (0.24 Hz, PsPM-like): large positive lag, implied cutoff, warning + QC report.
    ac_sim = simulate(
        Physiology(rate_bpm=15.0, rsa_amp_bpm=4.0),
        Protocol(duration_s=160.0, fs=50.0),
        Hardware(sensors=("ac_belt", "ecg"), ac_highpass_hz=0.24),
        seed=7,
    )
    ac_ecg_fs = float(1.0 / np.median(np.diff(ac_sim["ecg_time_s"])))
    ac_res = detect_respiration(
        {"ac_belt": (ac_sim["ac_belt"], 50.0), "ecg": (ac_sim["ecg"], ac_ecg_fs, ac_sim["ecg_time_s"])},
        polarity=1,
    )
    assert ac_res.summary["rsa_phase_lag_s"] > 0.30
    assert 0.15 <= ac_res.summary["rsa_implied_ac_hp_hz"] <= 0.45
    assert any("ac-coupled belt phase lead" in w.lower() for w in ac_res.warnings)
    html_path = save_detection_report(ac_res, tmp_path / "ac_qc.html")
    html_text = html_path.read_text(encoding="utf-8")
    assert "ac-coupled belt phase lead" in html_text.lower()
    assert "rsa lag +" in html_text.lower()

    # 3. Scope boundaries: weak/blunted RSA abstains, and ICU impedance never emits belt AC warning.
    weak_sim = simulate(
        Physiology(rate_bpm=15.0, rsa_amp_bpm=0.05),
        Protocol(duration_s=160.0, fs=50.0),
        Hardware(sensors=("ac_belt", "ecg"), ac_highpass_hz=0.24),
        seed=9,
    )
    w_fs = float(1.0 / np.median(np.diff(weak_sim["ecg_time_s"])))
    weak_res = detect_respiration(
        {"ac_belt": (weak_sim["ac_belt"], 50.0), "ecg": (weak_sim["ecg"], w_fs, weak_sim["ecg_time_s"])},
        polarity=1,
    )
    assert not any("ac-coupled belt phase lead" in w.lower() for w in weak_res.warnings)

    imp_res = detect_respiration(
        {"impedance": (ac_sim["ac_belt"], 50.0), "ecg": (ac_sim["ecg"], ac_ecg_fs, ac_sim["ecg_time_s"])},
        polarity=1,
    )
    assert not any("ac-coupled belt phase lead" in w.lower() for w in imp_res.warnings)

    # Threshold sits at +200 ms so modest DC biological scatter (+180 ms) stays quiet.
    from phrenic.landmarks import _rsa_ac_phase_warning

    base_ev = {"rsa_plv": 0.80, "rsa_sd_bpm": 2.0, "rsa_resp_hz": 0.25, "rsa_alignment": 0.85, "rsa_implied_ac_hp_hz": 0.08}
    assert _rsa_ac_phase_warning("belt", 1, {**base_ev, "rsa_phase_lag_s": 0.18}) is None
    assert _rsa_ac_phase_warning("belt", 1, {**base_ev, "rsa_phase_lag_s": 0.25}) is not None


def test_qc_sense_checks_decoupled_belt_spike_norms_and_inspect_window(tmp_path):
    from phrenic import detect_respiration

    # Build a 160 s recording with a 35 s noisy decoupled stretch AND a 25x belt-tug spike.
    rng = np.random.default_rng(42)
    sim = simulate(
        Physiology(rate_bpm=15.0, rsa_amp_bpm=4.0),
        Protocol(duration_s=160.0, fs=50.0),
        Hardware(sensors=("ac_belt", "ecg"), ecg_fs=250.0),
        seed=4,
    )
    belt = sim["ac_belt"].copy()
    t = sim["time_s"]
    amp = float(np.ptp(np.quantile(belt, [0.05, 0.95])))
    # 35 s decoupled belt with low-amplitude analogue noise (diff != 0, no breathing).
    decoupled = (t >= 95.0) & (t <= 130.0)
    belt[decoupled] = 0.015 * amp * rng.standard_normal(int(decoupled.sum()))
    # 25x belt tug spike at 45–47 s.
    tug = (t >= 45.0) & (t <= 47.0)
    belt[tug] += 25.0 * amp * np.sin(np.pi * (t[tug] - 45.0) / 2.0)

    res = detect_respiration(
        {"ac_belt": (belt, 50.0), "ecg": (sim["ecg"], 250.0, sim["ecg_time_s"])},
        polarity=1,
        run_id="bad_belt_qc",
    )
    assert "qc_pass" in res.breaths.columns and "qc_flags" in res.breaths.columns
    # Decoupled 35 s stretch must be caught in loose_mask rather than stitched as one 35 s breath.
    assert res.landmarks.loose_mask[(t >= 100.0) & (t <= 125.0)].mean() > 0.80
    assert float(res.breaths["duration_s"].max()) < 20.0
    assert any("loose" in w.lower() for w in res.warnings)
    assert any("amplitude spike" in w.lower() for w in res.warnings)
    assert res.qc_summary["n_qc_pass"] < len(res.breaths)

    # Arbitrary window inspection returns stats + saves a clean diagnostic plot.
    win = res.inspect_window(90.0, 135.0, output_path=tmp_path / "win_decoupled.png")
    assert (tmp_path / "win_decoupled.png").is_file()
    assert win.stats["loose_pct"] > 50.0
    assert win.stats["duration_s"] == pytest.approx(45.0)

    # Custom windows work inside save_detection_report().
    html_path = res.save_report(tmp_path / "qc_custom.html", windows=[(40.0, 55.0), (90.0, 135.0)])
    html_text = html_path.read_text(encoding="utf-8")
    assert "Check Warnings" in html_text
    assert "Max Cycle / Max Amp" in html_text

    # Polarity contradiction warning when user forces polarity=-1 on a positive belt with ECG.
    clean_sim = simulate(
        Physiology(rate_bpm=15.0, rsa_amp_bpm=4.0),
        Protocol(duration_s=120.0, fs=50.0),
        Hardware(sensors=("rip", "ecg"), ecg_fs=250.0),
        seed=5,
    )
    wrong_pol = detect_respiration(
        {"rip": (clean_sim["rip_volume"], 50.0), "ecg": (clean_sim["ecg"], 250.0, clean_sim["ecg_time_s"])},
        polarity=-1,
    )
    assert any("opposes strong cardiac rsa" in w.lower() for w in wrong_pol.warnings)

    # Normative advisory fires on very slow paced breathing (6 bpm vs ~16.5 bpm norm).
    slow_sim = simulate(
        Physiology(rate_bpm=6.0, rate_sd_bpm=0.2),
        Protocol(duration_s=140.0, fs=50.0),
        Hardware(sensors=("rip",)),
        seed=6,
    )
    slow_res = detect_respiration({"rip": (slow_sim["rip_volume"], 50.0)}, polarity=1, age=30)
    assert any("typical resting norms" in a.lower() for a in slow_res.advisories)

    # Wrong airflow units (e.g. mL/s instead of L/s) trigger a calibrated units warning.
    af_sim = simulate_respiration(duration_s=90.0, fs=50.0, seed=7)
    bad_units = detect_respiration({"airflow": (af_sim["flow_l_s"] * 1000.0, 50.0)})
    assert any("calibration units" in w.lower() for w in bad_units.warnings)


def test_spectral_sqi_multichannel_and_hysteresis_decoupled_belt(tmp_path):
    """Spectral SQI, multi-channel coherence, flatline detection, and hysteresis decoupled-belt masking."""
    from phrenic import detect_respiration

    rng = np.random.default_rng(19)
    sim = simulate(
        Physiology(rate_bpm=14.0, rsa_amp_bpm=4.0),
        Protocol(duration_s=150.0, fs=50.0),
        Hardware(sensors=("airway", "rip", "ecg", "ppg"), ecg_fs=250.0),
        seed=11,
    )
    res = detect_respiration(
        {
            "airflow": (sim["flow_l_s"], 50.0),
            "rip_chest": (sim["rip_volume"], 50.0),
            "ecg": (sim["ecg"], 250.0, sim["ecg_time_s"]),
            "ppg": (sim["ppg"], 50.0),
        },
        run_id="spectral_multi_ok",
    )
    assert res.spectral_qc is not None
    assert res.spectral_qc.sqi_mean > 0.85
    assert 11.0 <= 60.0 * res.spectral_qc.f0_hz <= 17.0
    assert "rip_chest" in res.spectral_qc.cross_channels
    assert res.spectral_qc.cross_channels["rip_chest"].coh_at_f0 > 0.70
    assert "ecg" in res.spectral_qc.cross_channels
    assert res.spectral_qc.cross_channels["ecg"].coh_at_f0 > 0.45
    assert not res.warnings

    html_path = res.save_report(tmp_path / "spectral_multi.html")
    html_txt = html_path.read_text(encoding="utf-8")
    assert "Time–Frequency &amp; Spectral Diagnostics" in html_txt
    assert "Spectral SQI / f0" in html_txt

    spec_path = tmp_path / "spectral_with_wave.png"
    res.plot_spectral(spec_path)
    assert spec_path.is_file()

    win = res.inspect_window(20.0, 60.0, output_path=tmp_path / "win_spec.png")
    assert (tmp_path / "win_spec.png").is_file()
    assert win.stats["window_sqi_mean"] is not None and win.stats["window_sqi_mean"] > 0.80

    # Near-constant flatline with tiny floating-point dust must yield SQI = 0 and loose = 100%.
    flat = 2048.0 + 1e-12 * rng.standard_normal(50 * 90)
    flat_res = detect_respiration({"ac_belt": (flat, 50.0)})
    assert flat_res.landmarks.loose_mask.mean() > 0.99
    assert flat_res.spectral_qc is not None and flat_res.spectral_qc.sqi_mean == pytest.approx(0.0)
    assert flat_res.warnings

    # Hysteresis decoupled-belt masking: 55 s collapsed stretch containing two tiny 2 s bumps
    # stays continuously masked instead of cutting off early.
    belt = sim["rip_volume"].copy()
    t = sim["time_s"]
    amp = float(np.ptp(np.quantile(belt, [0.05, 0.95])))
    hole = (t >= 55.0) & (t <= 110.0)
    belt[hole] = 0.04 * amp * np.sin(2.0 * np.pi * 0.25 * t[hole]) + 0.015 * amp * rng.standard_normal(int(hole.sum()))
    for tc in (85.0, 97.0):
        bump = (t >= tc) & (t <= tc + 2.0)
        belt[bump] += 0.12 * amp * np.sin(np.pi * (t[bump] - tc) / 2.0)
    res_hole = detect_respiration({"ac_belt": (belt, 50.0)}, polarity=1)
    assert res_hole.landmarks.loose_mask[(t >= 60.0) & (t <= 105.0)].mean() > 0.90

    # Clipped clean trace must not trigger a bogus "Frequent motion artefacts (0 bursts)" warning.
    clipped = np.clip(sim["rip_volume"], np.quantile(sim["rip_volume"], 0.08), np.quantile(sim["rip_volume"], 0.92))
    res_clip = detect_respiration({"impedance": (clipped, 50.0)})
    assert not any("frequent motion" in w.lower() for w in res_clip.warnings)


def test_cohort_qc_records_contact_sheets_and_dashboard(tmp_path):
    """Cohort QC extracts lightweight records, caps trace windows, detects systemic alerts, and builds HTML."""
    from phrenic import (
        cohort_qc_methods_summary,
        cohort_systemic_alerts,
        detect_respiration,
        qc_record,
        render_cohort_contact_sheet,
        save_cohort_qc_report,
        summarize_cohort_qc,
    )

    records = []
    for i in range(6):
        sim = simulate(
            Physiology(rate_bpm=14.0 + i * 0.5, rsa_amp_bpm=3.5),
            Protocol(duration_s=120.0, fs=50.0),
            Hardware(sensors=("rip",)),
            seed=30 + i,
        )
        sig = sim["rip_volume"].copy()
        if 1 <= i <= 3:
            # Force systematic clipping across half the cohort.
            sig = np.clip(sig, np.quantile(sig, 0.10), np.quantile(sig, 0.90))
        if i == 0:
            # Make run 0 completely flatline / unusable.
            sig[:] = 0.0
        res = detect_respiration({"rip": (sig, 50.0)}, polarity=1, run_id=f"sub_{i:02d}")
        rec = qc_record(res, run_id=f"sub_{i:02d}", report_path=f"qc/sub_{i:02d}.html", max_trace_window_s=45.0)
        if rec.trace_window_s is not None:
            assert (rec.trace_window_s[1] - rec.trace_window_s[0]) <= 45.0 + 1e-6
        records.append(rec)

    df = summarize_cohort_qc(records)
    assert len(df) == 6
    assert "phrenic_version" in df.columns and "cohort_rate_z" in df.columns
    # Worst-first sorting places the unusable flatline run first.
    assert df["run_id"].iat[0] == "sub_00"
    assert df["status"].iat[0] == "unusable"

    alerts = cohort_systemic_alerts(records)
    assert any("unusable" in a.lower() for a in alerts)
    assert any("clipping" in a.lower() for a in alerts)

    for kind in ("trace", "spectrogram", "spectral"):
        fig = render_cohort_contact_sheet(records, kind=kind, ncols=3, max_runs=6)
        out_png = tmp_path / f"sheet_{kind}.png"
        fig.savefig(out_png, dpi=100)
        assert out_png.is_file()

    csv_out = tmp_path / "cohort_qc.csv"
    json_out = tmp_path / "cohort_qc_prov.json"
    dash = save_cohort_qc_report(
        records,
        tmp_path / "cohort_qc.html",
        max_contact_runs=4,
        save_csv=csv_out,
        save_provenance_json=json_out,
    )
    txt = dash.read_text(encoding="utf-8")
    assert "Study-Wide Systemic Alerts" in txt
    assert "Clean Reference Sample" in txt
    assert "Reproducibility &amp; Methods Summary" in txt
    assert "qc/sub_00.html" in txt
    assert csv_out.is_file() and json_out.is_file()
    assert "phrenic v" in cohort_qc_methods_summary(records)
