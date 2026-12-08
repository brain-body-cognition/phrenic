"""Physics invariants, sensor calibration, replay, and CLI checks for phrenic."""

import ast
import itertools
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from scipy.integrate import cumulative_trapezoid, trapezoid
from scipy.signal import find_peaks, periodogram

from phrenic import (
    CLINICAL_DEVIANTS,
    MECHANICS_PRESETS,
    SENSOR_REGISTRY,
    BlindPrior,
    Hardware,
    NormativePrior,
    PhysiologicalState,
    Physiology,
    Protocol,
    SimulationPosterior,
    __version__,
    capnogram_from_flow,
    clinical_deviant,
    register_sensor,
    render_sensors,
    replay_sensor_array,
    simulate,
    simulate_batch,
    simulate_respiration,
    simulate_sensors_from_flow,
    simulate_two_pool_co2,
    solve_lung_mechanics,
    thoracic_impedance_from_chest,
)
from phrenic.cli import main


def test_determinism_and_coupled_clocks():
    kwargs = {"duration_s": 60, "sigh_times_s": (12,), "belt_clip_quantile": .92}
    a, b = simulate_respiration(**kwargs), simulate_respiration(**kwargs, ectopic_rate_per_min=0.0)
    assert a.keys() == b.keys()
    for key, value in a.items():
        if isinstance(value, np.ndarray):
            assert value.ndim == 1
            np.testing.assert_array_equal(value, b[key])
        elif isinstance(value, pd.DataFrame):
            pd.testing.assert_frame_equal(value, b[key])
        else:
            assert value == b[key]
    assert not np.array_equal(a["flow_l_s"], simulate_respiration(**kwargs, seed=1)["flow_l_s"])
    for clock, fs in (("time_s", a["fs"]), ("ecg_time_s", a["ecg_fs"]),
                      ("mri_vol_time_s", 1 / 1.5), ("mri_subtr_time_s", 8 / 1.5)):
        assert a[clock][0] == 0
        assert a[clock][-1] < kwargs["duration_s"]
        np.testing.assert_allclose(np.diff(a[clock]), 1 / fs)
    np.testing.assert_allclose(a["mri_vol_pe_mm"], a["mri_subtr_pe_mm"][::8], atol=1e-14)
    np.testing.assert_allclose(a["mri_subtr_pe_mm"], 1.2 * np.interp(
        a["mri_subtr_time_s"], a["time_s"], a["rip_volume"]), atol=1e-14)
    inverted = simulate_respiration(**kwargs, mri_polarity=-1)
    np.testing.assert_array_equal(inverted["mri_subtr_pe_mm"], -a["mri_subtr_pe_mm"])
    np.testing.assert_array_equal(inverted["rip_volume"], a["rip_volume"])


@pytest.mark.parametrize("phase", ["peak", "trough"])
def test_exact_volume_conservation_and_holds(phase):
    s = simulate_respiration(sigh_times_s=(20, 110), hold_intervals_s=((50, 7), (85, 5)),
                             hold_phase=phase, noise_level=0, vt_cv=0)
    fs, q, v = s["fs"], s["flow_l_s"], s["rip_volume"]
    truth = s["truth"]
    assert truth.is_sigh.sum() == 2
    for time in (20, 110):
        assert truth.query("start_s <= @time < end_s").iloc[0].is_sigh
    np.testing.assert_allclose(truth.vt_l, np.where(truth.is_sigh, 1.1, .5))
    np.testing.assert_allclose(v, cumulative_trapezoid(q, dx=1 / fs, initial=0), atol=1e-14)
    for b in truth.itertuples():
        a, i, e, z, end = np.rint(fs * np.array(
            [b.start_s, b.insp_end_s, b.exp_start_s, b.exp_end_s, b.end_s])).astype(int)
        assert trapezoid(q[a:i + 1], dx=1 / fs) == pytest.approx(b.vt_l, abs=1e-13)
        assert trapezoid(q[e:z + 1], dx=1 / fs) == pytest.approx(-b.vt_l, abs=1e-13)
        np.testing.assert_allclose(q[i:e + 1], 0)
        np.testing.assert_allclose(q[z:end + 1], 0)
        np.testing.assert_allclose(v[i:e + 1], b.vt_l, atol=1e-13)
        np.testing.assert_allclose(v[z:end + 1], 0, atol=1e-13)
        assert b.duration_s == pytest.approx(b.ti_s + b.te_active_s + b.inh_pause_s + b.exp_pause_s)
    for start, duration in ((50, 7), (85, 5)):
        mask = (s["time_s"] >= start) & (s["time_s"] < start + duration)
        assert np.all(q[mask] == 0)
        assert np.ptp(v[mask]) == 0
        assert v[mask][0] == pytest.approx(.5 if phase == "peak" else 0, abs=1e-13)
    np.testing.assert_allclose(s["nasal_pressure"], np.sign(q) * q ** 2 + .1, atol=1e-15)


def test_peak_and_trough_holds_at_recording_start():
    s_peak = simulate_respiration(hold_intervals_s=((0, 5), (8, 2)), hold_phase="peak")
    assert np.all(s_peak["flow_l_s"][:500] == 0)
    assert np.all(s_peak["rip_volume"][:500] == .5)
    assert np.ptp(s_peak["rip_volume"][800:1000]) == 0
    assert s_peak["truth"].iloc[0].start_s >= 5

    s_trough = simulate_respiration(hold_intervals_s=((0, 5),), hold_phase="trough")
    assert np.all(s_trough["flow_l_s"][:500] == 0)
    assert np.all(s_trough["rip_volume"][:500] == 0)
    assert s_trough["truth"].iloc[0].start_s == 5


@pytest.mark.parametrize("phase,windows", [
    ("peak", ((.02, 4),)),
    ("trough", ((.04, 4),)),
    ("peak", ((5, 4), (9.05, 2))),
    ("trough", ((5, 4), (9.05, 2))),
])
def test_reject_compressed_hold_breaths(phase, windows):
    with pytest.raises(ValueError, match="too close to fit"):
        simulate_respiration(hold_phase=phase, hold_intervals_s=windows)


def test_recording_end_and_half_open_clocks():
    kwargs = {"rate_bpm": 15, "rate_sd_bpm": 0, "noise_level": 0, "seed": 11}
    short = simulate_respiration(duration_s=6, **kwargs)
    long = simulate_respiration(duration_s=30, **kwargs)
    np.testing.assert_array_equal(short["flow_l_s"], long["flow_l_s"][:600])
    assert len(short["truth"]) == 1 and len(long["truth"]) == 7
    exact = simulate_respiration(duration_s=8, **kwargs)
    assert len(exact["truth"]) == 2 and exact["truth"].end_s.iloc[-1] == 8

    frac = simulate_respiration(duration_s=3.5, mri_tr_s=.7, mri_shots_per_tr=3)
    assert len(frac["time_s"]) == 350 and len(frac["ecg_time_s"]) == 1750
    assert len(frac["mri_vol_time_s"]) == 5 and len(frac["mri_subtr_time_s"]) == 15
    np.testing.assert_array_equal(frac["mri_vol_pe_mm"], frac["mri_subtr_pe_mm"][::3])

    high_n = simulate_respiration(duration_s=64.004, ecg_fs=500.0)
    assert len(high_n["ecg_time_s"]) == 32002
    for key in ("time_s", "mri_vol_time_s", "mri_subtr_time_s", "ecg_time_s"):
        assert high_n[key][-1] < 64.004


def test_mri_slow_tr_aliasing():
    s = simulate_respiration(rate_bpm=24, rate_sd_bpm=0, vt_cv=0,
                             mri_tr_s=2, mri_shots_per_tr=8, noise_level=0)
    for name, fs, expected in (("mri_vol_pe_mm", .5, 6), ("mri_subtr_pe_mm", 4, 24)):
        f, p = periodogram(s[name], fs=fs)
        assert f[np.argmax(p)] * 60 == pytest.approx(expected, abs=.5)


def test_loose_window_freezes_clipped_peak_without_clip_label():
    kwargs = {"sigh_times_s": (20,), "belt_clip_quantile": .92, "noise_level": 0}
    base = simulate_respiration(**kwargs)
    lo = int(np.flatnonzero(base["belt_clip_mask"])[0]) + 1
    hi = lo + 200
    dropout = simulate_respiration(**kwargs, loose_intervals_s=((lo / base["fs"], 2),))
    assert dropout["belt_upper_rail"] == base["belt_upper_rail"]
    assert dropout["belt_clip_mask"][lo - 1]
    assert not dropout["belt_clip_mask"][lo:hi].any()
    assert np.all(dropout["ac_belt"][lo:hi] == base["belt_upper_rail"])
    np.testing.assert_array_equal(dropout["belt_clip_mask"][hi:], base["belt_clip_mask"][hi:])


def test_mechanics_physics_invariants_and_linear_recoil():
    lin = simulate_respiration(
        duration_s=30, rate_bpm=12, rate_sd_bpm=0, vt_cv=0, noise_level=0,
        model="mechanics", resistance_cmh2o_s_l=6.0, rohrer_k2=0.0, compliance_l_cmh2o=0.10,
        exp_resistance_ratio=1.0, volume_resistance_slope=0.0, braking_tau_s=0.0, rc_ab_lag_s=0.0,
    )
    b = lin["truth"].iloc[2]
    i0 = round(b.exp_start_s * lin["fs"]) + 5
    i1 = i0 + 120
    t_dec = np.arange(i1 - i0) / lin["fs"]
    v_seg = lin["rip_volume"][i0:i1]
    np.testing.assert_allclose(v_seg, v_seg[0] * np.exp(-t_dec / (6.0 * 0.10)), atol=1e-10)

    s = simulate_respiration(duration_s=60, preset="moderate_bronchoconstriction",
                             ventilation_heterogeneity=0.0, noise_level=0, seed=3)
    p = s["params"]
    q, v, pmus = s["flow_l_s"], s["rip_volume"], s["pmus_cmh2o"]
    dp = pmus - v / p["compliance_l_cmh2o"]
    r_phase = np.where(dp >= 0.0, p["resistance_cmh2o_s_l"],
                       p["resistance_cmh2o_s_l"] * p["exp_resistance_ratio"])
    r_eff = r_phase * (1.0 + p["volume_resistance_slope"] * np.exp(-np.maximum(v, 0.0) / 0.22))
    residual = pmus - (r_eff * q + p["rohrer_k2"] * np.abs(q) * q + v / p["compliance_l_cmh2o"])
    np.testing.assert_allclose(residual, 0.0, atol=1e-12)
    np.testing.assert_allclose(s["rip_chest_volume"] + s["rip_abdomen_volume"], v, atol=1e-14)
    np.testing.assert_allclose(s["alveolar_pressure_cmh2o"], v / p["compliance_l_cmh2o"] - pmus, atol=1e-14)


def test_mechanics_bronchoconstriction_and_fixed_drive():
    quiet = simulate_respiration(duration_s=60, rate_sd_bpm=0, vt_cv=0, noise_level=0,
                                 preset="quiet_rest")
    mild = simulate_respiration(duration_s=60, rate_sd_bpm=0, vt_cv=0, noise_level=0,
                                preset="mild_bronchoconstriction")
    mod = simulate_respiration(duration_s=60, rate_sd_bpm=0, vt_cv=0, noise_level=0,
                               preset="moderate_bronchoconstriction")
    t_q, t_m, t_o = (s["truth"].iloc[3:] for s in (quiet, mild, mod))
    assert t_q.tptef_te.median() > t_m.tptef_te.median() > t_o.tptef_te.median()
    assert t_q.end_exp_volume_l.median() < t_m.end_exp_volume_l.median() < t_o.end_exp_volume_l.median()
    assert t_q.exp_pause_s.median() > 0.2 and t_o.exp_pause_s.median() < 0.1
    assert abs(t_q.rc_ab_phase_deg.median()) < abs(t_m.rc_ab_phase_deg.median()) < abs(t_o.rc_ab_phase_deg.median())

    low_r = simulate_respiration(duration_s=40, rate_sd_bpm=0, vt_cv=0, noise_level=0,
                                 model="mechanics", resistance_cmh2o_s_l=4.0, peak_pmus_cmh2o=6.0)
    high_r = simulate_respiration(duration_s=40, rate_sd_bpm=0, vt_cv=0, noise_level=0,
                                  model="mechanics", resistance_cmh2o_s_l=16.0, peak_pmus_cmh2o=6.0)
    assert low_r["truth"].vt_l.iloc[3:].median() > high_r["truth"].vt_l.iloc[3:].median() + 0.15


def test_mechanics_chest_wall_lag_and_events():
    s = simulate_respiration(
        duration_s=120, preset="quiet_rest", rate_sd_bpm=1.5, vt_cv=0.10,
        sigh_times_s=(30,), swallow_times_s=(70,),
        hold_intervals_s=((95, 5),), hold_phase="peak", noise_level=0, seed=7,
    )
    tr = s["truth"]
    b = tr.iloc[3]
    lo, hi = round(b.start_s * s["fs"]), round(b.end_s * s["fs"])
    assert np.argmax(s["rip_abdomen_volume"][lo:hi]) < np.argmax(s["rip_volume"][lo:hi]) < np.argmax(s["rip_chest_volume"][lo:hi])

    h0, h1 = round(95 * s["fs"]), round(100 * s["fs"])
    assert np.all(s["flow_l_s"][h0:h1] == 0.0)
    assert np.ptp(s["rip_volume"][h0:h1]) == 0.0
    assert abs(s["ac_belt"][h1 - 1]) < 0.35 * abs(s["ac_belt"][h0])

    sw0, sw1 = round(70 * s["fs"]), round(70.55 * s["fs"])
    assert np.all(s["flow_l_s"][sw0:sw1] == 0.0)

    sigh_idx = int(tr.index[tr.is_sigh][0])
    assert tr.loc[sigh_idx, "vt_l"] > 1.6 * tr.loc[~tr.is_sigh, "vt_l"].median()
    assert tr.loc[sigh_idx + 1, "peak_pmus_cmh2o"] < tr.loc[sigh_idx - 1, "peak_pmus_cmh2o"] * 1.1

    f_ppg, p_ppg = periodogram(s["ppg"] - np.mean(s["ppg"]), fs=s["fs"])
    cardiac_band = (f_ppg >= 0.7) & (f_ppg <= 2.0)
    assert f_ppg[cardiac_band][np.argmax(p_ppg[cardiac_band])] * 60 == pytest.approx(68.0, abs=3.0)


def test_zero_neuroimaging_or_neuroresp_imports_and_external_drive():
    pkg_dir = Path(__file__).resolve().parents[1] / "src" / "phrenic"
    for path in sorted(pkg_dir.rglob("*.py")):
        tree = ast.parse(path.read_text())
        imported = {
            alias.name.split(".")[0]
            for node in ast.walk(tree)
            if isinstance(node, ast.Import)
            for alias in node.names
        } | {
            (node.module or "").split(".")[0]
            for node in ast.walk(tree)
            if isinstance(node, ast.ImportFrom) and node.level == 0
        }
        assert not (imported & {"nibabel", "mne", "nilearn", "neuroresp", "sklearn", "torch"}), f"Unexpected import in {path.name}"

    t = np.arange(1000) / 100.0
    pmus = 6.0 * np.maximum(0.0, np.sin(2 * np.pi * 0.25 * t))
    out = solve_lung_mechanics(pmus, np.zeros(len(t), bool), fs=100.0)
    assert out["volume"].max() > 0.3
    np.testing.assert_allclose(out["rip_chest"] + out["rip_abdomen"], out["volume"], atol=1e-14)


def test_ou_slow_drift_and_sensors_from_flow():
    stat = simulate_respiration(duration_s=60, rate_sd_bpm=0, vt_cv=0, noise_level=0, preset="quiet_rest")
    assert stat["truth"].vt_l.iloc[3:].std() < 1e-3

    long_run = simulate_respiration(duration_s=600, rate_sd_bpm=0.8, vt_cv=0.08, noise_level=0,
                                    preset="quiet_rest", drift_amp_frac=0.08, seed=12)
    assert np.std(long_run["truth"].vt_l.to_numpy(float)) > 0.03

    base = simulate_respiration(duration_s=60, rate_bpm=24, rate_sd_bpm=0, vt_cv=0,
                                noise_level=0, preset="quiet_rest")
    replayed = simulate_sensors_from_flow(
        base["flow_l_s"] + 0.02, base["fs"], rc_fraction=0.45, rc_ab_lag_s=0.12,
        belt_clip_quantile=0.92, loose_intervals_s=((40, 4),),
        mri_tr_s=2.0, mri_shots_per_tr=8, seed=3,
    )
    np.testing.assert_allclose(
        replayed["rip_chest_volume"] + replayed["rip_abdomen_volume"],
        replayed["rip_volume"], atol=1e-14,
    )
    assert replayed["belt_clip_mask"].any()
    assert np.ptp(replayed["ac_belt"][4000:4400]) == 0.0
    for name, fs_mri, expected in (("mri_vol_pe_mm", 0.5, 6.0), ("mri_subtr_pe_mm", 4.0, 24.0)):
        f, p = periodogram(replayed[name], fs=fs_mri)
        assert f[np.argmax(p)] * 60 == pytest.approx(expected, abs=0.6)
    for key in ("capnogram_mmhg", "thermistor", "thoracic_impedance", "meg_chpi_ap_mm", "meg_chpi_pitch_deg", "bold_rv_rrf"):
        assert key in replayed and np.isfinite(replayed[key]).all()


def test_two_unit_shark_fin_capnogram_and_extended_sensors():
    t = np.arange(800) / 100.0
    pmus = 6.0 * np.maximum(0.0, np.sin(2 * np.pi * 0.25 * t))
    closed = np.zeros(len(t), bool)
    u1 = solve_lung_mechanics(pmus, closed, 100.0, ventilation_heterogeneity=0.0)
    u2 = solve_lung_mechanics(pmus, closed, 100.0, ventilation_heterogeneity=1e-9)
    np.testing.assert_allclose(u1["flow"], u2["flow"], atol=1e-6)
    np.testing.assert_allclose(u2["flow_fast"] + u2["flow_slow"], u2["flow"], atol=1e-14)

    q_sim = simulate_respiration(duration_s=60, rate_sd_bpm=0, vt_cv=0, noise_level=0,
                                 capno_delay_s=0.0, preset="quiet_rest", seed=2)
    o_sim = simulate_respiration(duration_s=60, rate_sd_bpm=0, vt_cv=0, noise_level=0,
                                 capno_delay_s=0.0, preset="moderate_bronchoconstriction", seed=2)

    def phase3_rise_mmhg(sim):
        b = sim["truth"].iloc[5]
        lo, hi = round(b.exp_start_s * sim["fs"]), round(b.end_s * sim["fs"])
        seg = sim["capnogram_mmhg"][lo:hi]
        above = np.flatnonzero(seg > 20.0)
        assert len(above) > 20
        return float(seg[above[int(0.90 * len(above))]] - seg[above[int(0.30 * len(above))]])

    rise_quiet = phase3_rise_mmhg(q_sim)
    assert rise_quiet < 2.0
    assert phase3_rise_mmhg(o_sim) > rise_quiet + 4.0

    delayed = simulate_respiration(duration_s=60, rate_sd_bpm=0, vt_cv=0, noise_level=0,
                                   capno_delay_s=2.0, preset="quiet_rest", seed=2)
    np.testing.assert_allclose(delayed["capnogram_mmhg"][200:], q_sim["capnogram_mmhg"][:-200], atol=1e-12)

    sigh_sim = simulate_respiration(duration_s=90, rate_bpm=14, rate_sd_bpm=0, vt_cv=0,
                                    sigh_times_s=(30.0,), mri_tr_s=1.0, noise_level=0,
                                    preset="quiet_rest", seed=3)
    f_th, p_th = periodogram(sigh_sim["thermistor"], fs=sigh_sim["fs"])
    assert f_th[np.argmax(p_th)] * 60 == pytest.approx(14.0, abs=1.0)
    assert np.corrcoef(sigh_sim["meg_chpi_ap_mm"], sigh_sim["rip_volume"])[0, 1] > 0.95
    assert np.corrcoef(sigh_sim["meg_chpi_pitch_deg"], sigh_sim["rip_volume"])[0, 1] > 0.95
    vt = sigh_sim["mri_vol_time_s"]
    bold = sigh_sim["bold_rv_rrf"]
    assert np.min(bold[(vt >= 40.0) & (vt <= 52.0)]) < np.min(bold[(vt >= 10.0) & (vt <= 25.0)]) - 0.15


def test_all_presets_and_sleep_apnoea_physics():
    for name in MECHANICS_PRESETS:
        s = simulate_respiration(duration_s=75, preset=name, noise_level=0, seed=4)
        np.testing.assert_allclose(
            s["rip_chest_volume"] + s["rip_abdomen_volume"], s["rip_volume"], atol=1e-14
        )
        assert len(s["truth"]) >= 4

    stiff = simulate_respiration(duration_s=60, preset="restrictive_stiff", noise_level=0, seed=2)
    trap = simulate_respiration(duration_s=60, preset="air_trapping", noise_level=0, seed=2)
    assert stiff["truth"].end_exp_volume_l.iloc[3:].median() < 0.02
    assert trap["truth"].end_exp_volume_l.iloc[3:].median() > 0.15
    assert stiff["truth"].tptef_te.iloc[3:].median() > trap["truth"].tptef_te.iloc[3:].median() + 0.08

    nrem = simulate_respiration(duration_s=120, preset="nrem_sleep", noise_level=0, seed=5)
    rem = simulate_respiration(duration_s=120, preset="rem_sleep", noise_level=0, seed=5)
    assert rem["truth"].vt_l.std() > 2.5 * nrem["truth"].vt_l.std()
    assert rem["truth"].duration_s.std() > 2.5 * nrem["truth"].duration_s.std()

    cs = simulate_respiration(duration_s=100, preset="cheyne_stokes", noise_level=0, seed=3)
    apnoea = (cs["time_s"] >= 39.0) & (cs["time_s"] <= 46.0)
    assert np.max(np.abs(cs["flow_l_s"][apnoea])) < 0.02
    assert np.ptp(cs["bold_rv_rrf"]) > 1.0

    osa = simulate_respiration(duration_s=75, preset="obstructive_apnoea", noise_level=0, seed=3)
    zero_idx = np.flatnonzero((osa["time_s"] >= 14.0) & (osa["time_s"] <= 34.0) & (osa["flow_l_s"] == 0.0))
    occ_start_s, occ_end_s = float(osa["time_s"][zero_idx[0]]), float(osa["time_s"][zero_idx[-1]])
    assert (occ_end_s - occ_start_s) == pytest.approx(12.0, abs=0.5)
    occ = (osa["time_s"] >= occ_start_s + 0.5) & (osa["time_s"] <= occ_end_s - 0.5)
    assert np.corrcoef(osa["rip_chest_volume"][occ], osa["rip_abdomen_volume"][occ])[0, 1] < -0.95


def test_head_motion_fidget_and_dc_rip_hold_creep():
    base = simulate_respiration(duration_s=50, preset="quiet_rest", hold_intervals_s=((20, 6),),
                                hold_phase="peak", noise_level=0.01, seed=4)
    fidget = simulate_respiration(duration_s=50, preset="quiet_rest", hold_intervals_s=((20, 6),),
                                  hold_phase="peak", motion_intervals_s=((32, 4),),
                                  noise_level=0.01, seed=4)
    np.testing.assert_array_equal(base["flow_l_s"], fidget["flow_l_s"])
    mw_mri = (fidget["mri_subtr_time_s"] >= 32.5) & (fidget["mri_subtr_time_s"] <= 35.5)
    assert np.max(np.abs(fidget["mri_subtr_pe_mm"][mw_mri] - base["mri_subtr_pe_mm"][mw_mri])) > 0.8
    hold = (base["time_s"] >= 20.5) & (base["time_s"] <= 25.5)
    assert np.ptp(base["lung_volume_l"][hold]) == 0.0
    assert np.ptp(base["rip_volume"][hold]) > 0.008
    assert base["rip_volume"][hold][-1] < base["rip_volume"][hold][0]


def test_trait_parameters_and_calibrated_defaults():
    early = simulate_respiration(duration_s=50, rate_sd_bpm=0, vt_cv=0, noise_level=0,
                                 preset="quiet_rest", insp_drive_exp=0.35, seed=1)
    late = simulate_respiration(duration_s=50, rate_sd_bpm=0, vt_cv=0, noise_level=0,
                                preset="quiet_rest", insp_drive_exp=1.00, seed=1)
    b_e, b_l = early["truth"].iloc[3], late["truth"].iloc[3]
    i_e = np.argmax(early["flow_l_s"][round(b_e.start_s * 100):round(b_e.insp_end_s * 100)]) / (100 * b_e.ti_s)
    i_l = np.argmax(late["flow_l_s"][round(b_l.start_s * 100):round(b_l.insp_end_s * 100)]) / (100 * b_l.ti_s)
    assert i_e < i_l - 0.12

    q = simulate_respiration(duration_s=60, preset="quiet_rest", seed=2)
    assert q["params"]["rsa_amp_bpm"] == pytest.approx(3.0)
    assert q["params"]["ar1_phi"] == pytest.approx(0.25)
    assert q["params"]["ar1_phi_depth"] == pytest.approx(0.50)

    def ppg_height_range(sim):
        peaks, _ = find_peaks(sim["ppg"], distance=round(0.55 * sim["fs"]), prominence=0.2)
        troughs = np.array([np.min(sim["ppg"][max(0, p - 35):p]) for p in peaks[2:-2]])
        return float(np.ptp(sim["ppg"][peaks[2:-2]] - troughs))

    flat_ppg = simulate_respiration(duration_s=50, rate_sd_bpm=0, vt_cv=0, noise_level=0,
                                    mayer_amp_bpm=0.0, preset="quiet_rest", ppg_pwa_scale=0.0, seed=3)
    strong_ppg = simulate_respiration(duration_s=50, rate_sd_bpm=0, vt_cv=0, noise_level=0,
                                      mayer_amp_bpm=0.0, preset="quiet_rest", ppg_pwa_scale=1.6, seed=3)
    assert ppg_height_range(strong_ppg) > ppg_height_range(flat_ppg) + 0.06
    assert simulate_respiration(duration_s=40, preset="healthy_ageing", seed=3)["params"]["ppg_pwa_scale"] == pytest.approx(0.60)

    time = np.arange(1500) / 100
    flow = np.sin(2 * np.pi * time / 4)
    np.testing.assert_array_equal(capnogram_from_flow(flow, 100), capnogram_from_flow(flow, 100, mixing_tau_s=.20))
    assert thoracic_impedance_from_chest(np.zeros_like(time), time, [1.0]).min() == pytest.approx(-.025)


@pytest.mark.parametrize("replay", [False, True])
def test_premature_beats_and_compensatory_pauses(replay):
    kwargs = {"fs": 50, "heart_rate_bpm": 60, "rsa_amp_bpm": 0, "mayer_amp_bpm": 0, "noise_level": 0, "seed": 42}
    if replay:
        flow = np.sin(2 * np.pi * np.arange(4500) / 250)
        sim = simulate_sensors_from_flow(flow, ectopic_rate_per_min=6, **kwargs)
    else:
        sim = simulate_respiration(duration_s=90, ectopic_rate_per_min=6, **kwargs)
    peaks = find_peaks(sim["ecg"], height=.65, distance=int(.5 * sim["ecg_fs"]))[0]
    rr = np.diff(peaks) / sim["ecg_fs"]
    premature = np.flatnonzero(rr < .8)
    assert len(premature) > 0 and np.all(rr[premature] >= .59)
    np.testing.assert_allclose(rr[premature] + rr[premature + 1], 2., atol=.005)


def test_two_pool_co2_sigh_and_rapid_shallow_cancellation():
    s_base = simulate_respiration(duration_s=90, fs=50, rate_bpm=14, rate_sd_bpm=0, vt_l=0.50,
                                  vt_cv=0, noise_level=0, preset="quiet_rest", seed=1)
    s_sigh = simulate_respiration(duration_s=90, fs=50, rate_bpm=14, rate_sd_bpm=0, vt_l=0.50,
                                  vt_cv=0, sigh_times_s=(30,), sigh_scale=2.2,
                                  noise_level=0, preset="quiet_rest", seed=1)
    g_base = simulate_two_pool_co2(s_base["flow_l_s"], s_base["fs"])
    g_sigh = simulate_two_pool_co2(s_sigh["flow_l_s"], s_sigh["fs"], vco2_l_min=g_base["vco2_l_min"])
    dco2 = g_sigh["paco2_mmhg"] - g_base["paco2_mmhg"]
    dbold = g_sigh["bold_co2_pct"] - g_base["bold_co2_pct"]
    win_co2 = (g_sigh["time_s"] >= 32) & (g_sigh["time_s"] <= 48)
    win_bold = (g_sigh["time_s"] >= 36) & (g_sigh["time_s"] <= 56)
    assert float(np.min(dco2[win_co2])) < -0.4
    assert float(np.min(dbold[win_bold])) < -0.15
    t_co2 = float(g_sigh["time_s"][win_co2][int(np.argmin(dco2[win_co2]))])
    t_bold = float(g_sigh["time_s"][win_bold][int(np.argmin(dbold[win_bold]))])
    assert t_bold > t_co2 + 2.0

    s_ff = simulate_respiration(duration_s=90, fs=50, rate_bpm=17, rate_sd_bpm=0, vt_l=0.50,
                                vt_cv=0, noise_level=0, preset="quiet_rest", seed=1)
    s_fs = simulate_respiration(duration_s=90, fs=50, rate_bpm=17, rate_sd_bpm=0, vt_l=0.43,
                                vt_cv=0, noise_level=0, preset="quiet_rest", seed=1)
    g_ff = simulate_two_pool_co2(s_ff["flow_l_s"], 50, vco2_l_min=g_base["vco2_l_min"])
    g_fs = simulate_two_pool_co2(s_fs["flow_l_s"], 50, vco2_l_min=g_base["vco2_l_min"])
    assert abs(float(g_fs["paco2_mmhg"][-1]) - 40.0) < abs(float(g_ff["paco2_mmhg"][-1]) - 40.0)


def test_replay_sensor_array_sources_and_demographics():
    sim = simulate_respiration(
        duration_s=60, fs=50, ecg_fs=500, model="mechanics", preset="quiet_rest",
        rate_bpm=14, rate_sd_bpm=0.5, vt_l=0.50, vt_cv=0.08,
        capno_delay_s=0.0, noise_level=0.01, seed=2,
    )
    out_af = replay_sensor_array(sim["flow_l_s"], sim["fs"], source="airflow", n_draws=16, seed=1)
    out_belt = replay_sensor_array(sim["ac_belt"], sim["fs"], source="belt", n_draws=16, seed=1)
    out_dual = replay_sensor_array(sim["rip_chest_volume"], sim["fs"], source="dual_rip",
                                   second_signal=sim["rip_abdomen_volume"], n_draws=16, seed=1)
    out_cap = replay_sensor_array(sim["capnogram_mmhg"], sim["fs"], source="capnogram", n_draws=16, seed=1)
    out_ecg = replay_sensor_array(sim["ecg"], sim["ecg_fs"], source="ecg", n_draws=12, seed=1)

    for out in (out_af, out_belt, out_dual, out_cap, out_ecg):
        for key in ("flow_l_s", "volume_l", "capnogram_mmhg", "paco2_mmhg", "mri_b0_mm", "bold_co2_pct"):
            env = out[key]
            assert np.all(env["p05"] <= env["median"] + 1e-12)
            assert np.all(env["median"] <= env["p95"] + 1e-12)
    # Standalone ECG replay recovers realistic HR and positive respiratory correlation.
    assert np.median(out_ecg["hr_bpm"]) == pytest.approx(68.0, abs=3.0)
    vol_4hz = np.interp(out_ecg["time_s"], sim["time_s"], sim["rip_volume"])
    assert abs(float(np.corrcoef(vol_4hz, out_ecg["volume_l"]["median"])[0, 1])) > 0.55

    # Custom ecg_extractor callback is honoured cleanly.
    called = []
    def custom_ecg(sig, fs):
        called.append((len(sig), fs))
        n4 = round(4.0 * len(sig) / fs)
        t4 = np.arange(n4) / 4.0
        return {"wave": np.sin(2 * np.pi * (14 / 60) * t4), "morph_rsa_r": 0.8}
    out_custom = replay_sensor_array(sim["ecg"], sim["ecg_fs"], source="ecg", n_draws=8, ecg_extractor=custom_ecg)
    assert len(called) == 1 and out_custom["morph_rsa_r"] == pytest.approx(0.8)

    assert float(np.corrcoef(sim["flow_l_s"], out_dual["flow_l_s"]["median"])[0, 1]) > 0.90
    young = replay_sensor_array(sim["ac_belt"], sim["fs"], source="belt", age=22, sex="M", height_cm=182, n_draws=30, seed=4)
    older = replay_sensor_array(sim["ac_belt"], sim["fs"], source="belt", age=74, sex="F", height_cm=160, n_draws=30, seed=4)
    assert float(np.std(young["hr_delta_bpm"]["median"])) > float(np.std(older["hr_delta_bpm"]["median"]))


def test_cli_simulate_presets_and_replay(tmp_path, capsys):
    from matplotlib.image import imread

    assert main(["presets", "--json"]) == 0
    presets = json.loads(capsys.readouterr().out)
    assert set(presets) == set(MECHANICS_PRESETS)

    demo = tmp_path / "mech"
    assert main(["simulate", "--out", str(demo), "--preset", "mild_bronchoconstriction",
                 "--duration-s", "45", "--sigh-times", "15", "--hold", "28:4", "--hold-phase", "peak",
                 "--belt-clip-quantile", ".92", "--seed", "2"]) == 0
    assert (demo / "truth.tsv").is_file()
    assert (demo / "flow.csv").is_file()
    assert (demo / "ecg.npz").is_file()
    assert (demo / "sub-sim_task-rest_desc-ripdual_physio.tsv.gz").is_file()
    meta = json.loads((demo / "metadata.json").read_text())
    assert meta["phrenic_version"] == __version__
    assert meta["units"]["rip"] == "L"
    assert meta["units"]["acbelt"] == "arbitrary units"
    assert meta["units"]["thoracic_impedance"] == "ohm"
    for path in demo.glob("*.csv"):
        assert set(pd.read_csv(path, nrows=0)) <= meta["units"].keys()
    png = imread(demo / "overview.png")
    assert png.shape[:2] == (1404, 1800)

    rep_flow = tmp_path / "replay_flow"
    assert main(["replay", str(demo / "flow.csv"), "--source", "airflow", "--fs", "100",
                 "--age", "35", "--sex", "female", "--n-draws", "12", "--out", str(rep_flow)]) == 0
    assert (rep_flow / "replay_sensors.csv").is_file()
    assert (rep_flow / "replay_bold.csv").is_file()

    rep_ecg = tmp_path / "replay_ecg"
    assert main(["replay", str(demo / "ecg.npz"), "--source", "ecg",
                 "--n-draws", "10", "--out", str(rep_ecg)]) == 0
    meta = json.loads((rep_ecg / "metadata.json").read_text())
    assert meta["source"] == "ecg"
    assert meta["phrenic_version"] == __version__
    assert meta["units"]["flow_l_s"] == "L/s"
    assert meta["units"]["bold_co2_pct"] == "%"
    for path in rep_ecg.glob("*.csv"):
        for column in pd.read_csv(path, nrows=0):
            channel = column if column == "time_s" else column.rsplit("_", 1)[0]
            assert channel in meta["units"]


def _top_level_dummy_sensor(state: PhysiologicalState, hardware: Hardware, rng: np.random.Generator) -> dict:
    return {"dummy_signal": 2.0 * state.volume[: len(state.time_s)]}


def test_zero_vascular_gains_preserve_seeded_waveforms():
    protocol = Protocol(duration_s=50, hold_intervals_s=((20, 15),))
    hw = Hardware(sensors=("ecg", "bp", "ppg"), ectopic_rate_per_min=4)
    default = simulate(protocol=protocol, hardware=hw, seed=71)
    explicit = simulate(Physiology(baroreflex_gain_bpm_per_mmhg=0, symp_vasoconstriction_gain=0),
                        protocol, hw, seed=71)
    for key in ("ecg", "bp_mmhg", "bp_map_mmhg", "ppg"):
        np.testing.assert_array_equal(explicit[key], default[key])
    np.testing.assert_array_equal(explicit["state"].beats_s, default["state"].beats_s)
    assert default["state"].map_mmhg is None and default["state"].vascular_tone is None


@pytest.mark.parametrize("challenge", [
    {"hold_intervals_s": ((40, 20),)},
    {"inspired_co2_blocks_s": ((40, 20, 30),)},
], ids=["breath-hold", "inhaled-co2"])
def test_vasoconstriction_raises_pressure_and_damps_finger_pulses(challenge):
    protocol = Protocol(duration_s=80, fs=100, **challenge)
    hw = Hardware(sensors=("ecg", "bp", "ppg"), noise_level=0, bp_resp_dip_mmhg=0)
    p = Physiology(rsa_amp_bpm=0, mayer_amp_bpm=0)
    control = simulate(p, protocol, hw, seed=71)
    active = simulate(p.with_updates(symp_vasoconstriction_gain=0.08), protocol, hw, seed=71)
    state = active["state"]
    t = state.time_s
    pre, late = (33 <= t) & (t < 40), (54 <= t) & (t < 60)
    assert state.paco2_mmhg[late].mean() > state.paco2_mmhg[pre].mean() + 2
    assert state.vascular_tone[late].mean() > state.vascular_tone[pre].mean()
    np.testing.assert_array_equal(active["bp_map_mmhg"], state.map_mmhg)
    for key in ("bp_mmhg", "bp_map_mmhg"):
        assert active[key][late].mean() > active[key][pre].mean() + 5
    np.testing.assert_array_equal(state.beats_s, control["state"].beats_s)
    # Pair complete finger pulses on identical ECG beats to isolate vascular effects.
    for start, end in zip(state.beats_s[:-1], state.beats_s[1:]):
        if 54 <= start < end <= 60:
            inside = (t >= start) & (t < end)
            pulse, reference = active["ppg"][inside], control["ppg"][inside]
            assert np.ptp(pulse) < 0.9 * np.ptp(reference)
            assert pulse.argmax() < reference.argmax()


@pytest.mark.parametrize("stiffness", [0.8, 1.6])
def test_delayed_baroreflex_slows_shared_beats_and_buffers_map(stiffness):
    protocol = Protocol(duration_s=80, fs=100, hold_intervals_s=((40, 20),))
    hw = Hardware(sensors=("ecg", "bp", "ppg"), ecg_fs=100, noise_level=0, bp_resp_dip_mmhg=0)
    p = Physiology(arterial_stiffness=stiffness, rsa_amp_bpm=0, mayer_amp_bpm=0, symp_vasoconstriction_gain=0.08)
    pressor = simulate(p, protocol, hw, seed=71)
    gain = 1.0
    active = simulate(p.with_updates(baroreflex_gain_bpm_per_mmhg=gain), protocol, hw, seed=71)
    state = active["state"]
    np.testing.assert_array_equal(state.vascular_tone, pressor["state"].vascular_tone)
    t, pressure = state.time_s, active["bp_map_mmhg"]
    late = (54 <= t) & (t < 60)
    assert pressure[0] + 3 < pressure[late].mean() < pressor["bp_map_mmhg"][late].mean() - 3
    # Independently recover the ECG clock from the arterial-line MAP.
    delayed_map = np.interp(t - 1.75, t, pressure)
    hr = p.heart_rate_bpm - gain * (delayed_map - pressure[0])
    cycles = cumulative_trapezoid(hr / 60, t, initial=0)
    expected_beats = np.interp(np.arange(0.5, cycles[-1], 1), cycles, t)
    np.testing.assert_allclose(state.beats_s, expected_beats, atol=1e-9, rtol=0)
    r_peaks = t[find_peaks(active["ecg"], height=0.5, distance=40)[0]]
    np.testing.assert_allclose(r_peaks, state.beats_s, atol=0.01, rtol=0)
    rr = np.diff(r_peaks[(54 <= r_peaks) & (r_peaks < 60)])
    assert np.mean(60 / rr) < p.heart_rate_bpm - 3


def test_typed_pipeline_selective_sensors_and_custom_registry():
    phys = Physiology.from_preset("quiet_rest", rate_bpm=15.0, vt_l=0.52)
    prot = Protocol(duration_s=45.0, fs=50.0)
    hw = Hardware(sensors=("ac_belt", "mri_b0"), noise_level=0.01)
    sim = simulate(phys, prot, hw, seed=3)
    assert isinstance(sim["state"], PhysiologicalState)
    assert "ac_belt" in sim and "mri_vol_pe_mm" in sim
    assert "ppg" not in sim and "ecg" not in sim and "capnogram_mmhg" not in sim

    # Re-rendering a PhysiologicalState with fresh Hardware honours new ECG/MRI clocks.
    rerender = render_sensors(
        sim["state"],
        Hardware(sensors=("ecg", "mri_b0", "bold"), ecg_fs=250.0, mri_tr_s=0.8),
        np.random.default_rng(9),
    )
    assert rerender["ecg_fs"] == 250.0 and len(rerender["ecg"]) == int(45.0 * 250.0)
    np.testing.assert_allclose(np.diff(rerender["mri_vol_time_s"]), 0.8, atol=1e-9)
    assert len(rerender["bold_co2_pct"]) == len(rerender["mri_vol_time_s"])

    register_sensor("dummy_optical", _top_level_dummy_sensor)
    try:
        sim2 = simulate(phys, prot, Hardware(sensors=("ac_belt", "dummy_optical")), seed=3)
        assert "dummy_signal" in sim2
        np.testing.assert_allclose(sim2["dummy_signal"], 2.0 * sim2["state"].volume[: len(sim2["time_s"])])
        # Parallel batch preserves custom registered top-level adapters across spawn workers.
        _, outs = simulate_batch(
            [phys, phys], protocol=Protocol(duration_s=15.0, fs=40.0),
            hardware=Hardware(sensors=("dummy_optical",)), n_workers=2, seed=5,
        )
        assert len(outs) == 2 and all("dummy_signal" in o for o in outs)
    finally:
        SENSOR_REGISTRY.pop("dummy_optical", None)


def test_closed_loop_co2_active_shaping_cues_and_stiffness():
    # Closed-loop CO2 + inhaled CO2 block raises PaCO2, capnogram, and ventilation depth.
    phys_co2 = Physiology.from_preset(
        "quiet_rest", rate_bpm=14.0, rate_sd_bpm=0.0, vt_l=0.50, vt_cv=0.0,
        chemo_gain=0.06, chemo_delay_s=4.0, chemo_tau_s=10.0,
    )
    prot_co2 = Protocol(duration_s=120.0, fs=50.0, inspired_co2_blocks_s=((40.0, 50.0, 30.0),))
    sim_co2 = simulate(phys_co2, prot_co2, Hardware(sensors=("airway", "capnogram", "bold"), noise_level=0.0), seed=1)
    t = sim_co2["time_s"]
    assert float(sim_co2["paco2_mmhg"][(t >= 70) & (t <= 90)].mean()) > float(sim_co2["paco2_mmhg"][t < 35].mean()) + 3.0
    assert float(sim_co2["capnogram_mmhg"][(t >= 70) & (t <= 90)].mean()) > float(sim_co2["capnogram_mmhg"][t < 35].mean()) + 5.0
    br = sim_co2["truth"]
    vt_pre = float(br.loc[br["start_s"] < 35.0, "vt_l"].mean())
    vt_hi = float(br.loc[(br["start_s"] >= 60.0) & (br["start_s"] <= 95.0), "vt_l"].mean())
    assert vt_hi > vt_pre * 1.15
    # Causal CO2 balance: adding a future inspired-CO2 block at 65 s does not alter PaCO2 at <= 60 s.
    sim_base = simulate(phys_co2, Protocol(duration_s=120.0, fs=50.0), Hardware(sensors=("bold",), noise_level=0.0), seed=1)
    sim_late = simulate(
        phys_co2, Protocol(duration_s=120.0, fs=50.0, inspired_co2_blocks_s=((65.0, 30.0, 30.0),)),
        Hardware(sensors=("bold",), noise_level=0.0), seed=1,
    )
    np.testing.assert_allclose(sim_base["paco2_mmhg"][t <= 60.0], sim_late["paco2_mmhg"][t <= 60.0], atol=1e-12)

    # Active expiratory hold extends high-Pmus fraction during each breath.
    p0 = Physiology.from_preset("quiet_rest", rate_sd_bpm=0.0, vt_cv=0.0, exp_active_hold_frac=0.0)
    p1 = Physiology.from_preset("quiet_rest", rate_sd_bpm=0.0, vt_cv=0.0, exp_active_hold_frac=0.6)
    s0 = simulate(p0, Protocol(duration_s=30.0, fs=50.0), Hardware(sensors=("airway",), noise_level=0.0), seed=1)
    s1 = simulate(p1, Protocol(duration_s=30.0, fs=50.0), Hardware(sensors=("airway",), noise_level=0.0), seed=1)
    frac0 = float(np.mean(s0["pmus_cmh2o"] > 0.7 * np.max(s0["pmus_cmh2o"])))
    frac1 = float(np.mean(s1["pmus_cmh2o"] > 0.7 * np.max(s1["pmus_cmh2o"])))
    assert frac1 > frac0 + 0.03

    # Cue-coupled breath clock clusters cue phases near cue_target_phase.
    cues = tuple(np.arange(10.0, 175.0, 4.65))
    p_cue = Physiology.from_preset("quiet_rest", rate_bpm=14.0, rate_sd_bpm=0.9, vt_cv=0.02)
    sc0 = simulate(p_cue, Protocol(duration_s=180.0, fs=40.0, cue_times_s=cues, cue_strength=0.0),
                   Hardware(sensors=("airway",), noise_level=0.0), seed=4)
    sc1 = simulate(p_cue, Protocol(duration_s=180.0, fs=40.0, cue_times_s=cues, cue_strength=0.22, cue_target_phase=0.40),
                   Hardware(sensors=("airway",), noise_level=0.0), seed=4)

    def _phase_stats(truth: pd.DataFrame) -> tuple[float, float]:
        starts = truth["start_s"].to_numpy()
        ends = truth["end_s"].to_numpy()
        phases = []
        for c in cues:
            idx = np.searchsorted(starts, c, side="right") - 1
            if 0 <= idx < len(starts) and starts[idx] <= c < ends[idx]:
                phases.append((c - starts[idx]) / max(1e-6, ends[idx] - starts[idx]))
        vec = np.mean(np.exp(2j * np.pi * np.asarray(phases)))
        mean_phi = float((np.angle(vec) / (2.0 * np.pi)) % 1.0)
        return float(abs(vec)), mean_phi

    conc0, _ = _phase_stats(sc0["truth"])
    conc1, mean_phi1 = _phase_stats(sc1["truth"])
    assert conc1 > conc0 + 0.25
    assert abs(((mean_phi1 - 0.40 + 0.5) % 1.0) - 0.5) < 0.12
    # Causal cue lock: a future cue at 4.0 s never alters Pmus before 4.0 s.
    p_det = Physiology.from_preset("quiet_rest", rate_bpm=12.0, rate_sd_bpm=0.0, vt_cv=0.0)
    s_nocue = simulate(p_det, Protocol(duration_s=20.0, fs=50.0), Hardware(sensors=("airway",), noise_level=0.0), seed=1)
    s_cue4 = simulate(
        p_det, Protocol(duration_s=20.0, fs=50.0, cue_times_s=(4.0,), cue_strength=0.30, cue_target_phase=0.40),
        Hardware(sensors=("airway",), noise_level=0.0), seed=1,
    )
    pre_cue = s_nocue["time_s"] < 4.0
    np.testing.assert_allclose(s_nocue["pmus_cmh2o"][pre_cue], s_cue4["pmus_cmh2o"][pre_cue], atol=1e-12)

    # Higher arterial stiffness damps finger PPG respiratory amplitude modulation.
    ppg_lo = simulate(
        Physiology.from_preset("quiet_rest", rate_sd_bpm=0.0, vt_cv=0.0, mayer_amp_bpm=0.0, arterial_stiffness=0.8),
        Protocol(duration_s=45.0, fs=50.0), Hardware(sensors=("ppg",), noise_level=0.0), seed=2,
    )["ppg"]
    ppg_hi = simulate(
        Physiology.from_preset("quiet_rest", rate_sd_bpm=0.0, vt_cv=0.0, mayer_amp_bpm=0.0, arterial_stiffness=2.0),
        Protocol(duration_s=45.0, fs=50.0), Hardware(sensors=("ppg",), noise_level=0.0), seed=2,
    )["ppg"]

    def _pwa_std(sig: np.ndarray) -> float:
        pks, _ = find_peaks(sig, distance=25)
        heights = [sig[p] - np.min(sig[max(0, p - 25) : p + 1]) for p in pks[2:-2]]
        return float(np.std(heights))

    assert _pwa_std(ppg_hi) < _pwa_std(ppg_lo) * 0.78


def test_priors_clinical_deviants_batch_and_simulation_posterior():
    copd = clinical_deviant("copd", rate_bpm=18.0)
    assert set(CLINICAL_DEVIANTS) >= {"copd", "ild", "sleep_apnoea", "rbd_autonomic", "dysfunctional_breathing"}
    assert copd.rate_bpm == 18.0 and copd.resistance_cmh2o_s_l > 8.0 and copd.ventilation_heterogeneity > 0.5

    child = NormativePrior(age=6)
    assert child.params()["vt_mu"] < 0.25 and child.params()["dead_mu"] < 0.09
    young = NormativePrior(age=22, sex="female", height_cm=166, bmi=22)
    older = NormativePrior(age=76, sex="female", height_cm=166, bmi=22)
    assert young.params()["rsa_log_mu"] > older.params()["rsa_log_mu"]
    assert older.params()["stiff_mu"] > young.params()["stiff_mu"]

    # Extract observed summary statistics strictly from the rendered AC belt waveform (not latent truth).
    def _belt_summary(sim: dict) -> dict:
        belt = sim["ac_belt"]
        fs = sim["fs"]
        pks, _ = find_peaks(belt, distance=int(1.4 * fs), prominence=0.35 * float(np.std(belt)))
        dt = np.diff(pks) / fs
        amp = np.array([belt[i] - np.min(belt[i:j]) for i, j in itertools.pairwise(pks)]) if len(pks) > 1 else np.array([])
        return {
            "obs_rate": float(60.0 / np.median(dt)) if len(dt) >= 4 else float("nan"),
            "obs_amp": float(np.median(amp)) if len(amp) >= 4 else float("nan"),
            "obs_dt_sd": float(np.std(dt, ddof=1)) if len(dt) >= 4 else float("nan"),
        }

    phys_bank = BlindPrior().sample_batch(64, seed=7)
    thetas, feats = simulate_batch(
        phys_bank,
        protocol=Protocol(duration_s=60.0, fs=40.0),
        hardware=lambda rng: Hardware(sensors=("ac_belt",), noise_level=float(rng.uniform(0.005, 0.02))),
        summarize=_belt_summary,
        seed=7,
    )
    assert len(thetas) == 64 and len(feats) == 64

    # Fitting on full Physiology.to_dict() skips all-None peak_pmus_cmh2o and preserves exact-zero chemo_gain.
    post_full = SimulationPosterior(n_neighbors=24).fit(feats, thetas)
    X_full, T_full, _, t_full_keys = post_full.to_training_arrays()
    assert X_full.shape[0] > 50 and "peak_pmus_cmh2o" not in t_full_keys
    chemo_col = t_full_keys.index("chemo_gain")
    np.testing.assert_array_equal(T_full[:, chemo_col], 0.0)

    post = SimulationPosterior(n_neighbors=24).fit(feats, thetas[["rate_bpm", "vt_l", "ar1_phi"]])
    probe_p = Physiology.from_preset("quiet_rest", rate_bpm=15.0, vt_l=0.55, ar1_phi=0.30)
    probe_obs = _belt_summary(simulate(probe_p, Protocol(duration_s=60.0, fs=40.0), Hardware(sensors=("ac_belt",)), seed=99))
    pred = post.predict(probe_obs)
    assert abs(pred["rate_bpm"]["mean"] - 15.0) < 2.0
    assert pred["rate_bpm"]["lo"] < pred["rate_bpm"]["hi"]
    assert pred["rate_bpm"]["n_features"] == 3

    # Missing all features falls back to the unconditional prior cleanly.
    miss = post.predict_one({"obs_rate": np.nan, "obs_amp": np.nan, "obs_dt_sd": np.nan}, "rate_bpm")
    assert miss["n_features"] == 0 and miss["sd"] > pred["rate_bpm"]["sd"]

    # SBC calibration keys missing-sensor subsets separately from full-sensor rows.
    val_thetas, val_feats = simulate_batch(
        BlindPrior().sample_batch(20, seed=101),
        protocol=Protocol(duration_s=60.0, fs=40.0),
        hardware=Hardware(sensors=("ac_belt",)),
        summarize=_belt_summary,
        seed=101,
    )
    val_partial = val_feats.copy()
    val_partial["obs_amp"] = np.nan
    sbc = post.sbc_check(val_partial, val_thetas[["rate_bpm", "vt_l", "ar1_phi"]], calibrate=True)
    assert set(sbc["target"]) == {"rate_bpm", "vt_l", "ar1_phi"}
    assert float(sbc.loc[sbc["target"] == "rate_bpm", "pearson_r"].iloc[0]) > 0.85
    assert all("obs_amp" not in k for k, _ in post.calibration_scale)

    rng = np.random.default_rng(12)
    v1_m = np.full(25, 14.0)
    v1_s = np.full(25, 0.5)
    v2_o = v1_m + rng.normal(0.0, 1.8, size=25)
    vsd = post.fit_visit_variance({"rate_bpm": v1_m}, {"rate_bpm": v2_o}, {"rate_bpm": v1_s})
    assert vsd["rate_bpm"] > 0.8
    nxt = post.predict_next_visit(probe_obs, "rate_bpm")
    assert nxt["total_sd"] > nxt["scan_sd"] and nxt["lo"] >= 0.0

    dev = post.deviation_profile(probe_obs, NormativePrior(age=35, sex="male"))
    assert "rate_bpm" in dev and 0.0 < dev["rate_bpm"]["centile"] < 100.0

    X, T, f_keys, t_keys = post.to_training_arrays()
    assert X.shape[0] == T.shape[0] > 50 and len(f_keys) == 3 and len(t_keys) == 3


def test_cli_help(capsys):
    with pytest.raises(SystemExit) as result:
        main(["--help"])
    assert result.value.code == 0
    assert "90% envelopes" in " ".join(capsys.readouterr().out.split())


@pytest.mark.parametrize("dual", [False, True])
def test_cli_bids_physio_replay(tmp_path, dual):
    fs = 10
    time = np.arange(400) / fs
    data = {"chest": np.cos(time)}
    options = ["--source", "belt"]
    if dual:
        data["abdomen"] = np.sin(time)
        options = ["--source", "dual_rip", "--column", "chest", "--second-column", "abdomen"]
    path = tmp_path / "sub-01_physio.tsv.gz"
    pd.DataFrame(data).to_csv(path, sep="\t", header=False, index=False)
    (tmp_path / "sub-01_physio.json").write_text(json.dumps({
        "Columns": list(data), "SamplingFrequency": fs,
    }))
    assert main(["replay", str(path), "--out", str(tmp_path), "--n-draws", "5", *options]) == 0
    actual = pd.read_csv(tmp_path / "replay_sensors.csv")
    np.testing.assert_array_equal(actual["time_s"], time)
    expected = replay_sensor_array(data["chest"], fs, source=options[1],
                                   second_signal=data.get("abdomen"), n_draws=5)
    np.testing.assert_allclose(actual["volume_l_median"], expected["volume_l"]["median"], atol=1e-12)


@pytest.mark.parametrize("clock_fields", [("time_s",), ("fs_hz",), ("time_s", "fs_hz")])
def test_ecg_replay_preserves_extractor_clock(clock_fields):
    grid = np.arange(360) / 4
    if "time_s" in clock_fields:
        grid += 0.125
    clock = {"time_s": grid, "fs_hz": 4.0}

    def extract(ecg, fs):
        return {"wave": np.sin(grid), **{key: clock[key] for key in clock_fields}}

    result = replay_sensor_array(np.zeros(44997), 500, source="ecg", ecg_extractor=extract, n_draws=5)
    assert result["fs"] == 4.0
    np.testing.assert_array_equal(result["time_s"], grid)


def test_bold_only_includes_volume_clock():
    result = simulate(Physiology(), Protocol(duration_s=40, fs=50),
                      Hardware(sensors=("bold",), mri_tr_s=0.8), seed=1)
    np.testing.assert_allclose(result["mri_vol_time_s"], np.arange(50) * 0.8)
    assert result["bold_co2_pct"].shape == result["bold_rv_rrf"].shape == (50,)


def test_loaded_lung_feedback_uses_reported_arterial_co2():
    from dataclasses import replace

    phys = Physiology(peak_pmus_cmh2o=7, resistance_cmh2o_s_l=24, exp_resistance_ratio=2.5,
                      ventilation_heterogeneity=0.4, volume_resistance_slope=0.3,
                      rate_sd_bpm=0, vt_cv=0, chemo_gain=0.045, chemo_tau_s=0, chemo_delay_s=3.33)
    pr = Protocol(duration_s=180, fs=30, inspired_co2_blocks_s=((65.6, 3.2, 20),),
                  hold_intervals_s=((0, 8), (34, 9)), hold_phase="peak",
                  obstructive_intervals_s=((85, 8.3),), swallow_times_s=(103.1,))
    hw = Hardware(sensors=(), ecg_fs=40)
    closed = simulate(phys, pr, hw)
    fixed = simulate(replace(phys, chemo_gain=0), pr, hw)
    # A delayed sample of the *reported* arterial trajectory must explain the
    # pressure on every recovered breath, even when closure interrupts inspiration.
    breaths = closed["truth"].merge(fixed["truth"], on="drive_start_s", suffixes=("", "_fixed"))
    assert len(breaths) >= 30
    sensed = np.interp(breaths.drive_start_s - phys.chemo_delay_s, closed["time_s"],
                       closed["state"].paco2_mmhg)
    expected = breaths.peak_pmus_cmh2o_fixed * np.exp(np.clip(phys.chemo_gain * (sensed - 38), -0.65, 1))
    np.testing.assert_allclose(breaths.peak_pmus_cmh2o, expected, atol=1e-10, rtol=1e-10)
    last = breaths.tail(10)
    assert last.end_exp_volume_l.mean() > 0.25
    assert last.vt_l.mean() > 1.3 * last.vt_l_fixed.mean()
    assert closed["state"].paco2_mmhg[-600:].mean() < fixed["state"].paco2_mmhg[-600:].mean() - 2


def test_probe_averages_measurement_noise_before_rounding():
    from dataclasses import replace

    from phrenic.cardiopulm import spo2_from_state

    state = simulate(protocol=Protocol(duration_s=180, fs=30), hardware=Hardware(sensors=()))["state"]
    # A half-integer baseline isolates fast toggling at the display threshold.
    hw = Hardware(spo2_baseline_pct=97.5, noise_level=0.03)
    state = replace(state, flow=np.full_like(state.flow, (0.50 - 0.15) * 14 / 60),
                    physiology=replace(state.physiology, dead_space_l=0))
    out = spo2_from_state(state, hw, np.random.default_rng(17))
    white = np.round(out["spo2_true_pct"] + np.random.default_rng(17).normal(0, 0.6, 180))
    changes = np.flatnonzero(np.diff(out["spo2_pct"]))
    assert 2 < changes.size < 0.55 * np.count_nonzero(np.diff(white))
    assert np.mean(np.diff(changes)) > 4


def test_broadband_autonomic_clock_spreads_hrv_power():
    from scipy.signal import welch

    from phrenic.sensors import _cardiac_beats

    t = np.arange(0, 600, 0.05)
    volume = 0.25 * (1 - np.cos(2 * np.pi * 0.24 * t))
    for seed in (4, 19, 53):
        beats, _, _ = _cardiac_beats(t, volume, t, 0.5, 68, 3, mayer_amp_bpm=2.5,
                                     rng=np.random.default_rng(seed))
        clock = np.arange(5, 595, 0.25)
        hr = np.interp(clock, beats[1:], 60 / np.diff(beats))
        f, power = welch(hr, fs=4, nperseg=1024)
        vlf = power[(f > 0) & (f < 0.04)]
        lf = power[(f >= 0.04) & (f <= 0.15)]
        assert 0.04 < vlf.sum() / power.sum() < 0.20
        assert lf.max() < 0.16 * lf.sum()


def test_stochastic_hardware_draws_reproduce_and_cover_nuisances():
    sensors = ("rip", "ac_belt", "mri_b0", "impedance")
    rng = np.random.default_rng(8)
    draws = [Hardware.sample_stochastic(rng, sensors, duration_s=12) for _ in range(64)]
    assert draws[0] == Hardware.sample_stochastic(np.random.default_rng(8), sensors, duration_s=12)
    assert {hw.polarity_flip for hw in draws} == {False, True}
    assert max(hw.noise_level for hw in draws) > 20 * min(hw.noise_level for hw in draws)
    for name in ("loose_intervals_s", "belt_clip_quantile", "dual_rail_clip_quantile", "ectopic_rate_per_min"):
        assert {bool(getattr(hw, name)) for hw in draws} == {False, True}
    for hw in draws:
        assert hw.sensors == sensors
        assert hw.pink_noise_scale > 0 and hw.postural_drift_scale > 0 and hw.mri_head_drift_mm > 0
        assert all(start >= 0 and start + length <= 12 for start, length in hw.loose_intervals_s)
    off = Hardware.sample_stochastic(rng, ("ecg",))
    assert not off.loose_intervals_s and off.dual_rail_clip_quantile is None and off.mri_head_drift_mm == 0


def test_stochastic_clipping_incidence_rail_range_and_pressure_spread():
    rng = np.random.default_rng(24)
    draws = [Hardware.sample_stochastic(rng, ("ac_belt", "impedance", "bp")) for _ in range(4096)]
    for rail in ("belt_clip_quantile", "dual_rail_clip_quantile"):
        levels = [getattr(hw, rail) for hw in draws if getattr(hw, rail) is not None]
        assert 0.12 < len(levels) / len(draws) < 0.16
        assert 0.94 <= min(levels) < max(levels) <= 0.995
    amplitudes = [hw.bp_mayer_mmhg for hw in draws]
    assert 0.25 <= min(amplitudes) < 0.3
    assert 1.0 < max(amplitudes) <= 1.1
    assert Hardware.sample_stochastic(rng, ("ecg",)).bp_mayer_mmhg == Hardware().bp_mayer_mmhg


def test_broadband_sensor_rendering_clipping_and_mri_clocks():
    from dataclasses import replace

    hw = Hardware(sensors=("rip", "ac_belt", "thermistor", "impedance", "mri_b0"), noise_level=0)
    state = simulate(protocol=Protocol(duration_s=180, fs=30), hardware=hw)["state"]

    def render(hardware):
        return render_sensors(state, hardware, np.random.default_rng(37))

    clean = render(hw)
    drifted = render(replace(hw, postural_drift_scale=0.3))
    pink = render(replace(hw, pink_noise_scale=0.15))
    flipped = render(replace(hw, polarity_flip=True))
    for name in ("rip_abdomen_volume", "rip_chest_volume", "ac_belt", "thermistor",
                 "thoracic_impedance", "mri_subtr_pe_mm"):
        np.testing.assert_array_equal(flipped[name], -clean[name])
        fs = hw.mri_shots_per_tr / hw.mri_tr_s if name.startswith("mri") else state.fs
        f, d = periodogram(drifted[name] - clean[name], fs)
        assert d[(f > 0) & (f < 0.08)].sum() > 0.85 * d.sum()
        f, p = periodogram(pink[name] - clean[name], fs)
        assert p[(f > 0.04) & (f < 0.5)].mean() > 2 * p[f > 2].mean()
    degraded = render(replace(hw, mri_head_drift_mm=0.12, loose_intervals_s=((20, 4),),
                              dual_rail_clip_quantile=0.90))
    z = degraded["thoracic_impedance"]
    np.testing.assert_allclose([z.min(), z.max()], np.quantile(clean["thoracic_impedance"], [0.1, 0.9]))
    assert (z == z.min()).mean() >= 0.1 and (z == z.max()).mean() >= 0.1
    np.testing.assert_array_equal(degraded["mri_vol_pe_mm"], degraded["mri_subtr_pe_mm"][::hw.mri_shots_per_tr])
    assert np.std(degraded["mri_vol_pe_mm"] - clean["mri_vol_pe_mm"]) > 0.02
    assert np.ptp(degraded["rip_abdomen_volume"][600:720]) == np.ptp(degraded["ac_belt"][600:720]) == 0
    np.testing.assert_array_equal(degraded["lung_volume_l"], clean["lung_volume_l"])
    np.testing.assert_allclose(degraded["rip_volume"], degraded["rip_abdomen_volume"] + degraded["rip_chest_volume"])


def test_to_arviz_optional_export_and_missing_dependency(monkeypatch):
    import builtins
    import sys
    import types

    from phrenic import SimulationPosterior, to_arviz

    rng = np.random.default_rng(11)
    n = 60
    rate = rng.uniform(10.0, 20.0, n)
    vt = rng.uniform(0.35, 0.70, n)
    feats = pd.DataFrame({"pace": rate + rng.normal(0, 0.4, n)})
    targs = pd.DataFrame({"rate_bpm": rate, "vt_l": vt})
    post = SimulationPosterior(n_neighbors=20).fit(feats, targs)

    # Clear ImportError when arviz is unavailable.
    real_import = builtins.__import__
    monkeypatch.delitem(sys.modules, "arviz", raising=False)

    def _block_arviz(name, *args, **kwargs):
        if name == "arviz":
            raise ImportError("No module named 'arviz'")
        return real_import(name, *args, **kwargs)

    monkeypatch.setattr(builtins, "__import__", _block_arviz)
    with pytest.raises(ImportError, match="Install arviz"):
        to_arviz({"rate_bpm": rate})
    monkeypatch.setattr(builtins, "__import__", real_import)

    # Lightweight stub verifying exact ArviZ from_dict payload & single-chain shape.
    captured = {}
    fake_az = types.ModuleType("arviz")

    def _from_dict(**kwargs):
        captured.update(kwargs)
        return types.SimpleNamespace(posterior=types.SimpleNamespace(attrs={}))

    fake_az.from_dict = _from_dict
    monkeypatch.setitem(sys.modules, "arviz", fake_az)
    idata = post.to_arviz({"pace": 15.0}, n_draws=64, include_prior=True, seed=3)
    assert captured["posterior"]["rate_bpm"].shape == (1, 64)
    assert captured["prior"]["vt_l"].shape == (1, 64)
    assert float(captured["observed_data"]["pace"]) == pytest.approx(15.0)
    assert idata.posterior.attrs["inference_library"] == "phrenic"
    assert idata.posterior.attrs["sampling_type"] == "iid_sbi_draws"

    # Also verify ArviZ 1.x signature: from_dict(data, *, coords=None, dims=None).
    captured_v1 = {}

    def _from_dict_v1(data, *, coords=None, dims=None):
        captured_v1["data"] = data
        return types.SimpleNamespace(posterior=types.SimpleNamespace(attrs={}))

    fake_az.from_dict = _from_dict_v1
    idata_v1 = post.to_arviz({"pace": 15.0}, n_draws=32, include_prior=True, seed=3)
    assert captured_v1["data"]["posterior"]["rate_bpm"].shape == (1, 32)
    assert idata_v1.posterior.attrs["sampling_type"] == "iid_sbi_draws"
