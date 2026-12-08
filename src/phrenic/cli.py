"""Command-line interface for phrenic (simulate, presets, replay, detect)."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from . import __version__
from .api import simulate_respiration
from .detect import annotate_respiration
from .fusion import FusionResult, fuse_rip_straps
from .hypotheses import refine_with_forward_model
from .landmarks import SENSORS as _DETECT_SENSORS
from .plot import save_simulation_figure
from .presets import MECHANICS_PRESETS
from .registry import sensor_metadata
from .replay import _SOURCES as _REPLAY_SOURCES
from .replay import replay_sensor_array

_SENSOR_UNITS = {
    "bp": {"bp_time_s": "s", "bp_mmhg": "mmHg", "bp_sbp_mmhg": "mmHg",
           "bp_dbp_mmhg": "mmHg", "bp_map_mmhg": "mmHg"},
    "spo2": {"spo2_time_s": "s", "spo2_pct": "%", "spo2_true_pct": "%", "pao2_mmhg": "mmHg"},
    "imu": {"imu_time_s": "s", "imu_acc_ap_m_s2": "m/s²", "imu_acc_si_m_s2": "m/s²",
            "imu_gyro_pitch_deg_s": "deg/s"},
    "eda": {"eda_time_s": "s", "eda_us": "µS", "eda_tonic_us": "µS", "eda_phasic_us": "µS"},
    "resp_emg": {"emg_time_s": "s", "resp_emg_uv": "µV", "resp_emg_env_uv": "µV"},
    "eeg": {"eeg_time_s": "s", "eeg_uv": "µV", "eog_uv": "µV", "ieeg_uv": "µV",
            "eeg_alpha_hz_inst": "Hz"},
}


def _interval(value: str) -> tuple[float, float]:
    try:
        start, duration = value.split(":")
        return float(start), float(duration)
    except ValueError:
        raise argparse.ArgumentTypeError("expected START:DURATION in seconds") from None


def _sigh_times(value: str) -> tuple[float, ...]:
    try:
        return tuple(float(token) for token in value.split(","))
    except ValueError:
        raise argparse.ArgumentTypeError("expected comma-separated sigh times in seconds") from None


def _build_simulate_parser(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("--out", type=Path, required=True, help="Directory for the simulated recordings")
    parser.add_argument("--model", choices=("analytic", "mechanics"), default=None,
                        help="Waveform engine: analytic lobes (default) or nonlinear RC + Konno-Mead mechanics")
    parser.add_argument("--preset", choices=tuple(MECHANICS_PRESETS), default=None,
                        help="Named physiology, lung-mechanics, or sleep preset (implies --model mechanics)")
    parser.add_argument("--resistance", dest="resistance_cmh2o_s_l", type=float, default=None,
                        help="Inspiratory linear airway resistance R1 in cmH2O*s/L (mechanics model)")
    parser.add_argument("--rohrer-k2", type=float, default=None,
                        help="Quadratic Rohrer resistance R2 in cmH2O*s^2/L^2 (mechanics model)")
    parser.add_argument("--compliance", dest="compliance_l_cmh2o", type=float, default=None,
                        help="Respiratory system compliance C in L/cmH2O (mechanics model)")
    parser.add_argument("--exp-resistance-ratio", type=float, default=None,
                        help="Expiratory-to-inspiratory resistance ratio R_exp/R_insp (mechanics model)")
    parser.add_argument("--volume-resistance-slope", type=float, default=None,
                        help="Inverse-volume resistance gain near FRC for bronchoconstriction (mechanics model)")
    parser.add_argument("--insp-drive-exp", type=float, default=None,
                        help="Inspiratory drive shape exponent controlling tPTIF/Ti and plateau flatness (mechanics model)")
    parser.add_argument("--braking-tau-s", type=float, default=None,
                        help="Post-inspiratory muscle relaxation time constant in s (mechanics model)")
    parser.add_argument("--ventilation-heterogeneity", type=float, default=None,
                        help="Two-unit parallel lung heterogeneity in [0, 1) for shark-fin capnography (mechanics model)")
    parser.add_argument("--capno-delay-s", type=float, default=2.0,
                        help="Sidestream capnography tubing transport delay in s (0 for mainstream)")
    parser.add_argument("--dead-space-l", type=float, default=0.15,
                        help="Anatomical dead space volume in litres for capnogram washout")
    parser.add_argument("--etco2-mmhg", type=float, default=38.0,
                        help="Baseline end-tidal CO2 plateau level in mmHg")
    parser.add_argument("--oral-leak-frac", type=float, default=0.0,
                        help="Fraction of airflow routed through the mouth [0, 1], attenuating nasal cannula pressure")
    parser.add_argument("--thermistor-tau-s", type=float, default=0.70,
                        help="Sleep-lab nasal/oral thermistor thermal lag in seconds")
    parser.add_argument("--peak-pmus", dest="peak_pmus_cmh2o", type=float, default=None,
                        help="Fixed baseline peak P_mus in cmH2O; overrides vt_l calibration (mechanics model)")
    parser.add_argument("--rc-fraction", type=float, default=None,
                        help="Ribcage share of total chest-wall volume (mechanics model)")
    parser.add_argument("--rc-ab-lag-s", type=float, default=None,
                        help="Ribcage lead relative to abdomen in seconds (mechanics model)")
    parser.add_argument("--ar1-phi", type=float, default=None,
                        help="Breath-to-breath timing AR(1) persistence in [0, 1) (mechanics model)")
    parser.add_argument("--ar1-phi-depth", type=float, default=None,
                        help="Breath-to-breath depth AR(1) persistence in [0, 1) (defaults to preset or --ar1-phi)")
    parser.add_argument("--drift-amp-frac", type=float, default=None,
                        help="Minute-scale slow ventilation drift fraction (mechanics model)")
    parser.add_argument("--post-sigh-pause-s", type=float, default=None,
                        help="Extra post-sigh expiratory pause in seconds (mechanics model)")
    parser.add_argument("--post-sigh-scale", type=float, default=None,
                        help="Drive scale applied to the recovery breath after a sigh (mechanics model)")
    parser.add_argument("--periodic-cycle-s", type=float, default=None,
                        help="Cheyne-Stokes waxing-waning cycle period in seconds (mechanics model)")
    parser.add_argument("--periodic-apnoea-frac", type=float, default=None,
                        help="Central apnoea fraction of each periodic cycle (mechanics model)")
    parser.add_argument("--obstructive", dest="obstructive_intervals_s", type=_interval, action="append",
                        metavar="START:DURATION", help="Obstructive apnoea window in seconds (repeatable, mechanics model)")
    parser.add_argument("--swallow-times", dest="swallow_times_s", type=_sigh_times, default=(),
                        help="Comma-separated swallow times in seconds causing ~0.6 s glottic pauses (mechanics model)")
    parser.add_argument("--duration-s", type=float, default=180., help="Recording length in seconds")
    parser.add_argument("--fs", type=float, default=100., help="Airway and belt sampling frequency in Hz")
    parser.add_argument("--rate-bpm", type=float, default=None, help="Mean breathing rate in breaths/min (default 14 or preset)")
    parser.add_argument("--rate-sd-bpm", type=float, default=None, help="Between-breath rate SD (default 1 or preset)")
    parser.add_argument("--duty-cycle", type=float, default=.40, help="Active inspiratory fraction")
    parser.add_argument("--inh-pause-s", type=float, default=.15, help="End-inspiratory pause in seconds")
    parser.add_argument("--exp-pause-s", type=float, default=.40, help="End-expiratory pause in seconds")
    parser.add_argument("--vt-l", type=float, default=None, help="Mean tidal volume in litres (default 0.50 or preset)")
    parser.add_argument("--vt-cv", type=float, default=None, help="Tidal volume coefficient of variation (default 0.08 or preset)")
    parser.add_argument("--sigh-times", dest="sigh_times_s", type=_sigh_times, default=(),
                        help="Comma-separated times selecting breaths to deepen")
    parser.add_argument("--sigh-scale", type=float, default=2.2, help="Sigh depth multiplier")
    parser.add_argument("--hold", dest="hold_intervals_s", type=_interval, action="append",
                        metavar="START:DURATION", help="Hold window in seconds (repeatable)")
    parser.add_argument("--hold-phase", choices=("trough", "peak"), default="trough")
    parser.add_argument("--ac-highpass-hz", type=float, default=.05, help="AC belt high-pass cutoff")
    parser.add_argument("--belt-clip-quantile", type=float, help="Clip the AC belt at this quantile")
    parser.add_argument("--loose", dest="loose_intervals_s", type=_interval, action="append",
                        metavar="START:DURATION", help="Freeze the AC belt in this window (repeatable)")
    parser.add_argument("--motion", dest="motion_intervals_s", type=_interval, action="append",
                        metavar="START:DURATION", help="Head fidget/movement window hitting MRI, MEG, PPG, and impedance (repeatable)")
    parser.add_argument("--mri-tr-s", type=float, default=1.5, help="Volume repetition time in seconds")
    parser.add_argument("--mri-shots-per-tr", type=int, default=8, help="Shot samples per volume")
    parser.add_argument("--mri-pe-scale", dest="mri_pe_scale_mm_per_l", type=float, default=1.2,
                        help="Phase-encoding displacement in mm per litre")
    parser.add_argument("--mri-polarity", type=int, choices=(-1, 1), default=1)
    parser.add_argument("--ecg-fs", type=float, default=500., help="ECG sampling frequency in Hz")
    parser.add_argument("--heart-rate-bpm", type=float, default=68., help="Baseline heart rate in beats/min")
    parser.add_argument("--ectopic-rate-per-min", type=float, default=0.0,
                        help="Premature beat rate per minute of eligible rhythm (default 0)")
    parser.add_argument("--rsa-amp-bpm", type=float, default=None, help="Breath-linked heart rate amplitude (default 3 mechanics, 6 analytic)")
    parser.add_argument("--mayer-amp-bpm", type=float, default=None,
                        help="Broadband ~0.1 Hz Mayer-wave HR amplitude in bpm (default 0 analytic, 2.5 mechanics)")
    parser.add_argument("--qrs-mod-depth", type=float, default=.20, help="Fractional QRS gain modulation")
    parser.add_argument("--ppg-pwa-scale", type=float, default=None,
                        help="Multiplier on respiratory PPG pulse-wave amplitude modulation (default 1.0 or preset)")
    parser.add_argument("--noise-level", type=float, default=.01, help="Relative sensor noise")
    parser.add_argument("--seed", type=int, default=0, help="Random seed")
    parser.add_argument("--pupil", action="store_true", help="Write pupil diameter and blink mask to pupil.csv")
    parser.add_argument("--fnirs", action="store_true", help="Write two-distance optical signals to fnirs.csv")
    for name in _SENSOR_UNITS:
        parser.add_argument("--" + name.replace("_", "-"), action="store_true",
                            help=f"Write {name} channels to {name}.csv")
    parser.add_argument("--no-plot", action="store_true", help="Skip overview.png")
    parser.set_defaults(hold_intervals_s=[], loose_intervals_s=[], obstructive_intervals_s=[], motion_intervals_s=[])


def _run_simulate(params: dict) -> int:
    out = params.pop("out")
    plot = not params.pop("no_plot")
    sim = simulate_respiration(**params)
    out.mkdir(parents=True, exist_ok=True)
    sim["truth"].to_csv(out / "truth.tsv", sep="\t", index=False)
    for filename, clock, column, values in (
        ("flow", "time_s", "flow_l_s", "flow_l_s"),
        ("nasal_pressure", "time_s", "nasal_pressure", "nasal_pressure"),
        ("mri_subtr", "mri_subtr_time_s", "pe_mm", "mri_subtr_pe_mm"),
        ("mri_vol", "mri_vol_time_s", "pe_mm", "mri_vol_pe_mm"),
    ):
        pd.DataFrame({"time_s": sim[clock], column: sim[values]}).to_csv(out / f"{filename}.csv", index=False)
    channel_units = {
        "time_s": "s", "flow_l_s": "L/s", "nasal_pressure": "arbitrary units",
        "pe_mm": "mm", "ecg": "arbitrary units",
    }
    for name, units in _SENSOR_UNITS.items():
        if params[name]:
            pd.DataFrame({key: sim[key] for key in units}).to_csv(out / f"{name}.csv", index=False)
            channel_units.update(units)
    if "pupil_time_s" in sim:
        pupil_units = {"pupil_time_s": "s", "pupil_diameter_mm": "mm",
                       "pupil_true_mm": "mm", "pupil_blink_mask": "boolean"}
        pd.DataFrame({k: sim[k] for k in pupil_units}).to_csv(out / "pupil.csv", index=False)
        channel_units.update(pupil_units)
    if "fnirs_time_s" in sim:
        optical = {key: value for key, value in sim.items() if key.startswith("fnirs_")}
        pd.DataFrame(optical).to_csv(out / "fnirs.csv", index=False)
        for key in optical:
            if key == "fnirs_time_s":
                channel_units[key] = "s"
            elif key.endswith("_um"):
                channel_units[key] = "µM"
            elif "_od_" in key:
                channel_units[key] = "natural-log OD"
            else:
                channel_units[key] = "relative intensity"
    for desc, sig_key, units in (("rip", "rip_volume", "L"), ("acbelt", "ac_belt", "arbitrary units")):
        channel_units[desc] = units
        stem = f"sub-sim_task-rest_desc-{desc}_physio"
        pd.Series(sim[sig_key]).to_csv(out / (stem + ".tsv.gz"), index=False, header=False)
        meta = {"Columns": ["respiratory"], "StartTime": 0., "SamplingFrequency": sim["fs"],
                "respiratory": {"Units": units}}
        if desc == "acbelt" and sim["belt_upper_rail"] is not None:
            meta["UpperRail"] = sim["belt_upper_rail"]
        (out / (stem + ".json")).write_text(json.dumps(meta, indent=2) + "\n")
    if sim["params"]["model"] == "mechanics":
        channel_units.update({
            "chest": "L", "abdomen": "L", "rip_chest_l": "L", "rip_abdomen_l": "L",
            "pmus_cmh2o": "cmH2O", "alveolar_pressure_cmh2o": "cmH2O",
            "ppg": "arbitrary units", "capnogram_mmhg": "mmHg", "thermistor": "arbitrary units",
            "thoracic_impedance": "ohm", "meg_chpi_ap_mm": "mm", "meg_chpi_pitch_deg": "deg",
            "bold_rv_rrf": "%",
        })
        dual_stem = "sub-sim_task-rest_desc-ripdual_physio"
        pd.DataFrame({
            "chest": sim["rip_chest_volume"],
            "abdomen": sim["rip_abdomen_volume"],
        }).to_csv(out / (dual_stem + ".tsv.gz"), sep="\t", index=False, header=False)
        dual_meta = {
            "Columns": ["chest", "abdomen"],
            "StartTime": 0.0,
            "SamplingFrequency": sim["fs"],
            "chest": {"Units": "L"},
            "abdomen": {"Units": "L"},
        }
        (out / (dual_stem + ".json")).write_text(json.dumps(dual_meta, indent=2) + "\n")
        pd.DataFrame({
            "time_s": sim["time_s"],
            "pmus_cmh2o": sim["pmus_cmh2o"],
            "alveolar_pressure_cmh2o": sim["alveolar_pressure_cmh2o"],
            "rip_chest_l": sim["rip_chest_volume"],
            "rip_abdomen_l": sim["rip_abdomen_volume"],
        }).to_csv(out / "mechanics.csv", index=False)
        pd.DataFrame({"time_s": sim["time_s"], "ppg": sim["ppg"]}).to_csv(out / "ppg.csv", index=False)
        pd.DataFrame({
            "time_s": sim["time_s"],
            "capnogram_mmhg": sim["capnogram_mmhg"],
            "thermistor": sim["thermistor"],
            "thoracic_impedance": sim["thoracic_impedance"],
            "meg_chpi_ap_mm": sim["meg_chpi_ap_mm"],
            "meg_chpi_pitch_deg": sim["meg_chpi_pitch_deg"],
        }).to_csv(out / "sensors_extra.csv", index=False)
        pd.DataFrame({
            "time_s": sim["mri_vol_time_s"],
            "bold_rv_rrf": sim["bold_rv_rrf"],
        }).to_csv(out / "bold_rrf.csv", index=False)
    np.savez_compressed(out / "ecg.npz", ecg=sim["ecg"], fs_ecg=sim["ecg_fs"])
    rendered_sensors = ["airway", "rip", "ac_belt", "ecg", "mri_b0"]
    if sim["params"]["model"] == "mechanics":
        rendered_sensors.extend(["capnogram", "thermistor", "impedance", "ppg", "meg", "bold"])
    if "fnirs_time_s" in sim:
        rendered_sensors.append("fnirs")
    if "pupil_time_s" in sim:
        rendered_sensors.append("pupil")
    for name in _SENSOR_UNITS:
        if params[name]:
            rendered_sensors.append(name)
    meta = {
        **sim["params"],
        "phrenic_version": __version__,
        "units": channel_units,
        "sensors": sensor_metadata(rendered_sensors),
    }
    (out / "metadata.json").write_text(json.dumps(meta, indent=2) + "\n")
    if plot:
        save_simulation_figure(sim, out / "overview.png")
    print(out)
    return 0


def _run_presets(as_json: bool) -> int:
    if as_json:
        print(json.dumps(MECHANICS_PRESETS, indent=2))
        return 0
    print(f"{'preset':28s} {'R1':>5s} {'C':>6s} {'R_exp':>5s} {'het':>5s} {'rc':>5s} {'lag_s':>6s}")
    for name, cfg in MECHANICS_PRESETS.items():
        print(
            f"{name:28s} "
            f"{cfg['resistance_cmh2o_s_l']:5.1f} "
            f"{cfg['compliance_l_cmh2o']:6.3f} "
            f"{cfg['exp_resistance_ratio']:5.2f} "
            f"{cfg['ventilation_heterogeneity']:5.2f} "
            f"{cfg['rc_fraction']:5.2f} "
            f"{cfg['rc_ab_lag_s']:+6.2f}"
        )
    return 0


def _load_replay_column(df: pd.DataFrame, path: Path, column: str | None) -> np.ndarray:
    if column is not None:
        if column not in df.columns:
            raise ValueError(f"Column {column!r} not found in {path}; available: {list(df.columns)}")
        return df[column].to_numpy(dtype=float)
    numeric = [c for c in df.columns if c.lower() not in ("time", "time_s", "t") and pd.api.types.is_numeric_dtype(df[c])]
    if len(numeric) != 1:
        raise ValueError(f"Specify --column for {path}; numeric candidates: {numeric}")
    return df[numeric[0]].to_numpy(dtype=float)


def _load_signal_input(
    path: Path,
    fs_arg: float | None,
    column: str | None,
    *,
    second_column: str | None = None,
    time_column: str | None = None,
    default_npz_key: str | None = "ecg",
) -> tuple[np.ndarray, float, np.ndarray | None, np.ndarray | None, pd.DataFrame | None]:
    if path.suffix.lower() == ".npz":
        data = np.load(path)
        key = column or (default_npz_key if default_npz_key and default_npz_key in data else None)
        if key is None or key not in data:
            raise ValueError(f"Specify --column for NPZ input; keys: {list(data.keys())}")
        sig = np.asarray(data[key], dtype=float)
        fs = float(fs_arg if fs_arg is not None else data.get("fs_ecg", data.get("fs", np.nan)))
        if not np.isfinite(fs) or fs <= 0:
            raise ValueError("Pass --fs when sampling frequency is not stored in the NPZ")
        return sig, fs, None, None, None
    is_tsv = path.name.lower().endswith((".tsv", ".tsv.gz", ".txt"))
    metadata = {}
    names = None
    if path.name.endswith(("_physio.tsv", "_physio.tsv.gz")):
        sidecar = path.with_name(path.name.removesuffix(".gz").removesuffix(".tsv") + ".json")
        metadata = json.loads(sidecar.read_text())
        if not isinstance(metadata, dict):
            raise ValueError(f"Expected a JSON object in {sidecar}")
        names = metadata.get("Columns")
        if not isinstance(names, list) or not names or not all(isinstance(c, str) for c in names):
            raise ValueError(f"Expected column names in {sidecar}")
    rate = fs_arg if fs_arg is not None else metadata.get("SamplingFrequency")
    if not isinstance(rate, (float, int)) or not np.isfinite(rate) or rate <= 0:
        raise ValueError("Provide a positive sampling frequency via --fs or BIDS SamplingFrequency")
    fs = float(rate)
    df = pd.read_csv(path, sep="\t" if is_tsv else ",", header=None if names else "infer")
    if names:
        if len(names) != len(df.columns) or len(set(names)) != len(names):
            raise ValueError(f"BIDS Columns must name each column of {path} exactly once")
        df.columns = names
    sig = _load_replay_column(df, path, column)
    second = _load_replay_column(df, path, second_column) if second_column else None
    time_s = _load_replay_column(df, path, time_column) if time_column else None
    return sig, fs, second, time_s, df


def _json_safe(value):
    if isinstance(value, dict):
        return {str(k): _json_safe(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_json_safe(v) for v in value]
    if isinstance(value, (np.bool_, bool)):
        return bool(value)
    if isinstance(value, (np.floating, float)):
        val = float(value)
        return val if np.isfinite(val) else None
    if isinstance(value, (np.integer, int)):
        return int(value)
    return value


def _run_replay(args: argparse.Namespace) -> int:
    sig, fs, second, _, _ = _load_signal_input(
        args.input, args.fs, args.column, second_column=args.second_column,
    )

    res = replay_sensor_array(
        sig, fs, source=args.source, second_signal=second,
        age=args.age, sex=args.sex, height_cm=args.height_cm, bmi=args.bmi,
        n_draws=args.n_draws, seed=args.seed, bold_tr_s=args.bold_tr_s,
    )
    out = args.out
    out.mkdir(parents=True, exist_ok=True)
    cols = {"time_s": res["time_s"]}
    sensor_units = {
        "flow_l_s": "L/s", "volume_l": "L", "rip_chest_z": "z-score", "rip_abdomen_z": "z-score",
        "capnogram_mmhg": "mmHg", "paco2_mmhg": "mmHg", "mri_b0_mm": "mm",
        "hr_delta_bpm": "beats/min", "ppg_env_pct": "%",
    }
    for name in sensor_units:
        env = res[name]
        cols[f"{name}_median"] = env["median"]
        cols[f"{name}_p05"] = env["p05"]
        cols[f"{name}_p95"] = env["p95"]
    pd.DataFrame(cols).to_csv(out / "replay_sensors.csv", index=False)
    pd.DataFrame({
        "time_s": res["bold_time_s"],
        "bold_co2_pct_median": res["bold_co2_pct"]["median"],
        "bold_co2_pct_p05": res["bold_co2_pct"]["p05"],
        "bold_co2_pct_p95": res["bold_co2_pct"]["p95"],
    }).to_csv(out / "replay_bold.csv", index=False)
    meta = {
        "phrenic_version": __version__,
        "units": {"time_s": "s", **sensor_units, "bold_co2_pct": "%"},
        "source": args.source,
        "fs_out": res["fs"],
        "n_draws": args.n_draws,
        "age": args.age,
        "sex": args.sex,
        "height_cm": args.height_cm,
        "bmi": args.bmi,
        "bold_tr_s": args.bold_tr_s,
    }
    if "morph_rsa_r" in res:
        meta["morph_rsa_r"] = res["morph_rsa_r"]
    (out / "metadata.json").write_text(json.dumps(meta, indent=2) + "\n")
    print(out)
    return 0


def _parse_polarity(raw: str) -> str | int:
    text = raw.strip().lower()
    if text == "auto":
        return "auto"
    if text in ("1", "+1"):
        return 1
    if text == "-1":
        return -1
    raise ValueError(f"Expected --polarity of 'auto', '1', or '-1'; got {raw!r}")


def _run_detect(args: argparse.Namespace) -> int:
    sig, fs, _, time_s, df = _load_signal_input(
        args.input, args.fs, args.column, time_column=args.time_column, default_npz_key=None,
    )
    rip_chest = rip_abdomen = None
    if args.rip_chest or args.rip_abdomen:
        if df is None:
            raise ValueError("--rip-chest and --rip-abdomen require a CSV or TSV input file")
        rip_chest = _load_replay_column(df, args.input, args.rip_chest) if args.rip_chest else None
        rip_abdomen = _load_replay_column(df, args.input, args.rip_abdomen) if args.rip_abdomen else None

    ecg = ecg_fs = None
    if args.ecg is not None:
        ecg, ecg_fs, _, _, _ = _load_signal_input(args.ecg, args.ecg_fs, args.ecg_column, default_npz_key="ecg")
    ppg = ppg_fs = None
    if args.ppg is not None:
        ppg, ppg_fs, _, _, _ = _load_signal_input(args.ppg, args.ppg_fs, args.ppg_column, default_npz_key="ppg")
    spo2 = spo2_fs = None
    if args.spo2 is not None:
        spo2, spo2_fs, _, _, _ = _load_signal_input(args.spo2, args.spo2_fs, args.spo2_column, default_npz_key="spo2")

    run_id = args.run_id or args.input.name.removesuffix(".gz").removesuffix(".tsv").removesuffix(".csv").removesuffix(".npz")
    detector_signal = sig
    if args.sensor == "rip" and rip_chest is not None and rip_abdomen is not None:
        detector_signal = fuse_rip_straps(rip_chest, rip_abdomen, fs, time_s=time_s)
    res = annotate_respiration(
        detector_signal, fs,
        sensor=args.sensor,
        time_s=time_s,
        polarity=_parse_polarity(args.polarity),
        rip_chest=rip_chest,
        rip_abdomen=rip_abdomen,
        spo2=spo2,
        spo2_fs=spo2_fs,
        ecg=ecg,
        ecg_fs=ecg_fs,
        ppg=ppg,
        ppg_fs=ppg_fs,
        compensate_lag=args.compensate_lag,
        run_id=run_id,
        source_channel="rip_fused" if isinstance(detector_signal, FusionResult) else args.column or args.sensor,
    )
    if args.tier2:
        res = refine_with_forward_model(res, sig, fs, time_s=time_s, ac_highpass_hz=args.ac_highpass_hz)

    out = args.out
    out.mkdir(parents=True, exist_ok=True)
    res.breaths.to_csv(out / "breaths.tsv", sep="\t", index=False)
    res.events.to_csv(out / "events.tsv", sep="\t", index=False)
    res.resp_events.to_csv(out / "resp_events.tsv", sep="\t", index=False)
    res.sensor_events.to_csv(out / "sensor_events.tsv", sep="\t", index=False)
    if args.report:
        from .report import save_detection_report

        save_detection_report(
            res,
            out / "qc_report.html",
            signal=detector_signal.signal if isinstance(detector_signal, FusionResult) else sig,
            fs=fs,
            time_s=time_s,
            title=f"Phrenic Detection QC — {run_id}",
        )
    meta = _json_safe({
        "phrenic_version": __version__,
        "run_id": run_id,
        "sensor": args.sensor,
        "sampling_rate_hz": fs,
        "tier2": bool(args.tier2),
        "n_breaths": len(res.breaths),
        "n_events": len(res.events),
        "polarity": {
            "polarity": res.polarity.polarity,
            "status": res.polarity.status,
            "confidence": res.polarity.confidence,
            "evidence": res.polarity.evidence,
        },
        "scores": res.scores,
        "summary": res.summary,
    })
    (out / "metadata.json").write_text(json.dumps(meta, indent=2) + "\n")
    print(out)
    return 0


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="phrenic",
        description="Mechanistic lung, chest-wall, and multi-sensor modelling of human breathing.",
    )
    parser.add_argument("--version", action="version", version=f"phrenic {__version__}")
    sub = parser.add_subparsers(dest="command", required=True)

    p_sim = sub.add_parser(
        "simulate",
        help="Generate coupled respiratory sensor recordings with known breath timing",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    _build_simulate_parser(p_sim)

    p_pre = sub.add_parser("presets", help="List named lung-mechanics and sleep presets")
    p_pre.add_argument("--json", action="store_true", help="Print preset parameters as JSON")

    p_rep = sub.add_parser(
        "replay",
        help="Project one or two recorded sensors across unobserved sensors with 90%% envelopes",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p_rep.add_argument("input", type=Path, help="Input CSV, TSV, or NPZ recording")
    p_rep.add_argument("--out", type=Path, required=True, help="Output directory")
    p_rep.add_argument("--source", choices=_REPLAY_SOURCES, default="airflow", help="Recorded sensor type")
    p_rep.add_argument("--fs", type=float, default=None, help="Sampling frequency in Hz (auto for BIDS physio and NPZ with stored rate)")
    p_rep.add_argument("--column", type=str, default=None, help="Signal column or NPZ key")
    p_rep.add_argument("--second-column", type=str, default=None, help="Abdomen strap column for --source dual_rip")
    p_rep.add_argument("--age", type=float, default=None, help="Age in years (6-100) for lifespan priors")
    p_rep.add_argument("--sex", type=str, default=None, help="Sex (female/male/F/M) for demographic priors")
    p_rep.add_argument("--height-cm", type=float, default=None, help="Height in cm for volume and dead-space priors")
    p_rep.add_argument("--bmi", type=float, default=None, help="BMI in kg/m^2")
    p_rep.add_argument("--n-draws", type=int, default=50, help="Monte Carlo draws for 5th-95th percentile bands")
    p_rep.add_argument("--bold-tr-s", type=float, default=1.5, help="BOLD output sampling TR in seconds")
    p_rep.add_argument("--seed", type=int, default=0, help="Random seed")

    p_det = sub.add_parser(
        "detect",
        help="Extract breath landmarks, infer belt polarity, and annotate respiratory and sensor events",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p_det.add_argument("input", type=Path, help="Input CSV, TSV, BIDS _physio.tsv(.gz), or NPZ recording")
    p_det.add_argument("--out", type=Path, required=True, help="Output directory for breaths.tsv, events.tsv, and HARP tables")
    p_det.add_argument("--sensor", choices=tuple(sorted(_DETECT_SENSORS)), default="belt", help="Recorded respiratory sensor type")
    p_det.add_argument("--fs", type=float, default=None, help="Sampling frequency in Hz (auto for BIDS physio and NPZ with stored rate)")
    p_det.add_argument("--column", type=str, default=None, help="Signal column or NPZ key")
    p_det.add_argument("--time-column", type=str, default=None, help="Optional explicit time column (seconds) in CSV/TSV input")
    p_det.add_argument("--polarity", type=str, default="auto", help="Orientation: 'auto' (RSA/waveform), '1', or '-1'")
    p_det.add_argument("--ecg", type=Path, default=None, help="Optional companion ECG file (CSV/TSV/BIDS/NPZ) for RSA polarity inference")
    p_det.add_argument("--ecg-fs", type=float, default=None, help="ECG sampling frequency in Hz (auto for BIDS/NPZ)")
    p_det.add_argument("--ecg-column", type=str, default=None, help="ECG column or NPZ key")
    p_det.add_argument("--ppg", type=Path, default=None, help="Optional companion PPG file (CSV/TSV/BIDS/NPZ) for RSA polarity inference")
    p_det.add_argument("--ppg-fs", type=float, default=None, help="PPG sampling frequency in Hz (auto for BIDS/NPZ)")
    p_det.add_argument("--ppg-column", type=str, default=None, help="PPG column or NPZ key")
    p_det.add_argument("--spo2", type=Path, default=None, help="Optional companion SpO2 file (CSV/TSV/BIDS/NPZ) for desaturation checks")
    p_det.add_argument("--spo2-fs", type=float, default=None, help="SpO2 sampling frequency in Hz")
    p_det.add_argument("--spo2-column", type=str, default=None, help="SpO2 column or NPZ key")
    p_det.add_argument("--rip-chest", type=str, default=None, help="Optional chest-band column name in tabular input")
    p_det.add_argument("--rip-abdomen", type=str, default=None, help="Optional abdomen-band column name in tabular input")
    p_det.add_argument("--compensate-lag", action="store_true", help="Shift thermistor or capnogram landmarks back for sensor lag")
    p_det.add_argument("--tier2", action="store_true", help="Run opt-in Tier 2 forward-model hypothesis refinement (AC belts only)")
    p_det.add_argument("--ac-highpass-hz", type=float, default=0.05, help="Assumed AC-belt high-pass cutoff in Hz for --tier2")
    p_det.add_argument("--run-id", type=str, default=None, help="Run identifier written into resp_events.tsv and sensor_events.tsv")
    p_det.add_argument("--report", action="store_true", help="Write a self-contained routine HTML QC report (qc_report.html) to --out")

    args = parser.parse_args(argv)
    if args.command == "simulate":
        params = vars(args)
        params.pop("command")
        return _run_simulate(params)
    if args.command == "presets":
        return _run_presets(args.json)
    if args.command == "detect":
        try:
            return _run_detect(args)
        except (ValueError, OSError) as exc:
            p_det.error(str(exc))
    try:
        return _run_replay(args)
    except (ValueError, OSError) as exc:
        p_rep.error(str(exc))


if __name__ == "__main__":
    sys.exit(main())
