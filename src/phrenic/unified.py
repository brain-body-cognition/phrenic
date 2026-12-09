"""Unified multi-channel respiratory detection entry point with provenance and timing intervals."""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import pandas as pd

from .cardiac_resp import CardiacRespResult, extract_cardiac_respiration
from .detect import (
    EVENT_COLUMNS,
    AnnotationResult,
    annotate_respiration,
    to_harp_event_tables,
)
from .fusion import FusionResult, fuse_rip_straps
from .hypotheses import (
    _InsufficientData,
    refine_with_forward_model,
    score_clipped_breath,
)
from .landmarks import (
    LandmarkResult,
    PolarityEstimate,
    _faults,
    _rsa_ac_phase_warning,
    _segments,
    extract_landmarks,
)
from .qc import WindowInspection, inspect_window, run_detection_qc
from .spectral_qc import SpectralQC, compute_spectral_qc

_DIRECT_PRIORITY = (
    "airflow",
    "nasal_pressure",
    "capnogram",
    "rip",
    "belt",
    "ac_belt",
    "impedance",
    "thermistor",
    "mri_b0",
)

_CHANNEL_ALIASES = {
    "flow": "airflow",
    "airway": "airflow",
    "co2": "capnogram",
    "etco2": "capnogram",
    "chest": "rip_chest",
    "thorax": "rip_chest",
    "thoracic": "rip_chest",
    "abdomen": "rip_abdomen",
    "abd": "rip_abdomen",
    "resp": "belt",
    "respiration": "belt",
    "pleth": "ppg",
    "pulse": "ppg",
    "b0": "mri_b0",
}


@dataclass
class DetectionResult:
    """Unified multi-channel detection output with provenance, QC, warnings, and timing intervals."""

    primary_channel: str
    primary_sensor: str
    channels_supplied: tuple[str, ...]
    secondary_channels: tuple[str, ...]
    annotation: AnnotationResult
    landmarks: LandmarkResult
    breaths: pd.DataFrame
    events: pd.DataFrame
    resp_events: pd.DataFrame
    sensor_events: pd.DataFrame
    scores: dict[str, float | None]
    traces: dict[str, np.ndarray]
    polarity: PolarityEstimate
    summary: dict
    channel_qc: dict[str, dict]
    warnings: tuple[str, ...]
    abstentions: tuple[str, ...]
    advisories: tuple[str, ...] = ()
    qc_summary: dict = field(default_factory=dict)
    fusion: FusionResult | None = None
    cardiac_resp: CardiacRespResult | None = None
    spectral_qc: SpectralQC | None = None
    primary_signal: np.ndarray = field(default_factory=lambda: np.array([], float), repr=False)
    primary_time_s: np.ndarray = field(default_factory=lambda: np.array([], float), repr=False)
    primary_fs: float = 0.0

    def save_report(
        self,
        output_path: str | Path,
        *,
        title: str | None = None,
        windows: list[tuple[float, float]] | None = None,
    ) -> Path:
        """Render a self-contained routine HTML QC report for this detection run."""
        from .report import save_detection_report

        return save_detection_report(self, output_path, title=title, windows=windows)

    def inspect_window(
        self,
        start_s: float,
        end_s: float,
        *,
        output_path: str | Path | None = None,
        show_states: bool = True,
        show_spectral: bool = True,
        title: str | None = None,
    ) -> WindowInspection:
        """Compute summary statistics and render a focused QC plot for [start_s, end_s]."""
        return inspect_window(
            self,
            start_s,
            end_s,
            output_path=output_path,
            show_states=show_states,
            show_spectral=show_spectral,
            title=title,
        )

    def plot_spectral(
        self,
        output_path: str | Path | None = None,
        *,
        primary_label: str | None = None,
        dpi: int = 150,
    ):
        """Render aligned breathing trace, spectrogram, continuous SQI, and log-frequency PSD (+ coherence)."""
        from .spectral_qc import render_spectral_figure

        if self.spectral_qc is None:
            raise ValueError("No spectral QC available for this recording (too short or sampling rate <= 1.5 Hz)")
        pol_sign = self.polarity.polarity if self.polarity.polarity in (-1, 1) else 1
        plot_sig = self.primary_signal * pol_sign if len(self.primary_signal) else None
        fig = render_spectral_figure(
            self.spectral_qc,
            self.breaths,
            signal_trace=plot_sig,
            time_s=self.primary_time_s if plot_sig is not None else None,
            clip_mask=self.landmarks.clip_mask if plot_sig is not None else None,
            loose_mask=self.landmarks.loose_mask if plot_sig is not None else None,
            primary_label=primary_label or self.primary_channel,
        )
        if output_path is not None:
            out = Path(output_path)
            out.parent.mkdir(parents=True, exist_ok=True)
            fig.savefig(out, dpi=dpi, facecolor=fig.get_facecolor())
        return fig


def _unpack_channel(name: str, spec) -> tuple[np.ndarray, float, np.ndarray]:
    if not isinstance(spec, (tuple, list)) or len(spec) not in (2, 3):
        raise ValueError(f"Channel {name!r} must be (signal, fs) or (signal, fs, time_s)")
    sig = np.asarray(spec[0], dtype=float)
    fs = float(spec[1])
    if sig.ndim != 1 or not sig.size or not np.isfinite(fs) or fs <= 0:
        raise ValueError(f"Channel {name!r} requires a nonempty 1D array and positive fs")
    if len(spec) == 3 and spec[2] is not None:
        t = np.asarray(spec[2], dtype=float)
        if t.shape != sig.shape or not np.isfinite(t).all() or (np.diff(t) <= 0).any():
            raise ValueError(f"Channel {name!r} has invalid time_s timestamps")
    else:
        t = np.arange(len(sig), dtype=float) / fs
    return sig, fs, t


def _channel_qc_summary(sig: np.ndarray, fs: float, t: np.ndarray, sensor: str) -> dict:
    finite_frac = float(np.isfinite(sig).mean())
    if finite_frac == 0.0:
        return {
            "sensor": sensor,
            "fs_hz": fs,
            "duration_s": float(t[-1] - t[0]) if len(t) > 1 else 0.0,
            "finite_fraction": 0.0,
            "clip_fraction": 0.0,
            "loose_fraction": 1.0,
            "usable_fraction": 0.0,
            "usable": False,
        }
    if sensor in set(_DIRECT_PRIORITY):
        rail, loose = _faults(sig, t, fs, sensor, None, None)
        clip_frac = float(rail.mean())
        loose_frac = float(loose.mean())
    else:
        clip_frac = 0.0
        loose_frac = float((~np.isfinite(sig)).mean())
        if np.nanstd(sig) < 1e-12:
            loose_frac = 1.0
    usable_frac = max(0.0, 1.0 - loose_frac)
    return {
        "sensor": sensor,
        "fs_hz": fs,
        "duration_s": float(t[-1] - t[0]) if len(t) > 1 else 0.0,
        "finite_fraction": finite_frac,
        "clip_fraction": clip_frac,
        "loose_fraction": loose_frac,
        "usable_fraction": usable_frac,
        "usable": bool(usable_frac >= 0.05 and np.nanstd(sig) > 1e-12),
    }


def _resample_to_grid(sig: np.ndarray, t_src: np.ndarray, t_dst: np.ndarray, fs: float) -> np.ndarray:
    if t_src.shape == t_dst.shape and np.array_equal(t_src, t_dst):
        return sig
    aligned = np.full(t_dst.shape, np.nan)
    for a, b in _segments(t_src, np.isfinite(sig), fs):
        i, j = np.searchsorted(t_dst, t_src[a]), np.searchsorted(t_dst, t_src[b - 1], side="right")
        aligned[i:j] = np.interp(t_dst[i:j], t_src[a:b], sig[a:b])
    return aligned


def _fold_cross_sensor_hdi(
    breaths: pd.DataFrame,
    t_bounds: tuple[float, float],
    sec_starts: np.ndarray,
    sec_peaks: np.ndarray,
    scale: float,
) -> pd.DataFrame:
    """Fold secondary-sensor timing disagreement into per-breath heuristic timing intervals."""
    if breaths.empty:
        return breaths
    b = breaths.copy()
    sec_starts = np.sort(sec_starts[np.isfinite(sec_starts)])
    sec_peaks = np.sort(sec_peaks[np.isfinite(sec_peaks)])
    for col, ref in (("start_s", sec_starts), ("insp_end_s", sec_peaks)):
        if not len(ref):
            continue
        vals = b[col].to_numpy(float)
        los = b[f"{col}_hdi_lo"].to_numpy(float, copy=True)
        his = b[f"{col}_hdi_hi"].to_numpy(float, copy=True)
        durs = b["duration_s"].to_numpy(float)
        for idx, (t_m, lo_m, hi_m, dur) in enumerate(zip(vals, los, his, durs)):
            if not (np.isfinite(t_m) and np.isfinite(lo_m) and np.isfinite(hi_m)):
                continue
            pos = int(np.searchsorted(ref, t_m))
            cands = [abs(float(ref[k]) - t_m) for k in (pos - 1, pos) if 0 <= k < len(ref)]
            if not cands:
                continue
            diff = min(cands)
            if diff <= 1.0:
                extra = scale * 0.80 * diff
                lo_hw = min(max(t_m - lo_m, 0.0), 0.45 * dur)
                hi_hw = min(max(hi_m - t_m, 0.0), 0.45 * dur)
                new_lo_hw = min(float(np.hypot(lo_hw, extra)), 0.45 * dur)
                new_hi_hw = min(float(np.hypot(hi_hw, extra)), 0.45 * dur)
                los[idx] = max(t_bounds[0], t_m - new_lo_hw)
                his[idx] = min(t_bounds[1], t_m + new_hi_hw)
        b[f"{col}_hdi_lo"] = los
        b[f"{col}_hdi_hi"] = his
    return b


def _fold_dual_strap_hdi(
    breaths: pd.DataFrame,
    t_bounds: tuple[float, float],
    ch_starts: np.ndarray,
    ch_peaks: np.ndarray,
    ab_starts: np.ndarray,
    ab_peaks: np.ndarray,
    lag_s: float,
    scale: float,
) -> pd.DataFrame:
    """Fold a single phase-lag-adjusted inter-strap residual disagreement into timing intervals."""
    if breaths.empty:
        return breaths
    b = breaths.copy()
    ch_starts = np.sort(ch_starts[np.isfinite(ch_starts)])
    ch_peaks = np.sort(ch_peaks[np.isfinite(ch_peaks)])
    ab_starts = np.sort(ab_starts[np.isfinite(ab_starts)])
    ab_peaks = np.sort(ab_peaks[np.isfinite(ab_peaks)])
    for col, ref_c, ref_a in (("start_s", ch_starts, ab_starts), ("insp_end_s", ch_peaks, ab_peaks)):
        if not len(ref_c) or not len(ref_a):
            continue
        vals = b[col].to_numpy(float)
        los = b[f"{col}_hdi_lo"].to_numpy(float, copy=True)
        his = b[f"{col}_hdi_hi"].to_numpy(float, copy=True)
        durs = b["duration_s"].to_numpy(float)
        for idx, (t_m, lo_m, hi_m, dur) in enumerate(zip(vals, los, his, durs)):
            if not (np.isfinite(t_m) and np.isfinite(lo_m) and np.isfinite(hi_m)):
                continue
            pc = int(np.searchsorted(ref_c, t_m))
            pa = int(np.searchsorted(ref_a, t_m))
            cc = [float(ref_c[k]) for k in (pc - 1, pc) if 0 <= k < len(ref_c)]
            ca = [float(ref_a[k]) for k in (pa - 1, pa) if 0 <= k < len(ref_a)]
            if not cc or not ca:
                continue
            t_ch = min(cc, key=lambda v: abs(v - t_m))
            t_ab = min(ca, key=lambda v: abs(v - t_m))
            if abs(t_ch - t_m) > 1.0 or abs(t_ab - t_m) > 1.0:
                continue
            resid = 0.5 * abs((t_ch - t_ab) + lag_s)
            if resid <= 1.0:
                extra = scale * 0.80 * resid
                lo_hw = min(max(t_m - lo_m, 0.0), 0.45 * dur)
                hi_hw = min(max(hi_m - t_m, 0.0), 0.45 * dur)
                new_lo_hw = min(float(np.hypot(lo_hw, extra)), 0.45 * dur)
                new_hi_hw = min(float(np.hypot(hi_hw, extra)), 0.45 * dur)
                los[idx] = max(t_bounds[0], t_m - new_lo_hw)
                his[idx] = min(t_bounds[1], t_m + new_hi_hw)
        b[f"{col}_hdi_lo"] = los
        b[f"{col}_hdi_hi"] = his
    return b


def detect_respiration(
    channels: Mapping[str, tuple[np.ndarray, float] | tuple[np.ndarray, float, np.ndarray]],
    *,
    polarity: str | int = "auto",
    compensate_lag: bool = False,
    tier2: bool = False,
    ac_highpass_hz: float = 0.05,
    allow_cardiac_derived: bool = False,
    age: float | None = None,
    sex: str | None = None,
    height_cm: float | None = None,
    bmi: float | None = None,
    run_id: str = "run",
) -> DetectionResult:
    """Unified multi-channel respiratory landmark, event, timing interval, and QC detector.

    Accepts a mapping of channel name -> (signal, fs) or (signal, fs, time_s).
    Recognised channels include airflow, nasal_pressure, capnogram,
    rip_chest + rip_abdomen (or single rip), belt, ac_belt, impedance,
    thermistor, mri_b0, ecg, ppg, spo2, and motion.
    """
    if not channels:
        raise ValueError("Expected at least one physiological channel")

    parsed: dict[str, tuple[np.ndarray, float, np.ndarray]] = {}
    raw_names: list[str] = []
    for raw_key, spec in channels.items():
        key = _CHANNEL_ALIASES.get(raw_key.strip().lower(), raw_key.strip().lower())
        if key in parsed:
            raise ValueError(f"Duplicate channel mapped to {key!r}")
        parsed[key] = _unpack_channel(raw_key, spec)
        raw_names.append(raw_key)

    channel_qc: dict[str, dict] = {}
    warnings: list[str] = []
    abstentions: list[str] = []
    for key, (sig, fs, t) in parsed.items():
        sensor_kind = "rip" if key in {"rip_chest", "rip_abdomen"} else key
        channel_qc[key] = _channel_qc_summary(sig, fs, t, sensor_kind)
        if not channel_qc[key]["usable"]:
            warnings.append(f"Channel {key!r} unusable (flat or missing) — skipped.")

    fusion: FusionResult | None = None
    rip_chest_arr = rip_abd_arr = None
    has_dual_rip = (
        "rip_chest" in parsed
        and "rip_abdomen" in parsed
        and (channel_qc["rip_chest"]["usable"] or channel_qc["rip_abdomen"]["usable"])
    )
    if has_dual_rip:
        c_sig, c_fs, c_t = parsed["rip_chest"]
        a_sig, a_fs, a_t = parsed["rip_abdomen"]
        if len(a_sig) != len(c_sig) or not np.allclose(a_t, c_t, rtol=0.0, atol=1e-6):
            a_sig = _resample_to_grid(a_sig, a_t, c_t, a_fs)
        fusion = fuse_rip_straps(c_sig, a_sig, c_fs, time_s=c_t)
        if fusion.opposed_straps:
            warnings.append(
                f"Opposed RIP straps (r={fusion.strap_correlation:+.2f}); "
                f"using {fusion.used_channels[0]} for timing. Cause unresolved."
            )
        elif len(fusion.used_channels) == 1:
            dropped = "abdomen" if fusion.used_channels[0] == "chest" else "chest"
            warnings.append(f"RIP {dropped} strap unusable — using single {fusion.used_channels[0]} strap.")
        if len(fusion.used_channels) == 2 and fusion.raw_straps is not None:
            rip_chest_arr, rip_abd_arr = fusion.raw_straps

    primary_key: str | None = None
    primary_sensor: str | None = None
    primary_sig = primary_t = None
    primary_fs = 0.0
    primary_label = ""

    for cand in _DIRECT_PRIORITY:
        if cand == "rip":
            if has_dual_rip and fusion is not None and fusion.used_channels:
                primary_key = "rip_fused"
                primary_sensor = "rip"
                primary_sig, primary_fs, primary_t = fusion.signal, fusion.fs, fusion.time_s
                primary_label = (
                    "rip (chest+abdomen)"
                    if len(fusion.used_channels) == 2
                    else f"rip_{fusion.used_channels[0]}"
                )
                break
            for single_key in ("rip", "rip_chest", "rip_abdomen"):
                if single_key in parsed and channel_qc[single_key]["usable"]:
                    primary_key = single_key
                    primary_sensor = "rip"
                    primary_sig, primary_fs, primary_t = parsed[single_key]
                    primary_label = single_key
                    break
            if primary_key is not None:
                break
        elif cand in parsed and channel_qc[cand]["usable"]:
            primary_key = cand
            primary_sensor = cand
            primary_sig, primary_fs, primary_t = parsed[cand]
            primary_label = cand
            break

    if primary_key is None:
        cardiac_key = next(
            (k for k in ("ecg", "ppg") if k in parsed and channel_qc[k]["usable"]),
            None,
        )
        if cardiac_key is None or not allow_cardiac_derived:
            first_key = next(iter(parsed))
            f_sig, f_fs, f_t = parsed[first_key]
            f_sensor = "rip" if first_key in {"rip_chest", "rip_abdomen"} else (
                first_key if first_key in set(_DIRECT_PRIORITY) else "belt"
            )
            ann = annotate_respiration(
                np.full(len(f_sig), np.nan),
                f_fs,
                sensor=f_sensor,
                time_s=f_t,
                polarity=polarity,
                run_id=run_id,
                source_channel=first_key,
            )
            if cardiac_key is None:
                abstentions.append("No usable respiratory channel available.")
            else:
                abstentions.append("Standalone cardiac-derived respiration requires allow_cardiac_derived=True.")
            dead_sqc = compute_spectral_qc(
                f_sig,
                f_fs,
                time_s=f_t,
                clip_mask=ann.landmarks.clip_mask,
                loose_mask=ann.landmarks.loose_mask,
            )
            dead_qc_summary = dead_sqc.summary_dict() if dead_sqc is not None else {}
            ann.summary["qc_summary"] = dead_qc_summary
            return DetectionResult(
                primary_channel=f"{first_key} (no timing)",
                primary_sensor=f_sensor,
                channels_supplied=tuple(raw_names),
                secondary_channels=tuple(k for k in parsed if k != first_key),
                annotation=ann,
                landmarks=ann.landmarks,
                breaths=ann.breaths,
                events=ann.events,
                resp_events=ann.resp_events,
                sensor_events=ann.sensor_events,
                scores=ann.scores,
                traces=ann.traces,
                polarity=ann.polarity,
                summary=ann.summary,
                channel_qc=channel_qc,
                warnings=tuple(warnings),
                abstentions=tuple(abstentions),
                qc_summary=dead_qc_summary,
                fusion=fusion,
                cardiac_resp=None,
                spectral_qc=dead_sqc,
                primary_signal=np.full_like(f_sig, np.nan),
                primary_time_s=f_t,
                primary_fs=f_fs,
            )
        c_sig, c_fs, c_t = parsed[cardiac_key]
        cr = extract_cardiac_respiration(c_sig, c_fs, sensor=cardiac_key, time_s=c_t, allow_timing=True)
        if cr.abstention_reason:
            abstentions.append(cr.abstention_reason)
        abstentions.append("No calibrated airflow supplied — physical tidal volume (vt_l) omitted.")
        empty_events = pd.DataFrame(columns=EVENT_COLUMNS)
        t_der = cr.derived_time_s
        traces = {
            "time_s": t_der,
            "sigh_prob": np.zeros(len(t_der)),
            "burst_prob": np.zeros(len(t_der)),
            "pause_prob": np.zeros(len(t_der)),
            "periodic_prob": np.zeros(len(t_der)),
        }
        scores: dict[str, float | None] = {
            "derived_rate_bpm": cr.rate_bpm,
            "derived_rate_bpm_hdi_lo": cr.rate_bpm_hdi_lo,
            "derived_rate_bpm_hdi_hi": cr.rate_bpm_hdi_hi,
            "cardiac_resp_snr": cr.snr,
            "polarity_status": cr.landmarks.polarity.status,
            "polarity_confidence": cr.landmarks.polarity.confidence,
            "depth_censored": False,
        }
        summary = dict(
            cr.landmarks.summary,
            observed_s=float(t_der[-1] - t_der[0]) if len(t_der) > 1 else 0.0,
            depth_censored=False,
            effort_evidence={},
            periodic_channels={},
            cardiac_derived={
                "status": cr.status,
                "timing_abstained": cr.timing_abstained,
                "abstention_reason": cr.abstention_reason,
                "rate_bpm": cr.rate_bpm,
                "rate_bpm_hdi_lo": cr.rate_bpm_hdi_lo,
                "rate_bpm_hdi_hi": cr.rate_bpm_hdi_hi,
                "snr": cr.snr,
                "channel_scores": cr.channel_scores,
                "heart_rate_bpm": cr.heart_rate_bpm,
                "rsa_sd_bpm": cr.rsa_sd_bpm,
            },
        )
        ann = AnnotationResult(
            cr.landmarks,
            cr.landmarks.breaths,
            empty_events,
            pd.DataFrame(),
            pd.DataFrame(),
            scores,
            traces,
            cr.landmarks.polarity,
            summary,
        )
        ann.resp_events, ann.sensor_events = to_harp_event_tables(
            ann, run_id, source_channel=cardiac_key
        )
        return DetectionResult(
            primary_channel=f"{cardiac_key} (derived)",
            primary_sensor=cardiac_key,
            channels_supplied=tuple(raw_names),
            secondary_channels=tuple(k for k in parsed if k != cardiac_key),
            annotation=ann,
            landmarks=cr.landmarks,
            breaths=ann.breaths,
            events=ann.events,
            resp_events=ann.resp_events,
            sensor_events=ann.sensor_events,
            scores=ann.scores,
            traces=ann.traces,
            polarity=ann.polarity,
            summary=ann.summary,
            channel_qc=channel_qc,
            warnings=tuple(warnings),
            abstentions=tuple(abstentions),
            fusion=None,
            cardiac_resp=cr,
            primary_signal=cr.derived_signal,
            primary_time_s=cr.derived_time_s,
            primary_fs=cr.derived_fs,
        )

    if rip_chest_arr is not None and primary_key != "rip_fused":
        rip_chest_arr = _resample_to_grid(rip_chest_arr, fusion.time_s, primary_t, fusion.fs)
        rip_abd_arr = _resample_to_grid(rip_abd_arr, fusion.time_s, primary_t, fusion.fs)

    ecg_arr = ecg_fs = ecg_t = None
    if "ecg" in parsed and channel_qc["ecg"]["usable"]:
        ecg_arr, ecg_fs, ecg_t = parsed["ecg"]
    ppg_arr = ppg_fs = ppg_t = None
    if "ppg" in parsed and channel_qc["ppg"]["usable"]:
        ppg_arr, ppg_fs, ppg_t = parsed["ppg"]
    spo2_arr = spo2_fs = spo2_t = None
    if "spo2" in parsed and channel_qc["spo2"]["usable"]:
        spo2_arr, spo2_fs, spo2_t = parsed["spo2"]
    motion_arr = None
    if "motion" in parsed and np.isfinite(parsed["motion"][0]).any():
        m_sig, m_fs, m_t = parsed["motion"]
        motion_arr = np.nan_to_num(_resample_to_grid(m_sig, m_t, primary_t, m_fs), nan=0.0)
    b0_arr = b0_fs = b0_start_s = None
    if "mri_b0" in parsed and primary_sensor in {"belt", "ac_belt", "rip"} and channel_qc["mri_b0"]["usable"]:
        b0_arr, b0_fs, b0_t = parsed["mri_b0"]
        b0_start_s = float(b0_t[0])

    ann_input = fusion if (primary_key == "rip_fused" and fusion is not None) else primary_sig
    ann = annotate_respiration(
        ann_input,
        primary_fs,
        sensor=primary_sensor,
        time_s=primary_t,
        polarity=polarity,
        rip_chest=rip_chest_arr if primary_key != "rip_fused" else None,
        rip_abdomen=rip_abd_arr if primary_key != "rip_fused" else None,
        mri_b0=b0_arr,
        b0_fs=b0_fs,
        b0_start_s=b0_start_s,
        spo2=spo2_arr,
        spo2_fs=spo2_fs,
        spo2_time_s=spo2_t,
        ecg=ecg_arr,
        ecg_fs=ecg_fs,
        ecg_time_s=ecg_t,
        ppg=ppg_arr,
        ppg_fs=ppg_fs,
        ppg_time_s=ppg_t,
        motion=motion_arr,
        compensate_lag=compensate_lag,
        run_id=run_id,
        source_channel=primary_label,
    )

    secondary_keys: list[str] = []
    sec_starts_list: list[np.ndarray] = []
    sec_peaks_list: list[np.ndarray] = []
    dual_strap_pair: tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, float] | None = None
    dual_strap_counts: tuple[int, int] | None = None
    if fusion is not None and len(fusion.used_channels) == 2 and fusion.raw_straps is not None:
        secondary_keys.extend(["rip_chest", "rip_abdomen"])
        c_raw, a_raw = fusion.raw_straps
        pol_use = ann.polarity.polarity if ann.polarity.polarity in (-1, 1) else 1
        l_ch = extract_landmarks(c_raw, fusion.fs, sensor="rip", time_s=fusion.time_s, polarity=pol_use)
        l_ab = extract_landmarks(a_raw, fusion.fs, sensor="rip", time_s=fusion.time_s, polarity=pol_use)
        dual_strap_counts = (len(l_ch.breaths), len(l_ab.breaths))
        if not l_ch.breaths.empty and not l_ab.breaths.empty:
            aligned = any("aligned" in n.lower() for n in fusion.notes)
            lag_s = float(fusion.phase_lag_s) if (aligned and fusion.phase_lag_s is not None) else 0.0
            dual_strap_pair = (
                l_ch.breaths["start_s"].to_numpy(float),
                l_ch.breaths["insp_end_s"].to_numpy(float),
                l_ab.breaths["start_s"].to_numpy(float),
                l_ab.breaths["insp_end_s"].to_numpy(float),
                lag_s,
            )
    else:
        for k in _DIRECT_PRIORITY:
            if k in parsed and k != primary_key and channel_qc[k]["usable"]:
                secondary_keys.append(k)
                s_sig, s_fs, s_t = parsed[k]
                l_sec = extract_landmarks(s_sig, s_fs, sensor=k, time_s=s_t, polarity="auto")
                if not l_sec.breaths.empty:
                    sec_starts_list.append(l_sec.breaths["start_s"].to_numpy(float))
                    sec_peaks_list.append(l_sec.breaths["insp_end_s"].to_numpy(float))
                break

    if (dual_strap_pair is not None or sec_starts_list) and not ann.breaths.empty:
        from .landmarks import _HDI_SCALE

        hdi_scale = _HDI_SCALE.get(primary_sensor, 1.90)
        t_bounds = (float(primary_t[0]), float(primary_t[-1]))
        if dual_strap_pair is not None:
            ann.breaths = _fold_dual_strap_hdi(ann.breaths, t_bounds, *dual_strap_pair, hdi_scale)
            ann.landmarks.breaths = _fold_dual_strap_hdi(
                ann.landmarks.breaths, t_bounds, *dual_strap_pair, hdi_scale
            )
        for s_st, s_pk in zip(sec_starts_list, sec_peaks_list):
            ann.breaths = _fold_cross_sensor_hdi(ann.breaths, t_bounds, s_st, s_pk, hdi_scale)
            ann.landmarks.breaths = _fold_cross_sensor_hdi(ann.landmarks.breaths, t_bounds, s_st, s_pk, hdi_scale)

    if tier2 and primary_sensor == "ac_belt":
        ann = refine_with_forward_model(
            ann, primary_sig, primary_fs, time_s=primary_t, ac_highpass_hz=ac_highpass_hz
        )

    clipped_depth_hdis: list[dict] = []
    if primary_sensor in {"belt", "ac_belt", "rip"} and ann.landmarks.clip_mask.any():
        clipped_sighs = ann.events.query("event_type == 'sigh' and subtype == 'clipped_deep_breath'")
        for row in clipped_sighs.itertuples():
            try:
                h = score_clipped_breath(
                    primary_sig * (ann.polarity.polarity or 1),
                    primary_fs,
                    float(row.onset_s),
                    float(row.end_s),
                    time_s=primary_t,
                    clip_mask=ann.landmarks.clip_mask,
                    ac_highpass_hz=ac_highpass_hz if primary_sensor == "ac_belt" else 0.0,
                )
                clipped_depth_hdis.append(
                    {
                        "onset_s": float(row.onset_s),
                        "end_s": float(row.end_s),
                        "depth_ratio_mean": h.estimates["reconstructed_depth_ratio"],
                        "depth_ratio_hdi_lo": h.estimates["reconstructed_depth_hdi_lo"],
                        "depth_ratio_hdi_hi": h.estimates["reconstructed_depth_hdi_hi"],
                        "p_deep_breath": h.posteriors["deep_breath"],
                    }
                )
            except (_InsufficientData, ValueError):
                continue
    if clipped_depth_hdis:
        ann.summary["clipped_depth_hdis"] = clipped_depth_hdis

    clip_pct = 100.0 * float(ann.landmarks.clip_mask.mean())
    loose_pct = 100.0 * float(ann.landmarks.loose_mask.mean())
    if clip_pct > 0.1:
        b0_n = ann.summary.get("b0_rescued_samples", 0)
        suffix = f" ({b0_n} samples rescued via MRI B0)" if b0_n else " — clipped peak depths censored"
        warnings.append(f"Rail clipping on {clip_pct:.1f}% of samples{suffix}.")
    if loose_pct > 1.0:
        warnings.append(f"Loose strap or signal dropout on {loose_pct:.1f}% of recording.")
    rsa_warn = _rsa_ac_phase_warning(primary_sensor, ann.polarity.polarity, ann.polarity.evidence)
    if rsa_warn is not None:
        warnings.append(rsa_warn)
    companion_for_spectral: dict[str, tuple[np.ndarray, float, np.ndarray]] = {}
    for ck, cspec in parsed.items():
        if ck == primary_key:
            continue
        if ck in {"ecg", "ppg"} or channel_qc.get(ck, {}).get("usable", False):
            companion_for_spectral[ck] = cspec
    spectral_qc = compute_spectral_qc(
        primary_sig,
        primary_fs,
        time_s=primary_t,
        clip_mask=ann.landmarks.clip_mask,
        loose_mask=ann.landmarks.loose_mask,
        companion_channels=companion_for_spectral or None,
        sensor=primary_sensor,
    )
    ann.breaths, qc_warnings, advisories, qc_summary = run_detection_qc(
        ann.breaths,
        ann.events,
        primary_sig,
        primary_t,
        primary_fs,
        primary_sensor,
        ann.landmarks.clip_mask,
        ann.landmarks.loose_mask,
        ann.polarity,
        ann.scores,
        polarity_override=(polarity in (-1, 1)),
        ecg=ecg_arr,
        ecg_fs=ecg_fs,
        ppg=ppg_arr,
        ppg_fs=ppg_fs,
        dual_strap_counts=dual_strap_counts,
        age=age,
        sex=sex,
        height_cm=height_cm,
        bmi=bmi,
        spectral_qc=spectral_qc,
    )
    warnings.extend(qc_warnings)
    ann.summary["qc_summary"] = qc_summary
    if ann.polarity.status == "unknown":
        abstentions.append(
            "Belt polarity unresolved (no strong cardiac RSA or airflow anchor) — "
            "cycle timing retained in instrument orientation."
        )
    if primary_sensor != "airflow":
        abstentions.append("No calibrated airflow supplied — physical tidal volume (vt_l) omitted.")
    if (
        primary_sensor not in {"airflow", "capnogram", "thermistor"}
        and spo2_arr is None
        and rip_chest_arr is None
        and (ann.events["event_type"] == "pause_or_hold").any()
    ):
        abstentions.append(
            "Single-belt pauses lack SpO2 or dual-RIP confirmation — clinical apnoea/hypopnoea indices omitted."
        )

    all_secondary = tuple(
        k
        for k in parsed
        if k != primary_key and not (primary_key == "rip_fused" and k in {"rip_chest", "rip_abdomen"})
    )
    ann.summary["unified_channels"] = {
        "primary_channel": primary_label,
        "primary_sensor": primary_sensor,
        "channels_supplied": tuple(raw_names),
        "secondary_channels": all_secondary,
        "warnings": tuple(warnings),
        "advisories": tuple(advisories),
        "abstentions": tuple(abstentions),
    }

    return DetectionResult(
        primary_channel=primary_label,
        primary_sensor=primary_sensor,
        channels_supplied=tuple(raw_names),
        secondary_channels=all_secondary,
        annotation=ann,
        landmarks=ann.landmarks,
        breaths=ann.breaths,
        events=ann.events,
        resp_events=ann.resp_events,
        sensor_events=ann.sensor_events,
        scores=ann.scores,
        traces=ann.traces,
        polarity=ann.polarity,
        summary=ann.summary,
        channel_qc=channel_qc,
        warnings=tuple(warnings),
        abstentions=tuple(abstentions),
        advisories=tuple(advisories),
        qc_summary=qc_summary,
        fusion=fusion,
        cardiac_resp=None,
        spectral_qc=spectral_qc,
        primary_signal=primary_sig,
        primary_time_s=primary_t,
        primary_fs=primary_fs,
    )

