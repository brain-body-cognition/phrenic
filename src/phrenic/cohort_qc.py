"""Multi-participant cohort QC aggregation, 5x5 contact sheets, and HTML triage dashboard."""

from __future__ import annotations

import base64
import html
import io
import itertools
import json
import math
from collections import Counter
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import TYPE_CHECKING

import numpy as np
import pandas as pd

from . import __version__

if TYPE_CHECKING:
    from .unified import DetectionResult

_INK = "#0f172a"
_SLATE = "#475569"
_BLUE = "#0284c7"
_VERMILION = "#dc2626"
_TEAL = "#0f766e"
_AMBER = "#d97706"
_BG = "#faf9f5"

_STATUS_RANK = {"unusable": 0, "warning": 1, "advisory": 2, "pass": 3}


@dataclass
class CohortQCRecord:
    """Memory-light per-recording QC summary + compact arrays for cohort contact sheets."""

    run_id: str
    primary_channel: str
    primary_sensor: str
    duration_s: float
    fs_hz: float
    status: str  # "pass" | "advisory" | "warning" | "unusable"
    n_breaths: int
    n_qc_pass: int
    qc_pass_fraction: float
    usable_pct: float
    clipped_pct: float
    loose_pct: float
    motion_pct: float
    median_rate_bpm: float | None
    spectral_f0_bpm: float | None
    spectral_f0_prominence_db: float | None
    sqi_mean: float | None
    sqi_p10: float | None
    low_sqi_pct: float | None
    harmonic_concentration: float | None
    spike_lift_db: float | None
    max_duration_s: float | None
    max_amplitude_ratio: float | None
    rate_norm_z: float | None
    polarity: int | None
    polarity_status: str
    rsa_alignment: float | None
    rsa_phase_lag_s: float | None
    warnings: tuple[str, ...]
    advisories: tuple[str, ...]
    report_path: str | None = None
    # Compact plotting thumbnails (~15 KB total per recording).
    f_psd: np.ndarray | None = None
    psd_median_db: np.ndarray | None = None
    psd_mean_db: np.ndarray | None = None
    stft_time_s: np.ndarray | None = None
    stft_freq_hz: np.ndarray | None = None
    stft_power_db: np.ndarray | None = None
    sqi_trace: np.ndarray | None = None
    trace_window_s: tuple[float, float] | None = None
    trace_window_reason: str = ""
    trace_t: np.ndarray | None = None
    trace_y: np.ndarray | None = None
    trace_clip: np.ndarray | None = None
    trace_loose: np.ndarray | None = None
    trace_starts_s: np.ndarray | None = None
    trace_peaks_s: np.ndarray | None = None

    def to_row(self) -> dict:
        """Return a flat JSON/DataFrame-friendly scalar dictionary for this run."""
        return {
            "run_id": self.run_id,
            "phrenic_version": __version__,
            "status": self.status,
            "primary_channel": self.primary_channel,
            "primary_sensor": self.primary_sensor,
            "duration_s": self.duration_s,
            "fs_hz": self.fs_hz,
            "n_breaths": self.n_breaths,
            "n_qc_pass": self.n_qc_pass,
            "qc_pass_fraction": self.qc_pass_fraction,
            "usable_pct": self.usable_pct,
            "clipped_pct": self.clipped_pct,
            "loose_pct": self.loose_pct,
            "motion_pct": self.motion_pct,
            "median_rate_bpm": self.median_rate_bpm,
            "spectral_f0_bpm": self.spectral_f0_bpm,
            "spectral_f0_prominence_db": self.spectral_f0_prominence_db,
            "sqi_mean": self.sqi_mean,
            "sqi_p10": self.sqi_p10,
            "low_sqi_pct": self.low_sqi_pct,
            "harmonic_concentration": self.harmonic_concentration,
            "spike_lift_db": self.spike_lift_db,
            "max_duration_s": self.max_duration_s,
            "max_amplitude_ratio": self.max_amplitude_ratio,
            "rate_norm_z": self.rate_norm_z,
            "polarity": self.polarity,
            "polarity_status": self.polarity_status,
            "rsa_alignment": self.rsa_alignment,
            "rsa_phase_lag_s": self.rsa_phase_lag_s,
            "n_warnings": len(self.warnings),
            "n_advisories": len(self.advisories),
            "warnings": "; ".join(self.warnings),
            "report_path": self.report_path,
        }


def _downsample_minmax_with_masks(
    t: np.ndarray,
    y: np.ndarray,
    clip: np.ndarray,
    loose: np.ndarray,
    max_points: int = 900,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    n = len(t)
    if n <= max_points or max_points < 4:
        return t.copy(), y.copy(), clip.copy(), loose.copy()
    bins = max_points // 2
    edges = np.linspace(0, n, bins + 1, dtype=int)
    ot, oy, oc, ol = [], [], [], []
    for a, b in itertools.pairwise(edges):
        if b <= a:
            continue
        seg = y[a:b]
        fin = np.flatnonzero(np.isfinite(seg))
        if not fin.size:
            continue
        lo = fin[int(np.argmin(seg[fin]))]
        hi = fin[int(np.argmax(seg[fin]))]
        c_bin = bool(np.any(clip[a:b]))
        l_bin = bool(np.any(loose[a:b]))
        pair = (lo, hi) if lo <= hi else (hi, lo)
        for idx in pair:
            ot.append(float(t[a + idx]))
            oy.append(float(seg[idx]))
            oc.append(c_bin)
            ol.append(l_bin)
    return (
        np.asarray(ot, float),
        np.asarray(oy, float),
        np.asarray(oc, bool),
        np.asarray(ol, bool),
    )


def _select_trace_window(
    t: np.ndarray,
    sqc,
    qc_summary: dict,
    max_window_s: float,
) -> tuple[float, float, str]:
    t0, t1 = float(t[0]), float(t[-1])
    dur = t1 - t0
    if dur <= max_window_s:
        return t0, t1, "full"

    half = 0.5 * max_window_s
    center = 0.5 * (t0 + t1)
    reason = "mid"
    worst = qc_summary.get("worst_anomaly_window")
    if worst is not None and len(worst) == 3:
        center = 0.5 * (float(worst[1]) + float(worst[2]))
        reason = "flagged"
    elif sqc is not None and len(sqc.sqi_trace) and float(np.min(sqc.sqi_trace)) < 0.55:
        lo_i = int(np.argmin(sqc.sqi_trace))
        center = float(sqc.stft_time_s[lo_i])
        reason = "low-SQI"

    a = max(t0, min(center - half, t1 - max_window_s))
    b = min(t1, a + max_window_s)
    return a, b, reason


def qc_record(
    result: DetectionResult,
    *,
    run_id: str | None = None,
    report_path: str | Path | None = None,
    max_trace_window_s: float = 60.0,
) -> CohortQCRecord:
    """Extract a compact, memory-safe CohortQCRecord from one DetectionResult."""
    if max_trace_window_s <= 0:
        raise ValueError("max_trace_window_s must be positive")

    rid = str(run_id or result.summary.get("run_id") or result.primary_channel)
    t = result.primary_time_s
    sig = result.primary_signal
    dur_s = float(t[-1] - t[0]) if len(t) > 1 else 0.0
    loose = result.landmarks.loose_mask
    clip = result.landmarks.clip_mask
    usable_pct = 100.0 * (1.0 - float(loose.mean())) if len(loose) else 0.0
    clip_pct = 100.0 * float(clip.mean()) if len(clip) else 0.0
    loose_pct = 100.0 * float(loose.mean()) if len(loose) else 0.0
    motion_pct = 100.0 * float(result.scores.get("motion_fraction") or 0.0)

    breaths = result.breaths
    n_b = len(breaths)
    n_pass = int(breaths["qc_pass"].sum()) if ("qc_pass" in breaths and n_b) else n_b
    qc_frac = float(n_pass / n_b) if n_b else 0.0
    med_rate = float(np.nanmedian(breaths["inst_rate_bpm"])) if n_b else None
    qc_sum = dict(result.qc_summary or {})
    sqc = result.spectral_qc

    sqi_mean = float(sqc.sqi_mean) if sqc is not None else None
    sqi_p10 = float(sqc.sqi_p10) if sqc is not None else None
    low_sqi_pct = (100.0 * float(sqc.low_sqi_fraction)) if sqc is not None else None
    f0_bpm = (60.0 * float(sqc.f0_hz)) if (sqc is not None and sqc.f0_hz > 0) else None
    f0_prom = float(sqc.f0_prominence_db) if sqc is not None else None
    harm_conc = float(sqc.harmonic_concentration) if sqc is not None else None
    spike_lift = float(sqc.spike_lift_db) if sqc is not None else None

    if n_b == 0 or usable_pct < 20.0 or (sqi_mean is not None and sqi_mean < 0.25):
        status = "unusable"
    elif result.warnings or clip_pct > 2.0 or loose_pct > 10.0:
        status = "warning"
    elif result.advisories:
        status = "advisory"
    else:
        status = "pass"

    ev = result.polarity.evidence or {}
    rsa_align = float(ev["rsa_alignment"]) if ev.get("rsa_alignment") is not None else None
    rsa_lag = float(ev["rsa_phase_lag_s"]) if ev.get("rsa_phase_lag_s") is not None else None

    f_psd = psd_med = psd_mean = None
    st_t = st_f = st_db = sqi_tr = None
    if sqc is not None:
        mf = (sqc.f_psd >= 0.05) & (sqc.f_psd <= 2.5)
        f_psd = sqc.f_psd[mf].astype(np.float32)
        psd_med = sqc.psd_median_db[mf].astype(np.float32)
        psd_mean = sqc.psd_mean_db[mf].astype(np.float32)
        nt = len(sqc.stft_time_s)
        stride = max(1, nt // 120)
        st_t = sqc.stft_time_s[::stride].astype(np.float32)
        st_f = sqc.stft_freq_hz.astype(np.float32)
        st_db = np.clip(sqc.stft_power_db[:, ::stride], -32.0, 6.0).astype(np.float32)
        sqi_tr = sqc.sqi_trace[::stride].astype(np.float32)

    tw_bounds = None
    tw_reason = ""
    tr_t = tr_y = tr_c = tr_l = tr_st = tr_pk = None
    if len(sig) >= 2 and len(sig) == len(t) and bool(np.isfinite(sig).any()):
        pol_sign = result.polarity.polarity if result.polarity.polarity in (-1, 1) else 1
        y_oriented = sig * pol_sign
        wa, wb, tw_reason = _select_trace_window(t, sqc, qc_sum, float(max_trace_window_s))
        tw_bounds = (wa, wb)
        mw = (t >= wa) & (t <= wb)
        if mw.sum() >= 2:
            tr_t, tr_y, tr_c, tr_l = _downsample_minmax_with_masks(
                t[mw], y_oriented[mw], clip[mw], loose[mw], max_points=900
            )
            if n_b:
                st_arr = breaths["start_s"].to_numpy(float)
                pk_arr = breaths["insp_end_s"].to_numpy(float)
                tr_st = st_arr[(st_arr >= wa) & (st_arr <= wb)].astype(np.float32)
                tr_pk = pk_arr[(pk_arr >= wa) & (pk_arr <= wb)].astype(np.float32)

    return CohortQCRecord(
        run_id=rid,
        primary_channel=result.primary_channel,
        primary_sensor=result.primary_sensor,
        duration_s=dur_s,
        fs_hz=float(result.primary_fs),
        status=status,
        n_breaths=n_b,
        n_qc_pass=n_pass,
        qc_pass_fraction=qc_frac,
        usable_pct=usable_pct,
        clipped_pct=clip_pct,
        loose_pct=loose_pct,
        motion_pct=motion_pct,
        median_rate_bpm=med_rate,
        spectral_f0_bpm=f0_bpm,
        spectral_f0_prominence_db=f0_prom,
        sqi_mean=sqi_mean,
        sqi_p10=sqi_p10,
        low_sqi_pct=low_sqi_pct,
        harmonic_concentration=harm_conc,
        spike_lift_db=spike_lift,
        max_duration_s=qc_sum.get("max_duration_s"),
        max_amplitude_ratio=qc_sum.get("max_amplitude_ratio"),
        rate_norm_z=qc_sum.get("rate_norm_z"),
        polarity=result.polarity.polarity,
        polarity_status=result.polarity.status,
        rsa_alignment=rsa_align,
        rsa_phase_lag_s=rsa_lag,
        warnings=tuple(result.warnings),
        advisories=tuple(result.advisories),
        report_path=str(report_path) if report_path is not None else None,
        f_psd=f_psd,
        psd_median_db=psd_med,
        psd_mean_db=psd_mean,
        stft_time_s=st_t,
        stft_freq_hz=st_f,
        stft_power_db=st_db,
        sqi_trace=sqi_tr,
        trace_window_s=tw_bounds,
        trace_window_reason=tw_reason,
        trace_t=tr_t,
        trace_y=tr_y,
        trace_clip=tr_c,
        trace_loose=tr_l,
        trace_starts_s=tr_st,
        trace_peaks_s=tr_pk,
    )


def _sort_worst_first(records: Sequence[CohortQCRecord]) -> list[CohortQCRecord]:
    def key(r: CohortQCRecord) -> tuple:
        sqi = r.sqi_mean if (r.sqi_mean is not None and np.isfinite(r.sqi_mean)) else -1.0
        return (_STATUS_RANK.get(r.status, 3), sqi, -len(r.warnings), -r.loose_pct, -r.clipped_pct, r.run_id)

    return sorted(records, key=key)


def summarize_cohort_qc(records: Sequence[CohortQCRecord]) -> pd.DataFrame:
    """Return a worst-first sorted cohort QC summary DataFrame (one row per recording)."""
    ordered = _sort_worst_first(records)
    df = pd.DataFrame([r.to_row() for r in ordered])
    if not df.empty and "median_rate_bpm" in df:
        rates = df["median_rate_bpm"].to_numpy(float)
        fin = rates[np.isfinite(rates)]
        if len(fin) >= 4:
            med = float(np.median(fin))
            mad_sd = float(1.4826 * np.median(np.abs(fin - med)))
            scale = mad_sd if mad_sd >= 0.5 else float(np.std(fin))
            df["cohort_rate_z"] = (rates - med) / scale if scale >= 0.5 else np.nan
        else:
            df["cohort_rate_z"] = np.nan
    return df


def cohort_systemic_alerts(records: Sequence[CohortQCRecord]) -> list[str]:
    """Identify study-wide hardware, wiring, sampling-rate, or attrition patterns across runs."""
    n = len(records)
    if n < 3:
        return []
    alerts: list[str] = []

    n_unusable = sum(r.status == "unusable" for r in records)
    tot_b = sum(r.n_breaths for r in records)
    tot_pass = sum(r.n_qc_pass for r in records)
    if n >= 5 and n_unusable / n >= 0.10:
        alerts.append(
            f"High unusable-run rate: {n_unusable}/{n} recordings ({100 * n_unusable / n:.0f}%) "
            "failed basic usability checks — check acquisition hardware or channel mapping."
        )
    if tot_b >= 50 and (1.0 - tot_pass / tot_b) > 0.20:
        drop_pct = 100.0 * (1.0 - tot_pass / tot_b)
        alerts.append(
            f"High breath-level QC attrition: {drop_pct:.1f}% of breaths ({tot_b - tot_pass}/{tot_b}) "
            "failed per-breath qc_pass — inspect dominant warning cause before applying listwise exclusion."
        )

    n_clip = sum(r.clipped_pct > 1.0 for r in records)
    if n >= 5 and n_clip / n >= 0.35:
        alerts.append(
            f"Systematic rail clipping: {n_clip}/{n} runs ({100 * n_clip / n:.0f}%) clip > 1% of samples — "
            "amplifier gain may be set too high across the protocol."
        )

    rsa_vals = [r.rsa_alignment for r in records if r.rsa_alignment is not None and abs(r.rsa_alignment) >= 0.35]
    if len(rsa_vals) >= 5:
        neg_frac = sum(v < 0 for v in rsa_vals) / len(rsa_vals)
        if neg_frac >= 0.70:
            alerts.append(
                f"Systematic inverted polarity: {sum(v < 0 for v in rsa_vals)}/{len(rsa_vals)} RSA-confident runs "
                "show negative alignment — belt polarity is likely inverted across the study."
            )

    lags = [r.rsa_phase_lag_s for r in records if r.rsa_phase_lag_s is not None and np.isfinite(r.rsa_phase_lag_s)]
    if len(lags) >= 5:
        med_lag = float(np.median(lags))
        if med_lag > 0.18:
            alerts.append(
                f"Systematic AC-belt phase lead: median HR-minus-belt RSA lag is {1000 * med_lag:+.0f} ms across "
                f"{len(lags)} runs — belt hardware likely applies a causal high-pass filter shifting breath peaks early."
            )

    mismatches = [
        r.run_id
        for r in records
        if r.median_rate_bpm is not None
        and r.spectral_f0_bpm is not None
        and r.spectral_f0_bpm > 4.0
        and (r.spectral_f0_prominence_db is None or r.spectral_f0_prominence_db >= 4.0)
        and abs(r.median_rate_bpm - r.spectral_f0_bpm) > 3.5
        and abs(r.median_rate_bpm - r.spectral_f0_bpm) / r.spectral_f0_bpm > 0.28
    ]
    if len(mismatches) >= 2:
        sample = ", ".join(mismatches[:5]) + ("..." if len(mismatches) > 5 else "")
        alerts.append(
            f"Spectral vs. detected rate mismatch on {len(mismatches)}/{n} runs ({sample}) — "
            "inspect for cardiac-lock splitting or wrong sampling frequency (fs)."
        )
    return alerts


def cohort_qc_methods_summary(records: Sequence[CohortQCRecord]) -> str:
    """Build a deterministic, copy-ready Methods/provenance summary paragraph from cohort QC records."""
    if not records:
        return "No recordings supplied."
    n = len(records)
    n_pass = sum(r.status == "pass" for r in records)
    n_adv = sum(r.status == "advisory" for r in records)
    n_warn = sum(r.status == "warning" for r in records)
    n_un = sum(r.status == "unusable" for r in records)
    tot_b = sum(r.n_breaths for r in records)
    tot_p = sum(r.n_qc_pass for r in records)
    sqis = [r.sqi_mean for r in records if r.sqi_mean is not None and np.isfinite(r.sqi_mean)]
    rates = [r.median_rate_bpm for r in records if r.median_rate_bpm is not None and np.isfinite(r.median_rate_bpm)]
    sensors = Counter(r.primary_sensor for r in records).most_common()
    sensor_txt = ", ".join(f"{s} (n={c})" for s, c in sensors)
    sqi_txt = f"{float(np.median(sqis)):.2f} (IQR {float(np.percentile(sqis, 25)):.2f}–{float(np.percentile(sqis, 75)):.2f})" if sqis else "n/a"
    rate_txt = f"{float(np.median(rates)):.1f} bpm" if rates else "n/a"
    ret_pct = 100.0 * tot_p / max(tot_b, 1)
    return (
        f"Respiratory detection and automated quality control were performed deterministically with phrenic "
        f"v{__version__} across {n} recordings ({sensor_txt}). "
        f"Run-level triage classified {n_pass} as QC Pass, {n_adv} as Check Advisories, {n_warn} as Check Warnings, "
        f"and {n_un} as Unusable (median time–frequency SQI {sqi_txt}; median breathing rate {rate_txt}). "
        f"Across all recordings, {tot_p:,} of {tot_b:,} detected breath cycles ({ret_pct:.1f}%) passed per-breath "
        f"quality checks (qc_pass=True)."
    )


def _status_color(rec: CohortQCRecord) -> str:
    if rec.status == "unusable" or (rec.sqi_mean is not None and rec.sqi_mean < 0.65) or rec.loose_pct > 5.0:
        return _VERMILION
    if rec.status == "warning":
        return _AMBER
    if rec.status == "advisory":
        return _BLUE
    return _TEAL


def _fig_to_b64(fig, dpi: int = 145) -> str:
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=dpi, facecolor=fig.get_facecolor())
    return base64.b64encode(buf.getvalue()).decode("ascii")


def render_cohort_contact_sheet(
    records: Sequence[CohortQCRecord],
    *,
    kind: str = "trace",
    ncols: int = 5,
    max_runs: int = 25,
    title: str | None = None,
):
    """Render a compact small-multiples contact sheet (up to 5x5) for eyeballing a cohort.

    kind may be 'trace' (capped maximal time window with landmarks), 'spectrogram'
    (full-run time-frequency spectrogram + SQI overlay), or 'spectral' (log-frequency Welch PSD).
    """
    import matplotlib.ticker as mticker
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    if kind not in {"trace", "spectrogram", "spectral"}:
        raise ValueError("kind must be one of 'trace', 'spectrogram', or 'spectral'")

    subset = list(records)[:max_runs]
    n = len(subset)
    if n == 0:
        raise ValueError("Expected at least one CohortQCRecord")

    cols = min(max(1, ncols), n)
    rows = math.ceil(n / cols)
    fig_w = min(14.5, max(5.5, 2.85 * cols))
    fig_h = max(3.1, 2.08 * rows + 0.90)

    fig = Figure(figsize=(fig_w, fig_h), facecolor=_BG)
    FigureCanvasAgg(fig)
    axes = np.atleast_2d(fig.subplots(rows, cols))

    for idx, ax in enumerate(axes.ravel()):
        if idx >= n:
            ax.axis("off")
            continue
        rec = subset[idx]
        col = _status_color(rec)
        sqi_txt = f"{rec.sqi_mean:.2f}" if rec.sqi_mean is not None else "n/a"
        rid_short = rec.run_id if len(rec.run_id) <= 15 else rec.run_id[:14] + "…"
        is_bottom = (idx + cols >= n)

        if kind == "spectral":
            ax.set_facecolor("white")
            if rec.f_psd is not None and rec.psd_median_db is not None and len(rec.f_psd) >= 2:
                ax.axvspan(0.08, 0.75, color=_TEAL, alpha=0.09, zorder=0)
                ax.axvspan(0.85, 2.20, color="#b45309", alpha=0.07, zorder=0)
                if rec.psd_mean_db is not None:
                    ax.plot(rec.f_psd, rec.psd_mean_db, color="#94a3b8", lw=0.8, ls=":")
                ax.plot(rec.f_psd, rec.psd_median_db, color=_INK, lw=1.3)
                if rec.spectral_f0_bpm is not None and rec.spectral_f0_bpm >= 3.0:
                    ax.axvline(rec.spectral_f0_bpm / 60.0, color=_TEAL, lw=0.9, alpha=0.85)
                if rec.median_rate_bpm is not None and rec.median_rate_bpm >= 3.0:
                    ax.axvline(rec.median_rate_bpm / 60.0, color=_BLUE, lw=0.9, ls="--", alpha=0.85)
            ax.set_xscale("log")
            ax.set_xlim(0.05, 2.5)
            ax.set_ylim(-40, 5)
            ax.set_xticks([0.1, 0.3, 1.0])
            ax.xaxis.set_minor_locator(mticker.NullLocator())
            ax.set_yticks([-30, 0])
            bpm_txt = f"{rec.median_rate_bpm:.0f} bpm" if rec.median_rate_bpm is not None else "n/a"
            if rec.rate_norm_z is not None and np.isfinite(rec.rate_norm_z) and abs(rec.rate_norm_z) >= 2.0:
                bpm_txt += f" ({rec.rate_norm_z:+.1f}SD)"
            ax.set_title(f"{rid_short} · SQI {sqi_txt} · {bpm_txt}", fontsize=7.5, weight="bold", color=col if col != _TEAL else _INK, pad=3)
            if is_bottom:
                ax.set_xticklabels(["0.1", "0.3", "1.0"])
                ax.set_xlabel("Hz (log)", fontsize=7.2, color=_SLATE)
            else:
                ax.set_xticklabels([])
            if idx % cols == 0:
                ax.set_ylabel("dB", fontsize=7.2, color=_SLATE)
            else:
                ax.set_yticklabels([])

        elif kind == "spectrogram":
            ax.set_facecolor(_INK)
            if (
                rec.stft_time_s is not None
                and rec.stft_freq_hz is not None
                and rec.stft_power_db is not None
                and len(rec.stft_time_s) >= 2
                and len(rec.stft_freq_hz) >= 2
            ):
                ax.pcolormesh(
                    rec.stft_time_s,
                    rec.stft_freq_hz,
                    rec.stft_power_db,
                    shading="auto",
                    cmap="magma",
                    vmin=-32.0,
                    vmax=6.0,
                )
                ax_sq = ax.twinx()
                ax_sq.plot(rec.stft_time_s, rec.sqi_trace, color="#38bdf8", lw=1.1, alpha=0.92)
                ax_sq.set_ylim(-0.05, 1.08)
                ax_sq.set_yticks([])
                for sp in ax_sq.spines.values():
                    sp.set_visible(False)
            ax.set_yscale("log")
            ax.set_ylim(0.05, 2.5)
            ax.set_yticks([0.1, 0.3, 1.0])
            ax.yaxis.set_minor_locator(mticker.NullLocator())
            ax.set_title(f"{rid_short} · SQI {sqi_txt} · loose {rec.loose_pct:.0f}%", fontsize=7.5, weight="bold", color=col if col != _TEAL else _INK, pad=3)
            if is_bottom:
                ax.set_xlabel("Time (s)", fontsize=7.2, color=_SLATE)
            else:
                ax.set_xticklabels([])
            if idx % cols == 0:
                ax.set_yticklabels(["0.1", "0.3", "1.0"])
                ax.set_ylabel("Hz (log)", fontsize=7.2, color=_SLATE)
            else:
                ax.set_yticklabels([])

        else:
            ax.set_facecolor("white")
            if rec.trace_t is not None and rec.trace_y is not None and len(rec.trace_t) >= 2:
                tt, yy = rec.trace_t, rec.trace_y
                ok = np.isfinite(yy)
                ylo, yhi = np.quantile(yy[ok], [0.02, 0.98]) if ok.any() else (-1.0, 1.0)
                pad = 0.22 * max(float(yhi - ylo), 1e-6)
                ax.set_ylim(ylo - pad, yhi + pad)
                if rec.trace_clip is not None and bool(np.any(rec.trace_clip)):
                    ax.fill_between(tt, ylo - pad, yhi + pad, where=rec.trace_clip, color=_VERMILION, alpha=0.22)
                if rec.trace_loose is not None and bool(np.any(rec.trace_loose)):
                    ax.fill_between(tt, ylo - pad, yhi + pad, where=rec.trace_loose, color="#64748b", alpha=0.28)
                ax.plot(tt, np.clip(yy, ylo - pad, yhi + pad), color=_INK, lw=0.85, zorder=4)
                if rec.trace_starts_s is not None and len(rec.trace_starts_s):
                    ax.scatter(rec.trace_starts_s, np.interp(rec.trace_starts_s, tt, yy), color=_BLUE, s=11, zorder=6)
                if rec.trace_peaks_s is not None and len(rec.trace_peaks_s):
                    ax.scatter(rec.trace_peaks_s, np.interp(rec.trace_peaks_s, tt, yy), color=_VERMILION, marker="s", s=9, zorder=6)
                ax.set_xlim(float(tt[0]), float(tt[-1]))
            ax.set_yticks([])
            span_txt = f"{rec.trace_window_s[0]:.0f}–{rec.trace_window_s[1]:.0f}s" if rec.trace_window_s else ""
            ax.set_title(f"{rid_short} · SQI {sqi_txt} ({span_txt})", fontsize=7.3, weight="bold", color=col if col != _TEAL else _INK, pad=3)
            if is_bottom:
                ax.set_xlabel("Time (s)", fontsize=7.2, color=_SLATE)

        for sp in ax.spines.values():
            sp.set_edgecolor(col)
            sp.set_linewidth(1.5 if col != _TEAL else 0.7)
        ax.tick_params(labelsize=6.6, colors=_SLATE, length=2)

    default_titles = {
        "trace": f"Capped-Window Breathing Traces ({n} runs · auto-focused on flagged/worst window)",
        "spectrogram": f"Full-Run Time–Frequency Spectrograms + SQI ({n} runs)",
        "spectral": f"Log-Frequency 1D Spectra: f0 vs. phrenic Rate ({n} runs)",
    }
    footnotes = {
        "trace": "Blue dots = breath starts · Red squares = insp ends · Red shading = rail clip · Grey = loose/dropout · Border: red = low SQI/unusable, amber = warning, blue = advisory, teal = pass.",
        "spectrogram": "Bright horizontal band = steady breathing · Dark holes = dropouts · Vertical flashes = motion/clipping · Cyan line = continuous SQI (0–1).",
        "spectral": "Solid = robust median Welch · Dotted = raw mean Welch · Teal line = spectral f0 · Dashed blue = phrenic detected rate.",
    }
    fig.suptitle(title or default_titles[kind], fontsize=11.5, weight="bold", color=_INK, y=0.985)
    fig.text(0.5, 0.012, footnotes[kind], ha="center", fontsize=7.8, color=_SLATE)
    fig.subplots_adjust(left=0.048, right=0.985, top=0.912, bottom=0.078, hspace=0.42, wspace=0.14)
    return fig


def _make_cohort_overview_figure(df: pd.DataFrame, records: Sequence[CohortQCRecord]) -> str:
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    fig = Figure(figsize=(12.2, 6.4), layout="constrained", facecolor="white")
    FigureCanvasAgg(fig)
    (ax1, ax2), (ax3, ax4) = fig.subplots(2, 2)

    colors = [_status_color(r) for r in records]

    sqi = df["sqi_mean"].to_numpy(float)
    use = df["usable_pct"].to_numpy(float)
    ok1 = np.isfinite(sqi) & np.isfinite(use)
    ax1.scatter(use[ok1], sqi[ok1], c=[c for c, o in zip(colors, ok1, strict=True) if o], s=36, alpha=0.85, edgecolors="white", lw=0.5)
    ax1.axhline(0.65, color=_VERMILION, ls=":", lw=0.9, alpha=0.8)
    ax1.set_xlim(-2, 104)
    ax1.set_ylim(-0.04, 1.06)
    ax1.set_xlabel("Usable signal (%)", fontsize=8.5, color=_SLATE)
    ax1.set_ylabel("Mean time-frequency SQI", fontsize=8.5, color=_SLATE)
    ax1.set_title("Signal Quality vs. Usable Fraction", loc="left", fontsize=9.5, weight="bold", color=_INK)
    for r in records[:4]:
        if r.sqi_mean is not None and (r.sqi_mean < 0.80 or r.usable_pct < 92.0):
            ax1.annotate(r.run_id[:14], (r.usable_pct, r.sqi_mean), xytext=(4, 3), textcoords="offset points", fontsize=7.2, color=_VERMILION)

    cat_counts: Counter[str] = Counter()
    for r in records:
        for w in r.warnings:
            wl = w.lower()
            if "clip" in wl:
                cat_counts["Rail clipping"] += 1
            elif "loose" in wl or "dropout" in wl:
                cat_counts["Loose / dropout"] += 1
            elif "amplitude spike" in wl:
                cat_counts["Amplitude spike"] += 1
            elif "motion" in wl or "hf lift" in wl:
                cat_counts["Motion / HF spikes"] += 1
            elif "signal quality" in wl:
                cat_counts["Low SQI"] += 1
            elif "disagrees" in wl or "matches cardiac" in wl:
                cat_counts["Rate / cardiac lock"] += 1
            elif "exceed" in wl:
                cat_counts["Long cycle (>15s)"] += 1
            elif "polarity" in wl or "phase lead" in wl:
                cat_counts["Polarity / AC phase"] += 1
            elif "coherence" in wl:
                cat_counts["Low coherence"] += 1
            else:
                cat_counts["Other warning"] += 1
    if cat_counts:
        top = cat_counts.most_common(7)[::-1]
        labels, vals = zip(*top, strict=True)
        ax2.barh(labels, vals, color=_AMBER, alpha=0.82)
        ax2.set_xlabel("Recordings affected", fontsize=8.5, color=_SLATE)
        ax2.set_title("Dominant Warning Causes Across Cohort", loc="left", fontsize=9.5, weight="bold", color=_INK)
    else:
        ax2.text(0.5, 0.5, "No warnings across cohort", ha="center", va="center", fontsize=10, color=_TEAL, weight="bold", transform=ax2.transAxes)
        ax2.set_title("Dominant Warning Causes Across Cohort", loc="left", fontsize=9.5, weight="bold", color=_INK)
        ax2.set_xticks([])
        ax2.set_yticks([])

    r_det = df["median_rate_bpm"].to_numpy(float)
    r_sp = df["spectral_f0_bpm"].to_numpy(float)
    ok3 = np.isfinite(r_det) & np.isfinite(r_sp) & (r_sp > 0)
    if ok3.any():
        hi = max(30.0, float(np.nanpercentile(np.concatenate([r_det[ok3], r_sp[ok3]]), 98)) * 1.1)
        # Shade typical quiet-adult resting norm band (~10.3-22.7 bpm, +/-2 SD) so abnormally low/high rates jump out.
        ax3.axhspan(10.3, 22.7, color=_TEAL, alpha=0.07, zorder=0)
        ax3.axvspan(10.3, 22.7, color=_TEAL, alpha=0.07, zorder=0)
        ax3.plot([0, hi], [0, hi], color="#94a3b8", ls="--", lw=1.0, zorder=1)
        ax3.scatter(r_sp[ok3], r_det[ok3], c=[c for c, o in zip(colors, ok3, strict=True) if o], s=36, alpha=0.85, edgecolors="white", lw=0.5, zorder=3)
        for r in records:
            is_mismatch = (
                r.median_rate_bpm
                and r.spectral_f0_bpm
                and abs(r.median_rate_bpm - r.spectral_f0_bpm) / max(r.spectral_f0_bpm, 1.0) > 0.25
            )
            is_rate_outlier = r.rate_norm_z is not None and np.isfinite(r.rate_norm_z) and abs(r.rate_norm_z) >= 2.5
            if is_mismatch or is_rate_outlier:
                ax3.annotate(r.run_id[:14], (r.spectral_f0_bpm, r.median_rate_bpm), xytext=(4, 3), textcoords="offset points", fontsize=7.2, color=_VERMILION)
        ax3.set_xlim(0, hi)
        ax3.set_ylim(0, hi)
    ax3.set_xlabel("Spectral f0 (bpm)", fontsize=8.5, color=_SLATE)
    ax3.set_ylabel("phrenic median rate (bpm)", fontsize=8.5, color=_SLATE)
    ax3.set_title("Detected Rate vs. Spectral f0 (shaded = resting ±2 SD)", loc="left", fontsize=9.5, weight="bold", color=_INK)

    mdur = df["max_duration_s"].to_numpy(float)
    lift = df["spike_lift_db"].to_numpy(float)
    ok4 = np.isfinite(mdur) & np.isfinite(lift)
    if ok4.any():
        ax4.scatter(mdur[ok4], lift[ok4], c=[c for c, o in zip(colors, ok4, strict=True) if o], s=36, alpha=0.85, edgecolors="white", lw=0.5)
        ax4.axvline(20.0, color=_AMBER, ls=":", lw=0.9)
        ax4.axhline(12.0, color=_AMBER, ls=":", lw=0.9)
    ax4.set_xlabel("Max cycle duration (s)", fontsize=8.5, color=_SLATE)
    ax4.set_ylabel("Mean/median HF spike lift (dB)", fontsize=8.5, color=_SLATE)
    ax4.set_title("Tail Extremes (Dropouts vs. Belt Tugs)", loc="left", fontsize=9.5, weight="bold", color=_INK)

    for ax in (ax1, ax2, ax3, ax4):
        ax.set_facecolor(_BG)
        ax.spines[["top", "right"]].set_visible(False)
        ax.tick_params(labelsize=8.0, colors=_SLATE)
    return _fig_to_b64(fig, dpi=145)


def save_cohort_qc_report(
    records: Sequence[CohortQCRecord],
    output_path: str | Path,
    *,
    title: str | None = None,
    max_contact_runs: int = 25,
    include_clean_sample: bool = True,
    save_csv: str | Path | None = None,
    save_provenance_json: str | Path | None = None,
) -> Path:
    """Write a self-contained HTML cohort QC triage dashboard with 5x5 contact sheets."""
    if not records:
        raise ValueError("Expected at least one CohortQCRecord")
    out = Path(output_path)
    out.parent.mkdir(parents=True, exist_ok=True)

    ordered = _sort_worst_first(records)
    df = summarize_cohort_qc(ordered)
    alerts = cohort_systemic_alerts(ordered)
    methods_txt = cohort_qc_methods_summary(ordered)

    if save_csv is not None:
        csv_path = Path(save_csv)
        csv_path.parent.mkdir(parents=True, exist_ok=True)
        df.to_csv(csv_path, index=False)
    if save_provenance_json is not None:
        json_path = Path(save_provenance_json)
        json_path.parent.mkdir(parents=True, exist_ok=True)
        prov = {
            "phrenic_version": __version__,
            "n_recordings": len(ordered),
            "status_counts": {s: sum(r.status == s for r in ordered) for s in ("pass", "advisory", "warning", "unusable")},
            "total_breaths": int(sum(r.n_breaths for r in ordered)),
            "total_qc_pass_breaths": int(sum(r.n_qc_pass for r in ordered)),
            "cohort_median_sqi": float(np.nanmedian(df["sqi_mean"])) if df["sqi_mean"].notna().any() else None,
            "cohort_median_rate_bpm": float(np.nanmedian(df["median_rate_bpm"])) if df["median_rate_bpm"].notna().any() else None,
            "systemic_alerts": alerts,
            "methods_summary": methods_txt,
        }
        json_path.write_text(json.dumps(prov, indent=2), encoding="utf-8")

    n = len(ordered)
    n_pass = sum(r.status == "pass" for r in ordered)
    n_adv = sum(r.status == "advisory" for r in ordered)
    n_warn = sum(r.status == "warning" for r in ordered)
    n_un = sum(r.status == "unusable" for r in ordered)
    tot_b = sum(r.n_breaths for r in ordered)
    tot_b_pass = sum(r.n_qc_pass for r in ordered)
    med_sqi = float(np.nanmedian(df["sqi_mean"])) if df["sqi_mean"].notna().any() else np.nan
    med_bpm = float(np.nanmedian(df["median_rate_bpm"])) if df["median_rate_bpm"].notna().any() else np.nan

    overview_b64 = _fig_to_b64(
        render_cohort_contact_sheet(
            ordered,
            kind="trace",
            max_runs=max_contact_runs,
            title=f"Worst {min(n, max_contact_runs)} of {n} Runs — Capped-Window Breathing Traces",
        )
    )
    spec_sheet_b64 = _fig_to_b64(
        render_cohort_contact_sheet(
            ordered,
            kind="spectrogram",
            max_runs=max_contact_runs,
            title=f"Worst {min(n, max_contact_runs)} of {n} Runs — Full-Run Spectrograms + Continuous SQI",
        )
    )
    psd_sheet_b64 = _fig_to_b64(
        render_cohort_contact_sheet(
            ordered,
            kind="spectral",
            max_runs=max_contact_runs,
            title=f"Worst {min(n, max_contact_runs)} of {n} Runs — Log-Frequency Spectra (f0 vs. phrenic Rate)",
        )
    )
    scatter_b64 = _make_cohort_overview_figure(df, ordered)

    clean_sample_html = ""
    if include_clean_sample and n > max_contact_runs:
        passing = [r for r in ordered if r.status in {"pass", "advisory"}]
        if passing:
            step = max(1, len(passing) // max_contact_runs)
            sample = passing[::step][:max_contact_runs]
            clean_trace_b64 = _fig_to_b64(
                render_cohort_contact_sheet(
                    sample,
                    kind="trace",
                    max_runs=max_contact_runs,
                    title=f"Clean Reference Sample ({len(sample)} of {len(passing)} Passing Runs) — Capped-Window Traces",
                )
            )
            clean_sample_html = (
                "<h2>Clean Reference Sample (Spot-Check)</h2>"
                f'<div class="fig"><img src="data:image/png;base64,{clean_trace_b64}" alt="Clean reference sample"></div>'
            )

    def fmt(val, pat="{:.2f}"):
        if val is None or (isinstance(val, (float, np.floating)) and not np.isfinite(val)):
            return "—"
        return pat.format(val)

    alerts_html = ""
    if alerts:
        items = "".join(f"<li>{html.escape(a)}</li>" for a in alerts)
        alerts_html = f"<div class='callout'><h3>Study-Wide Systemic Alerts</h3><ul>{items}</ul></div>"

    trows = []
    cohort_z_map = dict(zip(df["run_id"], df.get("cohort_rate_z", [np.nan] * len(df)), strict=True))
    for r in ordered:
        badge_cls = {"pass": "b-ok", "advisory": "b-info", "warning": "b-warn", "unusable": "b-bad"}[r.status]
        rid_cell = (
            f'<a href="{html.escape(r.report_path)}">{html.escape(r.run_id)}</a>'
            if r.report_path
            else html.escape(r.run_id)
        )
        cz = cohort_z_map.get(r.run_id, np.nan)
        z_txt = f"{fmt(r.rate_norm_z, '{:+.1f}')} / {fmt(cz, '{:+.1f}')}"
        trows.append(
            f'<tr data-status="{r.status}">'
            f"<td><strong>{rid_cell}</strong></td>"
            f'<td><span class="pill {badge_cls}">{r.status}</span></td>'
            f"<td>{fmt(r.sqi_mean)}</td>"
            f"<td>{r.usable_pct:.1f}%</td>"
            f"<td>{r.clipped_pct:.1f}% / {r.loose_pct:.1f}%</td>"
            f"<td>{r.n_qc_pass}/{r.n_breaths}</td>"
            f"<td>{fmt(r.median_rate_bpm, '{:.1f}')} / {fmt(r.spectral_f0_bpm, '{:.1f}')}</td>"
            f"<td>{z_txt}</td>"
            f"<td>{fmt(r.max_duration_s, '{:.1f} s')}</td>"
            f"<td>{fmt(r.spike_lift_db, '{:+.1f} dB')}</td>"
            f"<td class='warn-col'>{html.escape('; '.join(r.warnings)) or '—'}</td>"
            f"</tr>"
        )

    page_title = title or f"Phrenic Cohort QC Dashboard ({n} recordings)"
    html_doc = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<title>{html.escape(page_title)}</title>
<style>
  body {{ font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif; margin: 0; background: {_BG}; color: {_INK}; line-height: 1.45; }}
  .wrap {{ max-width: 1240px; margin: 0 auto; padding: 24px 28px 48px; }}
  h1 {{ font-size: 22px; margin: 0 0 4px; }}
  h2 {{ font-size: 15.5px; margin: 26px 0 10px; border-bottom: 1px solid #e2e8f0; padding-bottom: 4px; }}
  h3 {{ font-size: 13.5px; margin: 0 0 6px; }}
  .meta {{ font-size: 12.5px; color: {_SLATE}; margin-bottom: 14px; }}
  .chips {{ display: flex; flex-wrap: wrap; gap: 8px; margin: 12px 0 18px; }}
  .chip {{ background: white; border: 1px solid #e2e8f0; border-radius: 8px; padding: 8px 13px; min-width: 135px; }}
  .chip .k {{ font-size: 11px; text-transform: uppercase; letter-spacing: 0.04em; color: {_SLATE}; }}
  .chip .v {{ font-size: 16px; font-weight: 600; margin-top: 2px; }}
  .callout {{ background: #fffbeb; border-left: 4px solid {_AMBER}; padding: 10px 14px; border-radius: 6px; margin: 14px 0; font-size: 13px; }}
  .callout ul {{ margin: 4px 0 0 18px; padding: 0; }}
  .fig {{ background: white; border: 1px solid #e2e8f0; border-radius: 8px; padding: 8px; margin: 10px 0 18px; }}
  .fig img {{ width: 100%; height: auto; display: block; }}
  .controls {{ display: flex; gap: 8px; align-items: center; margin: 8px 0 10px; font-size: 13px; }}
  .controls input, .controls select {{ padding: 5px 8px; border: 1px solid #cbd5e1; border-radius: 6px; font-size: 13px; }}
  table {{ width: 100%; border-collapse: collapse; background: white; border: 1px solid #e2e8f0; border-radius: 8px; overflow: hidden; font-size: 12.2px; }}
  th, td {{ padding: 6px 9px; border-bottom: 1px solid #f1f5f9; text-align: left; vertical-align: top; }}
  th {{ background: #f8fafc; font-weight: 600; color: {_SLATE}; }}
  .warn-col {{ max-width: 320px; color: {_SLATE}; }}
  .pill {{ display: inline-block; padding: 2px 8px; border-radius: 999px; font-size: 11px; font-weight: 600; }}
  .b-ok {{ background: #dcfce7; color: #166534; }}
  .b-info {{ background: #e0f2fe; color: #075985; }}
  .b-warn {{ background: #fef3c7; color: #92400e; }}
  .b-bad {{ background: #fee2e2; color: #991b1b; }}
</style>
</head>
<body>
<div class="wrap">
  <h1>{html.escape(page_title)}</h1>
  <div class="meta">phrenic v{html.escape(__version__)} &middot; Sorted worst-first for rapid cohort triage</div>

  <div class="chips">
    <div class="chip"><div class="k">Total Runs</div><div class="v">{n}</div></div>
    <div class="chip"><div class="k">Pass / Adv / Warn / Bad</div><div class="v">{n_pass} / {n_adv} / {n_warn} / {n_un}</div></div>
    <div class="chip"><div class="k">Clean Breaths Retained</div><div class="v">{tot_b_pass:,} / {tot_b:,} ({100 * tot_b_pass / max(tot_b, 1):.1f}%)</div></div>
    <div class="chip"><div class="k">Cohort Median SQI</div><div class="v">{fmt(med_sqi)}</div></div>
    <div class="chip"><div class="k">Cohort Median Rate</div><div class="v">{fmt(med_bpm, '{:.1f} bpm')}</div></div>
  </div>

  {alerts_html}

  <h2>Cohort Summary Diagnostics</h2>
  <div class="fig"><img src="data:image/png;base64,{scatter_b64}" alt="Cohort summary diagnostics"></div>

  <h2>5×5 Contact Sheet — Capped-Window Breathing Traces (Worst First)</h2>
  <div class="fig"><img src="data:image/png;base64,{overview_b64}" alt="5x5 capped-window traces"></div>

  <h2>5×5 Contact Sheet — Full-Run Spectrograms &amp; Continuous SQI</h2>
  <div class="fig"><img src="data:image/png;base64,{spec_sheet_b64}" alt="5x5 spectrograms and SQI"></div>

  <h2>5×5 Contact Sheet — Log-Frequency Spectra (f0 vs. phrenic Rate)</h2>
  <div class="fig"><img src="data:image/png;base64,{psd_sheet_b64}" alt="5x5 log-frequency spectra"></div>

  {clean_sample_html}

  <h2>Worst-First Triage Table</h2>
  <div class="controls">
    <label>Status:
      <select id="statusFilter" onchange="filterRows()">
        <option value="all">All ({n})</option>
        <option value="unusable">Unusable ({n_un})</option>
        <option value="warning">Warning ({n_warn})</option>
        <option value="advisory">Advisory ({n_adv})</option>
        <option value="pass">Pass ({n_pass})</option>
      </select>
    </label>
    <input id="searchBox" type="text" placeholder="Filter run ID or warning text..." oninput="filterRows()">
  </div>
  <table id="qcTable">
    <thead>
      <tr>
        <th>Run ID</th><th>Status</th><th>SQI</th><th>Usable</th><th>Clip / Loose</th>
        <th>Breaths (QC)</th><th>Rate / f0 (bpm)</th><th>Rate z (Norm / Cohort)</th><th>Max Cycle</th><th>HF Lift</th><th>Warnings</th>
      </tr>
    </thead>
    <tbody>{''.join(trows)}</tbody>
  </table>

  <h2>Reproducibility &amp; Methods Summary</h2>
  <div class="callout" style="background:white; border-left-color:{_TEAL};">
    <p style="margin:0;">{html.escape(methods_txt)}</p>
  </div>
</div>
<script>
function filterRows() {{
  const st = document.getElementById('statusFilter').value;
  const q = document.getElementById('searchBox').value.toLowerCase();
  for (const tr of document.querySelectorAll('#qcTable tbody tr')) {{
    const okSt = (st === 'all') || (tr.dataset.status === st);
    const okQ = !q || tr.textContent.toLowerCase().includes(q);
    tr.style.display = (okSt && okQ) ? '' : 'none';
  }}
}}
</script>
</body>
</html>
"""
    out.write_text(html_doc, encoding="utf-8")
    return out

