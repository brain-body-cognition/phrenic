"""Self-contained routine visual QC HTML reports for phrenic detection runs."""

from __future__ import annotations

import base64
import html
import io
import itertools
from pathlib import Path
from typing import TYPE_CHECKING

import numpy as np
import pandas as pd

from . import __version__
from .detect import AnnotationResult
from .landmarks import _rsa_ac_phase_warning, _segments
from .spectral_qc import compute_spectral_qc, render_spectral_figure

if TYPE_CHECKING:
    from .unified import DetectionResult

_INK = "#0f172a"
_SLATE = "#475569"
_BLUE = "#0284c7"
_VERMILION = "#dc2626"
_TEAL = "#0d9488"
_AMBER = "#d97706"
_VIOLET = "#7c3aed"
_BG = "#faf9f5"


def _fig_to_b64(fig, dpi: int = 140) -> str:
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=dpi, facecolor=fig.get_facecolor())
    return base64.b64encode(buf.getvalue()).decode("ascii")


def _downsample_minmax(t: np.ndarray, y: np.ndarray, max_points: int = 3600) -> tuple[np.ndarray, np.ndarray]:
    """Preserve peaks and spikes when plotting long recordings on a full-run overview."""
    n = len(t)
    if n <= max_points:
        return t, y
    bins = max_points // 2
    edges = np.linspace(0, n, bins + 1, dtype=int)
    extrema = [0]
    for a, b in itertools.pairwise(edges):
        values = y[a:b]
        if np.isfinite(values).any():
            extrema.extend(sorted((a + np.nanargmin(values), a + np.nanargmax(values))))
        else:
            extrema.append(a)
    extrema.append(n - 1)
    return t[extrema], y[extrema]


def _mask_spans(mask: np.ndarray, t: np.ndarray, fs: float) -> list[tuple[float, float]]:
    if not len(mask) or not mask.any():
        return []
    edges = np.r_[0, np.flatnonzero(mask[1:] != mask[:-1]) + 1, len(mask)]
    dt = 1.0 / max(fs, 1e-6)
    return [(float(t[a]), float(t[b - 1]) + dt) for a, b in itertools.pairwise(edges) if mask[a]]


def _select_zoom_windows(
    t: np.ndarray,
    breaths: pd.DataFrame,
    events: pd.DataFrame,
    clip_mask: np.ndarray,
    loose_mask: np.ndarray,
    fs: float,
    worst_anomaly: tuple[str, float, float] | None = None,
    custom_windows: list[tuple[float, float]] | None = None,
) -> list[tuple[str, float, float]]:
    """Choose 3 informative 35 s trace windows: clean median, widest-HDI/flagged, and event/late."""
    t0, t1 = float(t[0]), float(t[-1])
    total = t1 - t0
    win = min(36.0, max(12.0, 0.30 * total))

    if custom_windows:
        return [
            (f"Custom window {i + 1}", max(t0, float(a)), min(t1, float(b)))
            for i, (a, b) in enumerate(custom_windows)
            if min(t1, float(b)) > max(t0, float(a))
        ] or [("Full recording", t0, t1)]

    def clamp_window(center: float) -> tuple[float, float]:
        a = max(t0, min(center - 0.5 * win, t1 - win))
        return a, min(t1, a + win)

    if total <= win * 1.15:
        return [("Full recording", t0, t1)]

    chosen: list[tuple[str, float, float]] = []

    def overlaps_existing(a: float, b: float) -> bool:
        return any(min(b, eb) - max(a, ea) > 0.45 * win for _, ea, eb in chosen)

    # 1. Clean representative window (breath nearest median timing interval half-width).
    if not breaths.empty and "start_s_hdi_lo" in breaths:
        hw = 0.5 * (breaths["start_s_hdi_hi"] - breaths["start_s_hdi_lo"])
        valid = np.isfinite(hw.to_numpy(float))
        if valid.any():
            med_hw = float(np.nanmedian(hw))
            idx = int(np.nanargmin(abs(hw.to_numpy(float) - med_hw)))
            c1 = float(breaths["start_s"].iat[idx])
        else:
            c1 = t0 + 0.25 * total
    else:
        c1 = t0 + 0.25 * total
    # Keep the whole displayed window within one fault-free, continuous span.
    clean_centres = []
    for i, j in _segments(t, ~(clip_mask | loose_mask), fs):
        if t[j - 1] - t[i] >= win:
            clean_centres.append(float(np.clip(c1, t[i] + win / 2, t[j - 1] - win / 2)))
    if clean_centres:
        c1 = min(clean_centres, key=lambda c: abs(c - c1))
        label = "Representative fault-free window"
    else:
        label = "Representative window (no full fault-free span)"
    a1, b1 = clamp_window(c1)
    chosen.append((label, a1, b1))

    # 2. Automatic widest-uncertainty or flagged segment.
    flag_label = "Widest timing interval"
    c2 = t0 + 0.55 * total
    if worst_anomaly is not None:
        w_lbl, wa, wb = worst_anomaly
        span_w = max(win, min(90.0, (wb - wa) + 16.0))
        c_a = max(t0, min(0.5 * (wa + wb) - 0.5 * span_w, t1 - span_w))
        a2, b2 = c_a, min(t1, c_a + span_w)
        chosen.append((w_lbl, a2, b2))
    else:
        if not breaths.empty and "start_s_hdi_lo" in breaths:
            hw_s = 0.5 * (breaths["start_s_hdi_hi"] - breaths["start_s_hdi_lo"]).to_numpy(float)
            hw_p = 0.5 * (breaths["insp_end_s_hdi_hi"] - breaths["insp_end_s_hdi_lo"]).to_numpy(float)
            hw_max = np.fmax(hw_s, hw_p)
            if np.isfinite(hw_max).any():
                best_i = int(np.nanargmax(hw_max))
                c2 = float(breaths["start_s"].iat[best_i])
                flag_label = f"Auto-flagged: widest Nominal 90% timing interval (+/-{1000 * hw_max[best_i]:.0f} ms)"
        if clip_mask.any():
            spans = _mask_spans(clip_mask, t, fs)
            if spans:
                ca, cb = max(spans, key=lambda s: s[1] - s[0])
                a_c, b_c = clamp_window(0.5 * (ca + cb))
                if not overlaps_existing(a_c, b_c):
                    c2 = 0.5 * (ca + cb)
                    flag_label = "Auto-flagged: rail-clipped segment"
        a2, b2 = clamp_window(c2)
        if overlaps_existing(a2, b2):
            a2, b2 = clamp_window(t0 + 0.55 * total)
        chosen.append((flag_label, a2, b2))

    # 3. Highlighted respiratory event or late-run window.
    c3 = t0 + 0.80 * total
    ev_label = "Late-recording check"
    if not events.empty:
        priority = events[events["event_type"].isin(["pause_or_hold", "tapering_burst", "sigh", "apnoea_hypopnoea"])]
        if not priority.empty:
            top = priority.sort_values("confidence", ascending=False).iloc[0]
            cand_c = 0.5 * (float(top["onset_s"]) + float(top["end_s"]))
            a_e, b_e = clamp_window(cand_c)
            if not overlaps_existing(a_e, b_e):
                c3 = cand_c
                ev_label = f"Highlighted event: {top['event_type']} ({top['subtype']})"
    a3, b3 = clamp_window(c3)
    if overlaps_existing(a3, b3):
        for frac in (0.82, 0.18, 0.50):
            ax, bx = clamp_window(t0 + frac * total)
            if not overlaps_existing(ax, bx):
                a3, b3 = ax, bx
                break
    chosen.append((ev_label, a3, b3))
    return chosen


def _make_timeline_figure(
    t: np.ndarray,
    sig: np.ndarray,
    fs: float,
    breaths: pd.DataFrame,
    events: pd.DataFrame,
    clip_mask: np.ndarray,
    loose_mask: np.ndarray,
    sensor: str,
) -> str:
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    fig = Figure(figsize=(11.5, 3.6), layout="constrained", facecolor="white")
    FigureCanvasAgg(fig)
    has_hdi = not breaths.empty and "start_s_hdi_lo" in breaths
    if has_hdi:
        ax, ax_u = fig.subplots(2, 1, sharex=True, gridspec_kw={"height_ratios": [3.0, 1.1]})
    else:
        ax = fig.subplots(1, 1)
        ax_u = None

    td, yd = _downsample_minmax(t, sig)
    ax.plot(td, yd, color=_INK, lw=0.8, zorder=3)
    # Use robust percentile y-limits when isolated extreme spikes would flatten the overview.
    fin = yd[np.isfinite(yd)]
    if fin.size >= 20:
        q01, q99 = float(np.quantile(fin, 0.01)), float(np.quantile(fin, 0.99))
        q_span = max(q99 - q01, 1e-9)
        full_span = float(np.max(fin) - np.min(fin))
        if full_span > 3.0 * q_span:
            y_lo = q01 - 0.35 * q_span
            y_hi = q99 + 0.35 * q_span
            ax.set_ylim(y_lo, y_hi)
            hi_t = td[np.isfinite(yd) & (yd > y_hi)]
            lo_t = td[np.isfinite(yd) & (yd < y_lo)]
            if len(hi_t):
                ax.scatter(hi_t, np.full_like(hi_t, y_hi - 0.03 * q_span), marker="^", s=16, color=_VERMILION, zorder=6, label="Off-scale spike")
            if len(lo_t):
                ax.scatter(lo_t, np.full_like(lo_t, y_lo + 0.03 * q_span), marker="v", s=16, color=_VERMILION, zorder=6)

    # Shaded fault & event spans.
    used_labels: set[str] = set()

    def shade(a: float, b: float, color: str, alpha: float, label: str):
        lbl = label if label not in used_labels else None
        if lbl:
            used_labels.add(label)
        ax.axvspan(a, b, color=color, alpha=alpha, lw=0, label=lbl, zorder=1)

    for a, b in _mask_spans(clip_mask, t, fs):
        shade(a, b, _VERMILION, 0.24, "Rail clip")
    for a, b in _mask_spans(loose_mask, t, fs):
        shade(a, b, "#64748b", 0.22, "Loose / dropout")

    ev_styles = {
        "sigh": (_TEAL, 0.18, "Sigh"),
        "tapering_burst": (_VIOLET, 0.16, "Tapering burst"),
        "pause_or_hold": (_BLUE, 0.22, "Pause / hold"),
        "apnoea_hypopnoea": ("#1d4ed8", 0.24, "Apnoea / hypopnoea"),
        "periodic_breathing": (_AMBER, 0.14, "Periodic breathing"),
        "swallow_or_motion": (_AMBER, 0.25, "Motion / transient"),
    }
    if not events.empty:
        for row in events.itertuples():
            if row.event_type in ev_styles:
                col, al, lbl = ev_styles[row.event_type]
                shade(float(row.onset_s), float(row.end_s), col, al, lbl)

    ax.set_title(f"Full-run timeline ({sensor})", loc="left", fontsize=10.5, weight="bold", color=_INK)
    ax.set_ylabel("Signal", fontsize=8.5, color=_SLATE)
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(labelsize=8, colors=_SLATE)
    if used_labels:
        ax.legend(loc="upper right", ncol=min(6, len(used_labels)), fontsize=7.5, frameon=True, facecolor="white", framealpha=0.88)

    if ax_u is not None:
        hw_ms = 500.0 * (breaths["start_s_hdi_hi"].to_numpy(float) - breaths["start_s_hdi_lo"].to_numpy(float))
        bt = breaths["start_s"].to_numpy(float)
        ax_u.fill_between(bt, 0, hw_ms, color=_BLUE, alpha=0.18)
        ax_u.plot(bt, hw_ms, color=_BLUE, lw=1.0)
        ax_u.set_ylabel("Timing half-width (ms)", fontsize=8, color=_SLATE)
        ax_u.set_xlabel("Time (s)", fontsize=8.5, color=_SLATE)
        ax_u.spines[["top", "right"]].set_visible(False)
        ax_u.tick_params(labelsize=8, colors=_SLATE)
    else:
        ax.set_xlabel("Time (s)", fontsize=8.5, color=_SLATE)
    ax.set_xlim(float(t[0]), float(t[-1]))
    return _fig_to_b64(fig)


def _make_zoom_figure(
    t: np.ndarray,
    sig: np.ndarray,
    fs: float,
    breaths: pd.DataFrame,
    events: pd.DataFrame,
    clip_mask: np.ndarray,
    loose_mask: np.ndarray,
    worst_anomaly: tuple[str, float, float] | None = None,
    custom_windows: list[tuple[float, float]] | None = None,
) -> str:
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    windows = _select_zoom_windows(
        t, breaths, events, clip_mask, loose_mask, fs,
        worst_anomaly=worst_anomaly, custom_windows=custom_windows,
    )
    fig = Figure(figsize=(11.5, 2.55 * len(windows)), layout="constrained", facecolor="white")
    FigureCanvasAgg(fig)
    axes = fig.subplots(len(windows), 1)
    if len(windows) == 1:
        axes = [axes]

    has_hdi = not breaths.empty and "start_s_hdi_lo" in breaths
    for idx, (ax, (label, a, b)) in enumerate(zip(axes, windows)):
        m = (t >= a) & (t <= b)
        tw, yw = t[m], sig[m]
        if len(tw) >= 2:
            ax.plot(tw, yw, color=_INK, lw=1.15, zorder=3, label="Waveform")
            ok = np.isfinite(yw)
            if ok.any():
                y_lo, y_hi = float(np.nanmin(yw)), float(np.nanmax(yw))
                pad = 0.14 * max(y_hi - y_lo, 1e-6)
                ax.set_ylim(y_lo - pad, y_hi + pad)

        for sa, sb in _mask_spans(clip_mask[m], tw, fs) if len(tw) else []:
            ax.axvspan(sa, sb, color=_VERMILION, alpha=0.18, lw=0, zorder=1)
        for sa, sb in _mask_spans(loose_mask[m], tw, fs) if len(tw) else []:
            ax.axvspan(sa, sb, color="#64748b", alpha=0.18, lw=0, zorder=1)

        if not breaths.empty and len(tw) >= 2:
            sub = breaths[(breaths["end_s"] >= a) & (breaths["start_s"] <= b)]
            st = sub["start_s"].to_numpy(float)
            pk = sub["insp_end_s"].to_numpy(float)
            st_in = st[(st >= a) & (st <= b)]
            pk_in = pk[(pk >= a) & (pk <= b)]
            if len(st_in):
                ax.scatter(
                    st_in, np.interp(st_in, tw, yw),
                    color=_BLUE, s=34, zorder=5, label="Onset / trough (start_s)" if idx == 0 else None,
                )
            if len(pk_in):
                ax.scatter(
                    pk_in, np.interp(pk_in, tw, yw),
                    color=_VERMILION, marker="s", s=28, zorder=5, label="Peak / insp_end_s" if idx == 0 else None,
                )
            if has_hdi:
                for row in sub.itertuples():
                    if a <= row.start_s <= b and np.isfinite(row.start_s_hdi_lo) and np.isfinite(row.start_s_hdi_hi):
                        ax.axvspan(
                            max(a, row.start_s_hdi_lo), min(b, row.start_s_hdi_hi),
                            color=_BLUE, alpha=0.16, lw=0, zorder=2,
                        )
                    if a <= row.insp_end_s <= b and np.isfinite(row.insp_end_s_hdi_lo) and np.isfinite(row.insp_end_s_hdi_hi):
                        ax.axvspan(
                            max(a, row.insp_end_s_hdi_lo), min(b, row.insp_end_s_hdi_hi),
                            color=_VERMILION, alpha=0.14, lw=0, zorder=2,
                        )
                if idx == 0:
                    ax.axvspan(a, a, color=_BLUE, alpha=0.22, label="Onset interval")
                    ax.axvspan(a, a, color=_VERMILION, alpha=0.20, label="Peak interval")

        ax.set_title(f"{label}  ({a:.1f}–{b:.1f} s)", loc="left", fontsize=9.8, weight="bold", color=_INK)
        ax.set_ylabel("Signal", fontsize=8.5, color=_SLATE)
        ax.set_xlim(a, b)
        ax.spines[["top", "right"]].set_visible(False)
        ax.tick_params(labelsize=8, colors=_SLATE)
        if idx == 0:
            ax.legend(loc="upper right", ncol=5, fontsize=7.6, frameon=True, facecolor="white", framealpha=0.90)

    axes[-1].set_xlabel("Time (s)", fontsize=8.5, color=_SLATE)
    return _fig_to_b64(fig)


def _make_summary_figure(breaths: pd.DataFrame) -> str | None:
    if breaths.empty:
        return None
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    fig = Figure(figsize=(11.5, 2.85), layout="constrained", facecolor="white")
    FigureCanvasAgg(fig)
    ax1, ax2, ax3 = fig.subplots(1, 3)

    durs = breaths["duration_s"].to_numpy(float)
    durs = durs[np.isfinite(durs)]
    if len(durs):
        ax1.hist(durs, bins=min(24, max(6, len(durs) // 3)), color=_BLUE, alpha=0.75, edgecolor="white")
        med = float(np.median(durs))
        ax1.axvline(med, color=_INK, ls="--", lw=1.2)
        ax1.set_title(f"Breath duration (med {med:.2f} s)", loc="left", fontsize=9.5, weight="bold", color=_INK)
        ax1.set_xlabel("Duration (s)", fontsize=8.5, color=_SLATE)
        ax1.set_ylabel("Breaths", fontsize=8.5, color=_SLATE)

    if "start_s_hdi_lo" in breaths:
        hw_s = 500.0 * (breaths["start_s_hdi_hi"] - breaths["start_s_hdi_lo"]).to_numpy(float)
        hw_p = 500.0 * (breaths["insp_end_s_hdi_hi"] - breaths["insp_end_s_hdi_lo"]).to_numpy(float)
        hw_s = hw_s[np.isfinite(hw_s)]
        hw_p = hw_p[np.isfinite(hw_p)]
        if len(hw_s):
            ax2.hist(hw_s, bins=min(20, max(6, len(hw_s) // 3)), color=_BLUE, alpha=0.60, edgecolor="white", label=f"Onset (±{np.median(hw_s):.0f} ms)")
        if len(hw_p):
            ax2.hist(hw_p, bins=min(20, max(6, len(hw_p) // 3)), color=_VERMILION, alpha=0.45, edgecolor="white", label=f"Peak (±{np.median(hw_p):.0f} ms)")
        ax2.set_title("Nominal 90% timing interval half-width", loc="left", fontsize=9.5, weight="bold", color=_INK)
        ax2.set_xlabel("Half-width (±ms)", fontsize=8.5, color=_SLATE)
        ax2.legend(fontsize=7.5, frameon=False)

    ie = breaths["ie_ratio"].to_numpy(float)
    ie = ie[np.isfinite(ie) & (ie > 0) & (ie < 5)]
    if len(ie):
        ax3.hist(ie, bins=min(20, max(6, len(ie) // 3)), color=_TEAL, alpha=0.75, edgecolor="white")
        med_ie = float(np.median(ie))
        ax3.axvline(med_ie, color=_INK, ls="--", lw=1.2)
        ax3.set_title(f"I:E ratio (med {med_ie:.2f})", loc="left", fontsize=9.5, weight="bold", color=_INK)
        ax3.set_xlabel("Ti / Te", fontsize=8.5, color=_SLATE)

    for ax in (ax1, ax2, ax3):
        ax.spines[["top", "right"]].set_visible(False)
        ax.tick_params(labelsize=8, colors=_SLATE)
    return _fig_to_b64(fig)


def save_detection_report(
    result: DetectionResult | AnnotationResult,
    output_path: str | Path,
    *,
    signal: np.ndarray | None = None,
    fs: float | None = None,
    time_s: np.ndarray | None = None,
    title: str | None = None,
    windows: list[tuple[float, float]] | None = None,
) -> Path:
    """Write a fast, self-contained HTML visual QC report for a single recording."""
    out = Path(output_path)
    out.parent.mkdir(parents=True, exist_ok=True)

    is_unified = hasattr(result, "primary_channel") and hasattr(result, "channel_qc")
    if is_unified:
        primary_channel = result.primary_channel
        sensor = result.primary_sensor
        channels_supplied = result.channels_supplied
        warnings_list = list(result.warnings)
        advisories_list = list(getattr(result, "advisories", ()))
        abstentions_list = list(result.abstentions)
        qc_summary = dict(getattr(result, "qc_summary", {}) or {})
        channel_qc = result.channel_qc
        sig = result.primary_signal if signal is None else np.asarray(signal, float)
        t = result.primary_time_s if time_s is None else np.asarray(time_s, float)
        rate_hz = result.primary_fs if fs is None else float(fs)
        cardiac_resp = result.cardiac_resp
    else:
        sensor = str(result.summary.get("source_sensor", "belt"))
        primary_channel = sensor
        channels_supplied = (sensor,)
        warnings_list = []
        advisories_list = []
        abstentions_list = []
        qc_summary = dict(result.summary.get("qc_summary", {}) or {})
        channel_qc = {}
        cardiac_resp = None
        rate_hz = float(fs if fs is not None else result.summary.get("sampling_rate_hz", 1.0))
        t = np.asarray(result.traces["time_s"] if time_s is None else time_s, float)
        if signal is not None:
            sig = np.asarray(signal, float)
        else:
            sig = np.full(len(t), np.nan)
        clip_pct_raw = 100.0 * float(result.landmarks.clip_mask.mean())
        loose_pct_raw = 100.0 * float(result.landmarks.loose_mask.mean())
        if clip_pct_raw > 0.1:
            warnings_list.append(f"Rail clipping on {clip_pct_raw:.1f}% of samples.")
        if loose_pct_raw > 1.0:
            warnings_list.append(f"Loose strap or signal dropout on {loose_pct_raw:.1f}% of recording.")
        rsa_warn = _rsa_ac_phase_warning(sensor, result.polarity.polarity, result.polarity.evidence)
        if rsa_warn is not None:
            warnings_list.append(rsa_warn)
        if result.polarity.status == "unknown":
            abstentions_list.append("Belt polarity unresolved — cycle timing retained in instrument orientation.")
        if sensor != "airflow":
            abstentions_list.append("No calibrated airflow supplied — physical tidal volume (vt_l) omitted.")

    breaths = result.breaths
    events = result.events
    clip_mask = result.landmarks.clip_mask
    loose_mask = result.landmarks.loose_mask
    pol = result.polarity

    # Align waveform orientation for plotting when polarity is known negative.
    plot_sig = sig * (pol.polarity if pol.polarity in (-1, 1) else 1) if len(sig) else sig

    has_wave = len(plot_sig) >= 2 and np.isfinite(plot_sig).any() and len(t) == len(plot_sig)
    timeline_b64 = (
        _make_timeline_figure(t, plot_sig, rate_hz, breaths, events, clip_mask, loose_mask, primary_channel)
        if has_wave
        else None
    )
    spectral_qc = getattr(result, "spectral_qc", None)
    if spectral_qc is None and has_wave:
        spectral_qc = compute_spectral_qc(
            plot_sig,
            rate_hz,
            time_s=t,
            clip_mask=clip_mask,
            loose_mask=loose_mask,
        )
    spectral_b64 = (
        _fig_to_b64(
            render_spectral_figure(
                spectral_qc,
                breaths,
                signal_trace=plot_sig if has_wave else None,
                time_s=t if has_wave else None,
                clip_mask=clip_mask if has_wave else None,
                loose_mask=loose_mask if has_wave else None,
                primary_label=primary_channel,
            )
        )
        if spectral_qc is not None
        else None
    )
    zoom_b64 = (
        _make_zoom_figure(
            t, plot_sig, rate_hz, breaths, events, clip_mask, loose_mask,
            worst_anomaly=qc_summary.get("worst_anomaly_window"),
            custom_windows=windows,
        )
        if has_wave
        else None
    )
    summary_b64 = _make_summary_figure(breaths)

    usable_pct = 100.0 * (1.0 - float(loose_mask.mean())) if len(loose_mask) else 0.0
    clip_pct = 100.0 * float(clip_mask.mean()) if len(clip_mask) else 0.0
    loose_pct = 100.0 * float(loose_mask.mean()) if len(loose_mask) else 0.0
    motion_pct = 100.0 * float(result.scores.get("motion_fraction") or 0.0)
    duration_s = float(t[-1] - t[0]) if len(t) > 1 else 0.0

    # Status badge.
    if cardiac_resp is not None and cardiac_resp.timing_abstained:
        badge_text, badge_cls = "Timing Abstained", "badge-warn"
    elif warnings_list or clip_pct > 2.0 or loose_pct > 10.0:
        badge_text, badge_cls = "Check Warnings", "badge-warn"
    elif advisories_list:
        badge_text, badge_cls = "Check Advisories", "badge-info"
    else:
        badge_text, badge_cls = "QC Pass", "badge-ok"

    # Polarity display.
    rsa_val = pol.evidence.get("rsa_alignment") if pol.evidence else None
    rsa_lag = pol.evidence.get("rsa_phase_lag_s") if pol.evidence else None
    pol_str = f"{pol.status} ({pol.polarity:+d})" if pol.polarity in (-1, 1) else pol.status
    if rsa_val is not None and rsa_val != 0.0:
        pol_str += f" · RSA {rsa_val:+.2f} (conf {pol.confidence:.2f})"
    elif pol.status == "inferred":
        pol_str += f" (conf {pol.confidence:.2f})"
    if rsa_lag is not None and np.isfinite(rsa_lag):
        pol_str += f" · RSA lag {1000.0 * rsa_lag:+.0f} ms"

    # Summary numbers.
    n_breaths = len(breaths)
    if n_breaths:
        med_rate = float(np.nanmedian(breaths["inst_rate_bpm"]))
        med_ie = float(np.nanmedian(breaths["ie_ratio"]))
        med_pk_dw = float(np.nanmedian(breaths["peak_dwell_s"]))
        med_tr_dw = float(np.nanmedian(breaths["trough_dwell_s"]))
        hdi_s_ms = (
            float(np.nanmedian(500.0 * (breaths["start_s_hdi_hi"] - breaths["start_s_hdi_lo"])))
            if "start_s_hdi_lo" in breaths
            else np.nan
        )
        hdi_p_ms = (
            float(np.nanmedian(500.0 * (breaths["insp_end_s_hdi_hi"] - breaths["insp_end_s_hdi_lo"])))
            if "insp_end_s_hdi_lo" in breaths
            else np.nan
        )
    else:
        med_rate = result.scores.get("derived_rate_bpm") or np.nan
        med_ie = med_pk_dw = med_tr_dw = hdi_s_ms = hdi_p_ms = np.nan

    def fmt(val, pattern="{:.2f}", dash="—"):
        if val is None or (isinstance(val, (float, np.floating)) and not np.isfinite(val)):
            return dash
        return pattern.format(val)

    # Warnings / abstentions HTML.
    notices_html = ""
    if warnings_list or advisories_list or abstentions_list:
        items = "".join(f"<li><strong>Warning:</strong> {html.escape(w)}</li>" for w in warnings_list)
        items += "".join(f"<li><strong>Advisory:</strong> {html.escape(a)}</li>" for a in advisories_list)
        items += "".join(f"<li><strong>Abstention:</strong> {html.escape(a)}</li>" for a in abstentions_list)
        notices_html = f"<div class='callout'><h3>Quality Control Notices</h3><ul>{items}</ul></div>"

    # Channel QC table.
    qc_html = ""
    if channel_qc:
        rows = []
        for k, q in channel_qc.items():
            rows.append(
                f"<tr><td><code>{html.escape(k)}</code></td><td>{html.escape(str(q['sensor']))}</td>"
                f"<td>{q['fs_hz']:.1f} Hz</td><td>{100 * q['usable_fraction']:.1f}%</td>"
                f"<td>{100 * q['clip_fraction']:.1f}%</td><td>{100 * q['loose_fraction']:.1f}%</td>"
                f"<td>{'Yes' if q['usable'] else 'No'}</td></tr>"
            )
        qc_html = (
            "<h2>Channel Quality Control</h2>"
            "<table><thead><tr><th>Channel</th><th>Type</th><th>Rate</th><th>Usable</th>"
            "<th>Clipped</th><th>Loose</th><th>Active</th></tr></thead>"
            f"<tbody>{''.join(rows)}</tbody></table>"
        )

    # Events & probabilities table.
    ev_rows = []
    if not events.empty:
        for row in events.head(40).itertuples():
            ev_rows.append(
                f"<tr><td>{html.escape(str(row.event_type))}</td><td>{html.escape(str(row.subtype))}</td>"
                f"<td>{row.onset_s:.2f} s</td><td>{row.duration_s:.2f} s</td>"
                f"<td>{fmt(row.confidence, '{:.2f}')}</td><td>{html.escape(str(row.evidence_tier))}</td></tr>"
            )
    events_html = (
        "<table><thead><tr><th>Event</th><th>Subtype</th><th>Onset</th><th>Duration</th>"
        "<th>Confidence</th><th>Evidence Tier</th></tr></thead>"
        f"<tbody>{''.join(ev_rows)}</tbody></table>"
        if ev_rows
        else "<p class='muted'>No respiratory events or transient faults flagged in this recording.</p>"
    )

    # Calibrated run-level consensus probabilities & Tobit depth HDIs.
    extra_notes = []
    bp = result.scores.get("burst_consensus_prob")
    sp = result.scores.get("sigh_consensus_prob")
    if bp is not None or sp is not None:
        extra_notes.append(
            f"Calibrated HCP consensus probabilities — P(tapering burst present): <strong>{fmt(bp, '{:.2f}')}</strong> · "
            f"P(deep breath/sigh present): <strong>{fmt(sp, '{:.2f}')}</strong>."
        )
    if cardiac_resp is not None and cardiac_resp.rate_bpm is not None:
        extra_notes.append(
            f"Cardiac-derived respiratory rate: <strong>{cardiac_resp.rate_bpm:.1f} bpm</strong> "
            f"(spectral interval [{cardiac_resp.rate_bpm_hdi_lo:.1f}, {cardiac_resp.rate_bpm_hdi_hi:.1f}] bpm; "
            f"modulation quality {cardiac_resp.snr:.2f}, HR {fmt(cardiac_resp.heart_rate_bpm, '{:.0f}')} bpm)."
        )
    for cd in result.summary.get("clipped_depth_hdis", []):
        extra_notes.append(
            f"Tobit clipped sigh ({cd['onset_s']:.1f}–{cd['end_s']:.1f} s): reconstructed depth "
            f"<strong>{cd['depth_ratio_mean']:.2f}×</strong> tidal "
            f"(90% equal-tailed interval [{cd['depth_ratio_hdi_lo']:.2f}×, {cd['depth_ratio_hdi_hi']:.2f}×], "
            f"P(deep)={cd['p_deep_breath']:.2f})."
        )
    extra_html = "".join(f"<p class='note'>{n}</p>" for n in extra_notes)

    n_qc_pass = qc_summary.get("n_qc_pass")
    max_dur_val = qc_summary.get("max_duration_s", float(np.nanmax(breaths["duration_s"])) if n_breaths else np.nan)
    max_amp_val = qc_summary.get("max_amplitude_ratio", np.nan)
    rate_z_val = qc_summary.get("rate_norm_z", np.nan)
    sqi_mean_val = qc_summary.get("sqi_mean", spectral_qc.sqi_mean if spectral_qc is not None else np.nan)
    f0_bpm_val = qc_summary.get(
        "spectral_f0_bpm", (60.0 * spectral_qc.f0_hz) if (spectral_qc is not None and spectral_qc.f0_hz > 0) else np.nan
    )
    breaths_chip = f"{n_qc_pass}/{n_breaths} pass" if n_qc_pass is not None else str(n_breaths)
    rate_chip = fmt(med_rate, "{:.1f} bpm")
    if rate_z_val is not None and np.isfinite(rate_z_val):
        rate_chip += f" (z={rate_z_val:+.1f})"
    extremes_chip = f"{fmt(max_dur_val, '{:.1f} s')} / {fmt(max_amp_val, '{:.1f}×')}"
    sqi_chip = f"{fmt(sqi_mean_val, '{:.2f}')} / {fmt(f0_bpm_val, '{:.1f} bpm')}"

    page_title = title or f"Phrenic Detection QC — {primary_channel}"
    html_doc = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<title>{html.escape(page_title)}</title>
<style>
  body {{ font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif; margin: 0; background: {_BG}; color: {_INK}; line-height: 1.45; }}
  .wrap {{ max-width: 1120px; margin: 0 auto; padding: 24px 28px 48px; }}
  .header {{ display: flex; justify-content: space-between; align-items: flex-start; border-bottom: 1px solid #e2e8f0; padding-bottom: 14px; margin-bottom: 18px; }}
  h1 {{ font-size: 21px; margin: 0 0 6px; }}
  h2 {{ font-size: 15px; margin: 24px 0 10px; color: {_INK}; border-bottom: 1px solid #e2e8f0; padding-bottom: 4px; }}
  h3 {{ font-size: 13.5px; margin: 0 0 6px; }}
  .meta {{ font-size: 12.5px; color: {_SLATE}; }}
  .badge {{ padding: 4px 11px; border-radius: 999px; font-size: 12px; font-weight: 600; white-space: nowrap; }}
  .badge-ok {{ background: #dcfce7; color: #166534; }}
  .badge-warn {{ background: #fef3c7; color: #92400e; }}
  .badge-info {{ background: #e0f2fe; color: #075985; }}
  .chips {{ display: flex; flex-wrap: wrap; gap: 8px; margin: 12px 0 16px; }}
  .chip {{ background: white; border: 1px solid #e2e8f0; border-radius: 8px; padding: 8px 12px; min-width: 120px; }}
  .chip .k {{ font-size: 11px; text-transform: uppercase; letter-spacing: 0.04em; color: {_SLATE}; }}
  .chip .v {{ font-size: 16px; font-weight: 600; margin-top: 2px; }}
  .callout {{ background: #fffbeb; border-left: 4px solid {_AMBER}; padding: 10px 14px; border-radius: 6px; margin: 14px 0; font-size: 13px; }}
  .callout ul {{ margin: 4px 0 0 18px; padding: 0; }}
  .fig {{ background: white; border: 1px solid #e2e8f0; border-radius: 8px; padding: 8px; margin: 10px 0 16px; }}
  .fig img {{ width: 100%; height: auto; display: block; }}
  table {{ width: 100%; border-collapse: collapse; background: white; border: 1px solid #e2e8f0; border-radius: 8px; overflow: hidden; font-size: 12.5px; }}
  th, td {{ padding: 7px 10px; border-bottom: 1px solid #f1f5f9; text-align: left; }}
  th {{ background: #f8fafc; font-weight: 600; color: {_SLATE}; }}
  .muted {{ color: {_SLATE}; font-size: 13px; }}
  .note {{ font-size: 13px; color: {_INK}; background: white; border-left: 3px solid {_TEAL}; padding: 8px 12px; margin: 8px 0; border-radius: 4px; }}
</style>
</head>
<body>
<div class="wrap">
  <div class="header">
    <div>
      <h1>{html.escape(page_title)}</h1>
      <div class="meta">
        phrenic v{html.escape(__version__)} &middot;
        Primary timing: <strong>{html.escape(primary_channel)}</strong> ({rate_hz:.1f} Hz, {duration_s:.1f} s) &middot;
        Channels: {html.escape(", ".join(channels_supplied))} &middot;
        Polarity: <strong>{html.escape(pol_str)}</strong>
      </div>
    </div>
    <span class="badge {badge_cls}">{badge_text}</span>
  </div>

  <div class="chips">
    <div class="chip"><div class="k">Usable</div><div class="v">{usable_pct:.1f}%</div></div>
    <div class="chip"><div class="k">Clipped / Loose / Motion</div><div class="v">{clip_pct:.1f}% / {loose_pct:.1f}% / {motion_pct:.1f}%</div></div>
    <div class="chip"><div class="k">Spectral SQI / f0</div><div class="v">{sqi_chip}</div></div>
    <div class="chip"><div class="k">Breaths (QC Pass)</div><div class="v">{breaths_chip}</div></div>
    <div class="chip"><div class="k">Median Rate (Norm z)</div><div class="v">{rate_chip}</div></div>
    <div class="chip"><div class="k">Max Cycle / Max Amp</div><div class="v">{extremes_chip}</div></div>
    <div class="chip"><div class="k">Nominal 90% timing interval</div><div class="v">±{fmt(hdi_s_ms, '{:.0f}')} / ±{fmt(hdi_p_ms, '{:.0f}')} ms</div></div>
    <div class="chip"><div class="k">I:E / Dwell (pk, tr)</div><div class="v">{fmt(med_ie, '{:.2f}')} ({fmt(med_pk_dw, '{:.2f}')}, {fmt(med_tr_dw, '{:.2f}')} s)</div></div>
  </div>

  {notices_html}
  {extra_html}

  <h2>Full-Run Overview</h2>
  {f'<div class="fig"><img src="data:image/png;base64,{timeline_b64}" alt="Full-run timeline"></div>' if timeline_b64 else '<p class="muted">Raw waveform not attached; pass signal=... to render timeline plots.</p>'}

  <h2>Time–Frequency &amp; Spectral Diagnostics</h2>
  {f'<div class="fig"><img src="data:image/png;base64,{spectral_b64}" alt="Time-frequency spectrogram, SQI, and log-frequency PSD"></div>' if spectral_b64 else '<p class="muted">Recording too short or low sampling rate for spectral diagnostics.</p>'}

  <h2>Zoomed Trace Windows (Peaks, Troughs, &amp; Nominal 90% timing intervals)</h2>
  {f'<div class="fig"><img src="data:image/png;base64,{zoom_b64}" alt="Zoomed windows"></div>' if zoom_b64 else '<p class="muted">No waveform trace available for zoomed windows.</p>'}

  <h2>Breath &amp; Uncertainty Distributions</h2>
  {f'<div class="fig"><img src="data:image/png;base64,{summary_b64}" alt="Run summary"></div>' if summary_b64 else '<p class="muted">No complete breath cycles available for summary distributions.</p>'}

  {qc_html}

  <h2>Detected Events &amp; Transients</h2>
  {events_html}
</div>
</body>
</html>
"""
    out.write_text(html_doc, encoding="utf-8")
    return out

