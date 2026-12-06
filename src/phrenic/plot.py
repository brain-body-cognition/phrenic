"""Overview figures for coupled Phrenic simulations."""

from __future__ import annotations

from pathlib import Path

import numpy as np

_TEAL = "#17698d"
_ORANGE = "#b85d19"
_INK = "#334155"


def save_simulation_figure(sim: dict, output_path: str | Path) -> Path:
    """Plot the coupled sensor recordings on their native clocks."""
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig = Figure(figsize=(10, 7.8), layout="constrained")
    FigureCanvasAgg(fig)
    axes = fig.subplots(5, 1, sharex=True)
    time, params = sim["time_s"], sim["params"]
    flow, belts, pressure, mri, ecg = axes
    flow.axhline(0, color=_INK, alpha=.5, ls="--", lw=.65)
    flow.plot(time, sim["flow_l_s"], color=_TEAL, lw=1)
    offset = np.median(sim["rip_volume"]) - np.median(sim["ac_belt"])
    belts.plot(time, sim["rip_volume"], color=_TEAL, lw=1.25, label="DC RIP")
    if "rip_chest_volume" in sim and "rip_abdomen_volume" in sim:
        belts.plot(time, sim["rip_chest_volume"], color="#64748b", lw=.75, ls="--",
                   alpha=.8, label="Ribcage")
        belts.plot(time, sim["rip_abdomen_volume"], color="#0284c7", lw=.75, ls=":",
                   alpha=.85, label="Abdomen")
    belts.plot(time, sim["ac_belt"] + offset, color=_ORANGE, lw=.85, label="AC belt (median aligned)")
    pressure.plot(time, sim["nasal_pressure"], color=_TEAL, lw=.95)
    mri.plot(sim["mri_subtr_time_s"], sim["mri_subtr_pe_mm"], color=_TEAL, lw=1.2, label="Sub-TR shots")
    mri.plot(sim["mri_vol_time_s"], sim["mri_vol_pe_mm"], "o--", color=_ORANGE, lw=.85,
             ms=3, label="Once per volume")
    ecg.plot(sim["ecg_time_s"], sim["ecg"], color=_INK, lw=.65)

    for ax, heading, units in zip(
        axes, ("Airway flow", "Chest expansion", "Nasal cannula pressure",
               "MRI phase-encoding displacement", "Chest ECG"),
        ("L/s", "L or a.u.", "a.u.", "mm", "a.u."), strict=True,
    ):
        ax.set_title(heading, loc="left", color=_INK, weight="bold", fontsize=11)
        ax.set_ylabel(units, color=_INK, fontsize=9)
        ax.spines[["top", "right"]].set_visible(False)
        ax.spines[["left", "bottom"]].set_color("#aab3bf")
        ax.tick_params(labelsize=8, colors=_INK)
    for ax in (belts, mri):
        ncols = 4 if (ax is belts and "rip_chest_volume" in sim) else 2
        ax.legend(loc="lower right", bbox_to_anchor=(1, 1), ncol=ncols, frameon=False, fontsize=8)

    events = [(a, b, "Sigh", _ORANGE) for a, b in sim["sigh_windows_s"]]
    for key, label, colour in (("hold_intervals_s", "Hold", _TEAL), ("loose_intervals_s", "Loose strap", _INK)):
        events.extend((a, a + d, label, colour) for a, d in params[key])
    duration = params["duration_s"]
    labels = set()
    positions = []
    for start, end, label, colour in sorted(events):
        for ax in axes:
            ax.axvspan(start, end, color=colour, alpha=.09, lw=0, zorder=0)
        if label in labels:
            continue
        labels.add(label)
        x = np.clip((start + end) / (2 * duration), .045, .955)
        occupied = {lane for previous, lane in positions if abs(x - previous) < .11}
        level = next(lane for lane in range(3) if lane not in occupied)
        positions.append((x, level))
        flow.text(x, .98 - .19 * level, label, transform=flow.transAxes, ha="center",
                  va="top", color=colour, fontsize=8, weight="bold")
    if labels:
        ymin, ymax = flow.get_ylim()
        flow.set_ylim(ymin, ymax + (ymax - ymin) * .28)
    ecg.set(xlabel="Time (s)", xlim=(0, duration))
    fig.savefig(output_path, dpi=180, facecolor="white")
    return output_path
