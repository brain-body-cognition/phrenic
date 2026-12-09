"""Respiratory phase timing on the native sample clock.

Flow is in L/s and inspiration-positive. A capnogram rises on expiration.
Unknown displacement polarity retains an instrument-oriented cycle for timing.
"""

from __future__ import annotations

import itertools
from dataclasses import dataclass

import numpy as np
import pandas as pd
from scipy.integrate import trapezoid
from scipy.ndimage import gaussian_filter1d, maximum_filter1d, minimum_filter1d
from scipy.optimize import brentq
from scipy.signal import butter, find_peaks, hilbert, sosfiltfilt, welch

from .types import Hardware

LANDMARK_COLUMNS = (
    "start_s",
    "insp_start_s",
    "insp_peak_s",
    "insp_end_s",
    "exp_start_s",
    "exp_peak_s",
    "exp_end_s",
    "end_s",
    "duration_s",
    "inst_rate_bpm",
    "ti_s",
    "te_s",
    "peak_dwell_s",
    "trough_dwell_s",
    "duty_cycle",
    "ie_ratio",
    "excursion",
    "vt_l",
    "clipped",
    "polarity_known",
    "source_sensor",
    "segment",
    "tptif_ti",
    "tptef_te",
    "peak_timing_asym",
    "flatness_in",
    "flatness_ex",
    "q_peak_in",
    "q_peak_ex",
    "log_peak_flow_ratio",
    "etco2",
    "etco2_time_s",
    "phase3_slope",
    "start_s_hdi_lo",
    "start_s_hdi_hi",
    "insp_end_s_hdi_lo",
    "insp_end_s_hdi_hi",
)
FLOW_SENSORS = {"airflow", "nasal_pressure"}
SENSORS = FLOW_SENSORS | {"capnogram", "rip", "belt", "ac_belt", "thermistor", "impedance", "mri_b0"}

# Empirical Tier 1 width multipliers. Coverage depends on sensor, reference and cohort.
_HDI_SCALE = {
    "airflow": 1.75,
    "nasal_pressure": 2.00,
    "capnogram": 1.55,
    "thermistor": 2.00,
    "rip": 2.15,
    "belt": 2.25,
    "ac_belt": 2.00,
    "impedance": 1.50,
    "mri_b0": 1.80,
}


@dataclass
class PolarityEstimate:
    polarity: int | None
    status: str
    confidence: float
    evidence: dict[str, float]


@dataclass
class LandmarkResult:
    breaths: pd.DataFrame
    states: np.ndarray
    state_runs: pd.DataFrame
    polarity: PolarityEstimate
    clip_mask: np.ndarray
    loose_mask: np.ndarray
    summary: dict


def _spans(values):
    edges = np.r_[0, np.flatnonzero(values[1:] != values[:-1]) + 1, len(values)]
    return itertools.pairwise(edges)


def _runs(mask):
    return [(a, b) for a, b in _spans(mask) if mask[a]]


def _window(fs, seconds):
    return max(1, round(fs * seconds))


def _inputs(signal, fs, sensor, time_s):
    x = np.asarray(signal, dtype=float)
    if sensor not in SENSORS or not np.isfinite(fs) or fs <= 0 or x.ndim != 1 or not x.size:
        raise ValueError("Expected a respiratory sensor, a nonempty vector and a positive rate")
    t = np.arange(len(x)) / fs if time_s is None else np.asarray(time_s, dtype=float)
    if t.shape != x.shape or not np.isfinite(t).all() or (np.diff(t) <= 0).any():
        raise ValueError("Expected finite, increasing timestamps on the signal grid")
    return x, t


def _segments(t, good, fs):
    for a, b in _runs(good):
        cuts = np.r_[a, a + 1 + np.flatnonzero(np.diff(t[a:b]) > 1.5 / fs), b]
        yield from itertools.pairwise(cuts)


def _mask(supplied, x):
    if supplied is None:
        return np.zeros(len(x), bool)
    out = np.asarray(supplied, bool)
    if out.shape != x.shape:
        raise ValueError("Mask must match primary signal")
    return out.copy()


def _faults(x, t, fs, sensor, clip_mask, loose_mask):
    rail, loose = _mask(clip_mask, x), _mask(loose_mask, x) | ~np.isfinite(x)
    for lo, hi in _segments(t, np.isfinite(x), fs):
        y = x[lo:hi]
        low, high = np.quantile(y, [0.01, 0.99])
        scale = high - low
        if float(np.ptp(y)) <= 1e-9 * max(1.0, float(np.max(np.abs(y)))):
            loose[lo:hi] = True
            continue
        y_min, y_max = float(np.min(y)), float(np.max(y))
        # Digitiser plateaux are equal to machine precision. Real low-flow and
        # CO2 plateaux and DC end-volume dwells can be perfectly flat as well.
        tol = 8 * np.finfo(float).eps * max(abs(y).max(), 1e-12)
        rail_tol = max(tol, 0.005 * scale)
        min_rail_n = 3 if sensor == "ac_belt" else max(3, round(0.05 * fs))
        for i, j in _runs(abs(np.diff(y)) <= tol):
            j += 1
            if j - i < 3:
                continue
            value = y[i]
            # True amplifier rail clipping sits at the segment's actual min/max ceiling,
            # not merely at the 99th percentile where neighbouring samples still rise higher.
            extreme = (value <= y_min + rail_tol) or (value >= y_max - rail_tol)
            left = lo + i
            right = lo + j
            midrange = low + 0.15 * scale < value < high - 0.15 * scale
            # A DC hold can retain its last extremum while the sensor works.
            seconds = (j - i) / fs
            zero_dropout = seconds >= 10 and value == 0 and sensor != "capnogram"
            frozen_belt = seconds >= 4 and (
                sensor == "ac_belt" or midrange and sensor in {"belt", "impedance", "mri_b0"}
            )
            if zero_dropout or frozen_belt:
                loose[left:right] = True
                continue
            if extreme and sensor != "capnogram" and (j - i) >= min_rail_n and (j - i) / fs < 4:
                # A smooth arrival at a volume extremum is physiological.
                # A hard limiter interrupts a moving flank on both edges.
                d = abs(np.diff(y[max(0, i - _window(fs, 0.25)) : min(len(y), j + _window(fs, 0.25))]))
                if (
                    sensor == "ac_belt"
                    or i
                    and j < len(y)
                    and d.size
                    and min(abs(y[i - 1] - value), abs(y[j] - value)) > 0.10 * d.max()
                ):
                    rail[left:right] = True
        if sensor == "ac_belt":
            # A near-silent ADC is distinguishable from a noisy oscillation arrest.
            w = _window(fs, 0.4)
            amp = maximum_filter1d(y, w) - minimum_filter1d(y, w)
            for i, j in _runs(amp < max(tol, scale * 1e-7)):
                if j - i >= fs * 4:
                    loose[lo + i : lo + j] = True
        # Sustained decoupled belt/impedance stretches carry analogue noise (diff != 0)
        # yet collapse >= 14 dB below the recording's clean breathing envelope. Using
        # Schmitt-trigger hysteresis (-14 dB core >= 26 s expanding into -10 dB shoulders
        # with brief < 5 s bumps bridged) masks the full dropout without cutting off early,
        # while preserving bounded voluntary holds and clinical apnoeas (<= 20 s).
        if sensor in {"ac_belt", "belt", "rip", "impedance"} and (hi - lo) >= round(60 * fs):
            ys = gaussian_filter1d(y, max(0.5, fs * 0.18), mode="nearest")
            w4 = _window(fs, 4.0)
            amp4 = maximum_filter1d(ys, w4) - minimum_filter1d(ys, w4)
            amp4_s = gaussian_filter1d(amp4, max(0.5, fs * 1.5), mode="nearest")
            pos_amp = amp4[amp4 > tol]
            if pos_amp.size >= round(20 * fs):
                base_amp = float(np.percentile(pos_amp, 60))
                if base_amp > tol:
                    gain_db = 20.0 * np.log10(np.maximum(amp4_s, tol) / base_amp)
                    core = gain_db < -14.0
                    shoulder = gain_db < -10.0
                    # Bridge brief < 5 s bumps inside a collapsed shoulder or core.
                    bridge_n = round(5.0 * fs)
                    for arr_m in (core, shoulder):
                        for gi, gj in _runs(~arr_m):
                            if 0 < gi and gj < len(arr_m) and (gj - gi) <= bridge_n:
                                arr_m[gi:gj] = True
                    core_long = np.zeros_like(core)
                    for ci, cj in _runs(core):
                        if (cj - ci) / fs >= 26.0:
                            core_long[ci:cj] = True
                    if core_long.any():
                        for si, sj in _runs(shoulder):
                            if core_long[si:sj].any():
                                loose[lo + si : lo + sj] = True
        # A flatline flag (including an upstream ADC flag) describes the
        # samples, not their cause. Recover only a quiet, bounded interval
        # with recognisable breaths on both flanks of this continuous clock.
        if sensor in FLOW_SENSORS or sensor in {"thermistor", "rip", "ac_belt", "belt", "impedance"}:
            for i, j in _runs(loose[lo:hi]):
                if not 10 <= (j - i) / fs <= 28:
                    continue
                span = _window(fs, 14)
                flanks = (y[max(0, i - span) : i], y[j : j + span])
                flat = y[i:j]
                level = np.median(flat)
                spread = np.ptp(np.quantile(flat, [0.05, 0.95]))
                for side in flanks:
                    if len(side) < 4 * fs:
                        break
                    side = gaussian_filter1d(side, max(0.5, fs * 0.15))
                    floor, ceiling = np.quantile(side, [0.05, 0.95])
                    swing = ceiling - floor
                    if swing <= max(10 * spread, 0.05 * scale, tol):
                        break
                    if not floor - 0.25 * swing <= level <= ceiling + 0.25 * swing:
                        break
                    if any(
                        not len(find_peaks(sign * side, prominence=0.35 * swing)[0]) for sign in (1, -1)
                    ):
                        break
                else:
                    loose[lo + i : lo + j] = False
    return rail, loose


def _flow_zero(y, fs, nasal=False):
    """Estimate zero via slow-slope samples near the local balanced-flow mean."""
    width = _window(fs, 24)
    centres = np.unique(np.r_[0, np.arange(0, len(y), _window(fs, 3)), len(y) - 1])
    slope = abs(np.gradient(y)) if len(y) > 1 else np.zeros_like(y)
    levels = []
    for c in centres:
        a, b = max(0, c - width // 2), min(len(y), c + width // 2 + 1)
        v = y[a:b]
        scale = np.ptp(np.quantile(v, [0.02, 0.98]))
        trimmed = np.clip(v, *np.quantile(v, [0.01, 0.99]))
        mean = np.mean(trimmed)
        if nasal and np.ptp(trimmed):
            # Balance inspired and expired *flow* when estimating the pressure offset.
            low = trimmed.min()
            span = np.ptp(trimmed)
            normalised = (trimmed - low) / span

            def net_flow(level, pressure=normalised):
                residual = pressure - level
                return np.mean(np.sign(residual) * np.sqrt(abs(residual)))

            mean = low + span * brentq(net_flow, 0, 1)
        # A shallow tidal extremum is slow too. Keep the zero estimate
        # close to the balanced-flow mean during dip–surge transitions.
        near = abs(v - mean) <= 0.08 * scale
        slow = slope[a:b] <= np.quantile(slope[a:b], 0.25)
        stable = v[near & slow]
        levels.append(np.median(stable) if len(stable) >= 0.04 * len(v) else mean)
    return y - np.interp(np.arange(len(y)), centres, levels)


def _dominant_resp_hz(y: np.ndarray, fs: float) -> float:
    """Return dominant respiratory frequency (>0.65 Hz) when narrowband fast breathing dominates."""
    if fs < 4.0 or len(y) < max(16, round(6 * fs)):
        return 0.0
    hi = min(3.0, 0.45 * fs)
    if hi <= 0.65:
        return 0.0
    nperseg = min(len(y), max(16, round(12 * fs)))
    f, p = welch(y - np.median(y), fs=fs, nperseg=nperseg, detrend="linear")
    resp = (f >= 0.18) & (f <= hi)
    if not resp.any() or p[resp].sum() <= 0:
        return 0.0
    f_r, p_r = f[resp], p[resp]
    # First-power frequency weighting tempers slow postural drift without letting broadband HF
    # noise dominate; require a genuine narrowband fast peak and non-trivial displacement power.
    pk_hz = float(f_r[int(np.argmax(f_r * p_r))])
    if pk_hz <= 0.65:
        return 0.0
    f_fast, p_fast = f_r[f_r >= 0.65], p_r[f_r >= 0.65]
    disp_fast = float(p_fast.sum() / max(float(p_r.sum()), 1e-30))
    conc = float(p_fast[abs(f_fast - pk_hz) <= 0.30].sum() / max(float(p_fast.sum()), 1e-30))
    return pk_hz if (disp_fast >= 0.12 and conc >= 0.45) else 0.0


def _velocity(y, fs, sensor, compensate_lag=False, fast_hz: float = 0.0):
    if sensor in FLOW_SENSORS or sensor == "thermistor":
        q = _flow_zero(y, fs, nasal=sensor == "nasal_pressure")
        if sensor == "nasal_pressure":
            q = np.sign(q) * np.sqrt(abs(q))
        if sensor == "thermistor" and compensate_lag and len(q) > 1:
            # Invert the default one-pole thermal response after noise smoothing.
            alpha = np.exp(-1 / (fs * Hardware().thermistor_tau_s))
            q = gaussian_filter1d(q, max(0.5, 0.07 * fs), mode="nearest")
            q = q + alpha / (1 - alpha) * np.diff(q, prepend=q[0])
        return gaussian_filter1d(q, max(0.45, 0.025 * fs), mode="nearest"), q
    if sensor in {"rip", "belt", "ac_belt", "impedance"}:
        sigma_s = min(0.18, max(0.035, 0.12 / fast_hz)) if fast_hz > 0.65 else 0.18
    elif sensor == "capnogram":
        sigma_s = 0.045
    else:
        sigma_s = 0.09
    clean = gaussian_filter1d(y, max(0.5, fs * sigma_s), mode="nearest")
    speed = np.gradient(clean) * fs if len(y) > 1 else np.zeros_like(y)
    return (-speed if sensor == "capnogram" else speed), clean


def _prune_belt_ripples(core, y, fs, fast_hz: float = 0.0):
    """Remove brief cardiogenic or motion ripples using sigh-resistant median excursion."""
    raw_lobes = [(int(core[a]), a, b) for a, b in _spans(core) if int(core[a]) in (-1, 1)]
    if len(raw_lobes) < 3:
        return
    n = len(y)
    raw_excs = np.array([abs(y[min(b - 1, n - 1)] - y[a]) for _, a, b in raw_lobes], dtype=float)
    if len(raw_excs) >= 4:
        q95 = float(np.quantile(raw_excs, 0.95))
        plausible = raw_excs[raw_excs >= max(float(np.quantile(raw_excs, 0.40)), 0.25 * q95)]
        global_med = float(np.median(plausible)) if plausible.size else float(np.median(raw_excs))
    else:
        global_med = float(np.median(raw_excs))
    if global_med <= 0.0:
        return
    centres = np.array([0.5 * (a + b) / fs for _, a, b in raw_lobes], dtype=float)
    big = raw_excs >= 0.30 * global_med
    big_t, big_e = centres[big], raw_excs[big]

    def local_scale(t_mid):
        if not big_t.size:
            return global_med
        lo = int(np.searchsorted(big_t, t_mid - 25.0, side="left"))
        hi = int(np.searchsorted(big_t, t_mid + 25.0, side="right"))
        med = float(np.median(big_e[lo:hi])) if hi - lo >= 3 else global_med
        return max(med, 0.35 * global_med)

    brief_s = min(0.75, 0.42 / fast_hz) if fast_hz > 0.65 else 0.75
    ramp_s = max(0.10, 0.53 * brief_s) if fast_hz > 0.65 else 0.40

    def req_excursion(dur_s, sc):
        # Brief (<0.75 s) reversals require stronger displacement so ~1 Hz cardiogenic
        # pulses are rejected while quiet slow breaths and full-excursion fast breaths pass.
        if dur_s < brief_s:
            req = 0.11 + 0.24 * min(1.0, max(0.0, (brief_s - dur_s) / ramp_s))
        else:
            req = 0.11
        return req * sc

    # Pass 1: wipe individual sub-threshold lobes BEFORE grouping so tiny ripples inside
    # a multi-second hold/pause cannot merge onto an adjacent real inhalation or exhalation.
    kept = []
    for s, a, b in raw_lobes:
        exc = abs(float(y[min(b - 1, n - 1)] - y[a]))
        sc = local_scale(0.5 * (a + b) / fs)
        if exc < req_excursion((b - a) / fs, sc):
            core[a:b] = 0
        else:
            kept.append((s, a, b))

    # Group remaining lobes into alternating movements (only merging across brief <0.8 s gaps).
    groups = []
    max_join = round((min(0.8, 0.45 / fast_hz) if fast_hz > 0.65 else 0.8) * fs)
    for s, a, b in kept:
        if groups and groups[-1][0] == s and a - groups[-1][2] <= max_join:
            groups[-1][2] = b
            groups[-1][3].append((a, b))
        else:
            groups.append([s, a, b, [(a, b)]])

    # Cache local breath scale per initial group and recompute only when two groups merge.
    for g in groups:
        g.append(local_scale(0.5 * (g[1] + g[2]) / fs))

    # Iteratively prune the weakest sub-threshold movement; O(N_lobes) in memory.
    while len(groups) >= 2:
        worst_idx = -1
        worst_ratio = 1.0
        for idx, (_, a, b, _, sc) in enumerate(groups):
            exc = abs(float(y[min(b - 1, n - 1)] - y[a]))
            dur_s = (b - a) / fs
            ratio = exc / max(req_excursion(dur_s, sc), 1e-12)
            if ratio < worst_ratio:
                worst_ratio = ratio
                worst_idx = idx
        if worst_idx < 0:
            break
        _, _, _, segs, _ = groups.pop(worst_idx)
        for a, b in segs:
            core[a:b] = 0
        if (
            0 < worst_idx < len(groups)
            and groups[worst_idx - 1][0] == groups[worst_idx][0]
            and groups[worst_idx][1] - groups[worst_idx - 1][2] <= max_join
        ):
            right = groups.pop(worst_idx)
            groups[worst_idx - 1][2] = right[2]
            groups[worst_idx - 1][3].extend(right[3])
            groups[worst_idx - 1][4] = local_scale(0.5 * (groups[worst_idx - 1][1] + right[2]) / fs)


def _states(v, fs, sensor, y=None, fast_hz: float = 0.0):
    # Use local slope scale so that attenuation and posture changes do not
    # determine the threshold for the remainder of the night.
    av = abs(v)
    v_cap = float(np.quantile(av, 0.85))
    av_win = np.minimum(av, 3.0 * v_cap) if v_cap > 0 else av
    ref = pd.Series(av_win).rolling(_window(fs, 20), center=True, min_periods=1).quantile(0.88).to_numpy()
    fraction = 0.025 if sensor in FLOW_SENSORS or sensor == "thermistor" else 0.095
    threshold = fraction * np.maximum(ref, np.quantile(av_win, 0.9) * 0.15)
    core = np.where(v > threshold, 1, np.where(v < -threshold, -1, 0)).astype(np.int16)
    if sensor in {"rip", "belt", "ac_belt", "impedance"}:
        min_lobe_s = min(0.18, max(0.08, 0.22 / fast_hz)) if fast_hz > 0.65 else 0.18
    else:
        min_lobe_s = 0.14
    for a, b in _spans(core):
        if core[a] and b - a < min_lobe_s * fs:
            core[a:b] = 0
    if sensor in {"rip", "belt", "ac_belt", "impedance"} and y is not None:
        _prune_belt_ripples(core, y, fs, fast_hz=fast_hz)
    elif sensor in FLOW_SENSORS:
        # Integral of flow measures volume; integral of belt speed measures
        # displacement. Brief reversals must accumulate a plausible excursion.
        breath_scale = np.quantile(abs(v), 0.98)
        lobes = [(a, b) for a, b in _spans(core) if core[a]]
        areas = [np.sum(abs(v[a:b])) for a, b in lobes if np.max(abs(v[a:b])) > 0.15 * breath_scale]
        area_floor = 0.035 * np.median(areas) if areas else 0
        for a, b in lobes:
            if np.max(abs(v[a:b])) < 0.04 * breath_scale or np.sum(abs(v[a:b])) < area_floor:
                core[a:b] = 0
    if sensor in FLOW_SENSORS:
        # Locate the return to zero within each gap bracketed by accepted
        # flow lobes. The larger threshold above rejects isolated noise;
        # using it for phase timing would systematically trim both lobes.
        jitter = np.median(abs(np.diff(v, n=2))) / np.sqrt(6) if len(v) > 2 else 0.0
        floor = np.minimum(threshold, np.maximum(0.001 * ref, 2 * jitter))
        radius = _window(fs, 0.2)
        for a, b in _runs(core == 0):
            if a:
                sign = core[a - 1]
                k = a
                while k < min(b, a + radius) and sign * v[k] > floor[k]:
                    core[k] = sign
                    k += 1
            if b < len(core):
                sign = core[b]
                k = b - 1
                while k >= max(a, b - radius) and core[k] == 0 and sign * v[k] > floor[k]:
                    core[k] = sign
                    k -= 1
    state = core.copy()
    for a, b in _runs(core == 0):
        if not a or b == len(core):
            state[a:b] = 999
        elif b - a < 0.16 * fs:
            mid = (a + b) // 2
            state[a:mid], state[mid:b] = core[a - 1], core[b]
        else:
            state[a:b] = 2 if core[a - 1] == 1 else 0
    return state


def _capno_states(y, slope_states, fs):
    """Confirm each gas transition by reaching the opposite plateau."""
    # Local plateau levels accommodate changing end-tidal CO2. A floor
    # on the swing keeps cardiogenic ripples during long dwells subthreshold.
    window = pd.Series(y).rolling(_window(fs, 30), center=True, min_periods=1)
    low, high = window.quantile(0.1).to_numpy(), window.quantile(0.9).to_numpy()
    swing = np.maximum(high - low, 0.35 * np.ptp(np.quantile(y, [0.05, 0.95])))
    high_zone = y >= low + 0.80 * swing
    low_zone = y <= high - 0.75 * swing
    states = np.full(len(y), 999, np.int16)
    zones = np.where(high_zone, 1, np.where(low_zone, -1, 0))
    speed = np.gradient(y)
    curvature = np.gradient(speed)
    previous, enter, leave = 0, 0, 0
    for a, b in _spans(zones):
        zone = zones[a]
        if not zone:
            continue
        if previous and previous != zone:
            if zone == -1:
                # Only a confirmed washout can end a plateau. Follow its
                # descending flank back to the knee of the smoothed gas trace.
                left = max(enter, leave - _window(fs, 0.5))
                steep = leave - 1 + np.argmin(speed[leave - 1 : a + 1])
                k = left + np.argmin(curvature[left : steep + 1])
            else:
                # Preserve expiration at the foot of the CO2 upstroke.
                k = a
                while k and slope_states[k - 1] == -1:
                    k -= 1
            states[leave:k] = 2 if zone == 1 else 0
            states[k : a + 1] = -zone
            end = a + 1
            while end < b and slope_states[end] == -zone:
                end += 1
            states[a + 1 : end] = -zone
            states[end:b] = 0 if zone == 1 else 2
        else:
            states[leave:b] = 0 if zone == 1 else 2
        previous, enter, leave = zone, a, b
    return states


def _crossing(q, t, level, anchor):
    """Rising crossing nearest a confirmed edge, interpolated on the native clock."""
    left = np.flatnonzero((q[:-1] <= level) & (q[1:] > level))
    if not left.size:
        return t[anchor]
    times = t[left] + (level - q[left]) / (q[left + 1] - q[left]) * (t[left + 1] - t[left])
    return times[np.argmin(abs(times - t[anchor]))]


def _plateau_midpoint(t: np.ndarray, idx: int, mask: np.ndarray) -> float:
    a = idx
    while a > 0 and mask[a - 1]:
        a -= 1
    b = idx
    while b + 1 < len(t) and mask[b + 1]:
        b += 1
    return 0.5 * (float(t[a]) + float(t[b]))


def _parabolic_extremum(raw, y, t, lo, hi, sign, rail):
    """Refine a continuous turn extremum via 3-point parabola, or center flat/clipped plateaux."""
    n = len(t)
    z = sign * y
    k = lo + int(np.argmin(z[lo : hi + 1]))
    if rail is not None:
        r0, r1 = max(lo, k - 1), min(n, k + 2)
        if rail[r0:r1].any():
            hit = r0 + int(np.flatnonzero(rail[r0:r1])[0])
            return _plateau_midpoint(t, hit, rail)
    tol = 8.0 * np.finfo(float).eps * max(float(np.max(abs(raw[lo : hi + 1]))), 1e-12)
    flat = abs(raw - raw[k]) <= tol
    a_q = k
    while a_q > lo and flat[a_q - 1]:
        a_q -= 1
    b_q = k
    while b_q < hi and flat[b_q + 1]:
        b_q += 1
    if b_q - a_q + 1 >= 3:
        return 0.5 * (float(t[a_q]) + float(t[b_q]))
    if lo < k < hi:
        denom = float(z[k - 1] - 2.0 * z[k] + z[k + 1])
        if denom > 0.0:
            delta = float(np.clip(0.5 * (z[k - 1] - z[k + 1]) / denom, -0.5, 0.5))
            dt = float(t[k + 1] - t[k]) if delta >= 0.0 else float(t[k] - t[k - 1])
            return float(t[k]) + delta * dt
    return float(t[k])


def _belt_foot(raw, y, v, acceleration, t, left, movement, fs, dwell, rail=None, stop=None):
    # Between contiguous movements (or rounded low-fs turns) the parabolic extremum is the foot.
    # Across a genuine flat dwell, follow the next moving flank to its exit elbow.
    edge, sign = movement.start, movement.sign
    lo = max(left, edge - _window(fs, 0.5))
    hi = min(movement.peak, edge + _window(fs, 0.2))
    if rail is not None:
        r_lo = max(left, (stop if stop is not None else lo) - 1)
        r_hi = min(len(t), hi + 2)
        if rail[r_lo:r_hi].any():
            hit = r_lo + int(np.flatnonzero(rail[r_lo:r_hi])[0])
            return _plateau_midpoint(t, hit, rail), False
    if not dwell:
        return _parabolic_extremum(raw, y, t, lo, hi, sign, rail), False

    local_exc = max(float(np.ptp(y[left : movement.peak + 1])), 1e-12)
    dwell_s = float(t[edge] - t[stop]) if (stop is not None and edge > stop) else 0.0
    flat_span = float(np.ptp(y[stop : edge + 1])) if (stop is not None and edge > stop) else 0.0
    genuine_dwell = dwell_s >= max(0.35, 3.5 / fs) and (dwell_s >= 1.2 or flat_span <= 0.06 * local_exc)
    if not genuine_dwell:
        return _parabolic_extremum(raw, y, t, lo, hi, sign, rail), False

    # A coarse displacement encoder can report a long flat extremum even
    # through a smooth turn. The first two resolved steps bracket the early
    # moving flank. Near a rounded foot displacement grows quadratically,
    # so extrapolate sqrt(displacement) to zero from the half-code crossings.
    raw_flank = sign * raw[lo : movement.stop]
    foot = np.argmin(raw_flank[: hi - lo + 1])
    steps = np.flatnonzero(np.diff(raw_flank[foot:])) + foot + 1
    if len(steps) >= 2:
        first, second = steps[:2]
        height = raw_flank[first] - raw_flank[foot]
        increment = raw_flank[second] - raw_flank[first]
        if first - foot >= 3 and second - first >= 3 and height > 0 and np.isclose(
            increment, height, rtol=0.02, atol=0
        ):
            t1, t2 = (0.5 * (t[lo + j - 1] + t[lo + j]) for j in (first, second))
            return max(t[lo + foot], t1 - (t2 - t1) / (np.sqrt(3) - 1)), True

    z_win = sign * y[lo : edge + 1]
    k_min = lo + int(np.argmin(z_win))
    if fs <= 15.0:
        # On low-fs (e.g. 10 Hz) belts, two central-difference passes span 400 ms and push
        # the tangent up the rising flank. Use direct departure from the flat floor instead.
        y_floor = float(sign * y[k_min])
        level = y_floor + 0.03 * local_exc
        above = np.flatnonzero(sign * y[k_min : min(movement.peak + 1, edge + 2)] > level)
        if above.size:
            k_hi = k_min + int(above[0])
            if k_hi > k_min:
                y0, y1 = float(sign * y[k_hi - 1]), float(sign * y[k_hi])
                frac = float(np.clip((level - y0) / max(y1 - y0, 1e-12), 0.0, 1.0))
                t_dep = float(t[k_hi - 1] + frac * (t[k_hi] - t[k_hi - 1]))
                return float(np.clip(t_dep, t[k_min], t[edge])), True
        return float(t[k_min]), True

    speed = sign * v[lo : hi + 1]
    # Leaving the preceding movement also bends the trace, but with the
    # opposite velocity. Search only the new flank's initial acceleration.
    moving = speed > 0.02 * speed.max()
    if not moving.any():
        return float(t[edge]), True
    curvature = np.where(moving, sign * acceleration[lo : hi + 1], -np.inf)
    if curvature.max() <= 0:
        return float(t[edge]), True
    elbow = lo + np.argmax(curvature)
    # A rounded turn accumulates displacement before the slope detector
    # fires. Intersect the accelerating velocity tangent with zero velocity.
    tangent = t[elbow] - v[elbow] / acceleration[elbow]
    return float(np.clip(tangent, t[k_min], t[edge])), True


@dataclass
class _Movement:
    sign: int
    start: int
    stop: int
    peak: int
    onset: float
    offset: float


def _movements(st, v, y, raw, t, fs, sensor, rail=None):
    """Confirm alternating lobes first, then refine their shared boundaries."""
    lobes = []
    for i, j in _spans(st):
        sign = st[i]
        if sign not in (-1, 1):
            continue
        # Join interruptions of the same movement (e.g. interrupted expansion).
        if lobes and lobes[-1].sign == sign:
            i = lobes.pop().start
        profile = y if sensor in FLOW_SENSORS else v
        peak = i + np.argmax(sign * profile[i:j])
        end = t[j] if j < len(t) else t[-1] + 1 / fs
        lobes.append(_Movement(sign, i, j, peak, t[i], end))

    belt = sensor in {"rip", "belt", "ac_belt"}
    if not belt and sensor not in FLOW_SENSORS and sensor != "impedance":
        return lobes
    if belt:
        foot_trace = gaussian_filter1d(raw, max(0.5, fs * 0.035), mode="nearest")
        velocity = np.gradient(foot_trace, t)
        acceleration = np.gradient(velocity, t)
    for previous, current in itertools.pairwise(lobes):
        edge = current.start
        left = previous.peak
        stop = previous.stop
        dwell = stop < edge
        if belt:
            onset, keep_dwell = _belt_foot(
                raw, foot_trace, velocity, acceleration, t, left, current, fs, dwell, rail=rail, stop=stop
            )
            offset = min(t[stop], onset) if keep_dwell else onset
        elif sensor == "impedance":
            if rail is not None:
                r_lo = max(left, stop - 1)
                r_hi = min(len(t), edge + 2)
                if rail[r_lo:r_hi].any():
                    hit = r_lo + int(np.flatnonzero(rail[r_lo:r_hi])[0])
                    mid = _plateau_midpoint(t, hit, rail)
                    current.onset = mid
                    previous.offset = mid
            continue
        else:
            flank = slice(left, current.peak + 1)
            q = current.sign * y[flank]
            times = t[flank]
            # A pause has two physical edges. Time active flow on each side
            # at 5% of its own peak; a direct reversal has one shared zero.
            level = 0.05 * q[-1] if dwell else 0.
            onset = _crossing(q, times, level, edge - left)
            offset = onset
            if dwell:
                offset = min(onset, _crossing(q, times, 0.05 * q[0], stop - left))
        current.onset = onset
        previous.offset = offset
        # Keep sample states consistent with the fractional breath timestamps.
        i, j = t.searchsorted([offset, onset])
        st[min(stop, i) : i] = previous.sign
        st[i:j] = 2 if current.sign == -1 else 0
        st[j : max(j, edge)] = current.sign
    return lobes


def _lobe_area(y, t, lobe):
    """Integrate the active lobe, including both fractional edge intervals."""
    lo = t.searchsorted(lobe.onset, side="right")
    hi = t.searchsorted(lobe.offset)
    edges = np.interp([lobe.onset, lobe.offset], t[max(0, lo - 1) : hi + 1], y[max(0, lo - 1) : hi + 1])
    values = lobe.sign * np.r_[edges[0], y[lo:hi], edges[1]]
    return trapezoid(np.maximum(values, 0), np.r_[lobe.onset, t[lo:hi], lobe.offset])


def _plateau(y, t, exp, end):
    """End-tidal maximum and Phase III slope in native gas units per second."""
    gas = y[exp.start:end]
    peak = end - 1 - np.argmax(gas[::-1])
    # Exclude the Phase II upstroke before fitting the middle half of Phase III.
    high = gas[0] + 0.85 * (y[peak] - gas[0])
    plateau = exp.start + np.flatnonzero(gas >= high)[0]
    lo, hi = t.searchsorted(t[plateau] + np.array([0.25, 0.75]) * (t[end] - t[plateau]),
                            side="left")
    slope = np.nan
    if hi - lo >= 2:
        slope = np.polyfit(t[lo:hi] - t[lo], y[lo:hi], 1)[0]
    return peak, slope


def _timing_hdi(
    t_mark: float,
    dur_s: float,
    raw: np.ndarray,
    y: np.ndarray,
    v: np.ndarray,
    clock: np.ndarray,
    rail_seg: np.ndarray,
    fs: float,
    sensor: str,
    secondary_times: np.ndarray | None = None,
) -> tuple[float, float]:
    """Estimate a heuristic timing interval around a detected landmark (nominal 90%)."""
    n = len(clock)
    if n < 2 or not np.isfinite(t_mark):
        return (np.nan, np.nan)
    idx = int(np.clip(np.searchsorted(clock, t_mark), 0, n - 1))
    if idx > 0 and abs(clock[idx - 1] - t_mark) < abs(clock[idx] - t_mark):
        idx -= 1

    # 1. Local amplitude noise: white HF jitter + high-frequency/cardiogenic ripple residual.
    win = _window(fs, 4.0)
    w0, w1 = max(0, idx - win), min(n, idx + win + 1)
    seg_raw = raw[w0:w1]
    seg_y = y[w0:w1]
    if sensor == "nasal_pressure":
        # y is zero-corrected, square-root-linearised flow; raw is pressure.
        seg_raw = seg_y
        seg_y = v[w0:w1]  # smoothed flow on the same amplitude scale
    local_swing = float(np.ptp(seg_y))
    if local_swing <= 0:
        local_swing = float(np.ptp(seg_raw))
    local_swing = max(local_swing, 1e-12)
    sigma_hf = (
        float(np.median(np.abs(np.diff(seg_raw, n=2)))) / (0.6745 * np.sqrt(6.0))
        if len(seg_raw) >= 3
        else 0.0
    )
    resid = seg_raw - seg_y
    sigma_rip = 1.4826 * float(np.median(np.abs(resid - np.median(resid))))
    sigma_amp = max(float(np.hypot(sigma_hf, 0.65 * sigma_rip)), 0.008 * local_swing)

    # 2. Local slope-to-noise ratio and turning-zone width.
    if sensor in FLOW_SENSORS or sensor == "thermistor":
        rad = _window(fs, 0.28)
        s0, s1 = max(0, idx - rad), min(n, idx + rad + 1)
        slope_arr = abs(np.gradient(y[s0:s1], clock[s0:s1])) if s1 - s0 >= 2 else np.array([0.0])
        flank_slope = float(np.quantile(slope_arr, 0.85))
        sigma_turn = sigma_amp / max(flank_slope, 1e-6 * local_swing)
    elif sensor == "capnogram":
        rad = _window(fs, 0.35)
        s0, s1 = max(0, idx - rad), min(n, idx + rad + 1)
        slope_arr = abs(np.gradient(y[s0:s1], clock[s0:s1])) if s1 - s0 >= 2 else np.array([0.0])
        flank_slope = float(np.quantile(slope_arr, 0.85))
        w_slope = sigma_amp / max(flank_slope, 1e-6 * local_swing)
        # Corner timing uncertainty on a capnogram is governed by the Phase II /
        # washout transition width (gas mixing and tubing dispersion), not just
        # infrared baseline noise on the steep mid-flank.
        t_rad = _window(fs, min(1.0, 0.40 * dur_s))
        c0, c1 = max(0, idx - t_rad), min(n, idx + t_rad + 1)
        seg_c = y[c0:c1]
        lo_c, hi_c = float(np.quantile(seg_c, 0.05)), float(np.quantile(seg_c, 0.95))
        span_c = max(hi_c - lo_c, 1e-12)
        mid_mask = (seg_c >= lo_c + 0.15 * span_c) & (seg_c <= lo_c + 0.85 * span_c)
        w_trans = 0.0
        if mid_mask.any():
            # Find the contiguous transition flank nearest to idx.
            rel_idx = idx - c0
            runs_m = _runs(mid_mask)
            if runs_m:
                a_m, b_m = min(runs_m, key=lambda ab: min(abs(ab[0] - rel_idx), abs(ab[1] - 1 - rel_idx)))
                w_trans = float(clock[c0 + b_m - 1] - clock[c0 + a_m])
        sigma_turn = max(w_slope, 0.32 * w_trans, 0.025)
    else:
        rad_v = _window(fs, 0.60)
        s0, s1 = max(0, idx - rad_v), min(n, idx + rad_v + 1)
        flank_slope = float(np.quantile(abs(v[s0:s1]), 0.85)) if s1 > s0 else 0.0
        w_slope = sigma_amp / max(flank_slope, 1e-6 * local_swing)
        rad_t = _window(fs, min(1.0, 0.35 * dur_s))
        t0, t1 = max(0, idx - rad_t), min(n, idx + rad_t + 1)
        y_ref = float(y[idx])
        band = max(sigma_amp, 0.015 * local_swing)
        near = abs(y[t0:t1] - y_ref) <= band
        # Contiguous near-extremum plateau spanning idx.
        rel = idx - t0
        left = rel
        while left > 0 and near[left - 1]:
            left -= 1
        right = rel
        while right + 1 < len(near) and near[right + 1]:
            right += 1
        w_turn = 0.5 * float(clock[t0 + right] - clock[t0 + left])
        sigma_turn = max(w_slope, 0.55 * w_turn)

    # 3. Plateau and rail censoring bounds.
    lo_plat = t_mark
    hi_plat = t_mark
    rail_rad = max(1, _window(fs, 0.15))
    r_lo, r_hi = max(0, idx - rail_rad), min(n, idx + rail_rad + 1)
    if rail_seg[r_lo:r_hi].any():
        hit = r_lo + int(np.flatnonzero(rail_seg[r_lo:r_hi])[0])
        a_r = hit
        while a_r > 0 and rail_seg[a_r - 1]:
            a_r -= 1
        b_r = hit
        while b_r + 1 < n and rail_seg[b_r + 1]:
            b_r += 1
        lo_plat = min(lo_plat, float(clock[a_r]))
        hi_plat = max(hi_plat, float(clock[b_r]))
    else:
        # Quantized flat staircase plateau at raw[idx].
        tol = 8.0 * np.finfo(float).eps * max(float(np.max(abs(seg_raw))), 1e-12)
        a_q = idx
        while a_q > 0 and abs(raw[a_q - 1] - raw[idx]) <= tol:
            a_q -= 1
        b_q = idx
        while b_q + 1 < n and abs(raw[b_q + 1] - raw[idx]) <= tol:
            b_q += 1
        if b_q - a_q + 1 >= 3:
            lo_plat = min(lo_plat, float(clock[a_q]))
            hi_plat = max(hi_plat, float(clock[b_q]))

    # 4. Sampling-clock resolution and optional cross-sensor disagreement.
    sigma_fs = 0.5 / fs
    sigma_cross = 0.0
    if secondary_times is not None and len(secondary_times):
        pos = int(np.searchsorted(secondary_times, t_mark))
        cands = [
            abs(float(secondary_times[k]) - t_mark)
            for k in (pos - 1, pos)
            if 0 <= k < len(secondary_times)
        ]
        if cands:
            diff = min(cands)
            if diff <= 1.0:
                sigma_cross = 0.80 * diff

    scale = _HDI_SCALE.get(sensor, 1.90)
    half_w = scale * float(np.sqrt(sigma_turn**2 + sigma_fs**2 + sigma_cross**2))
    half_w = float(np.clip(half_w, sigma_fs, max(sigma_fs, 0.45 * dur_s)))
    hdi_lo = max(float(clock[0]), min(t_mark - half_w, lo_plat))
    hdi_hi = min(float(clock[-1]), max(t_mark + half_w, hi_plat))
    return hdi_lo, hdi_hi


def _rsa_stats(y, t, fs, pulse, rate, pulse_t, is_ppg):
    """Compute cardiac RSA alignment and circular HR-minus-belt phase vector."""
    if rate <= 2 or fs <= 1.2 or len(y) < 20 * fs or len(pulse) < 15 * rate:
        return None
    centred = pulse - np.median(pulse)
    if not is_ppg and abs(np.quantile(centred, 0.005)) > np.quantile(centred, 0.995):
        centred = -centred
    height = np.quantile(centred, 0.995)
    peaks = find_peaks(centred, distance=max(1, int(0.32 * rate)), prominence=0.24 * height)[0]
    beats = pulse_t[peaks] - (0.20 if is_ppg else 0.0)
    rr = np.diff(beats)
    ok = (rr > 0.32) & (rr < 1.8)
    if np.count_nonzero(ok) < 12 or ok.mean() < 0.8:
        return None
    hr = np.interp(t, ((beats[1:] + beats[:-1]) / 2)[ok], 60 / rr[ok])
    sos = butter(2, [0.12, 0.55], fs=fs, btype="bandpass", output="sos")
    hr, belt = (sosfiltfilt(sos, z) for z in (hr, y))
    inner = slice(_window(fs, 3), -_window(fs, 3))
    hr_sd = float(np.std(hr[inner]))
    if hr_sd < 0.35 or np.std(belt[inner]) < 1e-12:
        return None
    phase = np.angle(hilbert(hr)[inner] * hilbert(belt)[inner].conj())
    z_mean = complex(np.mean(np.exp(1j * phase)))
    cos_align = float(np.real(z_mean))
    plv = float(abs(z_mean))
    seg_belt = belt[inner]
    nperseg = min(len(seg_belt), max(8, round(30.0 * fs)))
    f_psd, p_psd = welch(seg_belt, fs=fs, nperseg=nperseg, detrend="linear")
    band = (f_psd >= 0.10) & (f_psd <= 0.55)
    f_resp = float(f_psd[band][int(np.argmax(p_psd[band]))]) if band.any() and p_psd[band].sum() > 0 else 0.25
    return cos_align, z_mean, plv, hr_sd, f_resp


def _rsa(y, t, fs, pulse, rate, pulse_t, is_ppg):
    stats = _rsa_stats(y, t, fs, pulse, rate, pulse_t, is_ppg)
    return None if stats is None else stats[0]


def _summarize_rsa_lag(cardiac_obs: list[tuple[float, complex, float, float, float]], polarity: int | None) -> dict[str, float]:
    """Summarise oriented HR-minus-belt phase lag (positive = belt peaks lead HR)."""
    if not cardiac_obs or polarity not in (-1, 1):
        return {}
    z_tot = complex(np.mean([polarity * z for _, z, _, _, _ in cardiac_obs]))
    plv = float(abs(z_tot))
    hr_sd = float(np.median([sd for _, _, _, sd, _ in cardiac_obs]))
    f_resp = float(np.median([fr for _, _, _, _, fr in cardiac_obs]))
    out: dict[str, float] = {"rsa_plv": plv, "rsa_sd_bpm": hr_sd, "rsa_resp_hz": f_resp}
    if plv < 0.35 or f_resp <= 0.0:
        return out
    dphi = float(np.angle(z_tot))  # phase(HR) - phase(oriented_belt)
    lag_s = float(-dphi / (2.0 * np.pi * f_resp))
    out["rsa_phase_lag_s"] = lag_s
    # One-pole causal high-pass phase lead theta = arctan(f_hp / f_resp) in (0, 77 deg).
    if 0.0 < -dphi < 1.35 and plv >= 0.45 and hr_sd >= 0.50:
        out["rsa_implied_ac_hp_hz"] = float(f_resp * np.tan(-dphi))
    elif lag_s <= 0.0 and plv >= 0.45 and hr_sd >= 0.50:
        out["rsa_implied_ac_hp_hz"] = 0.0
    return out


def _collect_rsa_obs(
    x: np.ndarray,
    t: np.ndarray,
    fs: float,
    sensor: str,
    ecg,
    ecg_fs,
    ecg_time_s,
    ppg,
    ppg_fs,
    ppg_time_s,
) -> list[tuple[float, complex, float, float, float]]:
    """Collect per-segment RSA circular-phase statistics against companion ECG/PPG."""
    obs: list[tuple[float, complex, float, float, float]] = []
    for a, b in _segments(t, np.isfinite(x), fs):
        y = x[a:b]
        if len(y) < 4 * fs or not np.ptp(y):
            continue
        displacement = np.cumsum(_velocity(y, fs, sensor)[0]) / fs if sensor == "thermistor" else y
        for values, rate, timestamps, is_ppg in (
            (ecg, ecg_fs, ecg_time_s, False),
            (ppg, ppg_fs, ppg_time_s, True),
        ):
            if values is None:
                continue
            rate = fs if rate is None else rate
            c = np.asarray(values, float)
            if c.ndim != 1 or not np.isfinite(rate) or rate <= 0:
                raise ValueError("Invalid cardiac waveform or sampling rate")
            ct = t[0] + np.arange(len(c)) / rate if timestamps is None else np.asarray(timestamps, float)
            if ct.shape != c.shape or not np.isfinite(ct).all() or (np.diff(ct) <= 0).any():
                raise ValueError("Invalid cardiac timestamps")
            valid = np.isfinite(c) & (ct >= t[a]) & (ct <= t[b - 1])
            for i, j in _segments(ct, valid, rate):
                overlap = (t[a:b] >= ct[i]) & (t[a:b] <= ct[j - 1])
                stats = _rsa_stats(displacement[overlap], t[a:b][overlap], fs, c[i:j], rate, ct[i:j], is_ppg)
                if stats is not None:
                    obs.append(stats)
    return obs


def _rsa_ac_phase_warning(sensor: str, polarity: int | None, evidence: dict[str, float] | None) -> str | None:
    """Flag likely AC-coupled belt phase lead (>200 ms) in awake spontaneous breathing."""
    if sensor not in {"belt", "ac_belt", "rip"} or polarity not in (-1, 1) or not evidence:
        return None
    lag = evidence.get("rsa_phase_lag_s")
    plv = evidence.get("rsa_plv")
    hr_sd = evidence.get("rsa_sd_bpm")
    f_resp = evidence.get("rsa_resp_hz")
    cos_a = evidence.get("rsa_alignment")
    if lag is None or plv is None or hr_sd is None or f_resp is None or cos_a is None:
        return None
    if plv < 0.45 or hr_sd < 0.50 or abs(cos_a) < 0.35:
        return None
    if not (0.20 < lag < 0.35 / max(f_resp, 0.1)):
        return None
    hp = evidence.get("rsa_implied_ac_hp_hz")
    hp_clause = f", implied 1-pole AC high-pass ~{hp:.2f} Hz at {f_resp:.2f} Hz" if hp and hp > 0 else ""
    return (
        f"Belt peaks lead cardiac RSA by +{1000.0 * lag:.0f} ms (PLV {plv:.2f}{hp_clause}) — "
        "in healthy awake spontaneous breathing this flags an AC-coupled belt phase lead that shifts "
        "cross-correlations with pupil, EEG, or BOLD (interpret cautiously in ICU or mechanically "
        "ventilated patients where baroreflex phase can shift)."
    )


def infer_polarity(
    signal: np.ndarray,
    fs: float,
    *,
    sensor: str = "belt",
    time_s: np.ndarray | None = None,
    ecg: np.ndarray | None = None,
    ecg_fs: float | None = None,
    ppg: np.ndarray | None = None,
    ppg_fs: float | None = None,
    ecg_time_s: np.ndarray | None = None,
    ppg_time_s: np.ndarray | None = None,
) -> PolarityEstimate:
    """Estimate orientation from movement asymmetry and optional cardiac timing.

    For inferred directions confidence is the smoothed fraction correct in
    the corresponding synthetic calibration stratum. For abstentions it is
    the subthreshold cue magnitude. The signed vote is retained in evidence.
    """
    x, t = _inputs(signal, fs, sensor, time_s)
    if sensor in FLOW_SENSORS or sensor == "capnogram":
        return PolarityEstimate(1, "known", 1.0, {})
    dwell, duty, cardiac = [], [], []
    cardiac_obs: list[tuple[float, complex, float, float, float]] = []
    long_hold_spans = 0
    for a, b in _segments(t, np.isfinite(x), fs):
        y = x[a:b]
        if len(y) < 4 * fs or not np.ptp(y):
            continue
        fast_hz = _dominant_resp_hz(y, fs) if sensor in {"rip", "belt", "ac_belt", "impedance"} else 0.0
        v, smooth = _velocity(y, fs, sensor, fast_hz=fast_hz)
        st = _states(v, fs, sensor, y=smooth, fast_hz=fast_hz)
        lengths = {k: [] for k in (1, -1, 0, 2)}
        for i, j in _spans(st):
            if st[i] in lengths and i and j < len(st):
                dur_span = (j - i) / fs
                if st[i] in (0, 2) and dur_span > 2.5:
                    long_hold_spans += 1
                if dur_span < 5.0:
                    lengths[st[i]].append(dur_span)
        if min(len(lengths[k]) for k in (1, -1)) >= 3:
            rise, fall = (np.median(lengths[k]) for k in (1, -1))
            duty.append(np.clip((fall - rise) / (fall + rise) * 7, -1, 1))
            peak, trough = (np.sum(lengths[k]) / len(lengths[1]) for k in (2, 0))
            dwell.append(np.clip((trough - peak) / max(0.32, trough + peak), -1, 1))
        for values, rate, timestamps, is_ppg in (
            (ecg, ecg_fs, ecg_time_s, False), (ppg, ppg_fs, ppg_time_s, True)
        ):
            if values is None:
                continue
            rate = fs if rate is None else rate
            c = np.asarray(values, float)
            if c.ndim != 1 or not np.isfinite(rate) or rate <= 0:
                raise ValueError("Invalid cardiac waveform or sampling rate")
            # Thermal flow tracks volume velocity, while the cardiac
            # forward model couples heart rate to expansion.
            displacement = np.cumsum(v) / fs if sensor == "thermistor" else y
            ct = t[0] + np.arange(len(c)) / rate if timestamps is None else np.asarray(timestamps, float)
            if ct.shape != c.shape or not np.isfinite(ct).all() or (np.diff(ct) <= 0).any():
                raise ValueError("Invalid cardiac timestamps")
            valid = np.isfinite(c) & (ct >= t[a]) & (ct <= t[b - 1])
            for i, j in _segments(ct, valid, rate):
                overlap = (t[a:b] >= ct[i]) & (t[a:b] <= ct[j - 1])
                stats = _rsa_stats(displacement[overlap], t[a:b][overlap], fs, c[i:j], rate, ct[i:j], is_ppg)
                if stats is not None:
                    cardiac.append(stats[0])
                    cardiac_obs.append(stats)
    d = float(np.median(dwell)) if dwell else 0.0
    ie = float(np.median(duty)) if duty else 0.0
    rsa = float(np.median(cardiac)) if cardiac else 0.0
    if long_hold_spans >= 2 and not cardiac:
        # Voluntary multi-second peak or trough holds reflect protocol phase rather than
        # passive anatomical end-expiratory rest, so abstain from morphology-only polarity.
        morphology = 0.0
    else:
        morphology = np.clip(1.70 * d + 0.65 * ie, -1, 1)
    if sensor == "ac_belt":
        morphology *= 0.38
    score = np.clip(morphology + (1 - abs(morphology) * 0.65) * rsa, -1, 1)
    confidence = float(abs(score))
    confident = confidence >= 0.55
    if confident:
        # Reproduce these counts with polarity_calibration(7219) in the
        # planted benchmark. A Jeffreys prior avoids certainty in finite bins.
        if sensor == "ac_belt" and cardiac:
            correct, total = (130, 130) if confidence >= 0.80 else (127, 127)
        else:
            correct, total = (128, 152) if confidence >= 0.80 else (73, 113)
        confidence = (correct + 0.5) / (total + 1)
    resolved_pol = int(np.sign(score)) if confident else None
    ev = {"dwell_asymmetry": d, "ie_asymmetry": ie, "rsa_alignment": rsa, "signed_vote": float(score)}
    ev.update(_summarize_rsa_lag(cardiac_obs, resolved_pol))
    return PolarityEstimate(
        resolved_pol,
        "inferred" if confident else "unknown",
        confidence,
        ev,
    )


def extract_landmarks(
    signal: np.ndarray,
    fs: float,
    *,
    sensor: str = "belt",
    time_s: np.ndarray | None = None,
    polarity: str | int = "auto",
    clip_mask: np.ndarray | None = None,
    loose_mask: np.ndarray | None = None,
    ecg: np.ndarray | None = None,
    ecg_fs: float | None = None,
    ppg: np.ndarray | None = None,
    ppg_fs: float | None = None,
    ecg_time_s: np.ndarray | None = None,
    ppg_time_s: np.ndarray | None = None,
    compensate_lag: bool = False,
    secondary_starts_s: np.ndarray | None = None,
    secondary_peaks_s: np.ndarray | None = None,
) -> LandmarkResult:
    """Extract complete cycles. Capnogram peaks denote the plateau before CO2 fall.

    Flow peaks are positive phase magnitudes (L/s for airflow, relative flow
    for nasal pressure); flatness is active mean flow divided by peak flow.
    Only calibrated airflow supplies tidal volume. Gas metrics use native units.
    With capno delay compensation all output times use the corrected gas clock.
    Finite bounded flatlines with cyclic recovery can clear a loose flag. Unknown-polarity cycle
    times remain usable as instrument phase but have no anatomical sign.
    """
    x, t = _inputs(signal, fs, sensor, time_s)
    rail, loose = _faults(x, t, fs, sensor, clip_mask, loose_mask)
    if polarity == "auto":
        p = infer_polarity(
            np.where(loose, np.nan, x),
            fs,
            sensor=sensor,
            time_s=t,
            ecg=ecg,
            ecg_fs=ecg_fs,
            ecg_time_s=ecg_time_s,
            ppg_time_s=ppg_time_s,
            ppg=ppg,
            ppg_fs=ppg_fs,
        )
    elif polarity in (1, -1):
        ev_known: dict[str, float] = {}
        if (ecg is not None or ppg is not None) and sensor in {"belt", "ac_belt", "rip", "thermistor"}:
            obs = _collect_rsa_obs(
                np.where(loose, np.nan, x), t, fs, sensor,
                ecg, ecg_fs, ecg_time_s, ppg, ppg_fs, ppg_time_s,
            )
            if obs:
                ev_known["rsa_alignment"] = float(np.median([s[0] for s in obs]))
                ev_known.update(_summarize_rsa_lag(obs, int(polarity)))
        p = PolarityEstimate(int(polarity), "known", 1.0, ev_known)
    elif polarity == "unknown":
        p = PolarityEstimate(None, "unknown", 0.0, {})
    else:
        raise ValueError("polarity must be auto, unknown, 1 or -1")
    shift = Hardware().capno_delay_s if compensate_lag and sensor == "capnogram" else 0.0
    t = t - shift
    states = np.full(len(x), 999, dtype=np.int16)
    records, runs = [], []
    status = "true" if p.status == "known" else p.status
    sec_starts = (
        np.sort(np.asarray(secondary_starts_s, float))
        if secondary_starts_s is not None and len(secondary_starts_s)
        else None
    )
    sec_peaks = (
        np.sort(np.asarray(secondary_peaks_s, float))
        if secondary_peaks_s is not None and len(secondary_peaks_s)
        else None
    )
    segment_ids = np.full(len(x), -1, int)
    for seg, (a, b) in enumerate(_segments(t, ~loose, fs)):
        segment_ids[a:b] = seg
        if b - a < 3:
            continue
        raw = x[a:b] * (p.polarity or 1)
        fast_hz = _dominant_resp_hz(raw, fs) if sensor in {"rip", "belt", "ac_belt", "impedance"} else 0.0
        v, y = _velocity(raw, fs, sensor, compensate_lag, fast_hz=fast_hz)
        st = _states(v, fs, sensor, y=y, fast_hz=fast_hz)
        if sensor == "capnogram":
            st = _capno_states(y, st, fs)
        clock = t[a:b]
        lobes = _movements(st, v, y, raw, clock, fs, sensor, rail=rail[a:b])
        states[a:b] = st
        min_dur = (
            0.30
            if sensor in (FLOW_SENSORS | {"capnogram"})
            else (min(0.38, max(0.28, 0.55 / fast_hz)) if fast_hz > 0.65 else 0.60)
        )
        for first, second, third in zip(lobes, lobes[1:], lobes[2:]):
            if first.sign != 1 or first.start == 0:
                continue
            start, ie = first.onset, first.offset
            es, ee = second.onset, second.offset
            end = third.onset
            peak_i, peak_e = first.peak, second.peak
            etco2 = etco2_time = slope = np.nan
            if sensor == "capnogram":
                # Gas remains in expiration through the alveolar plateau.
                ie, ee = es, end
                peak_e, slope = _plateau(y, clock, second, third.start)
                etco2, etco2_time = y[peak_e], clock[peak_e]
            dur, ti, te = end - start, ie - start, ee - es
            if not min_dur <= dur <= 180 or ti <= 0 or te <= 0:
                continue
            ip, ep = clock[peak_i], clock[peak_e]
            i, m = clock.searchsorted([start, end])
            if i >= m:
                continue
            exc = np.ptp(y[i:m])
            flow_shape = (np.nan,) * 8
            vt = np.nan
            if sensor in FLOW_SENSORS:
                qi, qe = y[peak_i], -y[peak_e]
                if qi > 0 and qe > 0:
                    ai, ae = _lobe_area(y, clock, first), _lobe_area(y, clock, second)
                    tpi, tpe = (ip - start) / ti, (ep - es) / te
                    flow_shape = (tpi, tpe, tpi - tpe, ai / (ti * qi), ae / (te * qe),
                                  qi, qe, np.log(qi / qe))
                    if sensor == "airflow":
                        vt = ai
            s_lo, s_hi = _timing_hdi(
                start, dur, raw, y, v, clock, rail[a:b], fs, sensor, sec_starts
            )
            p_lo, p_hi = _timing_hdi(
                ie, dur, raw, y, v, clock, rail[a:b], fs, sensor, sec_peaks
            )
            records.append(
                (
                    start,
                    start,
                    ip,
                    ie,
                    es,
                    ep,
                    ee,
                    end,
                    dur,
                    60 / dur,
                    ti,
                    te,
                    es - ie,
                    end - ee,
                    ti / dur,
                    ti / te,
                    exc,
                    vt,
                    rail[a + i : a + m].any(),
                    status,
                    sensor,
                    seg,
                    *flow_shape,
                    etco2,
                    etco2_time,
                    slope,
                    s_lo,
                    s_hi,
                    p_lo,
                    p_hi,
                )
            )
    # Faults and missing clock intervals break runs even if signs match.
    for seg, (a, b) in enumerate(_segments(t, np.ones(len(x), bool), fs)):
        for i, j in _spans(states[a:b]):
            lo, hi = a + i, a + j
            end = t[hi] if hi < b else t[hi - 1] + 1 / fs
            runs.append(
                (
                    int(states[lo]),
                    t[lo],
                    end,
                    end - t[lo],
                    lo,
                    hi,
                    segment_ids[lo] if states[lo] != 999 else -1,
                )
            )
    run_columns = ["state", "start_s", "end_s", "duration_s", "start_index", "stop_index", "segment"]
    summary = {
        "source_sensor": sensor,
        "sampling_rate_hz": float(fs),
        "clock_shift_s": -shift,
        "timing_interval_method": "tier1_heuristic",
        "clip_fraction": float(rail.mean()),
        "polarity_known": status,
        "loose_fraction": float(loose.mean()),
    }
    for k in ("rsa_phase_lag_s", "rsa_plv", "rsa_implied_ac_hp_hz"):
        if k in p.evidence:
            summary[k] = p.evidence[k]
    return LandmarkResult(
        pd.DataFrame.from_records(records, columns=LANDMARK_COLUMNS),
        states,
        pd.DataFrame(runs, columns=run_columns),
        p,
        rail,
        loose,
        summary,
    )
