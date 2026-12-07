"""Research annotations derived from respiratory waveforms on their native clock."""

from __future__ import annotations

import json
from dataclasses import dataclass

import numpy as np
import pandas as pd
from scipy.ndimage import (
    gaussian_filter1d,
    maximum_filter1d,
    minimum_filter1d,
    uniform_filter1d,
)
from scipy.signal import butter, correlate, find_peaks, hilbert, sosfiltfilt

from . import __version__
from .landmarks import (
    LandmarkResult,
    PolarityEstimate,
    _flow_zero,
    _inputs,
    _runs,
    _segments,
    _window,
    extract_landmarks,
)

EVENT_COLUMNS = (
    "onset_s",
    "end_s",
    "duration_s",
    "event_type",
    "subtype",
    "confidence",
    "evidence_tier",
    "censored_reason",
    "source_sensor",
    "peak_ratio",
    "n_breaths",
)


@dataclass
class AnnotationResult:
    landmarks: LandmarkResult
    breaths: pd.DataFrame
    events: pd.DataFrame
    resp_events: pd.DataFrame
    sensor_events: pd.DataFrame
    scores: dict[str, float | None]
    traces: dict[str, np.ndarray]
    polarity: PolarityEstimate
    summary: dict


def _tapers(depth, measured, start, end):
    """Require an abrupt onset and several elevated breaths followed by recovery."""
    labels = np.full(len(depth), -1, int)
    for i in np.flatnonzero(depth >= 1.45):
        if i < 1 or labels[i] >= 0 or i + 2 >= len(depth):
            continue
        if not np.isfinite(measured[i - 1]) or measured[i] < 1.25 * measured[i - 1]:
            continue
        rise = depth[i] * (1 - measured[i - 1] / measured[i])
        if rise < 0.25 or depth[i + 1] < 1 + 0.30 * (depth[i] - 1) or depth[i + 1] > depth[i]:
            continue
        for j in range(i + 2, len(depth)):
            elapsed = end[j] - start[i]
            part = depth[i : j + 1]
            if elapsed > 60 or not np.isfinite(part).all() or depth[j] > depth[i]:
                break
            steps = -np.diff(part)
            if (
                elapsed >= 10
                and depth[j] <= 0.78 * depth[i]
                and np.mean(steps > 0) >= 0.65
                and rise > 1.35 * np.mean(steps)
                and rise >= 0.5 * (depth[i] - 1)
                and np.median(part[1:-1]) > 1.1
            ):
                # Include the remainder of the descent up to the local baseline.
                while j + 1 < len(depth) and 1 <= depth[j + 1] < depth[j] and end[j + 1] - start[i] <= 60:
                    j += 1
                labels[i : j + 1] = i
                break
            if depth[j] < 1:
                break
    return labels


def _transients(x, fs, sensor, external):
    """Identify short interruptions returning to same-sign flow, then broadband jerks."""
    scale = np.ptp(np.quantile(x, [0.05, 0.95]))
    swallow = np.zeros(len(x), bool)
    if not scale or len(x) < 5:
        return swallow, external.copy()
    d = np.diff(x, prepend=x[0])
    mad = np.median(np.abs(d - np.median(d)))
    # A discontinuity must also be appreciable in native breath-amplitude units.
    jerk = abs(d) > max(5 * 1.4826 * mad, 0.14 * scale)
    # A steep but smooth expiratory lobe is physiological. Require a
    # discontinuity in slope for the single-sample motion criterion.
    jerk &= abs(np.diff(d, prepend=d[0])) > 0.08 * scale
    if sensor in {"airflow", "rip"}:
        quiet = (
            abs(x) < 0.035 * scale
            if sensor == "airflow"
            else abs(gaussian_filter1d(x, max(0.65, 0.05 * fs), order=1)) < 0.06 * scale / fs
        )
        for a, b in _runs(quiet):
            if a < 2 or b >= len(x) - 1 or not 0.08 <= (b - a) / fs < 2.5:
                continue
            w = _window(fs, 0.24)
            left, right = x[max(0, a - w) : a], x[b : b + w]
            if sensor == "airflow":
                before, after = np.median(left), np.median(right)
                notch = before * after > 0 and min(abs(before), abs(after)) > 0.12 * scale
            else:
                before, after = left[-1] - left[0], right[-1] - right[0]
                notch = before * after > 0 and min(abs(before), abs(after)) > 0.024 * scale
            if notch:
                swallow[a:b] = True
    if fs > 4 and len(x) > 18:
        high = sosfiltfilt(butter(2, min(3.0, 0.4 * fs), fs=fs, btype="high", output="sos"), x)
        energy = np.sqrt(np.maximum(0, uniform_filter1d(high**2, _window(fs, 0.3))))
        jerk &= energy > 0.05 * scale
        jerk |= energy > max(0.13 * scale, 6 * np.median(energy))
    if sensor == "capnogram":
        # The physiological CO2 fall is sharp. Test broadband energy against
        # the size of habitual transitions on this channel.
        jerk = np.zeros(len(x), bool)
        if fs > 4 and len(x) > 18:
            jerk = energy > max(0.20 * scale, 2.5 * np.quantile(energy, 0.95))
    guard = maximum_filter1d(swallow, _window(fs, 0.8))
    motion = maximum_filter1d(jerk & ~guard, _window(fs, 0.8)) | external
    swallow &= ~maximum_filter1d(motion, _window(fs, 0.5))
    return swallow, motion


def _ac_pauses(y, fs, period):
    """Find loss and return of oscillation while an AC strap is still recording."""
    if fs <= 1.2 or len(y) <= max(15, 3 * fs * period):
        return []
    sos = butter(2, [0.15, 0.60], fs=fs, btype="bandpass", output="sos")
    wave = sosfiltfilt(sos, y)
    power = uniform_filter1d(wave**2, _window(fs, period / 2))
    rms = np.sqrt(np.maximum(0, power))
    ref = pd.Series(rms).rolling(_window(fs, 90), center=True, min_periods=1).quantile(0.65).to_numpy()
    pauses = []
    flank = _window(fs, 2 * period)
    for i, j in _runs(rms < 0.35 * ref):
        if j - i < 4 * fs or i < flank or j + flank > len(y):
            continue
        # Exclude the filter transition at either end when checking the quiet core.
        trim = min(_window(fs, period / 2), (j - i) // 4)
        core = slice(i + trim, j - trim)
        if np.median(rms[core]) > 0.15 * np.median(ref[core]):
            continue
        before, after = slice(i - flank, i), slice(j, j + flank)
        if any(np.median(rms[side]) < 0.6 * np.median(ref[side]) for side in (before, after)):
            continue
        # Third differences suppress a smooth AC relaxation and retain sample
        # jitter. Require residual variation of both signs relative to the
        # neighbouring recording; a frozen ADC or noiseless decay fails here.
        residual = np.diff(y[core], n=3)
        if len(residual) < 3:
            continue
        jitter = min(np.median(abs(np.diff(y[side], n=3))) for side in (before, after))
        floor = max(0.05 * jitter, 16 * np.spacing(np.max(abs(y[core]))))
        low, high = np.quantile(residual, [0.25, 0.75])
        if low < -floor and high > floor:
            pauses.append((i, j, True))
    # Invert the nominal one-pole high-pass in derivative form. The
    # oscillation envelope erodes a four-second arrest at both ends.
    # The reconstructed velocity localises the flat chest wall even while
    # the recorded belt is still relaxing exponentially.
    smooth = gaussian_filter1d(y, max(0.65, 0.12 * fs))
    speed = np.gradient(smooth) * fs + 2 * np.pi * 0.05 * (smooth - np.median(y))
    ref_speed = pd.Series(abs(speed)).rolling(_window(fs, 40), center=True, min_periods=1).quantile(0.90)
    for i, j in _runs(abs(speed) < 0.095 * ref_speed.to_numpy()):
        if (j - i) / fs < 4 or i < flank or j + flank > len(y):
            continue
        core = slice(i + _window(fs, 0.4), j - _window(fs, 0.4))
        jitter = min(
            np.median(abs(np.diff(y[side], n=3))) for side in (slice(i - flank, i), slice(j, j + flank))
        )
        floor = max(0.05 * jitter, 16 * np.spacing(max(abs(y[core]).max(), 1.0)))
        q1, q3 = np.quantile(np.diff(y[core], n=3), [0.25, 0.75])
        if (
            q1 < -floor
            and q3 > floor
            and all(
                np.median(rms[side]) > 0.6 * np.median(ref[side])
                for side in (slice(i - flank, i), slice(j, j + flank))
            )
        ):
            pauses = [old for old in pauses if old[1] <= i or old[0] >= j]
            pauses.append((i, j, True))
    return sorted(pauses)


def _periodic(env, fs, reference, modulation=0.35):
    """Two complete peak–trough–peak or trough–peak–trough cycles."""
    # The envelope modulation of interest is below 1/30 Hz.
    stride = max(1, int(fs / 2))
    samples = np.arange(0, len(env), stride)
    fs /= stride
    smooth = gaussian_filter1d(env[samples], max(0.5, fs * 3), mode="nearest")
    hits = []
    for sign in (1, -1):
        peaks = find_peaks(sign * smooth, distance=_window(fs, 24), prominence=0.15 * reference)[0]
        peaks = np.unique(np.r_[0, peaks, len(smooth) - 1])
        for a, m, b in zip(peaks, peaks[1:], peaks[2:]):
            periods = np.diff([a, m, b]) / fs
            if np.min(periods) < 30 or np.max(periods) > 90 or max(periods) / min(periods) > 1.45:
                continue
            left = smooth[a : m + 1]
            right = np.interp(np.linspace(m, b, len(left)), np.arange(m, b + 1), smooth[m : b + 1])
            if min(np.std(left), np.std(right)) < 1e-12 or np.corrcoef(left, right)[0, 1] < 0.72:
                continue
            turns = []
            for i, j in ((a, m), (m, b)):
                y = smooth[i : j + 1]
                template = sign * np.cos(2 * np.pi * np.arange(len(y)) / (len(y) - 1))
                if np.corrcoef(y, template)[0, 1] < (0.92 if modulation >= 0.35 else 0.80):
                    break
                turns.append(np.ptp(y))
                turning = np.argmin(sign * y) / (j - i)
                if (
                    not 0.18 <= turning <= 0.82
                    or np.ptp(y) < modulation * (y.max() + y.min())
                    or np.ptp(y) < 0.25 * reference
                ):
                    break
            else:
                if min(turns) >= 0.65 * max(turns):
                    # Extend to supported adjacent extrema, including partial edge cycles.
                    half = int((b - a) / 4)
                    lo, hi = max(0, a - half), min(len(smooth) - 1, b + half)
                    for left, right in ((lo, a), (b, hi)):
                        flank = smooth[left : right + 1]
                        if len(flank) < 4 or np.ptp(flank) < 0.55 * np.mean(turns):
                            continue
                        shape = sign * np.cos(np.pi * np.arange(len(flank)) / (len(flank) - 1))
                        if right == a:
                            shape = -shape
                        if np.corrcoef(flank, shape)[0, 1] > 0.93:
                            if right == a:
                                a = lo
                            else:
                                b = hi
                    hits.append((a, b + 1))
    mask = np.zeros(len(env), bool)
    for a, b in hits:
        mask[a * stride : b * stride] = True
    return mask


def _low_intervals(y, fs, period, sensor, ratio, base):
    # A centred range erodes the edges of a flat event by up to half a breath.
    # Short-window range localises a flat dwell independently of slow attenuation.
    short = _window(fs, 0.6)
    flat = (maximum_filter1d(y, short) - minimum_filter1d(y, short)) < 0.035 * base
    if sensor == "airflow":
        flat &= abs(y) <= 0.08 * base
    flat_windows = []
    for i, j in _runs(flat):
        if j - i < (4 - 0.5) * fs and j - i < 2.2 * period * fs:
            continue
        i, j = max(0, i - short // 2), min(len(y), j + short // 2)
        if (j - i) / fs < 4:
            continue
        flat_windows.append((i, j))
    intervals = [(i, j, True) for i, j in flat_windows]
    # Refine the edges of reduced (still cycling) ventilation on a
    # phase-insensitive amplitude proxy. A fixed padding can promote
    # an eight-second dip into a ten-second event.
    speed = gaussian_filter1d(y, max(0.6, 0.08 * fs), order=1) * fs * period / (2 * np.pi)
    amplitude = np.hypot(y - uniform_filter1d(y, _window(fs, period)), speed)
    for i, j in _runs(ratio <= 0.70):
        if (j - i) / fs < 10 - period or any(i < v and j > u for u, v in flat_windows):
            continue
        radius = _window(fs, period)
        interior = amplitude[i + radius // 2 : j - radius // 2]
        if not len(interior):
            continue
        low = np.mean(interior)
        boundaries = []
        for edge, direction in ((i, -1), (j, 1)):
            left, right = max(0, edge - radius), min(len(y), edge + radius)
            outside = (
                amplitude[max(0, left - 2 * radius) : left]
                if direction == -1
                else amplitude[right : right + 2 * radius]
            )
            if len(outside) < radius:
                boundaries.append(edge)
                continue
            high = np.mean(outside)
            # Moving the split trades one low-amplitude residual for a normal one.
            residual = (amplitude[left:right] - high) ** 2 - (amplitude[left:right] - low) ** 2
            loss = np.r_[0, np.cumsum(residual)]
            boundaries.append(left + (np.argmin(loss) if direction == -1 else np.argmax(loss)))
        start, stop = boundaries
        stop = min(len(y), stop + 1)
        if stop - start >= np.ceil(fs * 10):
            intervals.append((start, stop, False))
    return intervals


def _effort(chest, abdomen, a, b, fs):
    if chest is None:
        return None, []
    window = _window(fs, 30)
    verdicts, evidence = [], []
    for half in np.array_split(np.arange(a, b), 2):
        signals, ratios = [], []
        for strap in (chest, abdomen):
            pre = strap[max(0, a - window) : a]
            wave = strap[half]
            if (
                len(half) < 3
                or len(pre) < fs * 4
                or not np.isfinite(pre).all()
                or not np.isfinite(wave).all()
            ):
                return None, []
            ref = np.std(pre)
            if ref < 1e-12:
                return None, []
            signals.append(wave - wave.mean())
            ratios.append(np.std(wave) / ref)
        half_evidence = {
            "chest_fraction": float(ratios[0]),
            "abdomen_fraction": float(ratios[1]),
            "phase_lag_deg": None,
            "correlation": None,
        }
        evidence.append(half_evidence)
        if max(ratios) < 0.25:
            verdicts.append("central")
            continue
        lag = corr = 0.0
        if min(ratios) > 0.08:
            c, d = signals
            lag = abs(
                np.angle(np.mean(np.exp(1j * (np.angle(hilbert(c)) - np.angle(hilbert(d))))), deg=True)
            )
            corr = np.corrcoef(c, d)[0, 1]
            half_evidence.update(phase_lag_deg=float(lag), correlation=float(corr))
        half_evidence["paradoxical_effort"] = bool(lag > 55 or corr < -0.15)
        verdicts.append("obstructive")
    if verdicts[0] == verdicts[1]:
        return verdicts[0], evidence
    return ("mixed" if verdicts == ["central", "obstructive"] else None), evidence


def _breath_events(land, t, invalid, sensor):
    b = land.breaths.copy()
    starts, ends = t.searchsorted(b.start_s), t.searchsorted(b.end_s)
    prefix = np.r_[0, np.cumsum(invalid)]
    reject = prefix[ends] > prefix[starts]
    clipped = b.clipped.to_numpy(bool)
    depth = b["vt_l" if sensor == "airflow" else "excursion"].astype(float).mask(reject | clipped)
    duration = b.duration_s.astype(float).mask(reject)
    groups = (b.segment.ne(b.segment.shift()) | reject | np.r_[False, reject[:-1]][: len(b)]).cumsum()

    def median(values):
        return values.groupby(groups).transform(
            lambda s: s.rolling(21, center=True, min_periods=3).median()
        )

    reference = median(duration)
    b["depth_ratio"] = depth / median(depth)
    b["duration_ratio"] = duration / reference
    b["post_sigh_pause_s"] = b.trough_dwell_s.astype(float)
    b["has_inh_pause"] = b.peak_dwell_s.astype(float) >= 4
    b["has_exp_pause"] = b.post_sigh_pause_s >= 4
    b["event_censored"] = clipped | reject
    b["censored_reason"] = np.select([reject, clipped], ["transient_or_fault", "rail_clipping"], default="")
    labels = np.full(len(b), -1, int)
    for ix in b.groupby(groups, sort=False).indices.values():
        sub = b.iloc[ix]
        ids = _tapers(
            sub.depth_ratio.to_numpy(),
            depth.iloc[ix].to_numpy(),
            sub.start_s.to_numpy(),
            sub.end_s.to_numpy(),
        )
        labels[ix] = np.where(ids >= 0, ids + ix[0], -1)
    b["burst_id"], b["in_burst"] = labels, labels >= 0
    threshold = 1.75 if sensor == "airflow" else 1.85
    flanks = pd.concat([depth.groupby(groups).shift(i) for i in (-1, 1)], axis=1).max(axis=1)
    deep = b.depth_ratio.ge(threshold) & depth.ge(1.15 * flanks)
    excess = duration - reference
    delayed = (excess >= 1.35) & (b.duration_ratio >= 1.28)
    # A held plateau extends the clock without establishing a deep breath.
    viable = ~reject & ~b.in_burst & ~b.has_exp_pause & ~b.has_inh_pause
    if sensor == "ac_belt":
        viable &= duration < 2.5 * reference
    b["is_sigh"] = viable & (deep | delayed)
    timing = np.minimum(excess.clip(lower=0) / 1.35, (b.duration_ratio - 1).clip(lower=0) / 0.28)
    amp = ((b.depth_ratio - 1) / (threshold - 1)).clip(0, 1).fillna(0)
    b["sigh_confidence"] = np.where(
        viable,
        np.maximum(0.80 * amp, 0.60 * timing.fillna(0).clip(0, 1))
        + 0.10 * delayed * (clipped | (b.post_sigh_pause_s >= 0.6)),
        0.0,
    )
    return b.loc[
        :,
        [
            *land.breaths.columns,
            "depth_ratio",
            "duration_ratio",
            "is_sigh",
            "sigh_confidence",
            "post_sigh_pause_s",
            "in_burst",
            "burst_id",
            "has_inh_pause",
            "has_exp_pause",
            "event_censored",
            "censored_reason",
        ],
    ]


def _matched_burst(y, fs, period, base, damp, support):
    # Decimate the smoothed RMS to a common clock before matching. The response
    # at index i describes a fast rise beginning at i and its subsequent decay.
    stride = max(1, round(fs / 2))
    hz = fs / stride
    width = _window(fs, period)
    residual = y - uniform_filter1d(y, width, mode="nearest")
    rms = np.sqrt(np.maximum(0, uniform_filter1d(residual**2, width)))[::stride]
    ref = base[::stride]
    if len(rms) < max(18, 35 * hz) or hz <= 0.21:
        return np.zeros(len(y))
    sos = butter(2, [0.02, 0.10], fs=hz, btype="bandpass", output="sos")
    env = sosfiltfilt(sos, rms / np.maximum(ref, 1e-12))
    clock = np.arange(_window(hz, 40)) / hz
    kernel = np.where(clock < 5, clock / 5, np.exp(-(clock - 5) / 25))
    kernel -= kernel.mean()
    weights = (1 - maximum_filter1d(damp, _window(fs, 8)))[::stride]
    response = correlate(env * weights, kernel, mode="full", method="fft")[len(kernel) - 1 :]
    response = np.clip(9 * response / np.dot(kernel, kernel), 0, 1)
    native = np.interp(np.arange(len(y)), np.arange(len(rms)) * stride, response)
    return np.maximum(native, 0.8 * gaussian_filter1d(support.astype(float), max(0.5, fs))) * (1 - damp)


def _hold_type(sensor, p, y, i, j, fs):
    ac = sensor == "ac_belt"
    if p.polarity is None:
        return "flat_belt_candidate" if ac or sensor == "belt" else "unclassified_hold"
    w = _window(fs, 0.32)
    suffix = "hold" if j - i >= 8 * fs else "pause"
    if ac:
        k = min(j, i + _window(fs, 4))
        delta = np.median(y[max(i, k - w) : k]) - np.median(y[i : min(k, i + w)])
        return (
            "flat_belt_" + ("insp_" if delta < 0 else "exp_") + suffix
            if suffix == "hold"
            else ("insp_pause" if delta < 0 else "exp_pause")
        )
    left = y[max(0, i - _window(fs, 2)) : i]
    right = y[j : j + _window(fs, 2)]
    neighbours = np.r_[y[max(0, i - _window(fs, 12)) : i], y[j : j + _window(fs, 12)]]
    if not len(left) or not len(right):
        return "unclassified_hold"
    if sensor in {"airflow", "thermistor"}:
        active = left[abs(left) > 0.07 * np.ptp(neighbours)]
        resume = right[abs(right) > 0.07 * np.ptp(neighbours)]
        if not len(active) and not len(resume):
            return "unclassified_hold"
        high = active[-1] > 0 if len(active) else resume[0] < 0
    else:
        lo, hi = np.quantile(neighbours, [0.08, 0.92])
        level = (np.median(y[i:j]) - (hi + lo) / 2) / max((hi - lo) / 2, 1e-12)
        if abs(level) <= 0.25:
            return "unclassified_hold"
        high = level > 0
        if sensor == "capnogram":
            high = not high
    return ("insp_" if high else "exp_") + suffix


def annotate_respiration(
    signal: np.ndarray,
    fs: float,
    *,
    sensor: str = "belt",
    time_s: np.ndarray | None = None,
    polarity: str | int = "auto",
    clip_mask: np.ndarray | None = None,
    loose_mask: np.ndarray | None = None,
    rip_chest: np.ndarray | None = None,
    rip_abdomen: np.ndarray | None = None,
    spo2: np.ndarray | None = None,
    spo2_fs: float | None = None,
    ecg: np.ndarray | None = None,
    ecg_fs: float | None = None,
    ppg: np.ndarray | None = None,
    ppg_fs: float | None = None,
    motion: np.ndarray | None = None,
    compensate_lag: bool = False,
    run_id: str = "run",
    source_channel: str | None = None,
) -> AnnotationResult:
    """Annotate candidate events. Rates use observed recording time, in minutes or hours.

    Auxiliary RIP and motion use the primary grid. Separate-rate cardiac and
    SpO2 channels start on the uncorrected primary clock. SpO2 is in percent.
    """
    x, t = _inputs(signal, fs, sensor, time_s)
    land = extract_landmarks(
        x,
        fs,
        sensor=sensor,
        time_s=t,
        polarity=polarity,
        clip_mask=clip_mask,
        loose_mask=loose_mask,
        ecg=ecg,
        ecg_fs=ecg_fs,
        ppg=ppg,
        ppg_fs=ppg_fs,
        compensate_lag=compensate_lag,
    )

    def channel(values):
        arr = np.asarray(values, float)
        if arr.shape != x.shape:
            raise ValueError("RIP and motion channels must match the primary grid")
        return arr

    if (rip_chest is None) != (rip_abdomen is None):
        raise ValueError("Supply chest and abdomen together")
    chest = None if rip_chest is None else channel(rip_chest)
    abdomen = None if rip_abdomen is None else channel(rip_abdomen)
    sat = None if spo2 is None else np.asarray(spo2, float)
    if sat is not None:
        if sat.ndim != 1 or (spo2_fs is None and sat.shape != x.shape):
            raise ValueError("Supply spo2_fs for an independent saturation clock")
        if spo2_fs is not None and (not np.isfinite(spo2_fs) or spo2_fs <= 0):
            raise ValueError("Expected positive spo2_fs")
        sat_t = t if spo2_fs is None else t[0] + np.arange(len(sat)) / spo2_fs
    native_t = t
    t = t + land.summary["clock_shift_s"]
    observed = ~land.loose_mask
    spans = list(_segments(t, observed, fs))
    swallow = np.zeros(len(t), bool)
    moving = np.zeros(len(t), bool) if motion is None else channel(motion) > 0.5
    clean = x.copy() * (land.polarity.polarity or 1)
    for a, b in spans:
        if b - a >= 5:
            if sensor in {"airflow", "thermistor"}:
                clean[a:b] = _flow_zero(clean[a:b], fs)
            swallow[a:b], moving[a:b] = _transients(clean[a:b], fs, sensor, moving[a:b])
    breaths = _breath_events(land, t, ~observed | swallow | moving, sensor)
    traces = {k: np.zeros(len(t)) for k in ("sigh_prob", "burst_prob", "pause_prob", "periodic_prob")}
    records = []

    def emit(start, stop, kind, sub, tier, conf, r=np.nan, n=0, reason=None):
        records.append((start, stop, stop - start, kind, sub, conf, tier, reason, sensor, r, n))

    period = np.clip(breaths.duration_s.median(), 1.2, 10) if len(breaths) else 4.0
    taper = np.zeros(len(x), bool)
    for row in breaths.itertuples():
        i, j = t.searchsorted([row.start_s, row.end_s])
        traces["sigh_prob"][i:j] = row.sigh_confidence
        taper[i:j] = row.in_burst
    for _, g in breaths[breaths.in_burst].groupby("burst_id"):
        emit(
            g.start_s.iloc[0],
            g.end_s.iloc[-1],
            "tapering_burst",
            "descending_envelope",
            "breath_depth",
            0.85,
            g.depth_ratio.max(),
            len(g),
        )
    effort_evidence = {}
    counts = {"apnoea": 0, "hypopnoea": 0}
    for active, sub in ((swallow, "swallow"), (moving, "motion")):
        for i, j in _segments(t, active & observed, fs):
            emit(t[i], t[j - 1] + 1 / fs, "swallow_or_motion", sub, "waveform_transient", 0.75)
    airway = sensor in {"airflow", "capnogram", "thermistor"}
    usable = observed & ~moving & ~swallow
    for a, b in _segments(t, usable, fs):
        y = clean[a:b]
        if len(y) < max(20, fs * 2 * period) or not np.ptp(y):
            continue
        width = _window(fs, period)
        env = maximum_filter1d(y, width) - minimum_filter1d(y, width)
        # Causal 90th percentile, with a half-window guard for the centred
        # range measurement. Long events use the baseline at their onset.
        normal = ~(taper[a:b] | (traces["sigh_prob"][a:b] >= 0.60))
        normal = ~maximum_filter1d(~normal, width)
        hist = (
            pd.Series(np.where(normal, env, np.nan))
            .shift(width // 2 + 1)
            .rolling(_window(fs, 120), min_periods=width)
            .quantile(0.90)
        )
        base = hist.to_numpy()
        available = np.isfinite(base)
        if not available.any():
            continue
        base = np.maximum(hist.bfill().to_numpy(), 1e-12)
        ratio = env / base
        periodic = _periodic(env, fs, np.median(base)) if len(y) >= fs * 60 else np.zeros(len(y), bool)
        rhythmic = _periodic(env, fs, np.median(base), modulation=0.13) if len(y) >= fs * 60 else periodic
        for i, j in _runs(periodic):
            emit(
                t[a + i],
                t[a + j - 1] + 1 / fs,
                "periodic_breathing",
                "crescendo_decrescendo",
                "envelope_modulation",
                0.8,
            )
        traces["periodic_prob"][a:b] = 0.8 * periodic
        damper = np.where(traces["sigh_prob"][a:b] >= 0.6, traces["sigh_prob"][a:b], 0.0)
        burst = _matched_burst(y, fs, period, base, damper, taper[a:b])
        traces["burst_prob"][a:b] = np.where(periodic, 0.2 * burst, burst)
        intervals = _low_intervals(y, fs, period, sensor, ratio, base)
        if sensor == "ac_belt":
            pauses = _ac_pauses(y, fs, period)
            intervals = pauses + [
                (i, j, f)
                for i, j, f in intervals
                if not f and not any(i < v and j > u for u, v, _ in pauses)
            ]
        for i, j, flat in intervals:
            if not available[i] or land.clip_mask[a + i : a + j].any():
                continue
            start, stop = t[a + i], t[a + j - 1] + 1 / fs
            dur = stop - start
            core = env[i + width // 2 : max(i + width // 2 + 1, j - width // 2)] / base[i]
            r = float(np.median(core)) if len(core) else 1.0
            if not flat and (
                dur < 10 - 1e-8
                or periodic[i:j].any()
                or (np.ptp(np.quantile(core, [0.1, 0.9])) > 0.27 and r > 0.15)
            ):
                continue
            if sensor == "ac_belt" and not flat:
                # Motion-free deterministic relaxation has no oscillatory effort.
                interior = y[i + width // 2 : j - width // 2]
                if (
                    len(interior) < 4
                    or np.min(np.quantile(np.diff(interior, n=3), [0.25, 0.75]) * [-1, 1])
                    <= 1e-10 * base[i]
                ):
                    continue
            effort, halves = (
                _effort(chest, abdomen, *native_t.searchsorted([start, stop]), fs)
                if dur >= 10
                else (None, [])
            )
            desat = False
            if sat is not None:
                pre = sat[(sat_t >= start - 20) & (sat_t < start) & np.isfinite(sat)]
                after = sat[(sat_t >= start + 10) & (sat_t <= start + 45) & np.isfinite(sat)]
                desat = bool(len(pre) and len(after) and np.median(pre) - after.min() >= 3)
            if not flat and r >= 0.5 and rhythmic[i:j].any() and not desat:
                continue
            supported = airway or effort is not None or desat
            tier = (
                "confirmed_spo2"
                if desat
                else "dual_rip"
                if effort
                else "airway_signal"
                if airway
                else "belt_only_unconfirmed"
            )
            if flat and dur >= 4 - 1e-8:
                sub = _hold_type(sensor, land.polarity, y, i, j, fs)
                emit(start, stop, "pause_or_hold", sub, tier, 0.85 if supported else 0.55, r)
                traces["pause_prob"][a + i : a + j] = 0.85 if supported else 0.55
            if dur >= 10 - 1e-8 and r <= (0.70 if desat else 0.65):
                cat = "apnoea" if r <= 0.15 else "hypopnoea"
                sub = f"{effort}_{cat}" if effort else cat
                emit(start, stop, "apnoea_hypopnoea", sub, tier, 0.8 if supported else 0.4, r)
                counts[cat] += int(supported)
                if halves:
                    effort_evidence[float(start)] = halves
    # The discrete taper supplies its boundaries; the envelope match supplies
    # independent waveform support for the confidence assigned to that taper.
    for idx, record in enumerate(records):
        if record[3] == "tapering_burst":
            i, j = t.searchsorted(record[:2])
            strength = float(np.max(traces["burst_prob"][i:j]))
            records[idx] = (*record[:5], 0.55 + 0.4 * strength, *record[6:])
    for row in breaths[breaths.is_sigh].itertuples():
        i, j = t.searchsorted([row.start_s, row.end_s])
        if traces["pause_prob"][i:j].any() or traces["periodic_prob"][i:j].any():
            breaths.loc[row.Index, ["is_sigh", "sigh_confidence"]] = [False, 0.0]
            traces["sigh_prob"][i:j] = 0.0
            continue
        sub, tier = (
            ("clipped_deep_breath", "clipped_timing_only")
            if row.clipped
            else (
                ("isolated_sigh", "breath_depth")
                if row.depth_ratio >= 1.75
                else ("deep_breath_candidate", "breath_timing")
            )
        )
        emit(
            row.start_s,
            row.end_s,
            "sigh",
            sub,
            tier,
            row.sigh_confidence,
            row.depth_ratio,
            1,
            row.censored_reason or None,
        )
    events = pd.DataFrame.from_records(records, columns=EVENT_COLUMNS).sort_values(
        "onset_s", ignore_index=True
    )
    span = observed.sum() / fs

    def rate(value, scale=1.0):
        return float(value * scale / span) if span else None

    kinds = events.event_type
    scores = {
        "sigh_rate_per_min": rate(sum(kinds == "sigh"), 60),
        "sigh_score": rate(traces["sigh_prob"].sum() / fs),
        "burst_rate_per_min": rate(sum(kinds == "tapering_burst"), 60),
        "burst_occupancy": rate(events.loc[kinds == "tapering_burst", "duration_s"].sum()),
        "burst_score": rate(traces["burst_prob"].sum() / fs),
        "pause_rate_per_min": rate(sum(kinds == "pause_or_hold"), 60),
        "apnoea_index_per_hr": rate(counts["apnoea"], 3600)
        if airway or chest is not None or sat is not None
        else None,
        "hypopnoea_index_per_hr": rate(counts["hypopnoea"], 3600)
        if airway or chest is not None or sat is not None
        else None,
        "periodic_occupancy": rate(np.count_nonzero(traces["periodic_prob"]) / fs),
        "swallow_rate_per_min": rate(sum(events.subtype == "swallow"), 60),
        "motion_fraction": rate(np.sum(moving & observed) / fs),
        "depth_censored": bool(land.clip_mask.any()),
        "polarity_status": land.polarity.status,
        "polarity_confidence": land.polarity.confidence,
    }
    for trace in traces.values():
        trace[~observed] = np.nan
    summary = dict(
        land.summary,
        effort_evidence=effort_evidence,
        observed_s=float(span),
        depth_censored=scores["depth_censored"],
    )
    result = AnnotationResult(
        land,
        breaths,
        events,
        pd.DataFrame(),
        pd.DataFrame(),
        scores,
        {"time_s": t, **traces},
        land.polarity,
        summary,
    )
    result.resp_events, result.sensor_events = to_harp_event_tables(
        result, run_id, source_channel=source_channel
    )
    return result


def _harp_frame(rows, columns):
    """Use nullable measures so to_dict('records') gives HARP None for missing values."""
    types = dict.fromkeys(columns, "string")
    for key in ("score", "onset_sd_s", "severity"):
        if key in types:
            types[key] = "Float64"
    types.update(event_number="Int64", onset_s="float64", duration_s="float64")
    frame = pd.DataFrame.from_records(rows, columns=columns).astype(types)
    frame = frame.sort_values("onset_s", kind="stable", ignore_index=True)
    if "source_channel" in frame:
        frame["event_number"] = frame.groupby("source_channel", sort=False).cumcount() + 1
    else:
        frame["event_number"] = np.arange(1, len(frame) + 1, dtype=np.int64)
    return frame


def to_harp_event_tables(
    result: AnnotationResult,
    run_id: str,
    *,
    source_channel: str | None = None,
    evidence_channels: tuple[str, ...] | list[str] | None = None,
    source_clock_id: str | None = None,
    time_reference_id: str | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Return HARP respiratory and sensor event records on the input sample clock.

    Pass either frame's to_dict("records") to the corresponding HARP writer.
    HARP serialises the evidence-channel list and accepts periodic_breathing with
    strict_kinds=False. Onset uncertainty and artefact severity are unmeasured.
    """
    if not isinstance(run_id, str) or not run_id.strip():
        raise ValueError("run_id must be a non-empty string")
    if evidence_channels is not None and (
        not isinstance(evidence_channels, (list, tuple))
        or not all(isinstance(c, str) and c.strip() for c in evidence_channels)
    ):
        raise ValueError("evidence_channels must be a list or tuple of channel names")
    provenance = {
        "run_id": run_id,
        "time_reference_id": time_reference_id or run_id,
        "detector": "phrenic.detect",
        "detector_version": __version__,
    }
    primary = source_channel or result.summary.get("source_sensor")
    resp_rows, sensor_rows = [], []
    mapping = {"sigh": "sigh", "tapering_burst": "burst", "periodic_breathing": "periodic_breathing"}
    for row in result.events.itertuples(index=False):
        channel = source_channel or row.source_sensor or primary
        subtype = row.subtype
        fields = ("subtype", "evidence_tier", "censored_reason", "peak_ratio", "n_breaths")
        motion = row.event_type == "swallow_or_motion" and subtype == "motion"
        details = {}
        for field in fields + (("confidence",) if motion else ()):
            value = getattr(row, field)
            if isinstance(value, np.generic):
                value = value.item()
            details[field] = None if pd.isna(value) else value
        if row.event_type == "apnoea_hypopnoea" and row.onset_s in result.summary["effort_evidence"]:
            details["effort_halves"] = result.summary["effort_evidence"][row.onset_s]
        common = {
            **provenance,
            "onset_s": row.onset_s,
            "duration_s": row.duration_s,
            "details": json.dumps(details, allow_nan=False),
        }
        if motion:
            sensor_rows.append(
                {
                    **common,
                    "kind": "motion_spike",
                    "source_channel": channel,
                    "source_clock_id": source_clock_id,
                }
            )
            continue
        if row.event_type == "pause_or_hold":
            kind = "breath_hold" if row.duration_s >= 8 - 1e-8 else "pause"
        elif row.event_type == "apnoea_hypopnoea":
            kind = "hypopnoea" if "hypopnoea" in subtype else "apnoea"
        elif row.event_type == "swallow_or_motion" and subtype == "swallow":
            kind = "swallow"
        elif row.event_type in mapping:
            kind = mapping[row.event_type]
        else:
            raise ValueError(f"Unknown event {row.event_type!r} with subtype {subtype!r}")
        channels = [channel] if evidence_channels is None else list(evidence_channels)
        if evidence_channels is None:
            if row.evidence_tier == "confirmed_spo2":
                channels.append("spo2")
            if row.evidence_tier == "dual_rip" or subtype.startswith(
                ("central_", "mixed_", "obstructive_")
            ):
                channels.extend(["rip_chest", "rip_abdomen"])
        resp_rows.append(
            {
                **common,
                "kind": kind,
                "score": row.confidence,
                "evidence_channels": ",".join(channels),
            }
        )

    t = result.traces["time_s"]
    fs = result.summary["sampling_rate_hz"]
    fault_kind = (
        "strap_loose" if result.summary["source_sensor"] in {"belt", "ac_belt", "rip"} else "dropout"
    )
    for mask, kind in (
        (result.landmarks.clip_mask, "rail_clip"),
        (result.landmarks.loose_mask, fault_kind),
    ):
        for first, last in _segments(t, mask, fs):
            sensor_rows.append(
                {
                    **provenance,
                    "source_channel": primary,
                    "kind": kind,
                    "onset_s": t[first],
                    "duration_s": t[last - 1] - t[first] + 1 / fs,
                    "source_clock_id": source_clock_id,
                    "details": "{}",
                }
            )

    key = ("run_id", "event_number")
    interval = ("kind", "onset_s", "duration_s")
    detector = ("detector", "detector_version")
    tail = ("time_reference_id", "details")
    resp_columns = key + interval + ("onset_sd_s", "score", "evidence_channels") + detector + tail
    sensor_columns = (
        key + ("source_channel",) + interval + ("severity",) + detector + ("source_clock_id",) + tail
    )
    return _harp_frame(resp_rows, resp_columns), _harp_frame(sensor_rows, sensor_columns)
