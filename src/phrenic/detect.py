"""Research annotations derived from respiratory waveforms on their native clock."""

from __future__ import annotations

import itertools
import json
from dataclasses import dataclass

import numpy as np
import pandas as pd
from scipy.ndimage import (
    gaussian_filter1d,
    maximum_filter1d,
    median_filter,
    minimum_filter1d,
    uniform_filter1d,
)
from scipy.signal import (
    butter,
    correlate,
    fftconvolve,
    find_peaks,
    hilbert,
    sosfiltfilt,
    windows,
)

from . import __version__
from .fusion import FusionResult, _rescue_b0, fuse_rip_straps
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


def _tapers(depth, measured, prior, start, end):
    """Require an abrupt onset and several elevated breaths followed by recovery."""
    labels = np.full(len(depth), -1, int)
    for i in np.flatnonzero(depth >= 1.45):
        if i < 1 or labels[i] >= 0 or i + 2 >= len(depth):
            continue
        if not np.isfinite(measured[i - 1]) or measured[i] < 1.25 * measured[i - 1]:
            continue
        # Adjacent displacement excursions share a trough. One enlarged
        # breath can inflate both; a taper must persist into a third breath.
        if depth[i + 2] <= 1.10:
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
                while (
                    j + 1 < len(depth)
                    and depth[j] > 1.08
                    and 1 <= depth[j + 1] < depth[j]
                    and end[j + 1] - start[i] <= 60
                ):
                    j += 1
                labels[i : j + 1] = i
                break
            if depth[j] < 1:
                break
    # Sustained arousal can raise several breaths together without a
    # monotonic taper. Hold the pre-surge reference fixed across the chain.
    for i in np.flatnonzero(measured >= 1.6 * prior):
        if i == 0 or not np.isfinite(measured[i - 1]) or measured[i - 1] >= 1.35 * prior[i]:
            continue
        j = i + 1
        while j < len(depth) and measured[j] >= 1.35 * prior[i] and end[j] - start[i] <= 60:
            j += 1
        if j - i >= 4:
            # Join any overlapping taper, including its recovery breaths.
            old = labels[i:j]
            labels[np.isin(labels, old[old >= 0])] = i
            labels[i:j] = i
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
        if sensor == "airflow":
            quiet = abs(x) < 0.035 * scale
        else:
            # Smooth enough to suppress ~1 Hz cardiogenic ripples on active
            # flanks while preserving genuine glottic-closed swallow arrests.
            vel = gaussian_filter1d(x, max(0.8, 0.08 * fs), order=1) * fs
            quiet = abs(vel) < 0.06 * scale
        for a, b in _runs(quiet):
            dur_s = (b - a) / fs
            min_dur = 0.08 if sensor == "airflow" else 0.24
            max_dur = 2.5 if sensor == "airflow" else 2.2
            if a < 2 or b >= len(x) - 1 or not min_dur <= dur_s < max_dur:
                continue
            w = _window(fs, 0.24)
            left, right = x[max(0, a - w) : a], x[b : b + w]
            if len(left) < 2 or len(right) < 2:
                continue
            if sensor == "airflow":
                before, after = np.median(left), np.median(right)
                notch = before * after > 0 and min(abs(before), abs(after)) > 0.12 * scale
            else:
                before, after = left[-1] - left[0], right[-1] - right[0]
                flank_speed = min(abs(before), abs(after)) / max(w / fs, 1 / fs)
                quiet_span = float(np.ptp(x[a:b]))
                quiet_speed = quiet_span / max(dur_s, 1 / fs)
                notch = (
                    before * after > 0
                    and min(abs(before), abs(after)) > 0.045 * scale
                    and quiet_span < 0.030 * scale
                    and flank_speed > 4.0 * max(quiet_speed, 0.02 * scale)
                )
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
    elif sensor in {"airflow", "nasal_pressure"}:
        # Direct airway sensors can carry habitual CPAP blower hum or brisk panting
        # reversals on every breath; require energy well above habitual 95th-pct transitions.
        jerk = np.zeros(len(x), bool)
        if fs > 4 and len(x) > 18:
            jerk = energy > max(0.20 * scale, 2.5 * np.quantile(energy, 0.95))
    guard = maximum_filter1d(swallow, _window(fs, 0.8))
    motion = maximum_filter1d(jerk & ~guard, _window(fs, 0.8)) | external
    swallow &= ~maximum_filter1d(motion, _window(fs, 0.5))
    return swallow, motion


def _coughs(x, fs, sensor, motion, external):
    """Exploratory cough candidates on polarity-resolved airway signals."""
    cough = np.zeros(len(x), bool)
    if sensor not in {"airflow", "thermistor"} or fs <= 4 or len(x) < 4 * fs:
        return cough
    low, middle, high = np.quantile(x, [0.05, 0.50, 0.95])
    scale = middle - low
    if scale <= 0:
        return cough
    # Local prominence measures the spike relative to BOTH flanks. The 90%
    # prominence width approximates its full excursion back to breathing.
    peaks, props = find_peaks(
        -x,
        height=3 * scale - middle,
        plateau_size=(None, _window(fs, 0.25)),
        prominence=3 * scale,
        wlen=_window(fs, 3),
        width=(None, None),
        rel_height=0.9,
    )
    for peak, left, right in zip(peaks, props["left_ips"], props["right_ips"]):
        if (peak - left) / fs >= 0.25 or (right - left) / fs >= 1.5:
            continue
        a, b = int(np.floor(left)), int(np.ceil(right)) + 1
        guard = _window(fs, 0.65)  # includes the motion detector's dilation
        lo, hi = max(0, a - 2 * guard), min(len(x), b + 2 * guard)
        if lo == 0 or hi == len(x) or external[lo:hi].any():
            continue
        if motion[lo : a - guard].any() or motion[b + guard : hi].any():
            continue
        if np.max(x[lo:hi]) > high + scale or np.min(x[lo:a]) < low - scale or np.min(x[b:hi]) < low - scale:
            continue
        cough[a:b] = True
    return cough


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
        if np.median(rms[core]) > 0.24 * np.median(ref[core]):
            continue
        before, after = slice(i - flank, i), slice(j, j + flank)
        if any(np.median(rms[side]) < 0.55 * np.median(ref[side]) for side in (before, after)):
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
        residual = np.diff(y[core], n=3)
        if len(residual) < 3:
            continue
        q1, q3 = np.quantile(residual, [0.25, 0.75])
        if (
            q1 < -floor
            and q3 > floor
            and all(
                np.median(rms[side]) >= 0.55 * np.median(ref[side])
                for side in (slice(i - flank, i), slice(j, j + flank))
            )
        ):
            pauses = [old for old in pauses if old[1] <= i or old[0] >= j]
            pauses.append((i, j, True))
    return sorted(pauses)


def _periodic(env, fs, reference, modulation=0.35):
    """Find at least three successive, similarly timed wax–wane cycles."""
    stride = max(1, int(fs / 2))
    hz = fs / stride
    smooth = gaussian_filter1d(env[::stride], max(0.5, hz * 1.8), mode="nearest")
    mask = np.zeros(len(env), bool)
    if reference <= 0 or np.ptp(smooth) < 0.25 * reference:
        return mask
    for sign in (1, -1):
        peaks = find_peaks(sign * smooth, distance=_window(hz, 16), prominence=0.15 * reference)[0]
        periods = np.diff(peaks) / hz
        good = np.zeros(len(periods), bool)
        # Extrema lie on the decimated clock. A 90 s interval can span
        # either 187 or 188 samples at 25/12 Hz, for example.
        steps = np.diff(peaks)
        for k in np.flatnonzero((steps >= np.floor(20 * hz)) & (steps <= np.ceil(90 * hz))):
            a, b = peaks[k : k + 2]
            cycle = smooth[a : b + 1]
            swing = np.ptp(cycle)
            if swing < max(modulation * (cycle.max() + cycle.min()), 0.25 * reference):
                continue
            turning = np.argmin(sign * cycle) / (b - a)
            if 0.18 <= turning <= 0.82:
                template = sign * np.cos(np.linspace(0, 2 * np.pi, len(cycle)))
                good[k] = np.corrcoef(template, cycle)[0, 1] >= (0.85 if modulation >= 0.35 else 0.80)
        for k in np.flatnonzero(good[:-2] & good[1:-1] & good[2:]):
            three = periods[k : k + 3]
            if three.max() <= 1.45 * three.min():
                mask[peaks[k] * stride : (peaks[k + 3] + 1) * stride] = True
    return mask


def _low_intervals(y, fs, period, sensor, ratio, base):
    # A centred range erodes the edges of a flat event by up to half a breath.
    # Short-window range localises a flat dwell independently of slow attenuation.
    short = _window(fs, 0.6)
    disp = sensor in {"belt", "rip", "impedance", "mri_b0"}
    y_flat = gaussian_filter1d(y, max(0.5, 0.08 * fs), mode="nearest") if disp else y
    flat_frac = 0.044 if disp else 0.035
    flat = (maximum_filter1d(y_flat, short) - minimum_filter1d(y_flat, short)) < flat_frac * base
    if sensor == "airflow":
        flat &= abs(y) <= 0.08 * base
    flat_windows = []
    for i, j in _runs(flat):
        if j - i < (4 - 0.5) * fs and j - i < 2.2 * period * fs:
            continue
        i, j = max(0, i - short // 2), min(len(y), j + short // 2)
        if (j - i) / fs < 4:
            continue
        if disp and float(np.ptp(y_flat[i:j])) > 0.22 * float(np.median(base[i:j])):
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


def _belt_deep_breaths(y, t, fs, usable, rail, breaths, rescued=None):
    """Measure prolonged, prominent belt excursions independently of fine landmarks."""
    cycles = []
    width = _window(fs, 5) | 1
    kernel = windows.gaussian(width, std=max(0.5, (width - 1) / 5))
    kernel /= kernel.sum()
    for a, b in _segments(t, usable, fs):
        if b - a < width:
            continue
        # Reject single-sample spikes within the motion-free span. Reflection
        # keeps smoothing local at faults and clock gaps.
        x = median_filter(y[a:b], size=3, mode="nearest")
        sd = x.std()
        if not sd:
            continue
        z = (x - x.mean()) / sd
        smooth = fftconvolve(np.pad(z, width // 2, mode="reflect"), kernel, mode="valid")
        peaks, props = find_peaks(smooth, distance=_window(fs, 2), prominence=(None, None))
        if len(peaks) < 3:
            continue
        troughs = np.array([i + smooth[i:j].argmin() for i, j in itertools.pairwise(peaks)])
        peak = peaks[1:-1]
        left, right = troughs[:-1], troughs[1:]
        rms = np.sqrt(np.maximum(0, uniform_filter1d(z**2, _window(fs, 6), mode="nearest")))
        prominence = props["prominences"]
        # Two more enlarged excursions distinguish a sustained shoulder from
        # a single broad or rippled crest, even when fine landmarks split it.
        shoulder = np.minimum(prominence[2:], np.r_[prominence[3:], np.nan])
        # At a lower rail the two neighbouring positive crests flank one
        # clipped excursion. Measure it once, centred on the trough.
        lower = rail[a + right] & ~rail[a + peak]
        centre = np.where(lower, right, peak)
        local_prominence = np.minimum(smooth[peak], smooth[peaks[2:]]) - smooth[right]
        left, right = np.where(lower, peak, left), np.where(lower, peaks[2:], right)
        recovered = np.zeros(len(peak), bool)
        ratio = np.full(len(peak), np.nan)
        if rescued is not None:
            # Use like-for-like excursions on this span even when the fine
            # landmark extractor has no row for a prolonged coarse cycle.
            excursion = np.array([np.ptp(x[i:j+1]) for i, j in zip(left, right)])
            unresolved = np.r_[0, np.cumsum(rail[a:b] & ~rescued[a:b])]
            repaired = np.r_[0, np.cumsum(rescued[a:b])]
            complete = unresolved[right+1] == unresolved[left]
            recovered = complete & (repaired[right+1] > repaired[left])
            reference = pd.Series(np.where(complete, excursion, np.nan)).rolling(
                21, center=True, min_periods=3
            ).median().to_numpy()
            np.divide(excursion, reference, out=ratio, where=reference > 0)
        cycles.append(
            pd.DataFrame(
                {
                    "peak": a + centre,
                    "left": a + left,
                    "right": a + right,
                    "duration": t[a + peaks[2:]] - t[a + peak],
                    "cycle_s": t[a + right] - t[a + left],
                    "prominence": np.where(lower, local_prominence, prominence[1:-1]),
                    "shoulder": shoulder,
                    "envelope": 2 * rms[centre],
                    "clipped": rail[a + centre],
                    "rescued": recovered,
                    "depth_ratio": ratio,
                }
            )
        )
    if not cycles:
        return pd.DataFrame()
    c = pd.concat(cycles, ignore_index=True)
    typical = c.duration.median()
    raw = c.duration - typical
    boost = c.envelope - c.envelope.median()
    # A symmetrically stretched breath splits its excess across two successive
    # peak intervals. Credit the enclosing trough interval only with concurrent
    # RMS expansion or an observed rail at the crest or trough.
    expanded = boost > 0.5 * c.envelope.std(ddof=0)
    raw = np.where(expanded | c.clipped, np.maximum(raw, c.cycle_s - c.cycle_s.median()), raw)
    excess = np.where(expanded & (raw > 1.3), typical + raw + 0.25 * boost, raw)
    typical_prominence = c.prominence.median()
    prominent = c.prominence >= typical_prominence + 0.10 + 0.15 * c.duration.std(ddof=0)
    c["sustained"] = c.shoulder > 1.10 * typical_prominence
    c["strength"] = np.sqrt(np.maximum(0, (excess - 1.5) * c.prominence))
    # Rail saturation censors prominence, but a boosted envelope alone
    # cannot rescue a clipped cycle without measured duration excess.
    timing_only = c.clipped & ~c.rescued
    c = c.loc[np.where(timing_only, raw > 1.5, prominent) & (c.strength > 0)].copy()
    # A rippled crest may have several fine landmark rows. Assign the event
    # to the row containing the smoothed peak, retaining the full coarse cycle.
    c["row"] = -1
    if not breaths.empty:
        rows = breaths.start_s.searchsorted(t[c.peak], side="right") - 1
        owner = breaths.iloc[np.maximum(rows, 0)]
        aligned = (rows >= 0) & (t[c.peak] < owner.end_s.to_numpy())
        c.loc[aligned, "row"] = rows[aligned]
        # Several smoothed crests can belong to one fine breath. Keep its
        # strongest candidate, but retain every distinct unowned coarse cycle.
        owned = c[c.row >= 0].sort_values("strength").drop_duplicates("row", keep="last")
        c = pd.concat([owned, c[c.row < 0]])
    return c.sort_values("peak")


def _breath_events(land, t, invalid, sensor, rescued_depth=None):
    b = land.breaths.copy()
    starts, ends = t.searchsorted(b.start_s), t.searchsorted(b.end_s)
    prefix = np.r_[0, np.cumsum(invalid)]
    reject = prefix[ends] > prefix[starts]
    clipped = b.clipped.to_numpy(bool)
    depth = b["vt_l" if sensor == "airflow" else "excursion"].astype(float).mask(reject | clipped)
    if rescued_depth is not None:
        recovered = np.isfinite(rescued_depth) & ~reject
        depth.loc[recovered] = rescued_depth[recovered]
        clipped = clipped & ~recovered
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
    prior = depth.groupby(groups).transform(lambda s: s.shift().rolling(9, min_periods=3).median())
    for ix in b.groupby(groups, sort=False).indices.values():
        sub = b.iloc[ix]
        ids = _tapers(
            sub.depth_ratio.to_numpy(),
            depth.iloc[ix].to_numpy(),
            prior.iloc[ix].to_numpy(),
            sub.start_s.to_numpy(),
            sub.end_s.to_numpy(),
        )
        labels[ix] = np.where(ids >= 0, ids + ix[0], -1)
    b["burst_id"], b["in_burst"] = labels, labels >= 0
    b["is_sigh"] = False
    b["sigh_strength"] = 0.0
    b["sigh_confidence"] = 0.0
    if sensor not in {"belt", "ac_belt", "rip"}:
        excess = duration - reference
        # A held plateau extends the clock without establishing a deep breath.
        viable = ~reject & ~b.in_burst & ~b.has_exp_pause & ~b.has_inh_pause
        threshold = 1.75 if sensor == "airflow" else 1.85
        flanks = pd.concat([depth.groupby(groups).shift(i) for i in (-1, 1)], axis=1).max(axis=1)
        deep = b.depth_ratio.ge(threshold) & depth.ge(1.15 * flanks)
        deep |= (excess >= 1.35) & (b.duration_ratio >= 1.28) & (clipped | b.depth_ratio.ge(1.15))
        timing = (excess.clip(lower=0) / 1.35).fillna(0)
        amplitude = ((b.depth_ratio - 1).clip(lower=0) / (threshold - 1)).fillna(0)
        strength = np.maximum(timing, amplitude) + 0.5 * np.minimum(timing, amplitude)
        b["is_sigh"] = viable & deep
        b["sigh_strength"] = strength.where(b.is_sigh, 0.0)
        b["sigh_confidence"] = np.where(b.is_sigh, -np.expm1(-strength), 0.0)
    return b.loc[
        :,
        [
            *land.breaths.columns,
            "depth_ratio",
            "duration_ratio",
            "is_sigh",
            "sigh_confidence",
            "sigh_strength",
            "post_sigh_pause_s",
            "in_burst",
            "burst_id",
            "has_inh_pause",
            "has_exp_pause",
            "event_censored",
            "censored_reason",
        ],
    ]


def _matched_burst(y, fs, period, damp):
    """Return bounded localisation support and multi-scale log-RMS response."""
    stride = max(1, round(fs / 2))
    hz = fs / stride
    width = _window(fs, period)
    residual = y - uniform_filter1d(y, width, mode="nearest")
    rms = np.sqrt(np.maximum(0, uniform_filter1d(residual**2, width)))[::stride]
    native = np.zeros(len(y))
    before, after = _window(hz, 18), _window(hz, 35)
    anchor = np.arange(before, len(rms) - after)
    if not len(anchor):
        return native, native
    integral = np.r_[0, np.cumsum(rms)]

    def mean(left, right):
        lo, hi = round(left * hz), round(right * hz)
        return (integral[anchor + hi] - integral[anchor + lo]) / max(1, hi - lo)

    rest = mean(-18, -10)
    dip, surge, shoulder, tail = (mean(*w) for w in [(-10, -2), (0, 8), (8, 18), (25, 35)])
    # Core surge-and-taper morphology fires even without a preceding dip
    # (e.g. sudden arousal or task-release tapers). A shallow pre-surge dip
    # acts strictly as soft supporting evidence boosting confidence.
    scale = np.maximum(rest, max(1e-12, 0.25 * np.median(rms)))
    surge_gain = np.maximum(surge - rest, 0.70 * (surge - dip))
    taper = np.clip(
        np.minimum.reduce(
            [
                surge_gain / (0.50 * scale),
                (shoulder - tail) / (0.28 * scale),
                (surge - shoulder) / (0.18 * scale),
            ]
        ),
        0,
        1,
    )
    dip_boost = np.clip((rest - dip) / (0.35 * scale), 0, 1)
    strength = np.clip(taper * (0.75 + 0.35 * dip_boost), 0, 1)
    native = np.interp(np.arange(len(y)), anchor * stride, strength, left=0, right=0)
    attenuation = 1 - 0.65 * maximum_filter1d(damp, _window(fs, 8))
    # The three decay scales share a 2 s rise and the same envelope band.
    # Full windows stay inside the clean segment (motion, loose straps, gaps).
    reference = np.median(rms)
    if reference <= 0 or hz <= 0.20 or before + after + 1 <= 15:
        return native * attenuation, np.zeros(len(y))
    sos = butter(2, [0.02, 0.10], fs=hz, btype="bandpass", output="sos")
    lag = np.arange(-before, after + 1) / hz
    age = np.maximum(0, lag)
    rise = -np.expm1(-age / 2)
    # Attenuate isolated breaths before filtering to limit ringing on either flank.
    log_rms = np.log(np.maximum(rms, 1e-6) / reference)
    filtered = sosfiltfilt(sos, log_rms * (1 - maximum_filter1d(damp, width)[::stride]))
    gain = np.zeros(len(anchor))
    for tau in (8, 16, 32):
        kernel = sosfiltfilt(sos, rise * np.exp(-age / tau))
        kernel -= kernel.mean()
        kernel /= np.linalg.norm(kernel)
        gain = np.maximum(gain, correlate(filtered, kernel, mode="valid"))
    gain *= 1 + 0.20 * dip_boost
    projection = np.interp(np.arange(len(y)), anchor * stride, gain, left=0, right=0)
    return native * attenuation, projection * attenuation


# Five-fold participant-grouped CV log1p Platt calibration against Lynch & Power
# (2020) two-rater HCP consensus (n = 399 participants, 1,596 resting belt runs;
# out-of-fold burst Brier 0.139 / ECE 0.070 / kappa 0.621; sigh Brier 0.198 / ECE 0.085).
_CONSENSUS_CALIBRATION = {
    "burst": (-4.631807, 5.179828, 0.216073),
    "sigh": (-0.961123, 1.725925, 0.061029),
}


def calibrate_consensus_probability(
    score: float | None,
    kind: str,
    *,
    observed_s: float | None = None,
    sensor: str = "belt",
) -> float | None:
    """Map a resting belt burst_score or sigh_score to P(human consensus present)."""
    if kind not in _CONSENSUS_CALIBRATION:
        raise ValueError(f"Unknown calibration kind {kind!r}; expected 'burst' or 'sigh'")
    if score is None or not np.isfinite(score) or score < 0:
        return None
    if sensor not in {"belt", "ac_belt", "rip"}:
        return None
    if observed_s is not None and (not np.isfinite(observed_s) or observed_s < 60.0):
        return None
    a, b, s0 = _CONSENSUS_CALIBRATION[kind]
    logit = a + b * float(np.log1p(float(score) / s0))
    return float(1.0 / (1.0 + np.exp(-np.clip(logit, -30.0, 30.0))))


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
    signal: np.ndarray | FusionResult,
    fs: float,
    *,
    sensor: str = "belt",
    time_s: np.ndarray | None = None,
    polarity: str | int = "auto",
    clip_mask: np.ndarray | None = None,
    loose_mask: np.ndarray | None = None,
    rip_chest: np.ndarray | None = None,
    rip_abdomen: np.ndarray | None = None,
    mri_b0: np.ndarray | None = None,
    b0_fs: float | None = None,
    b0_start_s: float | None = None,
    spo2: np.ndarray | None = None,
    spo2_fs: float | None = None,
    spo2_time_s: np.ndarray | None = None,
    ecg: np.ndarray | None = None,
    ecg_fs: float | None = None,
    ppg: np.ndarray | None = None,
    ppg_fs: float | None = None,
    ecg_time_s: np.ndarray | None = None,
    ppg_time_s: np.ndarray | None = None,
    motion: np.ndarray | None = None,
    compensate_lag: bool = False,
    run_id: str = "run",
    source_channel: str | None = None,
) -> AnnotationResult:
    """Annotate candidate events. Rates use observed recording time, in minutes or hours.

    The belt sigh score averages deep-breath strength over observed time. Other
    sensors sum sigh strength per observed minute. The burst score averages
    positive matched log-RMS response and discrete excess depth over observed time.
    Both are physiology-informed indices. Plotting traces are bounded separately.

    Auxiliary RIP and motion use the primary grid. Separate-rate cardiac and
    SpO2 channels accept native timestamps and default to the primary origin. SpO2 is in percent.

    Dual RIP uses a Konno–Mead sum for landmarks and the original straps for
    effort. A precomputed FusionResult retains its chosen weight and clock.
    MRI displacement can restore depth on belt rails. Its native clock starts
    at the primary origin unless b0_start_s specifies a different origin.
    """
    fusion = signal if isinstance(signal, FusionResult) else None
    if fusion is not None:
        if sensor != "rip" or fs != fusion.fs or (time_s is not None and not np.array_equal(time_s, fusion.time_s)):
            raise ValueError("A fused RIP waveform requires its own RIP sampling grid")
        signal, time_s = fusion.signal, fusion.time_s
        if rip_chest is None and rip_abdomen is None and fusion.raw_straps is not None:
            rip_chest, rip_abdomen = fusion.raw_straps
    x, t = _inputs(signal, fs, sensor, time_s)

    def channel(values):
        arr = np.asarray(values, float)
        if arr.shape != x.shape:
            raise ValueError("RIP and motion channels must match the primary grid")
        return arr

    if (rip_chest is None) != (rip_abdomen is None):
        raise ValueError("Supply chest and abdomen together")
    chest = None if rip_chest is None else channel(rip_chest)
    abdomen = None if rip_abdomen is None else channel(rip_abdomen)
    if sensor == "rip" and chest is not None and fusion is None:
        fusion = fuse_rip_straps(chest, abdomen, fs, time_s=t)
        x = fusion.signal
    if fusion is not None and len(fusion.used_channels) < 2:
        chest = abdomen = None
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
        ecg_time_s=ecg_time_s,
        ppg_time_s=ppg_time_s,
        ppg=ppg,
        ppg_fs=ppg_fs,
        compensate_lag=compensate_lag,
    )

    sat = None if spo2 is None else np.asarray(spo2, float)
    if sat is not None:
        if sat.ndim != 1 or (spo2_time_s is None and spo2_fs is None and sat.shape != x.shape):
            raise ValueError("Supply spo2_fs for an independent saturation clock")
        if spo2_fs is not None and (not np.isfinite(spo2_fs) or spo2_fs <= 0):
            raise ValueError("Expected positive spo2_fs")
        if spo2_time_s is None:
            sat_t = t if spo2_fs is None else t[0] + np.arange(len(sat)) / spo2_fs
        else:
            sat_t = np.asarray(spo2_time_s, float)
            if sat_t.shape != sat.shape or not np.isfinite(sat_t).all() or (np.diff(sat_t) <= 0).any():
                raise ValueError("Invalid SpO2 timestamps")
    native_t = t
    t = t + land.summary["clock_shift_s"]
    observed = ~land.loose_mask
    spans = list(_segments(t, observed, fs))
    swallow = np.zeros(len(t), bool)
    moving = np.zeros(len(t), bool) if motion is None else channel(motion) > 0.5
    cough = np.zeros(len(t), bool)
    clean = x.copy() * (land.polarity.polarity or 1)
    for a, b in spans:
        if b - a >= 5:
            if sensor in {"airflow", "thermistor"}:
                clean[a:b] = _flow_zero(clean[a:b], fs)
            external = moving[a:b].copy()
            swallow[a:b], moving[a:b] = _transients(clean[a:b], fs, sensor, external)
            if land.polarity.polarity and sensor in {"airflow", "thermistor"}:
                cough[a:b] = _coughs(clean[a:b], fs, sensor, moving[a:b], external)
                for u, v in _runs(moving[a:b]):
                    region = slice(a + u, a + v)
                    if external[u:v].any() or (v - u) / fs >= 2.8:
                        cough[region] = False
                    elif cough[region].any():
                        moving[region] = False
                swallow[a:b] &= ~cough[a:b]
    usable = observed & ~moving & ~swallow & ~cough
    belt = sensor in {"belt", "ac_belt", "rip"}
    rescued = rescued_depth = None
    if belt and mri_b0 is not None:
        clean, rescue_mask = _rescue_b0(clean, native_t, fs, land.clip_mask, usable, mri_b0, b0_fs, b0_start_s)
        if rescue_mask.any():
            rescued = rescue_mask
            rescued_depth = np.full(len(land.breaths), np.nan)
            clipped_rows = land.breaths[land.breaths.clipped.astype(bool)]
            for a, b in _segments(t, usable, fs):
                if not rescued[a:b].any():
                    continue
                smooth = gaussian_filter1d(clean[a:b], max(0.5, fs * 0.09), mode="nearest")
                candidates = clipped_rows[(clipped_rows.start_s >= t[a]) & (clipped_rows.end_s <= t[b-1])]
                for row in candidates.itertuples():
                    i, j = t.searchsorted([row.start_s, row.end_s])
                    if rescued[i:j].any() and np.all(~land.clip_mask[i:j] | rescued[i:j]):
                        rescued_depth[row.Index] = np.ptp(smooth[i-a:j-a])
    breaths = _breath_events(land, t, ~usable, sensor, rescued_depth)
    belt_sighs = pd.DataFrame()
    if belt:
        belt_sighs = _belt_deep_breaths(clean, t, fs, usable, land.clip_mask, breaths, rescued)
        if not belt_sighs.empty:
            owned = belt_sighs[belt_sighs.row >= 0].set_index("row")
            owned = owned.loc[~breaths.loc[owned.index, "in_burst"]]
            breaths.loc[owned.index, "is_sigh"] = True
            breaths.loc[owned.index, "sigh_strength"] = owned.strength
            breaths.loc[owned.index, "sigh_confidence"] = -np.expm1(-owned.strength)
    traces = {k: np.zeros(len(t)) for k in ("sigh_prob", "burst_prob", "pause_prob", "periodic_prob")}
    records = []

    def emit(start, stop, kind, sub, tier, conf, r=np.nan, n=0, reason=None):
        records.append((start, stop, stop - start, kind, sub, conf, tier, reason, sensor, r, n))

    period = np.clip(breaths.duration_s.median(), 1.2, 10) if len(breaths) else 4.0
    taper = np.zeros(len(x), bool)
    for row in breaths.itertuples():
        i, j = t.searchsorted([row.start_s, row.end_s])
        taper[i:j] = row.in_burst
        if row.is_sigh and not belt:
            traces["sigh_prob"][i:j] = row.sigh_confidence
    if not belt_sighs.empty:
        for c in belt_sighs.itertuples():
            if not c.sustained and not taper[c.left : c.right].any():
                traces["sigh_prob"][c.left : c.right] = -np.expm1(-c.strength)
    sustained_hold = np.zeros(len(t), bool)
    burst_gain_seconds = 0.0
    envelope_bursts = set()
    periodic_channels = {}
    effort_evidence = {}
    counts = {"apnoea": 0, "hypopnoea": 0}
    for active, sub in ((swallow, "swallow"), (cough, "cough"), (moving, "motion")):
        tier = "unvalidated_exploratory" if sub == "cough" else "waveform_transient"
        for i, j in _segments(t, active & observed, fs):
            emit(t[i], t[j - 1] + 1 / fs, "swallow_or_motion", sub, tier, 0.75)
    airway = sensor in {"airflow", "capnogram", "thermistor"}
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
        # Test each strap on its own scale. A quiet airflow channel can
        # coexist with periodically modulated thoracoabdominal effort.
        sources = {"primary": periodic}
        if chest is not None and len(y) >= fs * 60:
            for name, strap in (("rip_chest", chest[a:b]), ("rip_abdomen", abdomen[a:b])):
                strap_mask = np.zeros(len(y), bool)
                for u, v in _runs(np.isfinite(strap)):
                    if v - u < fs * 60:
                        continue
                    wave = strap[u:v]
                    amplitude = maximum_filter1d(wave, width) - minimum_filter1d(wave, width)
                    reference = np.quantile(amplitude, 0.75)
                    if reference > 0:
                        strap_mask[u:v] = _periodic(amplitude, fs, reference)
                sources[name] = strap_mask
        periodic = np.logical_or.reduce(list(sources.values()))
        rhythmic = _periodic(env, fs, np.median(base), modulation=0.13) if len(y) >= fs * 60 else periodic
        for i, j in _runs(periodic):
            periodic_channels[t[a + i]] = [name for name, mask in sources.items() if mask[i:j].any()]
            emit(
                t[a + i],
                t[a + j - 1] + 1 / fs,
                "periodic_breathing",
                "crescendo_decrescendo",
                "envelope_modulation",
                0.8,
            )
        traces["periodic_prob"][a:b] = 0.8 * periodic
        damper = (traces["sigh_prob"][a:b] > 0).astype(float)
        burst, gain = _matched_burst(y, fs, period, damper)
        burst_gain_seconds += gain[~periodic].sum() / fs
        burst[periodic] = 0
        # Accept a shape match only with multiple observed breaths in the
        # surge and shoulder. Use the same anchor for the trace and the call.
        peaks = find_peaks(burst, height=0.45, distance=_window(fs, 25))[0]
        for peak in peaks:
            onset = t[a + peak]
            # End the bout when excursion returns near its pre-dip level.
            rest = np.median(env[max(0, peak - _window(fs, 18)) : peak - _window(fs, 10)])
            shoulder = peak + _window(fs, 12)
            limit = min(len(y) - 1, peak + _window(fs, 35))
            recovered = np.flatnonzero(env[shoulder:limit] <= 1.1 * rest)
            end = shoulder + recovered[0] if len(recovered) else limit
            first, last = breaths.start_s.searchsorted([onset - period / 2, t[a + end]])
            group = breaths.iloc[first:last]
            if len(group) < 3 or (~group.event_censored).sum() < 2:
                continue
            if group.start_s.iloc[0] < t[a] or group.end_s.iloc[-1] > t[b - 1]:
                continue
            if periodic[peak:end].any():
                continue
            existing = group.loc[group.in_burst, "burst_id"].unique()
            if len(existing):
                if len(existing) == 1 and abs(breaths.start_s.iat[existing[0]] - onset) <= period:
                    envelope_bursts.add(existing[0])
                continue
            # Counting nearby ordinary breaths can turn one sigh and its
            # recovery into a spurious multi-breath taper.
            elevated = group.depth_ratio.gt(1.10) & ~group.event_censored
            if group.is_sigh.any():
                if belt and not owned.loc[group.index[group.is_sigh], "sustained"].all():
                    continue
                # An isolated sigh can lie at either end of an otherwise good
                # window. Only relabel a sigh that initiates a sustained chain.
                following = (
                    elevated & elevated.shift(-1, fill_value=False) & elevated.shift(-2, fill_value=False)
                )
                if (
                    not following[group.is_sigh].all()
                    or group.end_s[elevated].iloc[-1] - group.start_s[group.is_sigh].iloc[0] < 15
                ):
                    continue
            if elevated.sum() < 3:
                continue
            envelope_bursts.add(first)
            breaths.loc[group.index, ["in_burst", "burst_id"]] = [True, first]
            breaths.loc[group.index, ["is_sigh", "sigh_confidence", "sigh_strength"]] = [False, 0.0, 0.0]
            lo, hi = t.searchsorted([group.start_s.iloc[0], group.end_s.iloc[-1]])
            traces["sigh_prob"][lo:hi] = 0
        support = gaussian_filter1d(taper[a:b].astype(float), max(0.5, fs))
        traces["burst_prob"][a:b] = np.where(periodic, 0, np.maximum(burst, 0.8 * support))
        intervals = _low_intervals(y, fs, period, sensor, ratio, base)
        pauses = []
        if sensor in {"ac_belt", "belt"}:
            pauses = _ac_pauses(y, fs, period)
            intervals = pauses + [
                (i, j, f)
                for i, j, f in intervals
                if (sensor == "belt" or not f or 10 <= (j - i) / fs <= 120)
                and not any(i < v and j > u for u, v, _ in pauses)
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
                after = sat[(sat_t >= start + 10) & (sat_t <= stop + 35) & np.isfinite(sat)]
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
                # Reject shallow cycling segments that contain completed breaths inside
                # the candidate window rather than a genuine respiratory arrest.
                inner_breaths = int(
                    ((breaths.start_s >= start + 0.3) & (breaths.end_s <= stop - 0.3)).sum()
                )
                if inner_breaths == 0:
                    phase_sensor = "ac_belt" if (i, j, True) in pauses else sensor
                    sub = _hold_type(phase_sensor, land.polarity, y, i, j, fs)
                    if (j - i) / fs >= 8:
                        sustained_hold[a + i : a + j] = True
                    emit(start, stop, "pause_or_hold", sub, tier, 0.85 if supported else 0.55, r)
                    traces["pause_prob"][a + i : a + j] = 0.85 if supported else 0.55
            if dur >= 10 - 1e-8 and r <= (0.70 if desat else 0.65):
                cat = "apnoea" if r <= 0.15 else "hypopnoea"
                sub = f"{effort}_{cat}" if effort else cat
                emit(start, stop, "apnoea_hypopnoea", sub, tier, 0.8 if supported else 0.4, r)
                counts[cat] += int(supported)
                if halves:
                    effort_evidence[float(start)] = halves
    for burst_id, g in breaths[breaths.in_burst].groupby("burst_id"):
        start, end = g.start_s.iloc[0], g.end_s.iloc[-1]
        i, j = t.searchsorted([start, end])
        if traces["periodic_prob"][i:j].any():
            breaths.loc[g.index, ["in_burst", "burst_id"]] = [False, -1]
            continue
        taper[i:j] = True
        burst_gain_seconds += ((g.depth_ratio - 1).clip(lower=0) * g.duration_s).sum()
        strength = float(np.max(traces["burst_prob"][i:j]))
        sub = (
            "descending_envelope"
            if g.depth_ratio.iloc[-1] < 0.8 * g.depth_ratio.max()
            else "sustained_surge"
        )
        tier = "breath_depth"
        if burst_id in envelope_bursts:
            sub, tier = "surge_and_taper", "respiratory_envelope"
        if rescued_depth is not None and np.isfinite(rescued_depth[g.index]).any():
            tier = "mri_b0_rescued"
        emit(
            start,
            end,
            "tapering_burst",
            sub,
            tier,
            0.55 + 0.4 * strength,
            g.depth_ratio.max(),
            len(g),
        )
    # Rebuild the trace from accepted events after burst and pause arbitration.
    traces["sigh_prob"].fill(0)
    belt_strength_seconds = 0.0
    if belt and not belt_sighs.empty:
        excluded = taper | sustained_hold | (traces["periodic_prob"] > 0)
        for candidate in belt_sighs.itertuples():
            i, j, row = candidate.left, candidate.right, candidate.row
            if excluded[i:j].any():
                if row >= 0:
                    breaths.loc[row, ["is_sigh", "sigh_confidence", "sigh_strength"]] = [False, 0.0, 0.0]
                continue
            confidence = -np.expm1(-candidate.strength)
            clipped = candidate.clipped or (row >= 0 and breaths.clipped.iat[row])
            depth = breaths.depth_ratio.iat[row] if row >= 0 and not clipped else np.nan
            recovered = candidate.rescued and np.isfinite(candidate.depth_ratio)
            if recovered:
                clipped = True
                depth = candidate.depth_ratio
                if row >= 0 and np.isfinite(rescued_depth[row]) and pd.notna(breaths.depth_ratio.iat[row]):
                    depth = breaths.depth_ratio.iat[row]
            if row >= 0:
                breaths.loc[row, ["is_sigh", "sigh_confidence", "sigh_strength"]] = [
                    True,
                    confidence,
                    candidate.strength,
                ]
            traces["sigh_prob"][i:j] = confidence
            belt_strength_seconds += candidate.strength * (t[j] - t[i])
            emit(
                t[i],
                t[j],
                "sigh",
                "clipped_deep_breath" if clipped else "isolated_sigh",
                "mri_b0_rescued" if recovered else "clipped_timing_only" if clipped else "breath_depth",
                confidence,
                depth,
                1,
            )
    elif not belt:
        for row in breaths[breaths.is_sigh].itertuples():
            i, j = t.searchsorted([row.start_s, row.end_s])
            if traces["pause_prob"][i:j].any() or traces["periodic_prob"][i:j].any():
                breaths.loc[row.Index, ["is_sigh", "sigh_confidence", "sigh_strength"]] = [False, 0.0, 0.0]
                continue
            traces["sigh_prob"][i:j] = row.sigh_confidence
            sub, tier = (
                ("clipped_deep_breath", "clipped_timing_only")
                if row.clipped
                else ("isolated_sigh", "breath_depth")
                if row.depth_ratio >= 1.75
                else ("deep_breath_candidate", "breath_timing")
            )
            emit(
                row.start_s,
                row.end_s,
                "sigh",
                sub,
                tier,
                row.sigh_confidence,
                np.nan if row.clipped else row.depth_ratio,
                1,
            )
    events = pd.DataFrame.from_records(records, columns=EVENT_COLUMNS).sort_values(
        "onset_s", ignore_index=True
    )
    span = observed.sum() / fs

    def rate(value, scale=1.0):
        return float(value * scale / span) if span else None

    kinds = events.event_type
    sigh_score = rate(belt_strength_seconds) if belt else rate(breaths.sigh_strength.sum(), 60)
    burst_score = rate(burst_gain_seconds)
    scores = {
        "sigh_rate_per_min": rate(sum(kinds == "sigh"), 60),
        "sigh_score": sigh_score,
        "sigh_consensus_prob": calibrate_consensus_probability(
            sigh_score, "sigh", observed_s=span, sensor=sensor
        ),
        "burst_rate_per_min": rate(sum(kinds == "tapering_burst"), 60),
        "burst_occupancy": rate(events.loc[kinds == "tapering_burst", "duration_s"].sum()),
        "burst_score": burst_score,
        "burst_consensus_prob": calibrate_consensus_probability(
            burst_score, "burst", observed_s=span, sensor=sensor
        ),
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
        periodic_channels=periodic_channels,
        observed_s=float(span),
        depth_censored=scores["depth_censored"],
    )
    if fusion is not None:
        summary["rip_fusion"] = {
            "chest_weight": fusion.chest_weight if fusion.used_channels else None,
            "phase_lag_s": fusion.phase_lag_s, "coherence": fusion.coherence,
            "used_channels": fusion.used_channels, "notes": fusion.notes,
            "strap_correlation": fusion.strap_correlation,
            "opposed_straps": fusion.opposed_straps,
            "inverted_strap": fusion.inverted_strap,  # legacy name for the excluded timing strap
        }
    if belt and mri_b0 is not None:
        summary["b0_rescued_samples"] = int(rescue_mask.sum())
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
        elif row.event_type == "swallow_or_motion" and subtype in {"swallow", "cough"}:
            kind = subtype
        elif row.event_type in mapping:
            kind = mapping[row.event_type]
        else:
            raise ValueError(f"Unknown event {row.event_type!r} with subtype {subtype!r}")
        channels = [channel] if evidence_channels is None else list(evidence_channels)
        if evidence_channels is None:
            if row.event_type == "periodic_breathing":
                sources = result.summary.get("periodic_channels", {}).get(row.onset_s, ["primary"])
                channels = list(dict.fromkeys(channel if name == "primary" else name for name in sources))
            if fusion_info := result.summary.get("rip_fusion"):
                channels.extend("rip_" + name for name in fusion_info["used_channels"])
            if row.evidence_tier == "mri_b0_rescued":
                channels.append("mri_b0")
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
                "evidence_channels": ",".join(dict.fromkeys(channels)),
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
