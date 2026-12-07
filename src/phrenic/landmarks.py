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
from scipy.signal import butter, find_peaks, hilbert, sosfiltfilt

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
)
SENSORS = {"airflow", "capnogram", "rip", "belt", "ac_belt", "thermistor", "impedance", "mri_b0"}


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
        if not np.ptp(y):
            loose[lo:hi] = True
            continue
        # Digitiser plateaux are equal to machine precision. Real low-flow and
        # CO2 plateaux and DC end-volume dwells can be perfectly flat as well.
        tol = 8 * np.finfo(float).eps * max(abs(y).max(), 1e-12)
        for i, j in _runs(abs(np.diff(y)) <= tol):
            j += 1
            if j - i < 3:
                continue
            value = y[i]
            extreme = value <= low + tol or value >= high - tol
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
            if extreme and sensor != "capnogram" and (j - i) / fs < 4:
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
        # A flatline flag (including an upstream ADC flag) describes the
        # samples, not their cause. Recover only a quiet, bounded interval
        # with recognisable breaths on both flanks of this continuous clock.
        if sensor in {"airflow", "thermistor", "rip", "ac_belt", "belt", "impedance"}:
            for i, j in _runs(loose[lo:hi]):
                if not 10 <= (j - i) / fs <= 120:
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


def _flow_zero(y, fs):
    """Estimate zero via slow-slope samples near the local balanced-flow mean."""
    width = _window(fs, 24)
    centres = np.unique(np.r_[0, np.arange(0, len(y), _window(fs, 3)), len(y) - 1])
    slope = abs(np.gradient(y)) if len(y) > 1 else np.zeros_like(y)
    levels = []
    for c in centres:
        a, b = max(0, c - width // 2), min(len(y), c + width // 2 + 1)
        v = y[a:b]
        scale = np.ptp(np.quantile(v, [0.02, 0.98]))
        mean = np.mean(np.clip(v, *np.quantile(v, [0.01, 0.99])))
        # A shallow tidal extremum is slow too. Keep the zero estimate
        # close to the balanced-flow mean during dip–surge transitions.
        near = abs(v - mean) <= 0.08 * scale
        slow = slope[a:b] <= np.quantile(slope[a:b], 0.25)
        stable = v[near & slow]
        levels.append(np.median(stable) if len(stable) >= 0.04 * len(v) else mean)
    return y - np.interp(np.arange(len(y)), centres, levels)


def _velocity(y, fs, sensor, compensate_lag=False):
    if sensor in {"airflow", "thermistor"}:
        q = _flow_zero(y, fs)
        if sensor == "thermistor" and compensate_lag and len(q) > 1:
            # Invert the default one-pole thermal response after noise smoothing.
            alpha = np.exp(-1 / (fs * Hardware().thermistor_tau_s))
            q = gaussian_filter1d(q, max(0.5, 0.07 * fs), mode="nearest")
            q = q + alpha / (1 - alpha) * np.diff(q, prepend=q[0])
        return gaussian_filter1d(q, max(0.45, 0.025 * fs), mode="nearest"), q
    clean = gaussian_filter1d(y, max(0.5, fs * (0.045 if sensor == "capnogram" else 0.09)), mode="nearest")
    speed = np.gradient(clean) * fs if len(y) > 1 else np.zeros_like(y)
    return (-speed if sensor == "capnogram" else speed), clean


def _states(v, fs, sensor):
    # Use local slope scale so that attenuation and posture changes do not
    # determine the threshold for the remainder of the night.
    ref = pd.Series(abs(v)).rolling(_window(fs, 20), center=True, min_periods=1).quantile(0.88).to_numpy()
    fraction = 0.025 if sensor in {"airflow", "thermistor"} else 0.095
    threshold = fraction * np.maximum(ref, np.quantile(abs(v), 0.9) * 0.15)
    core = np.where(v > threshold, 1, np.where(v < -threshold, -1, 0)).astype(np.int16)
    for a, b in _spans(core):
        if core[a] and b - a < 0.14 * fs:
            core[a:b] = 0
    if sensor == "airflow":
        # Accept flow lobes on their integrated magnitude before refining
        # onset timing at zero. A long quiet gap can have its own chatter scale.
        breath_scale = np.quantile(abs(v), 0.98)
        lobes = [(a, b) for a, b in _spans(core) if core[a]]
        areas = [np.sum(abs(v[a:b])) for a, b in lobes if np.max(abs(v[a:b])) > 0.15 * breath_scale]
        area_floor = 0.035 * np.median(areas) if areas else 0
        for a, b in lobes:
            if np.max(abs(v[a:b])) < 0.04 * breath_scale or np.sum(abs(v[a:b])) < area_floor:
                core[a:b] = 0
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
    previous, leave = 0, 0
    for a, b in _spans(zones):
        zone = zones[a]
        if not zone:
            continue
        if previous and previous != zone:
            if zone == -1:
                # Inspiration at the descending 65%-of-plateau crossing.
                k = (
                    leave
                    + np.flatnonzero(y[leave : a + 1] <= low[leave : a + 1] + 0.65 * swing[leave : a + 1])[
                        0
                    ]
                )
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
        previous, leave = zone, b
    return states


def _rsa(y, t, fs, cardiac, rate, origin, is_ppg):
    if rate <= 2 or fs <= 1.2 or len(y) < 20 * fs or len(cardiac) < 20 * rate:
        return None
    a = max(0, int(np.ceil((t[0] - origin) * rate)))
    b = min(len(cardiac), int((t[-1] - origin) * rate) + 1)
    pulse = cardiac[a:b]
    if len(pulse) < 15 * rate or not np.isfinite(pulse).all():
        return None
    centred = pulse - np.median(pulse)
    if not is_ppg and abs(np.quantile(centred, 0.005)) > np.quantile(centred, 0.995):
        centred = -centred
    height = np.quantile(centred, 0.995)
    peaks = find_peaks(centred, distance=max(1, int(0.32 * rate)), prominence=0.24 * height)[0]
    beats = origin + (peaks + a) / rate - (0.20 if is_ppg else 0.0)
    rr = np.diff(beats)
    ok = (rr > 0.32) & (rr < 1.8)
    if np.count_nonzero(ok) < 12 or ok.mean() < 0.8:
        return None
    hr = np.interp(t, ((beats[1:] + beats[:-1]) / 2)[ok], 60 / rr[ok])
    sos = butter(2, [0.12, 0.55], fs=fs, btype="bandpass", output="sos")
    hr, belt = (sosfiltfilt(sos, z) for z in (hr, y))
    inner = slice(_window(fs, 3), -_window(fs, 3))
    if np.std(hr[inner]) < 0.35 or np.std(belt[inner]) < 1e-12:
        return None
    phase = np.angle(hilbert(hr)[inner] * hilbert(belt)[inner].conj())
    return float(np.mean(np.cos(phase)))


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
) -> PolarityEstimate:
    """Estimate orientation from movement asymmetry and optional cardiac timing.

    For inferred directions confidence is the smoothed fraction correct in
    the corresponding synthetic calibration stratum. For abstentions it is
    the subthreshold cue magnitude. The signed vote is retained in evidence.
    """
    x, t = _inputs(signal, fs, sensor, time_s)
    if sensor in {"airflow", "capnogram"}:
        return PolarityEstimate(1, "known", 1.0, {})
    dwell, duty, cardiac = [], [], []
    for a, b in _segments(t, np.isfinite(x), fs):
        y = x[a:b]
        if len(y) < 4 * fs or not np.ptp(y):
            continue
        v, _ = _velocity(y, fs, sensor)
        st = _states(v, fs, sensor)
        lengths = {k: [] for k in (1, -1, 0, 2)}
        for i, j in _spans(st):
            if st[i] in lengths and i and j < len(st) and j - i < 5 * fs:
                lengths[st[i]].append((j - i) / fs)
        if min(len(lengths[k]) for k in (1, -1)) >= 3:
            rise, fall = (np.median(lengths[k]) for k in (1, -1))
            duty.append(np.clip((fall - rise) / (fall + rise) * 7, -1, 1))
            peak, trough = (np.sum(lengths[k]) / len(lengths[1]) for k in (2, 0))
            dwell.append(np.clip((trough - peak) / max(0.32, trough + peak), -1, 1))
        for values, rate, is_ppg in ((ecg, ecg_fs, False), (ppg, ppg_fs, True)):
            if values is None:
                continue
            rate = fs if rate is None else rate
            c = np.asarray(values, float)
            if c.ndim != 1 or not np.isfinite(rate) or rate <= 0:
                raise ValueError("Invalid cardiac waveform or sampling rate")
            # Thermal flow tracks volume velocity, while the cardiac
            # forward model couples heart rate to expansion.
            displacement = np.cumsum(v) / fs if sensor == "thermistor" else y
            score = _rsa(displacement, t[a:b], fs, c, rate, t[0], is_ppg)
            if score is not None:
                cardiac.append(score)
    d = float(np.median(dwell)) if dwell else 0.0
    ie = float(np.median(duty)) if duty else 0.0
    rsa = float(np.median(cardiac)) if cardiac else 0.0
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
    return PolarityEstimate(
        int(np.sign(score)) if confident else None,
        "inferred" if confident else "unknown",
        confidence,
        {"dwell_asymmetry": d, "ie_asymmetry": ie, "rsa_alignment": rsa, "signed_vote": float(score)},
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
    compensate_lag: bool = False,
) -> LandmarkResult:
    """Extract complete cycles. Capnogram peaks denote the plateau before CO2 fall.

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
            ppg=ppg,
            ppg_fs=ppg_fs,
        )
    elif polarity in (1, -1):
        p = PolarityEstimate(int(polarity), "known", 1.0, {})
    elif polarity == "unknown":
        p = PolarityEstimate(None, "unknown", 0.0, {})
    else:
        raise ValueError("polarity must be auto, unknown, 1 or -1")
    shift = Hardware().capno_delay_s if compensate_lag and sensor == "capnogram" else 0.0
    t = t - shift
    states = np.full(len(x), 999, dtype=np.int16)
    records, runs = [], []
    status = "true" if p.status == "known" else p.status
    segment_ids = np.full(len(x), -1, int)
    for seg, (a, b) in enumerate(_segments(t, ~loose, fs)):
        segment_ids[a:b] = seg
        if b - a < 3:
            continue
        v, y = _velocity(x[a:b] * (p.polarity or 1), fs, sensor, compensate_lag)
        st = _states(v, fs, sensor)
        if sensor == "capnogram":
            st = _capno_states(y, st, fs)
        states[a:b] = st
        # Join interruptions of the same movement, e.g. a swallow or
        # interrupted expansion. Only an opposing lobe starts a new phase.
        lobes = []
        for i, j in _spans(st):
            s = st[i]
            if s not in (-1, 1):
                continue
            if lobes and lobes[-1][0] == s:
                lobes[-1] = (s, lobes[-1][1], j)
            else:
                lobes.append((s, i, j))
        for first, second, third in zip(lobes, lobes[1:], lobes[2:]):
            if first[0] != 1:
                continue
            _, i, k = first
            _, l, n = second
            m = third[1]
            if not 0.6 <= t[a + m] - t[a + i] <= 180 or i == 0 or n >= len(v):
                continue
            peak_i = i + np.argmax(v[i:k])
            peak_e = l + np.argmin(v[l:n])
            if sensor == "capnogram":
                # Expiration persists through the alveolar plateau; CO2
                # alone does not measure end-inspiratory or expiratory flow.
                peak_e = m - 1 - np.argmax(y[l:m][::-1])
                k, n = l, m
            start, ip, ie, es, ep, ee, end = t[a + np.array([i, peak_i, k, l, peak_e, n, m])]
            dur, ti, te = end - start, ie - start, ee - es
            vt = trapezoid(np.maximum(y[i:k], 0), t[a + i : a + k]) if sensor == "airflow" else np.nan
            exc = np.ptp(y[i:m])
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
    return LandmarkResult(
        pd.DataFrame.from_records(records, columns=LANDMARK_COLUMNS),
        states,
        pd.DataFrame(runs, columns=run_columns),
        p,
        rail,
        loose,
        {
            "source_sensor": sensor,
            "sampling_rate_hz": float(fs),
            "clock_shift_s": -shift,
            "clip_fraction": float(rail.mean()),
            "polarity_known": status,
            "loose_fraction": float(loose.mean()),
        },
    )
