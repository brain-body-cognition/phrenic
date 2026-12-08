"""Local forward-model comparisons for ambiguous AC respiratory belt events.

Template evidences average over nuisance grids. Competing models share an
AR(1) residual model estimated on adjacent breathing at the scoring cadence.
Rail probabilities use a Bartlett-weighted composite likelihood.
Probabilities are conditional on the listed hypotheses and these local priors.
"""

from __future__ import annotations

import json
from copy import deepcopy
from dataclasses import dataclass
from types import SimpleNamespace

import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter1d, uniform_filter1d
from scipy.signal import find_peaks
from scipy.special import log_ndtr, logsumexp, softmax

from .detect import AnnotationResult, to_harp_event_tables
from .landmarks import _faults, _inputs, _mask, _runs, _segments
from .registry import _adapter_ac_belt
from .types import Hardware, Physiology


@dataclass
class HypothesisTestResult:
    winning_hypothesis: str
    log_bf: float
    posteriors: dict[str, float]
    estimates: dict[str, float]


class _InsufficientData(ValueError):
    """No contiguous candidate or usable local reference breathing."""


def _logmean(values):
    values = np.asarray(values)
    return float(np.logaddexp.reduce(values.ravel()) - np.log(values.size))


def _result(models, targets, estimates, *, unresolved=False, log_prior=None):
    # Equal prior within the physiological family; duplicating an unknown
    # polarity must not count as additional evidence for a hold.
    evidence = np.array(list(models.values()))
    target = np.array([name in targets for name in models])
    bf = _logmean(evidence[target]) - evidence[~target].max()
    weights = evidence if log_prior is None else evidence + log_prior
    posterior = dict(zip(models, map(float, softmax(weights)), strict=True))
    winner = max(posterior, key=posterior.get)
    if unresolved and winner in targets:
        winner = "hold_phase_unknown"
    return HypothesisTestResult(winner, float(bf), posterior, estimates)


def _window(signal, fs, time_s, onset, end, before, after):
    x, t = _inputs(signal, fs, "ac_belt", time_s)
    if not np.isfinite([onset, end]).all() or end <= onset:
        raise ValueError("Expected a finite, positive candidate interval")
    if onset < t[0] - 0.5 / fs or end > t[-1] + 1.01 / fs:
        raise _InsufficientData("Candidate outside recording")
    a, b = t.searchsorted([onset - before, end + after])
    i, j = t.searchsorted([onset, end])
    for lo, hi in _segments(t[a:b], np.isfinite(x[a:b]), fs):
        if a + lo <= i < j <= a + hi and t[i] - onset <= 1.01 / fs and end - t[j - 1] <= 1.01 / fs:
            sl = slice(a + lo, a + hi)
            return x[sl], t[sl] - onset, sl
    raise _InsufficientData("Candidate crosses a fault or clock gap")


def _baseline(x, t, fs, dur, clipped):
    # Measure the two flanks separately so gaps and the event itself cannot
    # create a fictitious cycle. Rail samples carry no amplitude information.
    # Reference physiology is narrow-band. Keep the scoring samples native.
    stride = max(1, int(fs // 16))
    x, t, clipped, fs = x[::stride], t[::stride], clipped[::stride], fs / stride
    flank = (t < 0) | (t >= dur)
    clean = flank & ~clipped
    if clean.sum() < max(4, 2 * fs):
        raise _InsufficientData("Too little uncensored reference breathing")
    low, high = np.quantile(x[clean], [0.05, 0.95])
    amp = (high - low) / 2
    if amp <= 8 * np.spacing(max(abs(low), abs(high))):
        raise _InsufficientData("No measurable reference excursion")
    periods, cycle_scales, cycle_centres = [], [], []
    for a, b in _runs(flank):
        y = x[a:b]
        sm = gaussian_filter1d(y, max(0.5, fs * 0.18))
        peaks = find_peaks(sm, prominence=0.45 * amp, distance=max(1, round(1.2 * fs)))[0]
        periods.extend(np.diff(t[a:b][peaks]))
        # If ordinary breaths also hit the ADC limit, fit their baseline
        # excursion using just the observable portions of each flank cycle.
        if clipped[a:b].any() and len(peaks) >= 2:
            samples = np.arange(peaks[0], peaks[-1])
            samples = samples[~clipped[a + samples]]
            if len(samples) >= max(4, (peaks[-1] - peaks[0]) / 2):
                # Fold complete cycles by their own periods and estimate the
                # shared quiet-breath excursion from the observable phases.
                phase = 2 * np.pi * np.interp(samples, peaks, np.arange(len(peaks)))
                design = np.column_stack([np.ones(len(phase)), np.cos(phase), np.sin(phase)])
                offset, cosine, sine = np.linalg.lstsq(design, y[samples], rcond=None)[0]
                cycle_scales.append(np.hypot(cosine, sine))
                cycle_centres.append(offset)
    if not periods:
        raise _InsufficientData("No complete reference cycles")
    centre = (low + high) / 2
    if cycle_scales:
        amp, centre = np.median(cycle_scales), np.median(cycle_centres)
    return centre, amp, np.median(periods)


@dataclass
class _ARNoise:
    phi: float
    sigma: float  # Innovation SD in the units of the scoring signal.

    @property
    def first(self):
        return np.sqrt(1 - self.phi**2)

    def whiten(self, r):
        # Stationary marginal for the first observation of each contiguous run.
        e = np.empty_like(r, dtype=float)
        e[..., 0] = self.first * r[..., 0]
        e[..., 1:] = r[..., 1:] - self.phi * r[..., :-1]
        return e

    def ll(self, residual):
        return -0.5 * np.sum((self.whiten(residual) / self.sigma) ** 2, axis=-1)


def _fit_noise(residual, flank, floor):
    # Only adjacent uncensored flank samples contribute lag pairs. The floor
    # is marginal template scatter, expressed on the innovation scale below.
    pairs = flank[1:] & flank[:-1]
    prev, curr = residual[:-1][pairs], residual[1:][pairs]
    if not len(prev):
        raise _InsufficientData("No adjacent clean reference samples")
    energy = prev @ prev
    phi = float(np.clip(prev @ curr / energy, 0, 0.97)) if energy > len(prev) * (1e-8 * floor) ** 2 else 0.0
    innov = curr - phi * prev
    sigma = max(floor * np.sqrt(1 - phi**2), np.sqrt(np.mean(innov**2)))
    return _ARNoise(phi, sigma)


def _belt_noise(x, t, dur, period, amp, clipped):
    # Remove the local respiratory fundamental before estimating residual
    # persistence. Fit each side independently and never bridge the event.
    residual = np.zeros_like(x)
    flank = np.zeros(len(x), bool)
    for side in (t < 0, t >= dur):
        clean = side & ~clipped
        if clean.sum() < 4:
            continue
        phase = 2 * np.pi * t[clean] / period
        design = np.column_stack((np.ones(len(phase)), np.cos(phase), np.sin(phase)))
        residual[clean] = x[clean] - design @ np.linalg.lstsq(design, x[clean], rcond=None)[0]
        flank |= clean
    return _fit_noise(residual, flank, 0.18 * amp)


def _ac_basis(volume, time, fs, hw, rng):
    """Noise-free, pre-limiter mean from the registered phrenic AC adapter."""
    physiology = Physiology()
    state = SimpleNamespace(
        time_s=time, fs=fs, physiology=physiology, rip_abdomen=volume * (1 - physiology.rc_fraction)
    )
    return _adapter_ac_belt(state, hw, rng)["ac_belt"]


def _check_cutoff(hz, fs):
    if not 0 <= hz < fs / 2:
        raise ValueError("AC cutoff must be nonnegative and below Nyquist")


def score_clipped_breath(
    signal, fs, onset_s, end_s, *, time_s=None, clip_mask=None, ac_highpass_hz=0.05
) -> HypothesisTestResult:
    """Compare normal and prolonged deep excursions with a two-sided Tobit likelihood."""
    return _clipped_breath(signal, fs, onset_s, end_s, time_s, clip_mask, ac_highpass_hz)


def _clipped_breath(signal, fs, onset_s, end_s, time_s, clip_mask, ac_highpass_hz, min_duration_ratio=0):
    _check_cutoff(ac_highpass_hz, fs)
    x, t, sl = _window(signal, fs, time_s, onset_s, end_s, 25, 25)
    clipped = (
        _faults(x, t, fs, "ac_belt", None, None)[0]
        if clip_mask is None
        else _mask(clip_mask, np.asarray(signal))[sl]
    )
    duration = end_s - onset_s
    centre, amp, period = _baseline(x, t, fs, duration, clipped)
    # Refinement can skip the template grid when the measured duration alone
    # rules out an upgrade. The public scorer evaluates any positive duration.
    if duration / period < min_duration_ratio:
        return None
    noise = _belt_noise(x, t, duration, period, amp, clipped)
    rail_weight = (1 - noise.phi) / (1 + noise.phi)
    inside = (t >= 0) & (t < duration)
    age, y = t[inside], x[inside] - centre
    # Infer censoring direction at each rail edge, including a rail below
    # the flank mean after an offset change. Masked samples are ADC bounds.
    upper_local = np.zeros(len(x), bool)
    for a, b in _runs(clipped):
        edges = [x[k] for k in (a - 1, b) if 0 <= k < len(x)]
        reference = np.mean(edges) if edges else centre
        upper_local[a:b] = x[a] > reference if x[a] != reference else x[a] >= centre
    upper = upper_local[inside]
    lower = clipped[inside] & ~upper
    observed = ~(upper | lower)
    observed_runs = list(_runs(observed))
    pole = np.exp(-2 * np.pi * ac_highpass_hz / fs)
    delay = np.exp(-2j * np.pi / (period * fs))
    transfer = pole * (1 - delay) / (1 - pole * delay)
    # Align an observed trough with its latent oscillation. The stored AC
    # state decays from -amp, independent of the subsequent tidal excursion.
    phase = np.angle(transfer)
    initial = -amp * pole ** (age * fs)
    hw = Hardware(ac_highpass_hz=ac_highpass_hz, noise_level=0, pink_noise_scale=0, postural_drift_scale=0)
    rng = np.random.default_rng(0)
    likelihoods, depths = [], []
    # Ordinary breaths can take a little longer or reach a little further.
    # Share their 1.15-period basis with the deep-breath family.
    normal = []
    for stretch in (0.85, 1.0, 1.15, 1.45, 1.80):
        width = stretch * period
        excursion = np.cos(phase) - np.cos(2 * np.pi * np.minimum(age / width, 1) - phase)
        unit = _ac_basis(excursion * amp / abs(transfer), age, fs, hw, rng)
        resumed = np.cos(phase) - np.cos(2 * np.pi * np.maximum(age - width, 0) / period - phase)
        base = initial
        if age[-1] > width:
            base = initial + _ac_basis(resumed * amp / abs(transfer), age, fs, hw, rng)
        vt = np.array(
            ([1.0, 1.25] if stretch <= 1.15 else []) + ([1.5, 2.0, 2.6, 3.3] if stretch >= 1.15 else [])
        )
        normal.extend(vt < 1.5)
        mu = (base + vt[:, None] * unit)[:, None, :] * np.array([-1, 1])[:, None]
        residual = y - mu
        # Restart the observed AR likelihood after every censored interval.
        # Gaussian normalisers cancel because all means use the same mask.
        ll = sum((noise.ll(residual[..., a:b]) for a, b in observed_runs), start=np.zeros(mu.shape[:2]))
        z = residual * (noise.first / noise.sigma)
        ll += rail_weight * (log_ndtr(-z[..., upper]).sum(axis=-1) + log_ndtr(z[..., lower]).sum(axis=-1))
        likelihoods.extend(np.logaddexp(ll[:, 0], ll[:, 1]) - np.log(2))
        depths.extend(vt)
    likelihoods = np.array(likelihoods)
    normal = np.array(normal)
    models = {"normal_breath": _logmean(likelihoods[normal]), "deep_breath": _logmean(likelihoods[~normal])}
    # Conservative 1:9 prior odds for an enlarged breath among candidates.
    # Keep log_bf prior-free; the posterior and depth estimate include the odds.
    log_prior = np.array([0.0, -np.log(9)])
    logweights = likelihoods + np.where(normal, -np.log(normal.sum()), log_prior[1] - np.log((~normal).sum()))
    post_w = softmax(logweights)
    depths_arr = np.asarray(depths, float)
    uniq_d, inv = np.unique(depths_arr, return_inverse=True)
    uniq_w = np.bincount(inv, weights=post_w)
    cdf = np.cumsum(uniq_w)
    # Piecewise-uniform bin edges around the discrete depth grid preserve honest
    # grid-resolution uncertainty even when posterior mass concentrates on one level.
    mids = 0.5 * (uniq_d[:-1] + uniq_d[1:])
    left_edge = max(1.0, float(uniq_d[0] - 0.5 * (uniq_d[1] - uniq_d[0]))) if len(uniq_d) > 1 else float(uniq_d[0])
    right_edge = float(uniq_d[-1] + 0.5 * (uniq_d[-1] - uniq_d[-2])) if len(uniq_d) > 1 else float(uniq_d[-1])
    edges = np.r_[left_edge, mids, right_edge]
    depth_hdi_lo = float(np.interp(0.05, np.r_[0.0, cdf], edges))
    depth_hdi_hi = float(np.interp(0.95, np.r_[0.0, cdf], edges))
    return _result(
        models,
        {"deep_breath"},
        {
            "reconstructed_depth_ratio": float(post_w @ depths_arr),
            "reconstructed_depth_hdi_lo": depth_hdi_lo,
            "reconstructed_depth_hdi_hi": depth_hdi_hi,
            "duration_ratio": float(duration / period),
            "residual_phi": noise.phi,
        },
        log_prior=log_prior,
    )


def score_flat_belt(
    signal, fs, onset_s, end_s, *, time_s=None, polarity=None, ac_highpass_hz=0.05
) -> HypothesisTestResult:
    """Compare static chest-wall holds, post-sigh ringing with breaths, and dropout."""
    if polarity not in (None, -1, 1):
        raise ValueError("Expected polarity +1, -1 or None")
    _check_cutoff(ac_highpass_hz, fs)
    x, t, _ = _window(signal, fs, time_s, onset_s, end_s, 15, 15)
    dur = end_s - onset_s
    centre, amp, period = _baseline(x, t, fs, dur, np.zeros(len(t), bool))
    if (t >= dur).sum() < fs * period / 2:
        raise _InsufficientData("Insufficient recovery flank")
    # Evaluate the respiratory-band path at at most 5 observations/s. The
    # extra cycle after release distinguishes recovery from a persistent step.
    stride = max(1, int(np.ceil(fs / 5)))
    offset = t.searchsorted(0) % stride
    age, y = t[offset::stride], (x[offset::stride] - centre) / amp
    noise = _belt_noise(y, age, dur, period, 1.0, np.zeros(len(y), bool))
    use = (age >= 0) & (age < dur + period)
    age, y = age[use], y[use]
    core = age < dur
    if not core.any() or core.all():
        raise _InsufficientData("Too few core or recovery samples")
    phases = np.arange(8)[:, None] * np.pi / 4
    resumed = np.cos(2 * np.pi * (age[~core] - dur) / period + phases)
    recovery = _logmean(noise.ll(y[~core] - resumed))

    # Penalised GLS profile of strap drift relative to the pre-hold baseline.
    # Give both breathing hypotheses the same offset and slope; the priors
    # allow half a flank amplitude of offset and of change over the hold.
    design = noise.whiten(np.array([np.ones(core.sum()), age[core] / dur])).T / noise.sigma
    gram = design.T @ design + 4 * np.eye(2)
    profile = np.linalg.solve(gram, design.T)
    # Integrate the profiled nuisance terms when comparing against dropout.
    complexity = 0.5 * np.linalg.slogdet(gram / 4)[1]

    def core_ll(mu):
        e = noise.whiten(y[core] - mu) / noise.sigma
        beta = e @ profile.T
        rss = np.sum((e - beta @ design.T) ** 2, axis=-1) + 4 * np.sum(beta**2, axis=-1)
        return -0.5 * rss - complexity

    def constant_level(samples, scale):
        # Integrate an unknown constant with N(0,1) prior in whitened space.
        sd = scale * noise.sigma
        u, e = noise.whiten(np.ones_like(samples)) / sd, noise.whiten(samples) / sd
        precision = 1 + u @ u
        level = (e @ u) / precision
        return -0.5 * (np.sum((e - level * u) ** 2) + level**2 + np.log(precision)) - len(e) * np.log(scale)

    # Other hypotheses restart AR noise at release; correct the first-sample
    # determinant for a persistent dropout scored as a single segment.
    loose = constant_level(y, 1.0) - np.log(noise.first)
    frozen = constant_level(y[core], 0.08) + recovery
    model = {"strap_loose": _logmean([loose, frozen])}
    taus = np.array([1.5, 3.2, 6.0])
    # Translate the nominal hardware cutoff to a prior on the AC time constant.
    prior = np.zeros(3) if ac_highpass_hz == 0 else -0.5 * np.log(taus * 2 * np.pi * ac_highpass_hz) ** 2
    prior -= logsumexp(prior)
    evidence_tau, decay = [], []
    best_decay = -np.inf
    for sign, name in [(polarity or 1, "insp_hold"), (-(polarity or 1), "exp_hold")]:
        by_tau = []
        for tau in taus:
            # Closed-form zero-input response of phrenic's high-pass pole,
            # marginal over entry phase on either side of the volume extremum.
            phase = np.array([-np.pi / 4, 0.0, np.pi / 4])[:, None]
            lag = np.angle(1j * 2 * np.pi * tau / period / (1 + 1j * 2 * np.pi * tau / period))
            tail = sign * np.cos(phase + lag) * np.exp(-age[core] / tau)
            by_tau.append(_logmean(core_ll(tail)) + recovery)
            ongoing = np.cos(2 * np.pi * age[core] / period + phases)
            waves = tail[:, None, None, :] + np.array([0.35, 0.75, 1.0])[:, None, None] * ongoing
            fitted = core_ll(waves)
            best_decay = max(best_decay, fitted.max())
            decay.append(_logmean(fitted) + recovery)
        evidence_tau.append(np.array(by_tau) + prior)
        model[name] = float(logsumexp(evidence_tau[-1]))
    model["post_sigh_ac_decay"] = float(logsumexp(np.reshape(decay, (2, 3)) + prior) - np.log(2))
    targets = {"insp_hold", "exp_hold"}
    if polarity is None:
        model["insp_hold"] = model["exp_hold"] = _logmean([model[k] for k in targets])
    tau_est = float(softmax(logsumexp(evidence_tau, axis=0)) @ taus)
    return _result(
        model,
        targets,
        {
            "estimated_tau_ac_s": tau_est,
            "residual_phi": noise.phi,
            "decay_rms_z": float(np.sqrt(max(0, -2 * (best_decay + complexity)) / core.sum())),
        },
        unresolved=polarity is None,
        log_prior=np.array([-np.log(2) if name in targets else 0.0 for name in model]),
    )


def score_burst_window(signal, fs, onset_s, end_s, *, time_s=None, sigh_mask=None) -> HypothesisTestResult:
    """Compare first-order recovery, a periodic depth wave and a short impulse in log RMS."""
    stop = min(end_s, onset_s + 45)
    x, t, sl = _window(signal, fs, time_s, onset_s, stop, 50, onset_s + 70 - stop)
    # Estimate noise on non-overlapping blocks outside the pre-burst dip
    # and taper so a long event does not set its own null.
    block = max(2, round(4 * fs))
    n = len(t) // block * block
    rms = x[:n].reshape(-1, block).std(axis=1)
    age = t[:n].reshape(-1, block).mean(axis=1)
    flank = (age < -10) | (age > max(45, end_s - onset_s) + 2)
    score = (age >= -25) & (age <= 45)
    if flank.sum() < 3 or np.sum(score & (age >= 0)) < 3 or np.median(rms[flank]) <= 0:
        raise _InsufficientData("Insufficient burst envelope or flanks")
    env = np.log(np.maximum(1e-6, rms / np.median(rms[flank])))
    noise = _fit_noise(env, flank, 0.12)
    age, env = age[score], env[score]
    amplitudes = np.log([1.25, 1.6, 2.2, 3.3])[:, None]

    def loglik(shape):
        return noise.ll(env - amplitudes * shape[..., None, :])

    taus = np.array([8.0, 16.0, 32.0])
    elapsed = np.maximum(age, 0)
    taper = -np.expm1(-elapsed / 2) * np.exp(-elapsed / taus[:, None])
    dip = np.exp(-0.5 * ((age + 6) / 3) ** 2) * (age < 0)
    # Equal prior for a dip-free arousal surge and a surge with a shallow dip.
    taper_ll = loglik(np.stack([taper, taper - 0.2 * dip], axis=1))
    by_tau = logsumexp(taper_ll, axis=(1, 2)) - np.log(2 * len(amplitudes))
    slow = np.cos(
        2 * np.pi * age / np.array([25, 40, 60, 90])[:, None, None] + np.arange(8)[:, None] * np.pi / 4
    )
    slow_ll = loglik(slow)
    centres = [0.0, 4.0]
    if sigh_mask is not None:
        marked = _mask(sigh_mask, np.asarray(signal))[sl] & (abs(t) < 9)
        if marked.any():
            centres.append(float(np.median(t[marked])))
    spikes = np.maximum(0, 1 - abs(age - np.array(centres)[:, None, None]) / np.array([2.0, 4.5])[:, None])
    spike_ll = loglik(spikes)
    quiet_ll = noise.ll(env)
    # First average over amplitude per transient, then include a quiet null.
    transient = np.append(logsumexp(spike_ll, axis=-1) - np.log(len(amplitudes)), quiet_ll)
    models = {
        "tapering_burst": _logmean(by_tau),
        "slow_depth_wave": _logmean(slow_ll),
        "isolated_or_motion": _logmean(transient),
    }
    if models["slow_depth_wave"] > models["isolated_or_motion"]:
        best_alt, structured = slow_ll.max(), models["slow_depth_wave"]
    else:
        best_alt, structured = spike_ll.max(), _logmean(spike_ll)
    return _result(
        models,
        {"tapering_burst"},
        {
            "estimated_decay_s": float(softmax(by_tau) @ taus),
            "residual_phi": noise.phi,
            "alternative_rms_z": float(np.sqrt(-2 * best_alt / len(env))),
            "alternative_vs_quiet": float(structured - quiet_ll),
        },
    )


def _quiet_windows(x, t, fs, valid, period):
    # Propose windows from local curvature at a respiratory timescale. A
    # linear strap drift cancels; a taper or a step still faces the likelihoods.
    for a, b in _segments(t, valid, fs):
        lag = max(1, round(fs * period / 4))
        if b - a < 6 * lag:
            continue
        y = uniform_filter1d(x[a:b], max(1, round(fs * 0.3)))
        curvature = abs(y[2 * lag :] - 2 * y[lag:-lag] + y[: -2 * lag])
        energy = uniform_filter1d(curvature, max(1, round(fs * period / 2)))
        ref = np.median(energy)
        for i, j in _runs(energy < 0.45 * ref):
            if (j - i) / fs >= 6:
                yield t[a + lag + i], t[a + lag + j - 1] + 1 / fs


def refine_with_forward_model(
    result: AnnotationResult, signal: np.ndarray, fs: float, *, time_s=None, ac_highpass_hz=0.05
) -> AnnotationResult:
    """Rescore local AC-belt candidates, retaining Tier 1 wherever evidence is unavailable.

    Rescue prolonged, enlarged clipped breaths and quiet intervals only on
    affirmative evidence. Keep Tier 1 holds and bursts on ambiguous fits.
    """
    sensor = result.summary["source_sensor"]
    if sensor not in {"belt", "ac_belt"}:
        raise ValueError("Forward hypotheses require an AC respiratory belt")
    _check_cutoff(ac_highpass_hz, fs)
    clock = result.traces["time_s"]
    x, t = _inputs(signal, fs, sensor, clock if time_s is None else time_s)
    if fs != result.summary["sampling_rate_hz"] or not np.array_equal(t, clock):
        raise ValueError("Tier 2 signal must match the Tier 1 sample clock")
    out = deepcopy(result)
    breaths = out.breaths
    original = out.events.to_dict("records")
    records = []
    kinds = ("pause_or_hold", "tapering_burst", "sigh")
    bflist = {kind: [] for kind in kinds}
    tally = {kind: {"scored": 0, "rescued": 0, "rejected": 0, "unavailable": 0} for kind in kinds}
    pending = {kind: [] for kind in kinds}
    for row in original:
        if row["event_type"] in pending:
            pending[row["event_type"]].append((row["onset_s"], row["end_s"], row))
        else:
            records.append(row)

    valid = np.isfinite(x) & ~result.landmarks.loose_mask
    for row in original:
        if row["event_type"] == "swallow_or_motion":
            i, j = t.searchsorted([row["onset_s"], row["end_s"]])
            valid[i:j] = False
    clipped = result.landmarks.clip_mask
    period = float(np.clip(breaths.duration_s.median(), 1.2, 10)) if len(breaths) else 4.0
    quiet = pending["pause_or_hold"]
    existing = quiet + pending["tapering_burst"] + pending["sigh"]
    for start, stop in _quiet_windows(x, t, fs, valid, period):
        i, j = t.searchsorted([start, stop])
        if not clipped[i:j].any() and not any(start < b and stop > a for a, b, _ in existing):
            quiet.append((start, stop, None))
    # Generate rail-centred cycles even when no fine landmark was returned.
    # In a persistently saturated run, ordinary periodic rail contact alone
    # is uninformative: nominate prolonged cycles or unusually wide plateaux.
    rails = _runs(clipped & valid)
    typical_width = np.median([j - i for i, j in rails]) if rails else 0
    frequent = len(rails) > max(4, 0.35 * len(breaths))
    flank = max(2, round(0.85 * period * fs))
    for i, j in rails:
        left, right = max(0, i - flank), min(len(t), j + flank)
        if i == left or j == right:
            continue
        # Direction of the discontinuity at the hardware rail.
        sign = 1 if x[i] > 0.5 * (x[i - 1] + x[j]) else -1
        a = left + np.argmin(sign * x[left:i])
        b = j + np.argmin(sign * x[j:right])
        if frequent and t[b] - t[a] < 1.15 * period and j - i < 1.25 * typical_width:
            continue
        if not any(t[a] < hi and t[b] > lo for lo, hi, _ in pending["sigh"]):
            pending["sigh"].append((t[a], t[b], None))
    possible = breaths.clipped & (breaths.duration_ratio >= 1.15)
    for b in breaths[possible & ~breaths.in_burst].itertuples():
        if not any(b.start_s < hi and b.end_s > lo for lo, hi, _ in pending["sigh"]):
            pending["sigh"].append((b.start_s, b.end_s, None))

    trace_name = {"pause_or_hold": "pause_prob", "tapering_burst": "burst_prob", "sigh": "sigh_prob"}
    evidence = {
        "pause_or_hold": "forward_model_ac",
        "tapering_burst": "forward_model_envelope",
        "sigh": "forward_model_tobit",
    }
    starts = breaths.start_s.to_numpy(float)
    ends = breaths.end_s.to_numpy(float)
    sigh_flags = breaths.is_sigh.to_numpy(bool, copy=True)
    strength = breaths.sigh_strength.to_numpy(float, copy=True)
    confidence = breaths.sigh_confidence.to_numpy(float, copy=True)
    in_burst = breaths.in_burst.to_numpy(bool, copy=True)
    burst_id = breaths.burst_id.to_numpy(int, copy=True)
    sigh_mask = result.traces["sigh_prob"] > 0
    occupied = np.zeros(len(t), bool)
    reconstructed = np.full(len(breaths), np.nan)
    delta_sigh = 0.0
    span = out.summary["observed_s"]
    for kind in kinds:
        for start, stop, old in pending[kind]:
            i, j = t.searchsorted([start, stop])
            frozen = (
                kind == "pause_or_hold"
                and old is not None
                and i < j
                and result.landmarks.loose_mask[i:j].all()
                and np.ptp(x[i:j]) == 0
            )
            if (
                i == j
                or (not valid[i:j].all() and not frozen)
                or (
                    old is None
                    and kind == "sigh"
                    and (occupied[i:j].any() or np.any(result.traces["periodic_prob"][i:j] > 0))
                )
            ):
                if old is not None:
                    records.append(old)
                    if kind != "sigh":
                        occupied[i:j] = True
                continue
            # Slice once before calling the public scorers; their validation
            # and forward grids scale with the local window, not run duration.
            if kind == "sigh" and not clipped[i:j].any():
                if old is not None:
                    records.append(old)
                continue
            bounds = (start - 51, start + 71) if kind == "tapering_burst" else (start - 26, stop + 26)
            a, b = t.searchsorted(bounds)
            local = {"time_s": t[a:b]}
            try:
                if kind == "sigh":
                    h = _clipped_breath(
                        x[a:b],
                        fs,
                        start,
                        stop,
                        **local,
                        clip_mask=clipped[a:b],
                        ac_highpass_hz=ac_highpass_hz,
                        min_duration_ratio=1.15,
                    )
                    if h is None:
                        if old is not None:
                            records.append(old)
                        continue
                    p = h.posteriors["deep_breath"]
                    subtype = "clipped_deep_breath"
                elif kind == "pause_or_hold":
                    h = score_flat_belt(
                        x[a:b],
                        fs,
                        start,
                        stop,
                        **local,
                        polarity=out.polarity.polarity,
                        ac_highpass_hz=ac_highpass_hz,
                    )
                    p = h.posteriors["insp_hold"] + h.posteriors["exp_hold"]
                    phase = max(("insp_hold", "exp_hold"), key=h.posteriors.get)
                    subtype = "flat_belt_" + (phase if out.polarity.polarity else "candidate")
                else:
                    h = score_burst_window(x[a:b], fs, start, stop, **local, sigh_mask=sigh_mask[a:b])
                    p = h.posteriors["tapering_burst"]
                    subtype = old["subtype"]
            except _InsufficientData:
                tally[kind]["unavailable"] += 1
                if old is not None:
                    records.append(old)
                    if kind != "sigh":
                        occupied[i:j] = True
                continue
            tally[kind]["scored"] += 1
            bflist[kind].append(h.log_bf)
            if kind == "sigh":
                upgrade = (
                    h.log_bf > 2
                    and h.winning_hypothesis == "deep_breath"
                    and h.estimates["reconstructed_depth_ratio"] >= 1.55
                    and not occupied[i:j].any()
                )
                if not upgrade:
                    if old is not None:
                        records.append(old)
                    continue
                keep = True
            elif kind == "pause_or_hold":
                # A finite, imperfect AC fit alone cannot veto observed cessation.
                # Require a literal dead strap or a well-fitting oscillating rival.
                dead = np.ptp(x[i:j]) == 0 and h.winning_hypothesis == "strap_loose"
                ongoing = h.winning_hypothesis == "post_sigh_ac_decay" and h.estimates["decay_rms_z"] < 1.5
                keep = h.log_bf > 2 if old is None else not (h.log_bf < -3 and (dead or ongoing))
            else:
                # A nearly flat or irregular envelope can fit none of these
                # shapes. Veto only positive evidence for a wave or a spike.
                keep = not (
                    h.log_bf < -3
                    and h.estimates["alternative_rms_z"] < 1.5
                    and h.estimates["alternative_vs_quiet"] > 2
                )
            if keep and old is not None and kind != "sigh" and h.log_bf <= 0:
                records.append(old)
                occupied[i:j] = True
                continue
            if old is None and keep:
                tally[kind]["rescued"] += 1
            if old is not None and not keep:
                tally[kind]["rejected"] += 1
            trace = out.traces[trace_name[kind]]
            if kind == "tapering_burst" and not keep:
                members = (starts >= start) & (ends <= stop)
                in_burst[members], burst_id[members] = False, -1
            elif kind == "sigh":
                # Coarse Tier 1 peaks need not coincide with fine breath boundaries.
                owners = (starts < stop) & (ends > start)
                old_strength = 0.0
                if old:
                    owners &= sigh_flags
                    old_strength = -np.log1p(-min(old["confidence"], 1 - 1e-15))
                # Add only the newly supported excess depth, in Tier 1's
                # strength-seconds units. Preserve an already stronger call.
                new_strength = max(old_strength, p * (h.estimates["reconstructed_depth_ratio"] - 1))
                delta_sigh += (stop - start) * (new_strength - old_strength)
                p = -np.expm1(-new_strength)
                idx = np.flatnonzero(owners)
                if len(idx):
                    owner = idx[np.argmax(np.minimum(stop, ends[idx]) - np.maximum(start, starts[idx]))]
                    reconstructed[owner] = h.estimates["reconstructed_depth_ratio"]
                    sigh_flags[owner], confidence[owner], strength[owner] = True, p, new_strength
            trace[i:j] = p if keep else 0.0
            if keep:
                if kind != "sigh":
                    occupied[i:j] = True
                row = (
                    dict(old)
                    if old
                    else {
                        "onset_s": start,
                        "end_s": stop,
                        "duration_s": stop - start,
                        "event_type": kind,
                        "source_sensor": sensor,
                        "censored_reason": None,
                        "peak_ratio": np.nan,
                        "n_breaths": int(kind == "sigh"),
                    }
                )
                row.update(
                    subtype=subtype,
                    confidence=p,
                    evidence_tier=evidence[kind],
                    log_bf=h.log_bf,
                    **h.estimates,
                )
                records.append(row)
    breaths["is_sigh"], breaths["sigh_confidence"], breaths["sigh_strength"] = (
        sigh_flags,
        confidence,
        strength,
    )
    breaths["reconstructed_depth_ratio"] = reconstructed
    breaths["in_burst"], breaths["burst_id"] = in_burst, burst_id
    out.events = (
        pd.DataFrame(records).sort_values("onset_s", ignore_index=True)
        if records
        else result.events.iloc[:0].copy()
    )
    if span:
        for kind, key in zip(kinds, ("pause", "burst", "sigh"), strict=True):
            out.scores[key + "_rate_per_min"] = (out.events.event_type == kind).sum() * 60 / span
        out.scores["burst_occupancy"] = (
            out.events.loc[out.events.event_type == "tapering_burst", "duration_s"].sum() / span
        )
        out.scores["sigh_score"] = max(0.0, result.scores["sigh_score"] + delta_sigh / span)
        # burst_score measures continuous Tier 1 envelope gain. The local
        # model changes event calls, occupancy and rate, not measured gain.
    for kind, values in bflist.items():
        tally[kind]["mean_log_bf"] = float(np.mean(values)) if values else None
    out.summary["tier2_hypotheses"] = tally
    # Preserve run/channel identity from the Tier 1 export where available.
    run_id, channel = "run", sensor
    if len(result.resp_events):
        run_id = result.resp_events.run_id.iat[0]
        channel = result.resp_events.evidence_channels.iat[0].split(",")[0]
    if len(result.sensor_events):
        run_id, channel = result.sensor_events.iloc[0][["run_id", "source_channel"]]
    out.resp_events, _ = to_harp_event_tables(out, run_id, source_channel=channel)
    refined = {
        (row["onset_s"], row["subtype"]): row for row in records if np.isfinite(row.get("log_bf", np.nan))
    }
    for event in out.resp_events.itertuples():
        details = json.loads(event.details)
        row = refined.get((event.onset_s, details["subtype"]))
        if row:
            for key in (
                "log_bf",
                "reconstructed_depth_ratio",
                "duration_ratio",
                "estimated_tau_ac_s",
                "estimated_decay_s",
                "residual_phi",
                "alternative_rms_z",
                "alternative_vs_quiet",
                "decay_rms_z",
            ):
                if np.isfinite(row.get(key, np.nan)):
                    details[key] = row[key]
            out.resp_events.at[event.Index, "details"] = json.dumps(details, allow_nan=False)
            out.resp_events.at[event.Index, "detector"] = "phrenic.hypotheses"
    return out
