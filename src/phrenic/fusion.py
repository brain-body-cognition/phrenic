"""Waveform fusion on a shared respiratory recording clock."""

from dataclasses import dataclass, field
from itertools import pairwise

import numpy as np
from scipy.signal import butter, correlate, csd, sosfiltfilt, welch


@dataclass
class FusionResult:
    signal: np.ndarray
    time_s: np.ndarray
    fs: float
    chest_weight: float
    phase_lag_s: float | None
    coherence: float | None
    used_channels: tuple[str, ...]
    notes: tuple[str, ...]
    # Retain the two original signals for effort classification independently
    # of volume normalisation and phase alignment.
    raw_straps: tuple[np.ndarray, np.ndarray] | None = field(default=None, repr=False, kw_only=True)
    strap_correlation: float | None = field(default=None, kw_only=True)
    inverted_strap: str | None = field(default=None, kw_only=True)

    @property
    def opposed_straps(self) -> bool:
        """Relative opposition; the legacy inverted_strap field names the excluded timing channel."""
        return self.inverted_strap is not None


def _spans(mask, t, fs):
    """Contiguous valid samples, splitting even a finite series at clock gaps."""
    edges = np.r_[0, np.flatnonzero((mask[1:] != mask[:-1]) | (np.diff(t) > 1.5 / fs)) + 1, len(t)]
    return [(a, b) for a, b in pairwise(edges) if mask[a]]


def _band(values, fs, upper=3.0):
    high = min(upper, 0.45 * fs)
    if high <= 0.08 or len(values) < max(8, 6 * fs):
        return None
    sos = butter(2, (0.08, high), fs=fs, btype="bandpass", output="sos")
    return sosfiltfilt(sos, values - np.median(values), padlen=min(15, len(values) - 1))


def _strap(x, t, fs):
    upper = min(3.0, 0.45 * fs)
    respiratory = np.full(x.shape, np.nan)
    quality, lengths = [], []
    for a, b in _spans(np.isfinite(x), t, fs):
        v = x[a:b]
        filtered = _band(v, fs, upper=upper)
        if filtered is None or not np.ptp(np.quantile(v, [0.01, 0.99])):
            continue
        f, p = welch(v, fs=fs, nperseg=min(len(v), max(8, round(24 * fs))), detrend="linear")
        total = p.sum()
        if total <= 0:
            continue
        fraction = p[(f >= 0.08) & (f <= upper)].sum() / total
        quality.append(fraction)
        lengths.append(len(v))
        respiratory[a:b] = filtered
    q = float(np.average(quality, weights=lengths)) if lengths else 0.0
    good = np.isfinite(respiratory)
    scale = np.ptp(np.quantile(respiratory[good], [0.1, 0.9])) if good.any() else 0.0
    return respiratory, scale, q


def _strap_alignment(c, d, t, fs):
    upper = min(3.0, 0.45 * fs)
    valid_spans = [
        (a, b)
        for a, b in _spans(np.isfinite(c) & np.isfinite(d), t, fs)
        if b - a >= max(8, round(6 * fs))
    ]
    max_span = max((b - a for a, b in valid_spans), default=0)
    if max_span >= round(40 * fs):
        n_welch = max(8, round(20 * fs))
    elif max_span >= max(16, round(12 * fs)):
        n_welch = max(8, min(max_span // 2, round(12 * fs)))
    else:
        n_welch = 0

    spectra = []
    signed_num = 0.0
    signed_den = 0.0
    f = None
    for a, b in valid_spans:
        x, y = c[a:b], d[a:b]
        rms = np.std(x) * np.std(y)
        if rms <= 0:
            continue
        xm, ym = x - x.mean(), y - y.mean()
        signed_num += float(np.dot(xm, ym))
        signed_den += float(len(x) * rms)
        if n_welch and len(x) >= 2 * n_welch:
            f, xx = welch(x, fs, nperseg=n_welch)
            _, yy = welch(y, fs, nperseg=n_welch)
            _, xy = csd(x, y, fs, nperseg=n_welch)
            spectra.append(len(x) * np.stack([xx, yy, xy]))

    coherence = None
    f_dom = None
    if spectra and f is not None:
        xx, yy, xy = np.sum(spectra, axis=0)
        band = (f >= 0.08) & (f <= upper)
        power = np.sqrt(np.maximum(0, (xx * yy).real))[band]
        if power.sum() > 0:
            coherence = float(
                np.clip(
                    np.sum(abs(xy[band]) ** 2 / np.maximum(power, 1e-300)) / power.sum(),
                    0,
                    1,
                )
            )
            total_band = (xx.real + yy.real)[band]
            if total_band.sum() > 0:
                f_dom = float(f[band][int(np.argmax(total_band))])

    # Cap lag search to a quarter of the dominant period so fast breathing cannot alias half a cycle.
    limit = round(0.8 * fs)
    if f_dom is not None and f_dom > 0:
        limit = min(limit, max(1, round(0.25 * fs / f_dom)))
    correlation = np.zeros(2 * limit + 1)
    for a, b in valid_spans:
        if b - a < limit + 1:
            continue
        x, y = c[a:b], d[a:b]
        rms = np.std(x) * np.std(y)
        if rms <= 0:
            continue
        xm, ym = x - x.mean(), y - y.mean()
        centre = len(x) - 1
        ac = correlate(ym, xm, method="fft")
        correlation += ac[centre - limit : centre + limit + 1] / rms
    signed_r = float(np.clip(signed_num / signed_den, -1.0, 1.0)) if signed_den > 0 else None
    pos_peak = float(correlation.max()) if correlation.size else 0.0
    neg_peak = float(correlation.min()) if correlation.size else 0.0
    lag = (int(correlation.argmax()) - limit) / fs if pos_peak > 0 else None
    return lag, coherence, signed_r, pos_peak, neg_peak


def fuse_rip_straps(chest, abdomen, fs, *, time_s=None, weight=None, align_phase=False, calibrated=False):
    """Estimate relative volume from two expansion-positive displacement signals.

    Positive lag denotes later abdominal motion. Alignment advances the later
    strap within each continuous span. Calibrated inputs in common units (e.g.
    mm) retain that scale. Otherwise dual inputs use robust respiratory swings.
    A single usable strap retains its input units. No usable strap yields NaNs.
    """
    c, d = np.asarray(chest, float), np.asarray(abdomen, float)
    if c.ndim != 1 or not c.size or c.shape != d.shape or not np.isfinite(fs) or fs <= 0:
        raise ValueError("Expected two matching strap vectors and a positive sampling rate")
    if weight is not None and not 0 <= weight <= 1:
        raise ValueError("Chest weight must be between zero and one")
    t = np.arange(len(c)) / fs if time_s is None else np.asarray(time_s, float)
    if t.shape != c.shape or not np.isfinite(t).all() or np.any(np.diff(t) <= 0):
        raise ValueError("Expected an increasing clock on the strap grid")

    cb, cs, cq = _strap(c, t, fs)
    db, ds, dq = _strap(d, t, fs)
    upper = min(3.0, 0.45 * fs)
    white_fraction = max(0.0, upper - 0.08) / (fs / 2)
    minimum_quality = max(0.15, white_fraction + 0.20 * (1 - white_fraction))
    live = [
        name
        for name, scale, q in (("chest", cs, cq), ("abdomen", ds, dq))
        if scale > 0 and q >= minimum_quality
    ]
    if len(live) < 2 or weight in (0, 1):
        if len(live) == 2:
            live = ["chest" if weight else "abdomen"]
        if not live:
            return FusionResult(
                np.full(c.shape, np.nan),
                t,
                fs,
                np.nan,
                None,
                None,
                (),
                ("No usable strap",),
            )
        use_chest = live == ["chest"]
        return FusionResult(
            (c if use_chest else d).copy(),
            t,
            fs,
            float(use_chest),
            None,
            None,
            tuple(live),
            ("Single strap in native units",),
        )

    raw_straps = c, d
    lag, coh, signed_r, pos_peak, neg_peak = _strap_alignment(cb, db, t, fs)
    if signed_r is not None and (signed_r <= -0.8 or (signed_r < -0.35 and -neg_peak > 1.25 * max(pos_peak, 0.0))):
        # A half-cycle lag can make opposed signals correlate positively at fast rates.
        # Without an independent reference, wiring and paradoxical effort are ambiguous.
        use_chest = cq >= dq
        winner = "chest" if use_chest else "abdomen"
        loser = "abdomen" if use_chest else "chest"
        return FusionResult(
            (c if use_chest else d).copy(),
            t,
            fs,
            float(use_chest),
            None,
            coh,
            (winner,),
            (
                "Single strap in native units",
                f"Opposed chest and abdominal motion; using {winner} for timing",
            ),
            raw_straps=raw_straps,
            strap_correlation=signed_r,
            inverted_strap=loser,
        )
    if weight is None:
        # A shared coherent rhythm favours the physiological weight. With
        # poorer agreement give more influence to the cleaner strap.
        adaptive = 0.45 * cq / (0.45 * cq + 0.55 * dq)
        weight = adaptive + (coh or 0) * (0.45 - adaptive)
    if not calibrated:
        c = (c - np.median(c[np.isfinite(c)])) / cs
        d = (d - np.median(d[np.isfinite(d)])) / ds
    notes = ["Common calibrated units" if calibrated else "Robust respiratory amplitude units"]
    if align_phase and lag and coh is not None and coh >= 0.50:
        later = (d if lag > 0 else c).copy()
        for a, b in _spans(np.isfinite(later), t, fs):
            later[a:b] = np.interp(t[a:b] + abs(lag), t[a:b], later[a:b], right=np.nan)
        if lag > 0:
            d = later
        else:
            c = later
        notes.append("Later strap aligned to leading strap")
    fused = np.where(
        np.isfinite(c) & np.isfinite(d),
        weight * c + (1 - weight) * d,
        np.where(np.isfinite(c), c, d),
    )
    return FusionResult(
        fused,
        t,
        fs,
        float(weight),
        lag,
        coh,
        tuple(live),
        tuple(notes),
        raw_straps=raw_straps,
        strap_correlation=signed_r,
        inverted_strap=None,
    )


def _agreement(belt, proxy, clean, fs):
    u, v = belt[clean], proxy[clean]
    if len(u) < 6 * fs or not np.std(u) or not np.std(v):
        return 0.0
    return float(np.corrcoef(u, v)[0, 1])


def _swing(values, time):
    # Remove local linear drift on the observed timestamps before estimating
    # the amplitude ratio. The censored samples never enter this fit.
    centered = values - np.median(values)
    centered -= time * np.dot(time, centered) / np.dot(time, time)
    return np.ptp(np.quantile(centered, [0.1, 0.9]))


def _rescue_b0(x, t, fs, rail, usable, mri_b0, b0_fs, b0_start_s=None):
    """Map signed B0 excursions beyond the ADC rail using adjacent clean respiration."""
    proxy = np.asarray(mri_b0, float)
    if proxy.ndim != 1 or (b0_fs is None and proxy.shape != x.shape):
        raise ValueError("Supply b0_fs for an independent B0 clock")
    rate = fs if b0_fs is None else b0_fs
    if not np.isfinite(rate) or rate <= 0:
        raise ValueError("Expected a positive B0 sampling rate")
    if b0_start_s is not None and (b0_fs is None or not np.isfinite(b0_start_s)):
        raise ValueError("A B0 clock offset requires a native rate and finite origin")
    aligned = proxy
    if b0_fs is not None:
        origin = t[0] if b0_start_s is None else b0_start_s
        aligned = (
            np.interp(
                t - origin,
                np.arange(len(proxy)) / rate,
                proxy,
                left=np.nan,
                right=np.nan,
            )
            if proxy.size
            else np.full_like(x, np.nan)
        )
    out, rescued = x.copy(), np.zeros(len(x), bool)
    if not np.any(rail & usable):
        return out, rescued
    for a, b in _spans(np.isfinite(aligned) & usable, t, fs):
        mask = rail[a:b]
        if not mask.any() or (~mask).sum() < 6 * fs:
            continue
        z, p, times = x[a:b], aligned[a:b], t[a:b]
        # Interpolate rails only for estimating band agreement. The donor is
        # never trained on censored samples, and gaps break calibration spans.
        zband = _band(np.interp(times, times[~mask], z[~mask]), fs, min(0.7, 0.45 * rate))
        pband = _band(p, fs, min(0.7, 0.45 * rate))
        if zband is None or pband is None:
            continue
        overall = _agreement(zband, pband, ~mask, fs)
        if abs(overall) < 0.35:
            continue
        for i, j in _spans(mask, times, fs):
            if i == 0 or j == len(z) or j - i < 2:
                continue
            if b0_fs is not None:
                first = np.ceil((times[i] - origin) * rate - 1e-9)
                last = np.floor((times[j - 1] - origin) * rate + 1e-9)
                if first > last:
                    continue
            lo, hi = max(0, i - round(24 * fs)), min(len(z), j + round(24 * fs))
            ok = ~mask[lo:hi]
            signed = _agreement(zband[lo:hi], pband[lo:hi], ok, fs)
            if signed * np.sign(overall) < 0.35:
                continue
            # Robust local gain from paired uncensored swings. Tie both
            # boundaries to the belt, cancelling offset and linear B0 drift.
            local_t = times[lo:hi][ok]
            local_t -= local_t.mean()
            width = _swing(p[lo:hi][ok], local_t)
            if width <= 0:
                continue
            gain = np.sign(signed) * _swing(z[lo:hi][ok], local_t) / width
            flank = [i - 1, j]
            excursion = gain * (p[i:j] - np.interp(times[i:j], times[flank], p[flank]))
            estimate = np.interp(times[i:j], times[flank], z[flank]) + excursion
            side = np.sign(np.median(z[i:j]) - np.median(z[lo:hi][ok]))
            tol = 16 * np.finfo(float).eps * max(np.max(abs(z[i:j])), abs(gain) * width)
            if side and np.any(side * (estimate - z[i:j]) > tol):
                out[a + i : a + j] = z[i:j] + side * np.maximum(0, side * (estimate - z[i:j]))
                rescued[a + i : a + j] = True
    return out, rescued
