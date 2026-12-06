"""Two-layer continuous-wave fNIRS observation of the shared breathing state."""

import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.signal import hilbert

from .sensors import _clock
from .types import Hardware, PhysiologicalState

# Prahl, https://omlc.org/spectra/hemoglobin/summary.html (M^-1 cm^-1,
# decadic). Interpolate in wavelength, then convert to natural-log OD.
_NM = np.arange(690, 901, 10)
_HBO = [276, 290, 314, 348, 390, 446, 518, 586, 650, 710, 756, 816,
        864, 916, 974, 1022, 1058, 1092, 1128, 1154, 1178, 1198]
_HBR = [2051.96, 1794.28, 1540.48, 1325.88, 1102.2, 1115.88, 1405.24,
        1548.52, 1311.88, 1075.44, 890.8, 761.72, 717.08, 693.76,
        693.04, 692.36, 691.32, 694.32, 705.84, 726.44, 743.6, 761.84]


def fnirs_from_state(state: PhysiologicalState, hardware: Hardware,
                     rng: np.random.Generator) -> dict[str, np.ndarray]:
    """Render apparent Hb changes (µM), natural-log ΔOD and relative intensities."""
    return _optics(hardware, rng, state.protocol.duration_s, state.latent_time_s,
                   state.volume, state.physiology.vt_l, state.beats_s, state.ecg_time_s,
                   state.mayer, state.time_s, state.paco2_mmhg, state.physiology.ppg_pwa_scale)


def _phasor(amplitude, degrees):
    return amplitude * np.exp(1j * np.deg2rad(degrees))


def _optics(hw, rng, duration, latent_time, volume, vt, beats, ecg_time, mayer,
            gas_time, paco2, pwa_scale):
    fs = hw.fnirs_fs_hz
    lag = hw.fnirs_short_long_hbr_lag_deg
    wl = np.asarray(hw.fnirs_wavelengths_nm, dtype=float)
    if (wl.shape != (2,) or not np.all((wl >= _NM[0]) & (wl <= _NM[-1]))
            or wl[0] == wl[1]):
        raise ValueError("Specify two distinct fNIRS wavelengths between 690 and 900 nm")
    if not (np.isfinite(fs) and fs > 0 and np.isfinite(hw.fnirs_dpf) and hw.fnirs_dpf > 0
            and 0 < hw.fnirs_short_mm < hw.fnirs_long_mm < np.inf and 0 <= lag <= 90
            and 0 <= hw.fnirs_mayer_scale < np.inf):
        raise ValueError("Invalid fNIRS sampling rate, path length, lag or Mayer scale")
    t = _clock(duration, fs)
    expansion = 2 * (np.interp(t, latent_time, volume) - np.median(volume)) / vt
    # Remove slow baseline changes while preserving the depth of individual breaths.
    fast = hilbert(np.sqrt(2) * (expansion - gaussian_filter1d(expansion, 3 * fs)))
    pressure = hilbert(np.interp(t, ecg_time, mayer)) * hw.fnirs_mayer_scale
    # A 6.5-s transit delay is a model parameterisation of the slow response.
    gas = gaussian_filter1d(np.interp(t - 6.5, gas_time, paco2) - paco2[0], 2 * fs)
    slow = hilbert(gas - gas.mean()) + gas.mean()

    # Arterial pulse height follows thoracic expansion at each shared RSA beat.
    pulse = np.zeros_like(t)
    heights = np.clip(1 - 0.16 * pwa_scale * np.interp(beats, t, expansion), 0.3, 1.7)
    for beat, height in zip(beats, heights):
        lo, hi = t.searchsorted([beat, beat + 0.65])
        age = t[lo:hi] - beat
        pulse[lo:hi] += height * np.exp(-0.5 * ((age - 0.19) / 0.075) ** 2)
    pulse = 0.39 * (pulse - pulse.mean())  # µM total, ~1.5 mOD RMS at 850 nm
    arterial = pulse[:, None] * np.array([0.95, 0.05])

    # Complex gains encode HbO minus HbR phase; a positive montage shift
    # advances long HbR. Calibrate the cortical gains from the observed mixture
    # at 8/35 mm, then mix by actual superficial/total path length.
    scalp_gain = np.array([[0.055, _phasor(0.022, 9)],
                           [0.13, _phasor(0.026, 40)],
                           [0.018, _phasor(0.006, 65)]])
    reference_gain = np.array([[0.033, _phasor(0.011, 9 + lag)],
                               [0.081, _phasor(0.016, 100)],
                               [0.09, _phasor(0.033, 135)]])
    ref_fraction = 8 / 35
    cortical_gain = (reference_gain - ref_fraction * scalp_gain) / (1 - ref_fraction)
    drivers = np.column_stack([fast, pressure, slow])
    shallow = arterial + (drivers @ scalp_gain).real
    cortex = 0.48 * arterial + (drivers @ cortical_gain).real
    fraction = hw.fnirs_short_mm / hw.fnirs_long_mm
    long = fraction * shallow + (1 - fraction) * cortex

    extinction = np.column_stack([np.interp(wl, _NM, coeff) for coeff in (_HBO, _HBR)])
    extinction *= np.log(10) * 1e-6  # natural-log OD per µM per cm
    out = {"fnirs_time_s": t}
    for name, distance, hb in (("short", hw.fnirs_short_mm, shallow),
                               ("long", hw.fnirs_long_mm, long)):
        prefix = f"fnirs_{name}_"
        out[prefix + "hbo_um"], out[prefix + "hbr_um"] = hb.T
        od = hb @ extinction.T * (distance / 10 * hw.fnirs_dpf)
        for wavelength, channel in zip(wl, od.T):
            label = np.format_float_positional(wavelength, trim="-")
            out[prefix + "od_" + label] = channel
            noise = rng.normal(0, hw.noise_level * 0.001, t.size)
            out[prefix + "raw_" + label] = np.exp(-channel + noise)
    return out
