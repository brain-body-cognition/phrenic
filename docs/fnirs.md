# Two-Layer Optical fNIRS Sensor

`phrenic` includes a pure-Python continuous-wave fNIRS sensor adapter (`fnirs.py`) that renders short-separation (superficial scalp) and long-separation (mixed scalp and cortex) optical recordings from the same underlying lungs, chest wall, blood gas, Mayer-wave, and heartbeat clock as every other sensor in the package.

This gives you coupled optical intensity, natural-log optical density, and apparent haemoglobin time series with exact ground truth for benchmarking optical respiratory extraction and short-channel denoising pipelines, without adding any neuroimaging or SNIRF dependencies to `phrenic`.

---

## Quickstart

### Python API

Select `"fnirs"` in `Hardware.sensors` to render only the optical channels (or leave `Hardware.sensors=None` in `simulate()` to render all 13 default adapters; see [Sensors & Evidence Tiers](sensors.md) for how defaults differ across `simulate()`, `simulate_respiration()`, and the CLI):

```python
from phrenic import Hardware, Physiology, Protocol, simulate

person = Physiology.from_preset("quiet_rest", rate_bpm=14.0, rsa_amp_bpm=5.0)
protocol = Protocol(duration_s=120.0, fs=50.0)
hardware = Hardware(
    sensors=("fnirs",),
    fnirs_fs_hz=12.5,
    fnirs_wavelengths_nm=(760.0, 850.0),
    fnirs_short_mm=8.0,
    fnirs_long_mm=35.0,
    fnirs_short_long_hbr_lag_deg=55.0,
)

sim = simulate(person, protocol, hardware, seed=1)
```

For quick scripts using `simulate_respiration()`, pass `fnirs=True` to include the default two-distance optical outputs alongside the other sensors:

```python
from phrenic import simulate_respiration

sim = simulate_respiration(duration_s=120.0, preset="quiet_rest", fnirs=True, seed=1)
```

When `fnirs=True` is used with `model="analytic"` and `mayer_amp_bpm` is omitted, `simulate_respiration()` enables the default 2.5 bpm Mayer-wave oscillation so the optical pressure band is active unless you explicitly pass `mayer_amp_bpm=0.0`.

To compare different optical hardware setups on the exact same breaths without regenerating the physiology, call `fnirs_from_state()` directly on `sim["state"]`:

```python
import numpy as np
from phrenic import Hardware, fnirs_from_state

alt_hw = Hardware(
    sensors=("fnirs",),
    fnirs_fs_hz=10.0,
    fnirs_wavelengths_nm=(785.0, 830.0),
    fnirs_short_mm=10.0,
    fnirs_long_mm=30.0,
    fnirs_dpf=5.0,
    fnirs_short_long_hbr_lag_deg=20.0,
    fnirs_mayer_scale=0.0,
)
alt_optics = fnirs_from_state(sim["state"], alt_hw, np.random.default_rng(2))
```

### Command-line interface

Pass `--fnirs` to `phrenic simulate` to write `fnirs.csv` alongside the other simulated recordings and record units for every optical column in `metadata.json`:

```sh
phrenic simulate --out demo --preset quiet_rest --duration-s 120 --fnirs
```

`fnirs.csv` contains 13 columns on the 12.5 Hz optical clock: `fnirs_time_s` plus short and long apparent HbO, HbR, natural-log optical density, and relative intensity at 760 and 850 nm.

---

## Configurable `Hardware` parameters

All optical settings live on `Hardware` so biological parameters remain separate from optode geometry and device wavelengths.

| Parameter | Default | Allowed range | Role |
| :--- | :--- | :--- | :--- |
| `fnirs_fs_hz` | `12.5` | Finite, `> 0` | Optical sampling rate in Hz |
| `fnirs_wavelengths_nm` | `(760.0, 850.0)` | Two distinct values in `[690, 900]` nm | Wavelength pair interpolated from Prahl molar extinction spectra |
| `fnirs_short_mm` | `8.0` | `0 < short < long` | Short-separation (scalp) source-detector distance in mm |
| `fnirs_long_mm` | `35.0` | `short < long < inf` | Long-separation (mixed scalp and cortex) source-detector distance in mm |
| `fnirs_dpf` | `6.0` | Finite, `> 0` | Differential pathlength factor applied across both wavelengths |
| `fnirs_short_long_hbr_lag_deg` | `55.0` | `[0, 90]` degrees | Fast respiratory-band phase advance of long-channel HbR relative to short-channel HbR |
| `fnirs_mayer_scale` | `1.0` | Finite, `>= 0` | Multiplier on the ~0.1 Hz Mayer-wave component (`0.0` disables optical Mayer waves) |

The shared `Hardware.noise_level` (default `0.01`) adds zero-mean Gaussian optical-density noise with standard deviation `noise_level * 0.001` natural-log OD inside `exp(-od + noise)` on the raw intensity channels (`*_raw_*`). Apparent haemoglobin (`*_hbo_um`, `*_hbr_um`) and optical density (`*_od_*`) arrays are noiseless forward targets, so setting `noise_level=0` makes `-np.log(raw)` equal `od` to machine precision.

---

## Output keys and units

Wavelength labels (`<wl>`) use compact decimal formatting (for example `760`, `850`, `785`, `830`, or `760.5`). Every key below is returned in the Python dictionary and written to `fnirs.csv` and `metadata.json["units"]` when running `phrenic simulate --fnirs`.

| Key | Unit | Description |
| :--- | :--- | :--- |
| `fnirs_time_s` | `s` | Optical sample clock at `fnirs_fs_hz` |
| `fnirs_short_hbo_um`, `fnirs_short_hbr_um` | `µM` | Apparent short-channel HbO and HbR changes |
| `fnirs_long_hbo_um`, `fnirs_long_hbr_um` | `µM` | Apparent long-channel HbO and HbR changes |
| `fnirs_short_od_<wl>`, `fnirs_long_od_<wl>` | `natural-log OD` | Noiseless natural-log optical density change `ΔOD` at wavelength `<wl>` |
| `fnirs_short_raw_<wl>`, `fnirs_long_raw_<wl>` | `relative intensity` | Relative optical intensity `exp(-ΔOD + noise)` at wavelength `<wl>` |

---

## Using simulated optics with `neuroresp`

The simulated raw intensities plug straight into [`neuroresp`](https://github.com/brain-body-cognition/neuroresp) for optical respiratory extraction (`respiration_from_fnirs()`) and short-channel plus optical-harmonic denoising (`denoise_fnirs()`):

```python
import numpy as np
from neuroresp import denoise_fnirs, respiration_from_fnirs
from phrenic import Hardware, Physiology, Protocol, simulate

sim = simulate(
    Physiology(rsa_amp_bpm=5.0),
    Protocol(duration_s=120.0),
    Hardware(sensors=("fnirs",)),
    seed=1,
)
fs_hz = sim["hardware"].fnirs_fs_hz

# Stack raw intensities with wavelengths in column order (nth entry per wavelength = same pair)
intensity = np.column_stack([
    sim["fnirs_short_raw_760"],
    sim["fnirs_long_raw_760"],
    sim["fnirs_short_raw_850"],
    sim["fnirs_long_raw_850"],
])

resp, breaths, summary = respiration_from_fnirs(
    intensity,
    fs_hz=fs_hz,
    wavelengths_nm=[760, 760, 850, 850],
    distances_mm=[8, 35, 8, 35],
)

cleaned = denoise_fnirs(
    sim["fnirs_long_hbo_um"][:, None],
    sim["fnirs_long_hbr_um"][:, None],
    resp,
    fs_hz=fs_hz,
    short_hbo=sim["fnirs_short_hbo_um"][:, None],
    short_hbr=sim["fnirs_short_hbr_um"][:, None],
)
```

Sweeping `fnirs_short_long_hbr_lag_deg` from `0` to `90` degrees on the same `PhysiologicalState` lets you reproduce both regimes seen in real human cohorts: low-lag montages where ordinary zero-lag short-channel regression removes respiratory HbR, and near-quadrature montages where zero-lag subtraction injects fast HbR respiratory variance unless lagged or orthogonalised optical-harmonic regressors are added.

---

## Two-layer optical model and empirical calibration

### Forward compartments

The adapter drives a superficial scalp compartment and a deeper cortical compartment from four shared signals in `PhysiologicalState`:

1. **Arterial cardiac pulse:** Beat-locked systolic pulses timed to `state.beats_s` (peaking 0.19 s after each R-peak, carrying respiratory sinus arrhythmia) whose pulse height falls during inspiration according to thoracic expansion and `Physiology.ppg_pwa_scale`. The arterial pulse is 95% HbO and 5% HbR (~1.5 mOD RMS at 850 nm in the short channel) and attenuated to 48% in the cortical layer.
2. **Fast breath-by-breath modulation:** High-passed normalised lung expansion enters scalp and cortex through complex phasor gains that control both amplitude and HbO-minus-HbR phase. At the 8/35 mm reference geometry, short-channel HbO minus HbR phase is `-9°`, while long-channel HbO minus HbR phase is `-(9 + fnirs_short_long_hbr_lag_deg)°`.
3. **Mayer-wave pressure (~0.1 Hz):** The shared `state.mayer` trajectory scaled by `fnirs_mayer_scale`, with HbO-minus-HbR phase of `-40°` in the short channel and `-100°` in the reference long mixture.
4. **Slow CO2 modulation:** Arterial `state.paco2_mmhg` shifted by a 6.5 s transit delay and Gaussian-smoothed (`sigma = 2 s`), with stronger relative expression in cortex than scalp (HbO-minus-HbR phase `-65°` short, `-135°` reference long).

Cortical gains are deconvolved from the 8/35 mm reference mixture (`ref_fraction = 8 / 35`), then re-mixed at the configured superficial path-length share `fraction = fnirs_short_mm / fnirs_long_mm`:

`long = fraction * shallow + (1 - fraction) * cortex`

Both compartments are projected through the modified Beer-Lambert law using Prahl's decadic molar extinction spectra interpolated at `fnirs_wavelengths_nm`, scaled by `ln(10) * 1e-6 * (distance_mm / 10) * fnirs_dpf` to yield natural-log `ΔOD`, and exponentiated to relative intensity `exp(-ΔOD + noise)`.

### Cross-cohort empirical calibration and honest limits

Default magnitudes and phase ranges were informed by a cross-cohort optical replication across MULPA (57 adults, rest and motor), von Lühmann Dataset I (12 to 14 adults, 50 Hz with chest belt), DOMRIBrain (25 paired SNIRF and expired-CO2 runs across visual and breath-hold tasks), Rybář `ds004514` (7.81 and 8.93 Hz), and Adub (10 Hz).

| Cohort (stratum) | Fast HbO / HbR RMS (µM) | Longer-wavelength RMS (mOD) | Fast HbO minus HbR phase | Short-to-long HbR phase |
| :--- | ---: | ---: | ---: | ---: |
| MULPA rest (short / long) | 0.062 / 0.021 ; 0.034 / 0.010 | 0.97 / 1.91 | `-13°` / `-80°` | `+89°` |
| von Lühmann, relaxed QC (short / long) | 0.109 / 0.041 ; 0.058 / 0.027 | 1.24 / 2.61 | `+11°` / `-39°` | `+33°` |
| DOMRIBrain visual (short / long) | 0.208 / 0.057 ; 0.097 / 0.050 | 2.61 / 5.25 | `-51°` / `-7°` | `-21°` |
| DOMRIBrain holds (short / long) | 0.272 / 0.065 ; 0.155 / 0.051 | 3.85 / 7.15 | `-18°` / `-2°` | `+7°` |

Keep four practical limits in mind when interpreting simulated fNIRS traces:

- **Montage-dependent phase and amplitude distributions, not universal constants:** Short-to-long HbR phase was near quadrature in MULPA (`+89°` rest, `+94°` motor, where zero-lag SSR increased fast HbR respiratory variance to 140% and 181% of raw), moderate in von Lühmann (`+33°`), and small or negative in DOMRIBrain (`-21°` visual, `+7°` holds, which uses closer 785/830 nm wavelengths and a wider long montage). Treat `fnirs_short_long_hbr_lag_deg` as a distribution to sweep across device and montage regimes rather than a single fixed biological constant.
- **Unresolved slow CO2 transit lag:** In DOMRIBrain's 25 simultaneous expired-CO2 runs, direct slow EtCO2 lag correlations were weak (`r = 0.060` to `0.151`) and reached the 20 s search boundary on short channels (long-channel medians 7.5 s during visual stimulation and 15.5 s during breath holds). The 6.5 s delay in `fnirs.py` is therefore an explicit model parameterisation rather than an empirically locked CO2 time constant.
- **Sampling-rate floor for optical head-PPG recovery:** Resampling von Lühmann recordings from 50 Hz down to 2 Hz showed that optical cardiac-modulation breath extraction remained viable down to 4 to 5 Hz, degraded sharply at 3 Hz, and failed by 2.5 Hz. `phrenic` defaults to 12.5 Hz, comfortably inside the validated `>= 8` to `10` Hz production range.
- **Simplified optical geometry:** The adapter models one short and one long optode pair with a single wavelength-independent DPF (`fnirs_dpf`), omitting wavelength-specific DPF differences, multi-channel spatial scalp heterogeneity, and probe-motion spikes.
