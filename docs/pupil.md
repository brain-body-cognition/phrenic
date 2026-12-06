# Pupil Diameter Sensor

`phrenic` includes a pure-Python pupil diameter sensor adapter (`pupil.py`) that renders clean and observed pupil diameter (in mm) on an eye tracker's clock from the same underlying lungs, ~0.10 Hz vasomotor waves, slow tidal-depth drift, and realised sigh windows as every other sensor in the package.

This gives you coupled respiratory, autonomic, and eye-tracking traces with exact ground truth (`pupil_true_mm`) alongside realistic blink dropouts and post-blink rebound (`pupil_diameter_mm`, `pupil_blink_mask`), with zero external eye-tracking dependencies.

---

## Quickstart

### Python API

Select `"pupil"` in `Hardware.sensors` to render only the eye-tracker channels (or leave `Hardware.sensors=None` in `simulate()` to render all 13 default adapters; see [Sensors & Evidence Tiers](sensors.md) for how defaults differ across `simulate()`, `simulate_respiration()`, and the CLI):

```python
from phrenic import Hardware, Physiology, Protocol, simulate

person = Physiology.from_preset("quiet_rest", rate_bpm=14.0)
protocol = Protocol(duration_s=120.0, fs=50.0, sigh_times_s=(65.0,))
hardware = Hardware(
    sensors=("pupil",),
    pupil_fs_hz=50.0,
    pupil_baseline_mm=4.06,
    pupil_resp_frac=0.0045,
    pupil_hippus_frac=0.015,
    pupil_drift_frac=0.04,
    pupil_sigh_frac=0.0,
    pupil_blink_rate_per_min=15.0,
)

sim = simulate(person, protocol, hardware, seed=1)
```

For quick scripts using `simulate_respiration()`, pass `pupil=True` to include the default pupil channels alongside the other sensors without altering the existing cardiac or belt traces:

```python
from phrenic import simulate_respiration

sim = simulate_respiration(duration_s=120.0, preset="quiet_rest", pupil=True, seed=1)
```

In `model="analytic"` runs where `mayer_amp_bpm` defaults to `0.0`, `simulate_respiration(..., pupil=True)` generates spontaneous ~0.10 Hz hippus after rendering the cardiac channels and uses a 0.025 Hz tonic drift wave so existing ECG and belt outputs remain unchanged.

To test different baseline diameters, sampling rates, blink rates, or optional sigh pulses on the exact same breaths without regenerating the physiology, call `pupil_from_state()` directly on `sim["state"]`:

```python
import numpy as np
from phrenic import Hardware, pupil_from_state

alt_hw = Hardware(
    sensors=("pupil",),
    pupil_fs_hz=40.0,
    pupil_baseline_mm=4.50,
    pupil_sigh_frac=0.024,
    pupil_blink_rate_per_min=0.0,
)
alt_pupil = pupil_from_state(sim["state"], alt_hw, np.random.default_rng(2))
```

### Command-line interface

Pass `--pupil` to `phrenic simulate` to write `pupil.csv` alongside the other simulated recordings and record units for every pupil column in `metadata.json`:

```sh
phrenic simulate --out demo --preset quiet_rest --duration-s 120 --pupil
```

`pupil.csv` contains 4 columns on the 50 Hz default eye-tracker clock: `pupil_time_s`, `pupil_diameter_mm`, `pupil_true_mm`, and `pupil_blink_mask`.

---

## Configurable `Hardware` parameters

All eye-tracker and pupil coupling settings live on `Hardware` so biological parameters remain separate from baseline diameter, camera clock, and blink behaviour.

| Parameter | Default | Allowed range | Role |
| :--- | :--- | :--- | :--- |
| `pupil_fs_hz` | `50.0` | Finite, `> 0` | Eye-tracker sampling rate in Hz |
| `pupil_baseline_mm` | `4.06` | Finite, `> 0` | Tonic baseline pupil diameter in mm |
| `pupil_resp_frac` | `0.0045` | Finite, `>= 0` | Fractional first-harmonic respiratory modulation amplitude for a typical resting breath (0.45% of baseline) |
| `pupil_hippus_frac` | `0.015` | Finite, `>= 0` | Fractional ~0.10 Hz vasomotor hippus coupling driven by `state.mayer` |
| `pupil_drift_frac` | `0.04` | Finite, `>= 0` | Fractional slow tonic drift coupling driven by `state.depth_drift` (or a 0.025 Hz sinusoid in analytic runs) |
| `pupil_sigh_frac` | `0.0` | Finite, `>= 0` | Optional extra fractional dilation pulse triggered 0.15 s after realised sigh onsets (peaking at 1.25 s); off by default |
| `pupil_blink_rate_per_min` | `15.0` | Finite, `>= 0` | Homogeneous Poisson blink rate per minute (`0.0` yields blink-free observed output equal to `pupil_true_mm`) |

---

## Output keys and units

Every key below is returned in the Python dictionary and written to `pupil.csv` and `metadata.json["units"]` when running `phrenic simulate --pupil`.

| Key | Unit | Description |
| :--- | :--- | :--- |
| `pupil_time_s` | `s` | Eye-tracker sample clock at `pupil_fs_hz` |
| `pupil_diameter_mm` | `mm` | Observed pupil diameter with `NaN` during closed-lid blink frames and post-blink rebound after reopening |
| `pupil_true_mm` | `mm` | Clean underlying pupil diameter before blink masking and post-blink rebound |
| `pupil_blink_mask` | `boolean` | `True` on closed-lid blink frames, matching the `NaN` entries in `pupil_diameter_mm` |

---

## Forward model, empirical calibration, and honest boundaries

### Forward mechanism

The adapter drives fractional diameter changes on the physiology clock from three shared inputs in `PhysiologicalState`, integrates them through a Hoeks-Levelt gamma iris response kernel peaking at 1.1 s (Hoeks & Levelt, 1993), and resamples onto `pupil_time_s`:

1. **Respiratory phase wave:** Normalised lung expansion `2 * (volume - v_floor) / vt_l - 1` combined with a flow lead `0.55 * 2 * flow / vt_l` and scaled by `pupil_resp_frac / 1.10`. The flow lead advances the drive so that after iris filtering the first harmonic has amplitude `pupil_resp_frac` at quiet rest and peaks in early expiration (around 210° to 240° after inspiratory onset). Deeper sighs and flat glottic holds pass naturally through `volume` and `flow`.
2. **Shared autonomic fluctuations:** Vasomotor ~0.10 Hz hippus enters via `pupil_hippus_frac * state.mayer`. Slow tonic arousal drift enters via `pupil_drift_frac` times breath-held `state.depth_drift` smoothed with a 0.035 Hz first-order low-pass filter (or a random-phase 0.025 Hz sinusoid when `depth_drift` is absent in analytic runs).
3. **Optional sigh pulse:** When `pupil_sigh_frac > 0`, each realised sigh in `state.sigh_windows_s` adds an extra Hoeks-Levelt gamma impulse starting 0.15 s after breath onset and peaking at 1.25 s.
4. **Blinks and post-blink rebound:** Homogeneous Poisson blink onsets mask `pupil_diameter_mm` to `NaN` for a closed-lid duration drawn from Normal(0.15 s, 0.03 s) clipped to [0.08, 0.24] s, keeping missingness separate from the small post-blink dilation (+0.9% at 0.75 s) and constriction (-1.0% at 1.25 s) that return near baseline by 2.75 s. When `"pupil"` and `"eeg"` are rendered together through `simulate()` or `simulate_respiration(..., pupil=True, eeg=True)`, both adapters share one blink onset stream so EOG deflections align with closed-lid pupil gaps.

### Empirical calibration

Default settings were calibrated across two direct-belt eye-tracking cohorts (Synchrony 2 and BBBD 4) plus a public Tobii Glasses cohort (`ds007537`) for physical millimetre scaling. Both direct-belt cohorts showed a small, expiration-peaking respiratory pupil wave (consistent with Schaefer et al., 2025) that exceeded all 199/199 within-block circular-shift surrogates (*p* = .005 each).

| Calibration source | Sample | Finding | Role in `pupil.py` |
| :--- | :--- | :--- | :--- |
| **Synchrony 2 (direct belt)** | 27 adults / 459 blocks | 0.49% [0.35%, 0.67%] harmonic amplitude; peak at 212° (~1.70 s); > 199/199 surrogates | Sets default `pupil_resp_frac = 0.0045` and early-expiratory phase |
| **BBBD 4 (direct belt)** | 34 adults / 63 blocks | 0.42% [0.32%, 0.55%] harmonic amplitude; peak at 233° (~1.88 s); > 199/199 surrogates | Confirms 0.45% amplitude and early-expiratory phase; calibrates post-blink rebound (+0.93% at 0.75 s, -0.96% at 1.25 s) |
| **Tobii Glasses (`ds007537`)** | 29 adults (8.29 h) | Median 4.06 mm [10th-90th percentile: 3.26 to 5.20 mm] | Sets default `pupil_baseline_mm = 4.06` |
| **Synchrony 2 & BBBD 4 sighs** | 24 and 13 adults | Synchrony +2.44% peak at 1.25 s (*p* = .015 vs shifts, *p* = .16 vs typical breaths); BBBD +2.81% at 1.75 s (*p* = .41 vs shifts, *p* = .45 vs typical breaths) | Leaves `pupil_sigh_frac = 0.0` by default (opt-in sensitivity parameter) |

### Honest boundaries

Keep three practical limits in mind when using simulated pupil traces:

- **Conditioning pupil on breathing and heart rate did not improve held-out TEPR SNR:** In Synchrony (24 adults, 2,204 active trials across 221 blocks), conditioning pupil diameter on respiratory phase, large breaths, and beat-to-beat heart rate changed held-out task-evoked pupillary response (TEPR) SNR from 0.450 to 0.448 (paired mean change -0.0015, 95% bootstrap interval -0.0164 to +0.0116). In BBBD (29 viewers), inter-subject movie correlation was similarly unchanged (0.523 to 0.521, paired change -0.0024, 95% interval -0.0086 to +0.0038). The breath-locked wave is genuine and replicable, but its ~0.45% amplitude is small beside typical task responses (~3.16% mean, ~7.75% within-block trial SD), luminance changes, and slow arousal fluctuations. Use `pupil.py` to model physiological phase coupling, blink-handling pipelines, and sensitivity tests rather than to expect large TEPR denoising gains.
- **Sigh-specific dilation is optional by default:** Because Synchrony's +2.44% peak at 1.25 s did not replicate against shifted or typical breaths in BBBD, `pupil_sigh_frac` defaults to `0.0`. Pass a positive value (such as `0.024`) only when explicitly testing a sigh-evoked impulse.
- **Cross-cohort millimetre scaling and unmodelled visual factors:** Neither direct-belt cohort measured its breath wave in millimetres, so the ~0.018 mm resting respiratory amplitude combines cohorts against the `ds007537` interaction-session baseline (recorded under variable luminance rather than an age-stratified dark-adapted rest standard). Pupillary light reflexes, accommodation, gaze-angle foreshortening, and cognitive evoked responses are omitted.

## References

- Hoeks, B., & Levelt, W. J. M. (1993). Pupillary dilation as a measure of attention: a quantitative system analysis. *Behavior Research Methods, Instruments, & Computers*, 25(1), 16–26. https://doi.org/10.3758/BF03204445
- Schaefer, M., Mathôt, S., Lundqvist, M., Lundström, J. N., & Arshamian, A. (2025). The pupillary respiratory-phase response: pupil size is smallest around inhalation onset and largest during exhalation. *The Journal of Physiology*, 603(6), 1607–1625. https://doi.org/10.1113/JP287205
