# Pupil Diameter Sensor

`phrenic` includes a pure-Python two-muscle iris sensor adapter (`pupil.py`) that renders clean and observed pupil diameter (in mm) on an eye tracker's clock from the same underlying lungs, ~0.10 Hz vasomotor waves, slow tidal-depth drift, and realised sigh/cue windows as every other sensor in the package, with optional Watson–Yellott (2012) luminance and age scaling plus time-varying pupillary light reflexes (PLR) for movie and reading tasks.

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
    pupil_luminance_cd_m2=15.0,
    pupil_age_years=65.0,
    pupil_sigh_frac=0.024,
    pupil_blink_rate_per_min=0.0,
)
alt_pupil = pupil_from_state(
    sim["state"], alt_hw, np.random.default_rng(2),
    luminance_cd_m2=(movie_time_s, movie_lum_cd_m2),
    arousal_drive=(movie_time_s, movie_arousal_frac),
)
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
| `pupil_para_peak_s` | `0.50` | Finite, `> 0` | Peak latency (s) of the fast parasympathetic sphincter gamma kernel |
| `pupil_para_order` | `4.0` | Finite, `> 0` | Shape order of the fast parasympathetic sphincter gamma kernel |
| `pupil_symp_peak_s` | `1.1` | Finite, `> 0` | Peak latency (s) of the slow sympathetic dilator gamma kernel (Hoeks & Levelt, 1993) |
| `pupil_symp_order` | `10.1` | Finite, `> 0` | Shape order of the slow sympathetic dilator gamma kernel |
| `pupil_resp_drive` | `"volume"` | `"volume"`, `"pmus"`, `"flow"`, `"volume_flow"` | Respiratory input driving the iris (`"volume"` matches cardiac RSA expansion; `"pmus"` uses inspiratory motor pressure) |
| `pupil_symp_resp_share` | `0.0` | `[0, 1]` | Fraction of respiratory drive routed through the slow sympathetic dilator (`0.0` = fast parasympathetic sphincter; `1.0` = slow sympathetic dilator) |
| `pupil_luminance_cd_m2` | `None` | `None` or finite `>= 0` | Optional scalar ambient luminance (cd/m²) for Watson & Yellott (2012) baseline diameter |
| `pupil_field_area_deg2` | `1000.0` | Finite, `> 0` | Illuminated visual field area (deg²) for Watson & Yellott (2012) |
| `pupil_age_years` | `None` | `None` or `[5, 100]` | Optional participant age (years) for Watson & Yellott (2012) senile miosis and dark-adapted diameter ceiling |
| `pupil_binocular` | `True` | `bool` | Binocular (`e = 1.0`) vs monocular (`e = 0.1`) viewing for Watson & Yellott (2012) |
| `pupil_cue_frac` | `0.0` | Finite, `>= 0` | Optional task-evoked sympathetic dilation pulse triggered 0.15 s after `Protocol.cue_times_s` |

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

## Forward model, empirical calibration, and limits

### Forward mechanism

The adapter separates the iris into a **fast parasympathetic sphincter** pathway and a **slow sympathetic dilator** pathway bounded smoothly inside physical muscle limits (`[2.0, D_max(age)]` mm; Usui & Hirata, 1995; Fan & Yao, 2011; Steinhauer et al., 2004; Marumo & Nakano, 2021):

1. **Steady-state baseline and pupillary light reflex (PLR):** Defaults to `pupil_baseline_mm = 4.06` mm when luminance and age are omitted. When `pupil_luminance_cd_m2` or `pupil_age_years` is set, equilibrium diameter follows the unified Watson & Yellott (2012) formula (`watson_yellott_diameter_mm()`). When a time-varying `luminance_cd_m2` trace is passed to `pupil_from_state()`, the equilibrium target passes through an asymmetric PLR filter (0.20 s retinal conduction delay, 0.22 s constriction time constant, 0.65 s redilation time constant; Loewenfeld, 1993).
2. **Fast parasympathetic respiratory wave:** Normalised lung expansion `(2 * (volume - v_floor) / vt_l - 1) / 0.91` (matching cardiac RSA phase in `sensors.py`, or optional `"pmus"`, `"flow"`, or legacy `"volume_flow"` drives) routes by default (`pupil_symp_resp_share = 0.0`) through a unit-area gamma sphincter kernel peaking at `pupil_para_peak_s = 0.50` s (`order = 4.0`). Because the transfer latency is fixed in seconds (~0.50 to 0.58 s behind peak expansion), faster breathing automatically rotates peak cycle phase forward while keeping time-domain lag near constant. Setting `pupil_symp_resp_share = 1.0` routes respiration through the slow sympathetic dilator (~1.1 s lag) for direct model comparison.
3. **Slow sympathetic autonomic and task fluctuations:** Vasomotor ~0.10 Hz hippus (`pupil_hippus_frac * state.mayer`), slow tonic arousal drift (`pupil_drift_frac` times 0.035 Hz low-passed `state.depth_drift`, or a 0.025 Hz sinusoid in analytic runs), optional continuous `arousal_drive`, optional sigh pulses (`pupil_sigh_frac`), and optional cue-evoked responses (`pupil_cue_frac` on `Protocol.cue_times_s`) pass through the Hoeks–Levelt sympathetic dilator kernel (`pupil_symp_peak_s = 1.1` s, `order = 10.1`).
4. **Mechanical iris saturation and blinks:** Combined autonomic changes pass through a smooth `delta / (1 + (delta / h)^4)^0.25` limiter against `[2.0, D_max(age)]` mm, keeping quiet-rest perturbations linear while preventing unphysical excursion under bright scenes, large sighs, or senile miosis. Homogeneous Poisson blink onsets mask `pupil_diameter_mm` to `NaN` for `clip(N(0.15, 0.03), 0.08, 0.24)` s and add post-blink rebound (+0.9% at 0.75 s, -1.0% at 1.25 s). When `"pupil"` and `"eeg"` render together, both share one blink onset stream.

### Empirical calibration

Default settings were calibrated across two direct-belt eye-tracking cohorts (Synchrony, a lab task cohort; BBBD, a naturalistic movie-watching cohort) plus a public Tobii Glasses cohort (`ds007537`) for physical millimetre scaling. Both direct-belt cohorts showed a small, expiration-peaking respiratory pupil wave (consistent with Schaefer et al., 2025) that exceeded all 199/199 within-block circular-shift surrogates (*p* = .005 each).

| Calibration source | Sample | Finding | Role in `pupil.py` |
| :--- | :--- | :--- | :--- |
| **Synchrony 2 (direct belt)** | 27 adults / 459 blocks | 0.49% [0.35%, 0.67%] harmonic amplitude; peak at 212° (~1.70 s); > 199/199 surrogates | Sets default `pupil_resp_frac = 0.0045` and early-expiratory phase |
| **BBBD 4 (direct belt)** | 34 adults / 63 blocks | 0.42% [0.32%, 0.55%] harmonic amplitude; peak at 233° (~1.88 s); > 199/199 surrogates | Confirms 0.45% amplitude and early-expiratory phase; calibrates post-blink rebound (+0.93% at 0.75 s, -0.96% at 1.25 s) |
| **Tobii Glasses (`ds007537`)** | 29 adults (8.29 h) | Median 4.06 mm [10th-90th percentile: 3.26 to 5.20 mm] | Sets default `pupil_baseline_mm = 4.06` |
| **Synchrony 2 & BBBD 4 sighs** | 24 and 13 adults | Synchrony +2.44% peak at 1.25 s (*p* = .015 vs shifts, *p* = .16 vs typical breaths); BBBD +2.81% at 1.75 s (*p* = .41 vs shifts, *p* = .45 vs typical breaths) | Leaves `pupil_sigh_frac = 0.0` by default (opt-in sensitivity parameter) |

### Limits

Keep three practical limits in mind when using simulated pupil traces:

- **Small effect beside task-evoked responses:** In Synchrony (24 adults, 2,204 active trials across 221 blocks), conditioning pupil diameter on respiratory phase, large breaths, and beat-to-beat heart rate left held-out task-evoked pupillary response (TEPR) SNR essentially unchanged (0.450 to 0.448; paired mean change -0.0015, 95% bootstrap interval -0.0164 to +0.0116). In BBBD (29 viewers), inter-subject movie correlation was similarly unchanged (0.523 to 0.521; paired change -0.0024, 95% interval -0.0086 to +0.0038). The ~0.45% breath wave is replicable, yet tiny beside typical task responses (~3.16% mean, ~7.75% within-block trial SD), luminance shifts, and slow arousal drift. Use `pupil.py` to model physiological phase coupling, blink handling, and sensitivity analyses.
- **Sigh-specific dilation is optional by default:** Because Synchrony's +2.44% peak at 1.25 s did not replicate against shifted or typical breaths in BBBD, `pupil_sigh_frac` defaults to `0.0`. Pass a positive value (such as `0.024`) only when explicitly testing a sigh-evoked impulse.
- **Cross-cohort millimetre scaling and remaining unmodelled visual factors:** Neither direct-belt cohort measured its breath wave in millimetres, so the ~0.018 mm resting respiratory amplitude combines cohorts against the `ds007537` interaction-session baseline. While Watson–Yellott age/luminance baselines, asymmetric PLR, and cue/arousal sympathetic dilation are supported, near-response accommodation, gaze-angle foreshortening, and realistic broadband 1/f wander remain omitted.

## References

- Hoeks, B., & Levelt, W. J. M. (1993). Pupillary dilation as a measure of attention: a quantitative system analysis. *Behavior Research Methods, Instruments, & Computers*, 25(1), 16–26. https://doi.org/10.3758/BF03204445
- Schaefer, M., Mathôt, S., Lundqvist, M., Lundström, J. N., & Arshamian, A. (2025). The pupillary respiratory-phase response: pupil size is smallest around inhalation onset and largest during exhalation. *The Journal of Physiology*, 603(6), 1607–1625. https://doi.org/10.1113/JP287205
- Loewenfeld, I. E. (1993). *The Pupil: Anatomy, Physiology, and Clinical Applications*. Iowa State University Press.
- Marumo, Y., & Nakano, T. (2021). Pharmacological dissociation of parasympathetic and sympathetic contributions to human pupil dilation. *Journal of Neurophysiology*, 126(5), 1656–1663. https://doi.org/10.1152/jn.00401.2021
- Steinhauer, S. R., Siegle, G. J., Condray, R., & Pless, M. (2004). Sympathetic and parasympathetic innervation of pupillary dilation during sustained processing. *International Journal of Psychophysiology*, 52(1), 77–86. https://doi.org/10.1016/j.ijpsycho.2003.12.005
- Usui, S., & Hirata, Y. (1995). Nonlinear dynamical modeling of the pupil light reflex: homeomorphic model of the iris muscle plant. *Biological Cybernetics*, 73(4), 329–340.
- Watson, A. B., & Yellott, J. I. (2012). A unified formula for light-adapted pupil size. *Journal of Vision*, 12(10), 12. https://doi.org/10.1167/12.10.12
