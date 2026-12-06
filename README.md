<p align="center">
  <img src="https://raw.githubusercontent.com/brain-body-cognition/phrenic/main/docs/assets/logo.png" alt="phrenic logo" width="440">
</p>

<p align="center">
  <strong>Mechanistic modelling of human breathing across physiological sensors.</strong>
</p>

<p align="center">
  <a href="https://github.com/brain-body-cognition/phrenic/blob/main/LICENSE"><img src="https://img.shields.io/badge/License-MIT-0d9488.svg" alt="License: MIT"></a>
  <img src="https://img.shields.io/badge/python-3.11%2B-1e293b.svg" alt="Python 3.11+">
</p>

<p align="center">
  <a href="https://brain-body-cognition.github.io/phrenic/">Interactive Simulator</a> ·
  <a href="https://brain-body-cognition.github.io/phrenic/docs/">Documentation</a> ·
  <a href="https://brain-body-cognition.github.io/phrenic/docs/model/">Model &amp; Calibration</a> ·
  <a href="https://brain-body-cognition.github.io/phrenic/docs/fnirs/">Optical fNIRS</a> ·
  <a href="https://brain-body-cognition.github.io/phrenic/docs/pupil/">Pupil Sensor</a> ·
  <a href="https://brain-body-cognition.github.io/phrenic/docs/sensors/">BP, SpO₂, IMU, EDA, EMG &amp; EEG</a> ·
  <a href="https://brain-body-cognition.github.io/phrenic/docs/sbi-and-extensibility/">Custom Sensors &amp; Inference</a> ·
  <a href="https://github.com/brain-body-cognition/phrenic/blob/main/CHANGELOG.md">Changelog</a> ·
  <a href="https://huggingface.co/datasets/brain-body-cognition/harp-public">HARP Archive</a> ·
  <a href="https://github.com/brain-body-cognition/neuroresp">neuroresp (Sister Package)</a>
</p>

---

> [!NOTE]
> [HARP](https://github.com/brain-body-cognition/harp) brings human respiratory recordings into a common format. [neuroresp](https://github.com/brain-body-cognition/neuroresp) recovers breathing from recordings and removes respiratory artefacts from fMRI and fNIRS. phrenic models how breathing generates sensor signals.

`phrenic` is a Python package and browser simulator for modelling human breathing from the lungs and chest wall out to the signals captured by lab, wearable, and brain-imaging sensors.

- **Simulate many sensors from one breathing body:** Generate paired airway flow, breathing belts, exhaled CO₂, ECG, finger pulse, MEG head motion, MRI, two-layer optical fNIRS, pupil diameter, and opt-in arterial pressure, pulse oximetry, head IMU, EDA, respiratory EMG, and phenomenological EEG/iEEG traces on the same clock, complete with real hardware problems such as clipped belts, loose straps, ectopic heartbeats, slow MRI sampling, short/long optical phase shifts, QRS bleed, and eye-tracker blinks.
- **Predict missing sensors and infer hidden physiology:** Feed in one recorded sensor (a belt, airflow trace, capnogram, or ECG) to estimate what the unrecorded sensors would look like with uncertainty bands, or run fast batches of simulations to estimate underlying breathing parameters from imperfect waveforms.
- **Explore and teach respiratory physics interactively:** Adjust breathing rate, airway resistance, lung stiffness, and posture live in the free browser simulator with 3D anatomy, cutaway views, and coupled waveforms.

Everything runs in pure NumPy and SciPy with no external binaries. A two-minute recording across all sensors takes roughly 200 ms, so generating hundreds of simulated people for validation or inference is practical on a laptop.

![Interactive browser simulator across resting, narrowed-airway, stiff-lung, and sleep states](https://raw.githubusercontent.com/brain-body-cognition/phrenic/main/docs/figures/readme_simulator_live.gif)

*Live browser companion to `phrenic` across resting, narrowed-airway, stiff-lung, and sleep conditions.*

## Workflows at a glance

| Goal | Entry point | What it does |
| :--- | :--- | :--- |
| **Explore or teach live in a browser** | [Interactive simulator](https://brain-body-cognition.github.io/phrenic/) | Vary breathing rate, airway resistance, lung stiffness, and posture with live 3D anatomy and waveforms |
| **Generate coupled synthetic recordings** | `phrenic simulate` / `simulate()` | Produce paired airway, belt, cardiac, MEG, MRI, optical fNIRS, pupil, and opt-in BP, SpO₂, IMU, EDA, EMG, and EEG traces with known ground truth and optional hardware faults |
| **Estimate unrecorded sensors from one trace** | `phrenic replay` / `replay_sensor_array()` | Anchor the breathing clock to a real belt, airflow, capnogram, or ECG trace and draw 5th to 95th percentile bands for missing sensors |
| **Add perturbations, clinical profiles, or custom sensors** | `Protocol`, `clinical_deviant()`, `register_sensor()` | Insert sighs, breath holds, inhaled CO₂ blocks, task cues, clinical parameter sets, or your own sensor model |
| **Infer latent breathing traits from waveforms** | `simulate_batch()` + `SimulationPosterior` | Build simulation banks, check calibration on held-out runs, and infer breathing parameters even when channels are missing |

## Install

Requires Python 3.11 or newer. Core dependencies are `numpy`, `scipy`, `pandas`, and `matplotlib`.

```sh
python -m pip install phrenic
```

---

## Simulate coupled sensors from one breathing body

Different breathing sensors rarely agree on the same person. A spirometer measures air moving at the mouth, while a scanner belt drifts or clips on a deep sigh, a capnogram lags behind airflow by a couple of seconds, and slow fMRI scans alias fast breaths. Because `phrenic` drives every sensor from the same underlying lungs, chest wall, blood gas, and heartbeat clock, you can tell which waveform features come from the body and which come from the hardware.

```sh
# List all 13 built-in resting, airway-narrowing, stiff-lung, ageing, and sleep presets
phrenic presets

# Simulate coupled signals with a sigh, a 6 s peak hold, belt clipping, and a loose strap
phrenic simulate --out demo --preset quiet_rest --duration-s 90 \
  --sigh-times 18 --hold 42:6 --hold-phase peak \
  --belt-clip-quantile 0.92 --loose 68:5
```

![Five coupled sensor views of the same simulated breaths](https://raw.githubusercontent.com/brain-body-cognition/phrenic/main/docs/figures/readme_simulator_coupled.png)

*Five views of the same simulated breaths: airway flow, DC chest and abdomen belts compared with an AC scanner belt (clipping on the sigh, decaying during the hold, and freezing during a loose strap), nasal pressure, fast versus slow MRI sampling, and chest ECG.*

In Python, you can select only the sensors you need by separating the person's biology (`Physiology`), the experimental schedule (`Protocol`), and the recording setup (`Hardware`):

```python
from phrenic import Hardware, Physiology, Protocol, simulate

person = Physiology.from_preset("quiet_rest", rate_bpm=14.0, chemo_gain=0.04)
protocol = Protocol(duration_s=90.0, fs=50.0, sigh_times_s=(25.0,))
hardware = Hardware(sensors=("ac_belt", "capnogram", "mri_b0", "bold"), belt_clip_quantile=0.92)

sim = simulate(person, protocol, hardware, seed=1)
```

### Two-layer optical fNIRS sensor

`phrenic` includes a pure-Python continuous-wave fNIRS adapter that renders short-separation (superficial scalp) and long-separation (mixed scalp and cortex) signals from the same shared breathing, heartbeat, Mayer-wave, and PaCO2 trajectory, with zero neuroimaging dependencies.

```python
import numpy as np
from phrenic import Hardware, Physiology, Protocol, fnirs_from_state, simulate, simulate_respiration

# Typed pipeline with configurable optode geometry, wavelengths, and HbR phase lag
sim = simulate(
    Physiology.from_preset("quiet_rest", rsa_amp_bpm=5.0),
    Protocol(duration_s=120.0),
    Hardware(
        sensors=("fnirs",),
        fnirs_fs_hz=12.5,
        fnirs_wavelengths_nm=(760.0, 850.0),
        fnirs_short_mm=8.0,
        fnirs_long_mm=35.0,
        fnirs_dpf=6.0,
        fnirs_short_long_hbr_lag_deg=55.0,
        fnirs_mayer_scale=1.0,
    ),
    seed=1,
)

# Quick convenience flag on simulate_respiration(), or direct re-rendering from state
quick = simulate_respiration(duration_s=120.0, preset="quiet_rest", fnirs=True, seed=1)
alt_optodes = fnirs_from_state(
    sim["state"],
    Hardware(sensors=("fnirs",), fnirs_wavelengths_nm=(785.0, 830.0), fnirs_short_mm=10.0, fnirs_long_mm=30.0),
    np.random.default_rng(2),
)
```

From the command line, `phrenic simulate --out demo --preset quiet_rest --duration-s 120 --fnirs` writes `fnirs.csv` and records units in `metadata.json`. Returned keys are `fnirs_time_s` (`s`), `fnirs_{short,long}_{hbo,hbr}_um` (`µM`), `fnirs_{short,long}_od_<wl>` (`natural-log OD`), and `fnirs_{short,long}_raw_<wl>` (`relative intensity`). See [Optical fNIRS Sensor](https://brain-body-cognition.github.io/phrenic/docs/fnirs/) for the empirical calibration ranges, montage-dependent phase limits, and unresolved CO2 lag details.

### Pupil diameter sensor

`phrenic` also includes a pure-Python pupil diameter adapter that renders clean and observed pupil diameter (in mm) on an eye tracker's clock from shared respiratory expansion and flow, ~0.10 Hz vasomotor hippus, slow tidal-depth drift, and Poisson blinks with post-blink rebound.

```python
import numpy as np
from phrenic import Hardware, Physiology, Protocol, pupil_from_state, simulate, simulate_respiration

# Typed pipeline with configurable baseline, coupling weights, optional sigh pulse, and blinks
sim = simulate(
    Physiology.from_preset("quiet_rest", rate_bpm=14.0),
    Protocol(duration_s=120.0, sigh_times_s=(65.0,)),
    Hardware(
        sensors=("pupil",),
        pupil_fs_hz=50.0,
        pupil_baseline_mm=4.06,
        pupil_resp_frac=0.0045,
        pupil_hippus_frac=0.015,
        pupil_drift_frac=0.04,
        pupil_sigh_frac=0.0,
        pupil_blink_rate_per_min=15.0,
    ),
    seed=1,
)

# Quick convenience flag on simulate_respiration(), or direct re-rendering from state
quick = simulate_respiration(duration_s=120.0, preset="quiet_rest", pupil=True, seed=1)
with_sigh = pupil_from_state(
    sim["state"],
    Hardware(sensors=("pupil",), pupil_sigh_frac=0.024, pupil_blink_rate_per_min=0.0),
    np.random.default_rng(2),
)
```

From the command line, `phrenic simulate --out demo --preset quiet_rest --duration-s 120 --pupil` writes `pupil.csv` and records units in `metadata.json`. Returned keys are `pupil_time_s` (`s`), `pupil_diameter_mm` (`mm`, with `NaN` during blinks), `pupil_true_mm` (`mm`), and `pupil_blink_mask` (`boolean`). Default settings reflect the 0.45% expiration-peaking breath wave replicated across Synchrony (0.49%) and BBBD (0.42%) and the 4.06 mm 29-person baseline, with `pupil_sigh_frac=0.0` because Synchrony's sigh pulse did not replicate in BBBD. Conditioning pupil diameter on breathing and heart rate did not improve held-out TEPR SNR; see [Pupil Sensor](https://brain-body-cognition.github.io/phrenic/docs/pupil/) for full calibration details and limits.

### Cardiopulmonary, motion, autonomic, and electrophysiology sensors

`phrenic` ships 6 additional opt-in sensors in `SENSOR_REGISTRY` (19 registered built-in sensors in total; `Hardware.sensors=None` still renders the 13 default sensors): HARP-calibrated arterial blood pressure (`"bp"`), pulse oximetry (`"spo2"`), and head-mounted IMU (`"imu"`), alongside literature-parameterised electrodermal activity (`"eda"`) and respiratory surface EMG (`"resp_emg"`), plus phenomenological single-channel scalp EEG, EOG, and limbic iEEG (`"eeg"`).

```python
import numpy as np
from phrenic import Hardware, Physiology, Protocol, bp_from_state, simulate, simulate_respiration

# Typed pipeline selecting the opt-in cardiopulmonary, autonomic, and EEG sensors
sim = simulate(
    Physiology.from_preset("quiet_rest", rate_bpm=14.0),
    Protocol(duration_s=120.0, sigh_times_s=(30.0,), hold_intervals_s=((70.0, 15.0),)),
    Hardware(
        sensors=("bp", "spo2", "imu", "eda", "resp_emg", "eeg"),
        motion_intervals_s=((50.0, 4.0),),
        eeg_nasal_pac_depth=0.0,   # strict null default on scalp EEG
        ieeg_nasal_pac_depth=0.35, # nasal-gated limbic theta/gamma modulation
    ),
    seed=1,
)

# Convenience flags on simulate_respiration(), or direct re-rendering from state
apnoea = simulate_respiration(duration_s=120.0, preset="obstructive_apnoea", spo2=True, resp_emg=True, seed=1)
normotensive_bp = bp_from_state(sim["state"], Hardware(bp_sbp_mmhg=120.0, bp_dbp_mmhg=75.0), np.random.default_rng(2))
```

From the command line, pass `--bp`, `--spo2`, `--imu`, `--eda`, `--resp-emg`, or `--eeg` to `phrenic simulate` to write `<sensor>.csv` and record channel units in `metadata.json`. Default arterial pressure targets reflect perioperative VitalDB arterial lines rather than an awake resting standard, IMU gains are calibrated for head placement only (chest IMU remains uncalibrated), `eda` and `resp_emg` are literature-parameterised, and `eeg` / `ieeg` is explicitly phenomenological rather than a multi-channel dipole or neural-mass model. See [Cardiopulmonary, Autonomic & EEG Sensors](https://brain-body-cognition.github.io/phrenic/docs/sensors/) for all parameters, CSV outputs, and HARP calibration targets.

---

## Predict missing sensors and infer hidden physiology

Most studies record only one or two breathing channels, such as a belt inside an MRI scanner, chest ECG during MEG, or a nasal cannula overnight. `phrenic` helps connect those incompatible recordings in two ways.

First, `replay_sensor_array()` anchors the breathing clock to one real trace and draws plausible 5th to 95th percentile bands for the sensors you never recorded, optionally incorporating age, sex, height, and BMI priors. Second, `simulate_batch()` and `SimulationPosterior` let you run simulation-based inference directly in NumPy and SciPy: you simulate hundreds of people from a broad age-free prior (`BlindPrior`), match a real recording to the closest simulated waveforms, and read off posterior estimates and intervals. When you want to check where a person sits for their age, `NormativePrior` compares those waveform estimates against lifespan reference curves without leaking age into the inference step.

```sh
# Predict unobserved sensors from a recorded airflow or belt file
phrenic replay demo/flow.csv --source airflow --fs 100 --age 35 --sex female --out demo-replay
```

```python
from phrenic import BlindPrior, clinical_deviant, replay_sensor_array, simulate_respiration

# Predict missing sensors from a belt recording
sim = simulate_respiration(duration_s=90, preset="quiet_rest", sigh_times_s=(25,))
env = replay_sensor_array(sim["ac_belt"], fs=sim["fs"], source="belt", age=42, sex="female")

# Sample a broad prior or start from a named clinical profile and vary severity
draws = BlindPrior().sample_batch(64, seed=0)
mild_copd = clinical_deviant("copd", rate_bpm=18.0)
```

See [Custom Sensors & Inference](https://brain-body-cognition.github.io/phrenic/docs/sbi-and-extensibility/) for adding new sensors, re-rendering the same breathing trace under a different MRI TR or ECG sampling rate, and running a full inference workflow.

---

## Where `phrenic` fits

Existing breathing simulators belong to separate worlds. Whole-body clinical engines focus on ICU ventilators and full cardiovascular haemodynamics, usually inside heavy C++ codebases. Psychophysiology signal generators are fast in Python, but they rely on simple periodic waves without lung mechanics, gas exchange, or scanner artefacts. Interactive 3D anatomy apps are useful in a classroom, yet they are closed products with no scriptable API.

`phrenic` sits in the space between them for human breathing research, neuroimaging, wearable measurement, and teaching. It leaves mechanical ICU ventilation and full clinical haemodynamics to dedicated clinical engines.

| Capability | `phrenic` | Clinical and ICU engines (e.g. Pulse, BioGears, SIMSPIRE) | Signal generators (e.g. NeuroKit2) | Anatomy and ventilator apps |
| :--- | :--- | :--- | :--- | :--- |
| Spontaneous lung, chest-wall, and CO₂ physics | Yes | Strong | No (periodic templates) | Varies |
| Coupled wearable, cardiopulmonary, autonomic, MRI/MEG/fNIRS, EEG, and pupil sensors with faults | Yes | Limited (clinical monitors) | Partial (no mechanics or imaging) | No |
| Fast Python batch runs, inverse inference, and sensor replay | Yes | Heavy (C++ or clinical focus) | Forward signals only | No |
| Free interactive browser companion | Yes | Rare | No | Paid or closed apps |
| ICU mechanical ventilation and full haemodynamics | Out of scope | Strong | No | Strong (ventilator apps) |

---

## Working with `neuroresp`

From a `phrenic simulate` run, use `flow.csv` with [`neuroresp airflow`](https://github.com/brain-body-cognition/neuroresp), the BIDS belt recordings with `neuroresp belt`, and `ecg.npz` with `neuroresp meg`. Explore the fMRI example in the [respiratory motion explainer](https://brain-body-cognition.github.io/neuroresp/explainers/respiratory-motion/).

Simulated fNIRS intensities and apparent haemoglobin arrays plug directly into `neuroresp.respiration_from_fnirs()` and `neuroresp.denoise_fnirs()`:

```python
import numpy as np
from neuroresp import denoise_fnirs, respiration_from_fnirs

intensity = np.column_stack([
    sim["fnirs_short_raw_760"],
    sim["fnirs_long_raw_760"],
    sim["fnirs_short_raw_850"],
    sim["fnirs_long_raw_850"],
])
resp, breaths, summary = respiration_from_fnirs(
    intensity,
    fs_hz=sim["hardware"].fnirs_fs_hz,
    wavelengths_nm=[760, 760, 850, 850],
    distances_mm=[8, 35, 8, 35],
)
cleaned = denoise_fnirs(
    sim["fnirs_long_hbo_um"][:, None],
    sim["fnirs_long_hbr_um"][:, None],
    resp,
    fs_hz=sim["hardware"].fnirs_fs_hz,
    short_hbo=sim["fnirs_short_hbo_um"][:, None],
    short_hbr=sim["fnirs_short_hbr_um"][:, None],
)
```

[HARP archive on Hugging Face](https://huggingface.co/datasets/brain-body-cognition/harp-public) · [Dataset adapters on GitHub](https://github.com/brain-body-cognition/harp)

## Documentation

The documentation site is at [brain-body-cognition.github.io/phrenic/docs](https://brain-body-cognition.github.io/phrenic/docs/).

- [Model & Calibration](https://brain-body-cognition.github.io/phrenic/docs/model/): how the lung, chest-wall, gas, and sensor models work, real quiet-rest comparisons, and calibration status.
- [Optical fNIRS Sensor](https://brain-body-cognition.github.io/phrenic/docs/fnirs/): two-layer scalp and cortex optical model, configurable `Hardware` parameters, CLI `--fnirs` outputs, empirical calibration ranges, and `neuroresp` integration.
- [Pupil Sensor](https://brain-body-cognition.github.io/phrenic/docs/pupil/): eye-tracker pupil diameter model, all 7 `Hardware` parameters, CLI `--pupil` outputs, empirical calibration, and honest task-pupillometry bounds.
- [Cardiopulmonary, Autonomic & EEG Sensors](https://brain-body-cognition.github.io/phrenic/docs/sensors/): opt-in `bp`, `spo2`, `imu`, `eda`, `resp_emg`, and phenomenological `eeg` / `ieeg` adapters, CLI flags, `Hardware` parameters, HARP calibration targets, and honest caveats.
- [Custom Sensors & Inference](https://brain-body-cognition.github.io/phrenic/docs/sbi-and-extensibility/): separating biology from hardware, registering custom sensors, priors and clinical profiles, and simulation-based inference.
- [Changelog](https://github.com/brain-body-cognition/phrenic/blob/main/CHANGELOG.md): release notes across versions.
- [Interactive breathing simulator](https://brain-body-cognition.github.io/phrenic/): browser companion running the same lung and sensor core.

## References

- Albanese, A., Cheng, L., Ursino, M., & Chbat, N. W. (2016). An integrated mathematical model of the human cardiopulmonary system: model development. *American Journal of Physiology-Heart and Circulatory Physiology*, 310(7), H899–H921. https://doi.org/10.1152/ajpheart.00230.2014
- Bates, J. H. T. (2009). *Lung Mechanics: An Inverse Modeling Approach*. Cambridge University Press. https://doi.org/10.1017/CBO9780511627156
- Birn, R. M., Smith, M. A., Jones, T. B., & Bandettini, P. A. (2008). The respiration response function: The temporal dynamics of fMRI signal fluctuations related to changes in respiration. *NeuroImage*, 40(2), 644–654. https://doi.org/10.1016/j.neuroimage.2007.11.059
- Charlton, P. H., Bonnici, T., Tarassenko, L., Clifton, D. A., Beale, R., & Watkinson, P. J. (2017). Extraction of respiratory signals from the electrocardiogram and photoplethysmogram: technical and physiological determinants. *Physiological Measurement*, 38(5), 669–690. https://doi.org/10.1088/1361-6579/aa670e
- Hoeks, B., & Levelt, W. J. M. (1993). Pupillary dilation as a measure of attention: a quantitative system analysis. *Behavior Research Methods, Instruments, & Computers*, 25(1), 16–26. https://doi.org/10.3758/BF03204445
- Konno, K., & Mead, J. (1967). Measurement of the separate volume changes of rib cage and abdomen during breathing. *Journal of Applied Physiology*, 22(3), 407–422. https://doi.org/10.1152/jappl.1967.22.3.407
- Otis, A. B., McKerrow, C. B., Bartlett, R. A., Mead, J., McIlroy, M. B., Selverstone, N. J., & Radford, E. P. (1956). Mechanical factors in distribution of pulmonary ventilation. *Journal of Applied Physiology*, 8(4), 427–443. https://doi.org/10.1152/jappl.1956.8.4.427
- Power, J. D., Lynch, C. J., Silver, B. M., Dubin, M. J., Martin, A., & Jones, R. M. (2019). Distinctions among real and apparent respiratory motions in human fMRI data. *NeuroImage*, 201, 116041. https://doi.org/10.1016/j.neuroimage.2019.116041
- Prahl, S. (1999). Tabulated molar extinction coefficient for hemoglobin in water. Oregon Medical Laser Center. https://omlc.org/spectra/hemoglobin/summary.html
- Raj, D., Anderson, A. W., & Gore, J. C. (2001). Respiratory effects in human functional magnetic resonance imaging due to bulk susceptibility changes. *Physics in Medicine and Biology*, 46(12), 3331–3340. https://doi.org/10.1088/0031-9155/46/12/318
- Schaefer, M., Mathôt, S., Lundqvist, M., Lundström, J. N., & Arshamian, A. (2025). The pupillary respiratory-phase response: pupil size is smallest around inhalation onset and largest during exhalation. *The Journal of Physiology*, 603(6), 1607–1625. https://doi.org/10.1113/JP287205

## Citation and licence

MIT Licence (see [LICENSE](https://github.com/brain-body-cognition/phrenic/blob/main/LICENSE)). Citation metadata is provided in [CITATION.cff](https://github.com/brain-body-cognition/phrenic/blob/main/CITATION.cff).
