<p align="center">
  <picture><source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/brain-body-cognition/phrenic/main/docs/assets/logos/phrenic-lockup-dark.svg"><img src="https://raw.githubusercontent.com/brain-body-cognition/phrenic/main/docs/assets/logos/phrenic-lockup-light.svg" height="52" alt="phrenic"></picture>
</p>

<p align="center">
  <a href="https://brain-body-cognition.github.io/phrenic/docs/detection/"><picture><source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/brain-body-cognition/phrenic/main/docs/assets/logos/phrenic-detect-lockup-dark.svg"><img src="https://raw.githubusercontent.com/brain-body-cognition/phrenic/main/docs/assets/logos/phrenic-detect-lockup-light.svg" height="32" alt="phrenic detect"></picture></a> &nbsp; <a href="https://brain-body-cognition.github.io/phrenic/"><picture><source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/brain-body-cognition/phrenic/main/docs/assets/logos/phrenic-web-lockup-dark.svg"><img src="https://raw.githubusercontent.com/brain-body-cognition/phrenic/main/docs/assets/logos/phrenic-web-lockup-light.svg" height="32" alt="phrenic web"></picture></a>
</p>

<p align="center">
  <strong>Mechanistic modelling of human breathing across physiological sensors.</strong>
</p>

<p align="center">
  <a href="https://github.com/brain-body-cognition/phrenic/blob/main/LICENSE"><img src="https://img.shields.io/badge/License-MIT-0d9488.svg" alt="License: MIT"></a>
</p>

<p align="center">
  <a href="https://brain-body-cognition.github.io/phrenic/">phrenic web</a> &nbsp;
  <a href="https://brain-body-cognition.github.io/phrenic/docs/">Documentation</a> &nbsp;
  <a href="https://brain-body-cognition.github.io/phrenic/docs/model/">Physiological Model</a> &nbsp;
  <a href="https://brain-body-cognition.github.io/phrenic/docs/sensors/">Sensors &amp; Evidence Tiers</a> &nbsp;
  <a href="https://brain-body-cognition.github.io/phrenic/docs/detection/">Landmarks &amp; Event Detection</a> &nbsp;
  <a href="https://brain-body-cognition.github.io/phrenic/docs/fnirs/">Optical fNIRS</a> &nbsp;
  <a href="https://brain-body-cognition.github.io/phrenic/docs/pupil/">Pupil Diameter</a> &nbsp;
  <a href="https://brain-body-cognition.github.io/phrenic/docs/sbi-and-extensibility/">Custom Sensors &amp; Inference</a> &nbsp;
  <a href="https://github.com/brain-body-cognition/phrenic/blob/main/CHANGELOG.md">Changelog</a> &nbsp;
  <a href="https://huggingface.co/datasets/brain-body-cognition/harp-public">HARP Archive</a> &nbsp;
  <a href="https://github.com/brain-body-cognition/neuroresp">neuroresp (Sister Package)</a>
</p>

---

> [!NOTE]
> [HARP](https://github.com/brain-body-cognition/harp) brings human respiratory recordings into a common format. [neuroresp](https://github.com/brain-body-cognition/neuroresp) recovers breathing from recordings and removes respiratory artefacts from fMRI and fNIRS. `phrenic` models how breathing generates sensor signals.

`phrenic` is a Python package and browser simulator for modelling human breathing from the lungs and chest wall out to the signals captured by lab, wearable, and brain-imaging sensors.

**Development status:** `phrenic` is under active development and empirical validation varies by sensor. Ten core and cardiopulmonary adapters have direct spectral and breath-interval benchmarks across multi-cohort human datasets (including held-out participants and unseen recording sites), four additional adapters match cohort summary statistics, and the remaining adapters are mechanistic or illustrative models. Every sensor records its evidence tier, calibration setting, and main limits in `SENSOR_SPECS`, `sim["sensor_metadata"]`, and CLI `metadata.json`. Check [Sensors & Evidence Tiers](https://brain-body-cognition.github.io/phrenic/docs/sensors/) before relying on a particular channel for quantitative work.

- **Simulate many sensors from one breathing body:** Generate paired airway, chest-wall, cardiac, neuroimaging, eye-tracking, autonomic, and electrophysiology signals on shared clocks, including real hardware faults such as clipped belts, loose straps, ectopic heartbeats, slow MRI sampling, short/long optical phase shifts, QRS bleed, and synchronised eye blinks.
- **Extract breath landmarks, detect events, and generate visual QC reports:** Pass any mix of recorded channels to `detect_respiration()` (or run `phrenic detect --report`) to fuse dual belts, resolve unknown belt polarity and flag AC-belt phase lead from cardiac RSA, annotate sighs, bursts, holds, and faults, and write a self-contained HTML QC report plus HARP event tables.
- **Predict missing sensors and infer hidden physiology:** Feed in one recorded sensor (a belt, airflow trace, capnogram, or ECG) to estimate what unrecorded sensors would look like with uncertainty bands, or run fast simulation batches to estimate underlying breathing parameters from imperfect waveforms.
- **Explore and teach respiratory physics interactively:** Adjust breathing rate, airway resistance, lung stiffness, and posture live in the free browser simulator with 3D anatomy, cutaway views, and coupled waveforms.

Everything runs in pure NumPy and SciPy with no external binaries. A two-minute recording across default sensors takes roughly 200 ms, so generating hundreds of simulated people for validation or inference is practical on a laptop.

![Interactive browser simulator across resting, narrowed-airway, stiff-lung, and sleep states](https://raw.githubusercontent.com/brain-body-cognition/phrenic/main/docs/figures/readme_simulator_live.gif)

*Live browser companion to `phrenic` across resting, narrowed-airway, stiff-lung, and sleep conditions.*

## Workflows at a glance

| Goal | Entry point | What it does |
| :--- | :--- | :--- |
| **Explore or teach live in a browser** | [Interactive simulator](https://brain-body-cognition.github.io/phrenic/) | Vary breathing rate, airway resistance, lung stiffness, and posture with live 3D anatomy and waveforms |
| **Generate coupled synthetic recordings** | `simulate()` / `phrenic simulate` | Produce paired sensor traces with known breath truth, optional hardware faults, and per-sensor evidence metadata |
| **Detect breath landmarks, events, and QC** | `detect_respiration()` / `save_detection_report()` / `phrenic detect --report` | Fuse dual belts, resolve unknown belt polarity and flag AC-belt phase lead from ECG/PPG RSA, annotate sighs, bursts, holds, and faults, write a visual HTML QC report, and optionally score ambiguous AC-belt segments with forward models |
| **Estimate unrecorded sensors from one trace** | `replay_sensor_array()` / `phrenic replay` | Anchor the breathing clock to a real belt, airflow, capnogram, or ECG trace and draw 5th to 95th percentile bands for missing sensors |
| **Add perturbations, clinical profiles, or custom sensors** | `Protocol`, `Hardware.sample_stochastic()`, `clinical_deviant()`, `register_sensor()` | Insert sighs, breath holds, inhaled CO₂ blocks, task cues, opt-in baroreflex/vasoconstriction coupling, stochastic hardware nuisances, or custom sensor adapters |
| **Infer latent breathing traits from waveforms** | `simulate_batch()` + `SimulationPosterior` / `to_arviz()` | Build simulation banks, check calibration on held-out runs, infer breathing parameters across missing channels, and export draws to ArviZ |

## Install

See the [package metadata](https://pypi.org/project/phrenic/) for supported Python versions. Core dependencies are `numpy`, `scipy`, `pandas`, and `matplotlib`.

```sh
python -m pip install phrenic
```

---

## Simulate coupled sensors from one breathing body

Different breathing sensors rarely agree on the same person. A spirometer measures air moving at the mouth, while a scanner belt drifts or clips on a deep sigh, a capnogram lags behind airflow by a couple of seconds, and slow fMRI scans alias fast breaths. Because `phrenic` drives every sensor from the same underlying lungs, chest wall, blood gas, and heartbeat clock, you can tell which waveform features come from the body and which come from the hardware.

```sh
# List built-in resting, airway-narrowing, stiff-lung, ageing, and sleep presets
phrenic presets

# Simulate coupled signals with a sigh, a 6 s peak hold, belt clipping, and a loose strap
phrenic simulate --out demo --preset quiet_rest --duration-s 90 \
  --sigh-times 18 --hold 42:6 --hold-phase peak \
  --belt-clip-quantile 0.92 --loose 68:5
```

![Five coupled sensor views of the same simulated breaths](https://raw.githubusercontent.com/brain-body-cognition/phrenic/main/docs/figures/readme_simulator_coupled.png)

*Five views of the same simulated breaths: airway flow, DC chest and abdomen belts compared with an AC scanner belt (clipping on the sigh, decaying during the hold, and freezing during a loose strap), nasal pressure, fast versus slow MRI sampling, and chest ECG.*

In Python, `simulate()` separates the person's biology (`Physiology`), the experimental schedule (`Protocol`), and the recording setup (`Hardware`), and returns per-sensor provenance alongside the waveforms:

```python
from phrenic import Hardware, Physiology, Protocol, simulate

person = Physiology.from_preset("quiet_rest", rate_bpm=14.0, chemo_gain=0.04)
protocol = Protocol(duration_s=90.0, fs=50.0, sigh_times_s=(25.0,))
hardware = Hardware(
    sensors=("airway", "ac_belt", "capnogram", "fnirs", "pupil"),
    belt_clip_quantile=0.92,
)

sim = simulate(person, protocol, hardware, seed=1)
print(sim["sensor_metadata"]["ac_belt"]["evidence_tier"])  # "waveform_checked"
```

### Sensors and evidence tiers

`SENSOR_REGISTRY` groups built-in sensor adapters by empirical evidence tier. Leaving `Hardware(sensors=None)` in `simulate()` renders the default respiratory, cardiac, neuroimaging, and eye-tracking channels, while `bp`, `spo2`, `imu`, `eda`, `resp_emg`, and `eeg` are opt-in. `simulate_respiration()` and `phrenic simulate` start from a compact core set and enable optional channels via flags (`--fnirs`, `--pupil`, `--bp`, `--spo2`, `--imu`, `--eda`, `--resp-emg`, `--eeg`).

| Evidence tier | Sensors | Current empirical basis |
| :--- | :--- | :--- |
| `waveform_checked` | `airway`, `rip`, `ac_belt`, `capnogram`, `impedance`, `ecg`, `ppg`, `mri_b0`, `bp`, `spo2` | Direct spectral and breath-interval or pulse-rate checks across multi-cohort human datasets covering rest, tasks, sleep, and ICU/surgical recordings, including held-out participants and unseen sites |
| `summary_calibrated` | `fnirs`, `pupil`, `imu`, `eeg` (scalp) | Selected summary statistics matched to optical, eye-tracking, head-motion, and awake-EEG datasets; whole-waveform spectra and noise floors remain open |
| `literature_mechanistic` | `thermistor`, `meg`, `eda`, `resp_emg` | Standard biophysical or textbook sensor equations (thermal lag, head-coil tilt, skin conductance responses, surface EMG carrier), with initial spectral checks on thermistor and EDA |
| `illustrative` | `bold`, `ieeg` (within `eeg`) | Idealised demonstration traces for controlled pipeline tests (global BOLD respiration response and single-channel limbic theta/gamma with `0.0` default respiratory coupling) |

See [Sensors & Evidence Tiers](https://brain-body-cognition.github.io/phrenic/docs/sensors/) for the full sensor table, CLI flags, `Hardware` parameters, and calibration limits, and [Optical fNIRS](https://brain-body-cognition.github.io/phrenic/docs/fnirs/) or [Pupil Diameter](https://brain-body-cognition.github.io/phrenic/docs/pupil/) for dedicated optical and eye-tracking guides.

---

## Detect breath landmarks and respiratory events

Run `phrenic detect` on real or simulated CSV, TSV, BIDS `_physio.tsv(.gz)`, or NPZ recordings to extract per-breath landmarks, resolve unknown belt polarity and check for AC-belt phase lead from simultaneous ECG or PPG, annotate sighs, tapering bursts, breath-holds, and faults, and export HARP-compatible event tables alongside an optional visual HTML QC report:

```sh
phrenic detect demo/sub-sim_task-rest_desc-acbelt_physio.tsv.gz \
  --sensor ac_belt --ecg demo/ecg.npz --out demo-detect --report
```

In Python, pass any mix of recorded channels on independent clocks to `detect_respiration()`, inspect any time slice with `res.inspect_window(start_s, end_s)`, plot aligned spectral diagnostics with `res.plot_spectral()`, and render a standalone HTML QC report with `save_detection_report(res, "qc.html")`. `phrenic` fuses dual belts, computes a continuous time–frequency Signal Quality Index (SQI) and cross-channel coherence, flags decoupled belts, extreme motion spikes, wrong units, or hidden AC-belt phase lead against cardiac RSA, checks resting rates against lifespan norms, and supports opt-in forward-model checks (`--tier2`) on ambiguous AC-belt holds, clipped sighs, and bursts. See [Landmarks & Event Detection](https://brain-body-cognition.github.io/phrenic/docs/detection/), [Quality Control Guide](https://brain-body-cognition.github.io/phrenic/docs/detection-qc/), [QC Technical Reference](https://brain-body-cognition.github.io/phrenic/docs/detection-qc-reference/), [How Accurate Is It?](https://brain-body-cognition.github.io/phrenic/docs/detection-performance/), and [Technical Validation](https://brain-body-cognition.github.io/phrenic/docs/detection-validation/).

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

From a `phrenic simulate` run, use `flow.csv` with [`neuroresp airflow`](https://github.com/brain-body-cognition/neuroresp), the BIDS belt recordings with `neuroresp belt`, `ecg.npz` with `neuroresp meg`, and `fnirs.csv` or raw optical arrays with `neuroresp.respiration_from_fnirs()` and `neuroresp.denoise_fnirs()` (see the worked optical example in [Optical fNIRS](https://brain-body-cognition.github.io/phrenic/docs/fnirs/) and the fMRI example in the [respiratory motion explainer](https://brain-body-cognition.github.io/neuroresp/explainers/respiratory-motion/)).

[HARP archive on Hugging Face](https://huggingface.co/datasets/brain-body-cognition/harp-public), [Dataset adapters on GitHub](https://github.com/brain-body-cognition/harp)

## Documentation

The documentation site is at [brain-body-cognition.github.io/phrenic/docs](https://brain-body-cognition.github.io/phrenic/docs/).

- [Physiological Model](https://brain-body-cognition.github.io/phrenic/docs/model/): lung mechanics, chest wall, two-pool CO₂ gas exchange, quiet-rest spirometry comparison, and solver equations.
- [Sensors & Evidence Tiers](https://brain-body-cognition.github.io/phrenic/docs/sensors/): full sensor reference, entry-point defaults, evidence tiers, `Hardware` parameters, CLI flags, and calibration limits.
- [Landmarks & Event Detection](https://brain-body-cognition.github.io/phrenic/docs/detection/): quick start for `detect_respiration()`, `phrenic detect --report`, and event annotation ([Quality Control Guide](https://brain-body-cognition.github.io/phrenic/docs/detection-qc/), [QC Technical Reference](https://brain-body-cognition.github.io/phrenic/docs/detection-qc-reference/), [How Accurate Is It?](https://brain-body-cognition.github.io/phrenic/docs/detection-performance/), [Technical Validation](https://brain-body-cognition.github.io/phrenic/docs/detection-validation/)).
- [Optical fNIRS](https://brain-body-cognition.github.io/phrenic/docs/fnirs/): two-layer scalp and cortex optical model, empirical calibration ranges, and `neuroresp` integration.
- [Pupil Diameter](https://brain-body-cognition.github.io/phrenic/docs/pupil/): eye-tracker pupil model, empirical breath-harmonic calibration, shared blink timing, and task-pupillometry bounds.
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
