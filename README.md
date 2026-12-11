<p align="center">
  <picture><source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/brain-body-cognition/phrenic/main/docs/assets/logos/phrenic-lockup-dark.svg"><img src="https://raw.githubusercontent.com/brain-body-cognition/phrenic/main/docs/assets/logos/phrenic-lockup-light.svg" height="52" alt="phrenic"></picture>
</p>

<p align="center">
  <strong>Measure, quality-check, and model human breathing across physiological sensors.</strong>
</p>

<p align="center">
  <a href="https://github.com/brain-body-cognition/phrenic/blob/main/LICENSE"><img src="https://img.shields.io/badge/License-Noncommercial-0d9488.svg" alt="License: PolyForm Noncommercial"></a>
</p>

<p align="center">
  <a href="https://brain-body-cognition.github.io/phrenic/">phrenic Lab</a> &nbsp;&nbsp;
  <a href="https://brain-body-cognition.github.io/phrenic/docs/">Documentation</a> &nbsp;&nbsp;
  <a href="https://brain-body-cognition.github.io/phrenic/docs/detection/">Detection &amp; QC</a> &nbsp;&nbsp;
  <a href="https://brain-body-cognition.github.io/phrenic/docs/sensors/">Sensors &amp; Tiers</a> &nbsp;&nbsp;
  <a href="https://pypi.org/project/phrenic/">PyPI</a>
</p>

---

`phrenic` is a Python toolkit and interactive browser simulator for human respiratory physiology:

- **Detect breath landmarks, events, and faults (`phrenic detect`):** Extract breath timing, pauses, sighs, and breath holds across airflow, nasal pressure, capnography, chest and abdominal belts, thermistors, thoracic impedance, and MRI B0 traces, with companion ECG/PPG polarity and AC phase-lead checks plus standalone HTML visual QC reports.
- **Simulate coupled sensors from one breathing body (`phrenic simulate`):** Generate paired airway, belt, capnography, cardiac, neuroimaging, and pupil signals on shared clocks, including realistic hardware faults such as clipped belts, loose straps, slow MRI sampling, and eye blinks.
- **Predict missing sensors and infer hidden physiology (`phrenic replay`, SBI):** Anchor one recorded sensor to estimate unobserved channels with uncertainty bands, or run fast simulation batches for Bayesian parameter inference.
- **Explore respiratory physics live (`phrenic Lab`):** Vary breathing rate, airway resistance, lung stiffness, and posture interactively in the browser with 3D anatomy and coupled waveforms.

Everything runs in pure NumPy and SciPy with no external binaries.

![Interactive browser simulator across resting, narrowed-airway, stiff-lung, and sleep states](https://raw.githubusercontent.com/brain-body-cognition/phrenic/main/docs/figures/readme_simulator_live.gif)

*Figure 1. `phrenic Lab` across resting, narrowed-airway, stiff-lung, and sleep states.*

## Tools at a glance

| Goal | Command / API | What it does |
| :--- | :--- | :--- |
| **Detect landmarks, events & QC** | [`phrenic detect`](https://brain-body-cognition.github.io/phrenic/docs/detection/) / `detect_respiration()` | Fuses dual belts, checks polarity and AC phase lead against ECG/PPG, flags faults, and writes HTML QC reports |
| **Simulate coupled sensors** | [`phrenic simulate`](https://brain-body-cognition.github.io/phrenic/docs/model/) / `simulate()` | Produces paired sensor traces with known breath truth and optional hardware faults |
| **Estimate unobserved sensors** | [`phrenic replay`](https://brain-body-cognition.github.io/phrenic/docs/sbi-and-extensibility/) / `replay_sensor_array()` | Anchors the breathing clock to one recorded sensor and projects missing channels with uncertainty bands |
| **Infer latent physiology** | [`simulate_batch()`](https://brain-body-cognition.github.io/phrenic/docs/sbi-and-extensibility/) + `SimulationPosterior` | Runs simulation-based Bayesian inference in NumPy and SciPy with age-free priors |
| **Explore or teach in browser** | [`phrenic Lab`](https://brain-body-cognition.github.io/phrenic/) | Live 3D anatomy, coupled waveforms, hardware fault presets, and cross-sensor reconstruction |

## Install

```sh
python -m pip install phrenic
```

---

<p>
  <picture><source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/brain-body-cognition/phrenic/main/docs/assets/logos/phrenic-detect-lockup-dark.svg"><img src="https://raw.githubusercontent.com/brain-body-cognition/phrenic/main/docs/assets/logos/phrenic-detect-lockup-light.svg" height="34" alt="phrenic detect"></picture>
</p>

Standard peak finders treat square-wave capnograms, zero-crossing airflow, flat-topped breath holds, and cardiogenic-rippled belts with one generic filter. `phrenic detect` separates cycle confirmation from physical corner backtracking, fuses dual chest and abdominal straps, checks unknown belt polarity and hidden AC high-pass phase advance against companion ECG or PPG, and computes a continuous time-frequency Signal Quality Index (SQI).

```sh
phrenic detect sub-01_task-rest_physio.tsv.gz --sensor ac_belt --ecg ecg.npz --out results --report
```

```python
from phrenic import detect_respiration, save_detection_report

res = detect_respiration({"belt": (belt, 50.0), "ecg": (ecg, 500.0)})
save_detection_report(res, "qc_report.html")
```

![Standalone HTML visual QC report with overview and zoomed landmark windows](https://raw.githubusercontent.com/brain-body-cognition/phrenic/main/docs/figures/detection_qc_preview.png)

*Figure 2. Standalone HTML visual QC report on a fused dual-belt recording with a sigh and a 10 s hold, showing detected breath onsets, peaks, and nominal 90% timing intervals.*

For multi-participant studies, `save_cohort_qc_report()` builds worst-first 5x5 contact sheets so dead straps, rail clipping, and cardiac-locked runs surface immediately. See [Detection & QC](https://brain-body-cognition.github.io/phrenic/docs/detection/) and [cohort benchmarks](https://brain-body-cognition.github.io/phrenic/docs/detection-performance/).

---

<p>
  <picture><source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/brain-body-cognition/phrenic/main/docs/assets/logos/phrenic-lockup-dark.svg"><img src="https://raw.githubusercontent.com/brain-body-cognition/phrenic/main/docs/assets/logos/phrenic-lockup-light.svg" height="34" alt="phrenic"></picture>
</p>

Different breathing sensors rarely agree on the same person. A spirometer measures airflow at the mouth, while a scanner belt clips on a deep sigh, a capnogram lags behind airflow by a couple of seconds, and slow fMRI scans alias fast breaths. Driving every sensor from one shared physiological model lets you tell which waveform features come from the body and which come from the hardware.

```sh
phrenic simulate --out demo --preset quiet_rest --duration-s 90 \
  --sigh-times 18 --hold 42:6 --hold-phase peak \
  --belt-clip-quantile 0.92 --loose 68:5
```

```python
from phrenic import Hardware, Physiology, Protocol, simulate

person = Physiology.from_preset("quiet_rest", rate_bpm=14.0)
protocol = Protocol(duration_s=90.0, fs=50.0, sigh_times_s=(25.0,))
hardware = Hardware(sensors=("airway", "ac_belt", "capnogram"), belt_clip_quantile=0.92)

sim = simulate(person, protocol, hardware, seed=1)
```

![Five coupled sensor views of the same simulated breaths](https://raw.githubusercontent.com/brain-body-cognition/phrenic/main/docs/figures/readme_simulator_coupled.png)

*Figure 3. Five views of the same simulated breaths: airway flow, DC chest and abdomen belts compared with a clipped and drifting AC scanner belt, nasal pressure, fast versus slow MRI sampling, and chest ECG.*

Empirical validation varies by sensor channel; check [Sensors & Evidence Tiers](https://brain-body-cognition.github.io/phrenic/docs/sensors/) for per-sensor calibration status, defaults, and limits.

---

## Predict missing sensors and infer hidden physiology

Most studies record only one breathing channel, such as a scanner belt, nasal cannula, or ECG. `replay_sensor_array()` anchors the breathing clock to one real recording and draws plausible 5th to 95th percentile bands for unobserved sensors, optionally incorporating age, sex, height, and BMI priors. For inverse modelling, `simulate_batch()` and `SimulationPosterior` estimate latent breathing parameters directly from imperfect waveforms using age-free priors (`BlindPrior`).

```sh
phrenic replay demo/flow.csv --source airflow --fs 100 --age 35 --sex female --out demo-replay
```

See [Custom Sensors & Inference](https://brain-body-cognition.github.io/phrenic/docs/sbi-and-extensibility/) for full inference workflows and custom sensor registration.

---

<p>
  <picture><source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/brain-body-cognition/phrenic/main/docs/assets/logos/phrenic-web-lockup-dark.svg"><img src="https://raw.githubusercontent.com/brain-body-cognition/phrenic/main/docs/assets/logos/phrenic-web-lockup-light.svg" height="34" alt="phrenic Lab"></picture>
</p>

Explore and teach respiratory physiology directly in the browser with live 3D anatomy, coupled sensor monitors, hardware fault presets, and cross-sensor reconstruction.
It works offline and can be installed as a standalone web app (PWA) on desktop, Android, or iOS.

[Open phrenic Lab](https://brain-body-cognition.github.io/phrenic/) &nbsp;&nbsp; [Bedside monitor](https://brain-body-cognition.github.io/phrenic/#mode=explore&story=bedside&state=quiet&disp=monitors)

**Install on a phone or tablet:** open the simulator online once and use Chrome’s **Install app** or **Add to Home screen** menu on Android, or Safari’s Share → Add to Home Screen on iPhone or iPad. Wait for “Offline simulator ready” in the footer before disconnecting. The simulator, 3D anatomy and paper companions then work offline; the external documentation and links require internet. For teaching, try the [Bedside monitor](https://brain-body-cognition.github.io/phrenic/#mode=explore&story=bedside&state=quiet&disp=monitors) shortcut. All readings are simulated, not patient monitoring.

![phrenic Lab view with aligned hardware monitors, 3D anatomy, and pressure-volume loops](https://raw.githubusercontent.com/brain-body-cognition/phrenic/main/docs/figures/readme_phrenic_web_lab_monitors.png)

*Lab view in Monitors mode: time-aligned spirometer, dual RIP, MRI PMU belt, capnograph, and ECG beside 3D anatomy and respiratory loops.*

![phrenic Lab Bedside and Anaesthesia view with translucent 2D subject and multiparameter monitor](https://raw.githubusercontent.com/brain-body-cognition/phrenic/main/docs/figures/readme_phrenic_web_bedside_monitors.png)

*Explore view in Bedside / Anaesthesia mode: supine sensor placement beside a live multiparameter monitor.*

---

## Documentation & Ecosystem

Full documentation, physiological model equations, sensor validation tables, and references live at [brain-body-cognition.github.io/phrenic/docs](https://brain-body-cognition.github.io/phrenic/docs/).

- **Indirect neuroimaging recovery & denoising:** Use [`neuroresp`](https://github.com/brain-body-cognition/neuroresp) to recover breathing from fMRI, MEG, fNIRS, and PPG and remove respiratory artefacts from brain scans.
- **Harmonised datasets:** Multi-cohort respiratory physiology archives live in [HARP](https://github.com/brain-body-cognition/harp) ([public dataset on Hugging Face](https://huggingface.co/datasets/brain-body-cognition/harp-public)).
- **Research programme & papers:** [Brain, Body & Cognition](https://brain-body-cognition.github.io/) and [Outputs](https://brain-body-cognition.github.io/outputs/).

## Citation & Licence

The current phrenic software and interactive Lab are available under the [PolyForm Noncommercial License 1.0.0](LICENSE). Non-commercial research, teaching and personal use are permitted; commercial use requires separate permission. The [v0.6.0 release](https://github.com/brain-body-cognition/phrenic/tree/v0.6.0) and earlier versions remain available under their original MIT licence. Third-party datasets, anatomy and dependencies retain their respective licences. The Lab’s explanatory text remains CC BY 4.0. Citation metadata is in [CITATION.cff](CITATION.cff).
