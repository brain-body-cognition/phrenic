<p align="center">
  <picture><source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/brain-body-cognition/phrenic/main/docs/assets/logos/phrenic-lockup-dark.svg"><img src="https://raw.githubusercontent.com/brain-body-cognition/phrenic/main/docs/assets/logos/phrenic-lockup-light.svg" height="52" alt="phrenic"></picture>
</p>

<p align="center">
  <strong>Measure, quality-check, and model human breathing across physiological sensors.</strong>
</p>

<p align="center">
  <a href="https://brain-body-cognition.github.io/phrenic/">phrenic web</a> &nbsp;&nbsp;
  <a href="https://brain-body-cognition.github.io/phrenic/docs/">Documentation</a> &nbsp;&nbsp;
  <a href="https://pypi.org/project/phrenic/">PyPI</a> &nbsp;&nbsp;
  <a href="https://brain-body-cognition.github.io/papers/">Papers</a>
</p>

---

`phrenic` is a Python toolkit and browser simulator for human respiratory physiology. It handles two sides of the same problem: detecting reliable breath landmarks and faults in direct respiratory recordings, and simulating how the same underlying breaths appear across different sensors.

Everything runs in pure NumPy and SciPy with no external binaries.

![Interactive browser simulator across resting, narrowed-airway, stiff-lung, and sleep states](https://raw.githubusercontent.com/brain-body-cognition/phrenic/main/docs/figures/readme_simulator_live.gif)

## Install

```sh
python -m pip install phrenic
```

---

<p>
  <picture><source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/brain-body-cognition/phrenic/main/docs/assets/logos/phrenic-detect-lockup-dark.svg"><img src="https://raw.githubusercontent.com/brain-body-cognition/phrenic/main/docs/assets/logos/phrenic-detect-lockup-light.svg" height="34" alt="phrenic detect"></picture>
</p>

Detect breath landmarks, pauses, sighs, breath holds, and sensor faults across direct respiratory channels, including airflow, nasal pressure, capnography, chest and abdominal belts, thermistors, thoracic impedance, and MRI B0 traces. When simultaneous ECG or PPG is available, `phrenic` resolves unknown belt polarity and checks for hidden AC high-pass phase shifts, then writes a self-contained HTML quality report.

```sh
phrenic detect sub-01_task-rest_physio.tsv.gz --sensor ac_belt --ecg ecg.npz --out results --report
```

```python
from phrenic import detect_respiration, save_detection_report

res = detect_respiration({"belt": (belt, 50.0), "ecg": (ecg, 500.0)})
save_detection_report(res, "qc_report.html")
```

See the [Detection & Quality Control guide](https://brain-body-cognition.github.io/phrenic/docs/detection/) and [cohort validation benchmarks](https://brain-body-cognition.github.io/phrenic/docs/detection-performance/).

---

<p>
  <picture><source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/brain-body-cognition/phrenic/main/docs/assets/logos/phrenic-lockup-dark.svg"><img src="https://raw.githubusercontent.com/brain-body-cognition/phrenic/main/docs/assets/logos/phrenic-lockup-light.svg" height="34" alt="phrenic"></picture>
</p>

Simulate paired airway, belt, capnography, cardiac, neuroimaging, and pupil signals from one shared physiological model. You can plant sighs, breath holds, or hardware faults such as clipped belts and loose straps, estimate unobserved sensors from a single recording, or run fast simulation batches for Bayesian inference.

```python
from phrenic import Hardware, Physiology, Protocol, simulate

person = Physiology.from_preset("quiet_rest", rate_bpm=14.0)
protocol = Protocol(duration_s=90.0, fs=50.0, sigh_times_s=(25.0,))
hardware = Hardware(sensors=("airway", "ac_belt", "capnogram"), belt_clip_quantile=0.92)

sim = simulate(person, protocol, hardware, seed=1)
```

![Five coupled sensor views of the same simulated breaths](https://raw.githubusercontent.com/brain-body-cognition/phrenic/main/docs/figures/readme_simulator_coupled.png)

See the [Physiological Model](https://brain-body-cognition.github.io/phrenic/docs/model/), [Sensors & Evidence Tiers](https://brain-body-cognition.github.io/phrenic/docs/sensors/) (for per-sensor validation status and limits), and [Custom Sensors & Inference](https://brain-body-cognition.github.io/phrenic/docs/sbi-and-extensibility/).

---

<p>
  <picture><source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/brain-body-cognition/phrenic/main/docs/assets/logos/phrenic-web-lockup-dark.svg"><img src="https://raw.githubusercontent.com/brain-body-cognition/phrenic/main/docs/assets/logos/phrenic-web-lockup-light.svg" height="34" alt="phrenic web"></picture>
</p>

Explore and teach respiratory physiology directly in the browser with live 3D anatomy, coupled waveforms, hardware fault presets, and cross-sensor reconstruction.

[Open phrenic web](https://brain-body-cognition.github.io/phrenic/)

---

## Documentation & Ecosystem

Full guides, validation tables, and references live at [brain-body-cognition.github.io/phrenic/docs](https://brain-body-cognition.github.io/phrenic/docs/).

`phrenic` is developed by the [Brain, Body & Cognition Group](https://brain-body-cognition.github.io/) at the University of Hull alongside [`neuroresp`](https://github.com/brain-body-cognition/neuroresp) (indirect respiratory recovery and denoising from fMRI, MEG, fNIRS, and PPG) and [HARP](https://github.com/brain-body-cognition/harp) (a harmonised multi-cohort archive of human respiratory recordings).

## Citation & Licence

Released under the [MIT Licence](https://github.com/brain-body-cognition/phrenic/blob/main/LICENSE). Citation metadata is in [CITATION.cff](https://github.com/brain-body-cognition/phrenic/blob/main/CITATION.cff).
