# phrenic

`phrenic` is a Python toolkit and interactive browser simulator for measuring, quality-checking, and modelling human breathing across physiological sensors. It pairs sensor-aware direct breath detection and visual HTML QC (`phrenic detect`) with a shared mechanistic forward model driving airway, wearable, cardiopulmonary, autonomic, eye-tracking, and brain-imaging sensors (`phrenic simulate`, `phrenic replay`, and `phrenic web`).

Everything runs in pure NumPy and SciPy with no external binaries. Empirical validation varies by sensor channel; see [Sensors & Evidence Tiers](sensors.md) for per-sensor calibration status, defaults, and limits.

- **[Physiological Model](model.md):** How the lung, chest-wall, gas-exchange, and heartbeat core works, how quiet rest compares against real human spirometry, and core solver equations.
- **[Sensors & Evidence Tiers](sensors.md):** Reference for built-in and opt-in sensors, entry-point defaults, evidence tiers, hardware parameters, and calibration limits.
- **[Landmarks & Event Detection](detection.md):** Quick-start guide for `detect_respiration()`, event annotation, and AC-belt phase-lead checks, paired with the [Quality Control Guide](detection-qc.md) ([QC Technical Reference](detection-qc-reference.md)), [How Accurate Is It?](detection-performance.md), and [Technical Validation](detection-validation.md).
- **[Optical fNIRS](fnirs.md):** Deep-dive on the two-layer scalp and cortical optical model, wavelength and optode geometry, cross-cohort ranges, and `neuroresp` integration.
- **[Pupil Diameter](pupil.md):** Deep-dive on the eye-tracker pupil model, empirical breath-harmonic calibration, shared pupil/EOG blink handling, and task-pupillometry bounds.
- **[Custom Sensors & Inference](sbi-and-extensibility.md):** How to separate biology from recording hardware, plug in a new sensor, sample age-free or demographic priors, and infer hidden parameters from waveforms.
- **[Tutorial: Lung mechanics and sensors](tutorials/lung-mechanics-and-sensors.md):** Worked Python notebook comparing analytic and mechanical breaths, bronchoconstriction loops, and real-airflow replay.
- **[phrenic web](https://brain-body-cognition.github.io/phrenic/):** Live 3D anatomy, hardware monitor views, and coupled waveforms in the browser.
- **[HARP archive](https://huggingface.co/datasets/brain-body-cognition/harp-public)** provides harmonised human respiratory recordings (dataset adapters on [GitHub](https://github.com/brain-body-cognition/harp)).
- **[Sister package: `neuroresp`](https://github.com/brain-body-cognition/neuroresp):** Recover breathing from neuroimaging and companion recordings (fMRI, MEG, fNIRS, ECG, PPG, capnography) and remove respiratory artefacts from brain scans.

