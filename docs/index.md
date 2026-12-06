# phrenic

`phrenic` simulates human breathing from the mechanics of the lungs, chest wall, and blood gas exchange out to the signals recorded by airway, wearable, cardiopulmonary, autonomic, eye-tracking, electrophysiology, and brain-imaging sensors. Every sensor is driven by the same underlying breaths and heartbeats, so you can separate physiological changes from hardware distortion such as belt clipping, slow MRI sampling, optical path-length mixing, blink dropouts, ECG bleed, or tubing delay.

**Development status:** `phrenic` is under active development. Empirical validation varies by sensor, ranging from direct quiet-rest waveform comparisons for airflow, dual RIP, and capnography upstrokes to summary-calibrated, mechanistic, and illustrative outputs. Every registered sensor carries an explicit evidence tier and calibration setting in `SENSOR_SPECS`, `sim["sensor_metadata"]`, and CLI `metadata.json`. Check [Sensors & Evidence Tiers](sensors.md) before relying on a particular channel for quantitative work.

Everything runs in pure NumPy and SciPy with no external binaries. You can explore respiratory physics interactively in a browser, generate synthetic ground truth to test analysis pipelines, predict unrecorded sensors from one trace, or run fast simulation batches for inverse modelling.

- **[Physiological Model](model.md):** How the lung, chest-wall, gas-exchange, and heartbeat core works, how quiet rest compares against real human spirometry, and core solver equations.
- **[Sensors & Evidence Tiers](sensors.md):** Master reference for all 19 registered sensors, entry-point defaults (`simulate()` vs `simulate_respiration()` vs CLI), four evidence tiers, parameters, and calibration limits.
- **[Optical fNIRS](fnirs.md):** Deep-dive on the two-layer scalp and cortical optical model, wavelength and optode geometry, cross-cohort ranges, and `neuroresp` integration.
- **[Pupil Diameter](pupil.md):** Deep-dive on the eye-tracker pupil model, empirical breath-harmonic calibration, shared pupil/EOG blink handling, and task-pupillometry bounds.
- **[Custom Sensors & Inference](sbi-and-extensibility.md):** How to separate biology from recording hardware, plug in a new sensor, sample age-free or demographic priors, and infer hidden parameters from waveforms.
- **[Tutorial: Lung mechanics and sensors](tutorials/lung-mechanics-and-sensors.md):** Worked Python notebook comparing analytic and mechanical breaths, bronchoconstriction loops, and real-airflow replay.
- **[Interactive browser simulator](https://brain-body-cognition.github.io/phrenic/):** Live 3D anatomy, cutaway views, and coupled waveforms with nothing to install.
- **[HARP archive](https://huggingface.co/datasets/brain-body-cognition/harp-public)** provides harmonised human respiratory recordings (dataset adapters on [GitHub](https://github.com/brain-body-cognition/harp)).
- **[Sister package: `neuroresp`](https://github.com/brain-body-cognition/neuroresp):** Recover breathing from real fMRI, fNIRS, MEG, ECG, PPG, capnography, belts, and spirometry and remove respiratory artefacts from brain scans.

