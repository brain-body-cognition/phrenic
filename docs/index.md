# phrenic

`phrenic` simulates human breathing from the mechanics of the lungs, chest wall, and blood gas exchange out to the signals recorded by airway, wearable, cardiopulmonary, autonomic, eye-tracking, electrophysiology, and brain-imaging sensors. Every sensor is driven by the same underlying breaths and heartbeats, so you can separate physiological changes from hardware distortion such as belt clipping, slow MRI sampling, optical path-length mixing, blink dropouts, ECG bleed, or tubing delay.

**Development status:** `phrenic` is under active development and empirical validation varies by sensor. Ten adapters now carry direct multi-cohort spectral and interval benchmarks (including held-out participants and unseen sites), four carry summary-statistic calibrations, and the remainder are mechanistic or illustrative models. Every registered sensor records its evidence tier, calibration setting, and main limits in `SENSOR_SPECS`, `sim["sensor_metadata"]`, and CLI `metadata.json`. Check [Sensors & Evidence Tiers](sensors.md) before relying on a particular channel for quantitative work.

Everything runs in pure NumPy and SciPy with no external binaries. You can explore respiratory physics interactively in a browser, generate synthetic ground truth to test analysis pipelines, predict unrecorded sensors from one trace, or run fast simulation batches for inverse modelling.

- **[Physiological Model](model.md):** How the lung, chest-wall, gas-exchange, and heartbeat core works, how quiet rest compares against real human spirometry, and core solver equations.
- **[Sensors & Evidence Tiers](sensors.md):** Master reference for all 19 registered sensors, entry-point defaults (`simulate()` vs `simulate_respiration()` vs CLI), four evidence tiers, parameters, and calibration limits.
- **[Landmarks & Event Detection](detection.md):** `phrenic detect` CLI and Python API for breath landmarking, cardiac-RSA polarity inference, spontaneous sighs, bursts, holds, and opt-in Tier 2 forward-model hypothesis checks (with real-cohort numbers in [Benchmarks & Status](DETECTION_STATUS.md)).
- **[Optical fNIRS](fnirs.md):** Deep-dive on the two-layer scalp and cortical optical model, wavelength and optode geometry, cross-cohort ranges, and `neuroresp` integration.
- **[Pupil Diameter](pupil.md):** Deep-dive on the eye-tracker pupil model, empirical breath-harmonic calibration, shared pupil/EOG blink handling, and task-pupillometry bounds.
- **[Custom Sensors & Inference](sbi-and-extensibility.md):** How to separate biology from recording hardware, plug in a new sensor, sample age-free or demographic priors, and infer hidden parameters from waveforms.
- **[Tutorial: Lung mechanics and sensors](tutorials/lung-mechanics-and-sensors.md):** Worked Python notebook comparing analytic and mechanical breaths, bronchoconstriction loops, and real-airflow replay.
- **[Interactive browser simulator](https://brain-body-cognition.github.io/phrenic/):** Live 3D anatomy, cutaway views, and coupled waveforms with nothing to install.
- **[HARP archive](https://huggingface.co/datasets/brain-body-cognition/harp-public)** provides harmonised human respiratory recordings (dataset adapters on [GitHub](https://github.com/brain-body-cognition/harp)).
- **[Sister package: `neuroresp`](https://github.com/brain-body-cognition/neuroresp):** Recover breathing from real fMRI, fNIRS, MEG, ECG, PPG, capnography, belts, and spirometry and remove respiratory artefacts from brain scans.

