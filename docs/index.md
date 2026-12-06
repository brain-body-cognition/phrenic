# phrenic

`phrenic` simulates human breathing from the mechanics of the lungs, chest wall, and blood gas exchange out to the signals recorded by airway, wearable, cardiopulmonary, autonomic, eye-tracking, electrophysiology, and brain-imaging sensors (including fMRI, MEG, two-layer optical fNIRS, pupil diameter, arterial pressure, SpO₂, head IMU, EDA, respiratory EMG, and phenomenological EEG/iEEG). Every sensor is driven by the same underlying breaths and heartbeats, which makes it easy to separate real physiological changes from hardware distortion such as belt clipping, slow MRI sampling, optical path-length mixing, blink dropouts, ECG bleed, or tubing delay.

Everything runs in pure NumPy and SciPy with no external binaries. You can use it interactively in a browser for teaching, generate synthetic ground truth to test analysis pipelines, predict unrecorded sensors from a single trace, or run fast simulation batches for inverse modelling.

- **[Model & Calibration](model.md):** How the lung, chest-wall, gas-exchange, and sensor models work, how simulated quiet breathing compares against real human spirometry, and which components are calibrated.
- **[Optical fNIRS Sensor](fnirs.md):** How the two-layer scalp and cortical fNIRS adapter works, configurable wavelength and distance parameters, CLI `--fnirs` outputs, empirical calibration ranges, and direct handoff into `neuroresp`.
- **[Pupil Sensor](pupil.md):** How the pupil diameter adapter models expiration-peaking respiratory modulation, hippus, slow drift, optional sigh pulses, and blink masking, alongside its empirical calibration and honest boundaries.
- **[Cardiopulmonary, Autonomic & EEG Sensors](sensors.md):** Opt-in arterial blood pressure (`bp`), pulse oximetry (`spo2`), head IMU (`imu`), electrodermal activity (`eda`), respiratory EMG (`resp_emg`), and phenomenological scalp EEG, EOG, and limbic iEEG (`eeg`), including `Hardware` parameters, CLI flags, HARP calibration targets, and honest caveats.
- **[Custom Sensors & Inference](sbi-and-extensibility.md):** How to separate biology from recording hardware, plug in a new sensor, sample age-free or demographic priors, and infer hidden parameters from waveforms.
- **[Tutorial: Lung mechanics and sensors](tutorials/lung-mechanics-and-sensors.md):** A worked Python notebook comparing analytic and mechanical breaths, parameter effects, bronchoconstriction loops, and real-airflow replay.
- **[Interactive browser simulator](https://brain-body-cognition.github.io/phrenic/):** Live 3D anatomy, cutaway views, and coupled waveforms with nothing to install.
- **[HARP archive](https://huggingface.co/datasets/brain-body-cognition/harp-public)** provides harmonised respiratory recordings. The [HARP repository](https://github.com/brain-body-cognition/harp) includes dataset adapters.
- **[Sister package: `neuroresp`](https://github.com/brain-body-cognition/neuroresp):** Extract breathing from real fMRI, fNIRS, MEG, ECG, belts, and spirometry and remove respiratory artefacts from brain scans.

