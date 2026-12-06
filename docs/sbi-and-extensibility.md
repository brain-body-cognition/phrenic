# Custom Sensors, Priors, and Inverse Modelling

When you want to compare sensors, test how a pipeline behaves under different scanner settings, or infer hidden breathing traits from real recordings, it helps to keep three things separate: the person's biology, the experimental protocol, and the measurement hardware. `phrenic` represents each one with its own configuration object (`Physiology`, `Protocol`, and `Hardware`) and connects them through a shared internal trajectory (`PhysiologicalState`).

```mermaid
flowchart LR
    P["Physiology<br/>rhythm, mechanics, CO₂ loop,<br/>cardiac and vascular coupling"] --> Core
    PR["Protocol<br/>duration, sighs, holds,<br/>inhaled CO₂, task cues"] --> Core
    Core["Forward physics<br/>drive, mechanics, and gas exchange"] --> S["PhysiologicalState<br/>flow, volume, effort, PaCO₂,<br/>heartbeats, chest-wall motion"]
    H["Hardware<br/>selected sensors, TR, ECG fs,<br/>clipping, loose belt, ectopy"] --> R["Sensor registry<br/>render_sensors()"]
    S --> R
    R --> Out["Coupled sensor outputs"]
    Out --> Inv["SimulationPosterior<br/>or external neural SBI"]
```

## 1. Separate biology from hardware (and swap sensors on the same breaths)

Passing `Physiology`, `Protocol`, and `Hardware` to `simulate()` lets you render only the channels you need. `SENSOR_REGISTRY` ships with 19 registered built-in sensors: leaving `Hardware.sensors=None` renders the 13 default sensors (including `"fnirs"` and `"pupil"`), while the 6 opt-in sensors (`"bp"`, `"spo2"`, `"imu"`, `"eda"`, `"resp_emg"`, and `"eeg"`) are rendered whenever listed in `Hardware.sensors`. Because the returned dictionary also includes `state`, you can re-render the exact same breathing trajectory under a faster MRI repetition time, a different ECG sampling rate, harsher belt clipping, alternate fNIRS optode wavelengths and distances, different eye-tracker baselines and blink rates, or new arterial pressure, oximetry, IMU, EDA, EMG, and EEG settings without regenerating the person.

```python
import numpy as np
from phrenic import Hardware, Physiology, Protocol, render_sensors, simulate

person = Physiology.from_preset(
    "quiet_rest",
    rate_bpm=14.0,
    chemo_gain=0.04,        # opt-in two-pool CO2 chemoreflex loop
    arterial_stiffness=1.3, # damps finger PPG respiratory pulse-height modulation
)
protocol = Protocol(
    duration_s=180.0,
    fs=50.0,
    inspired_co2_blocks_s=((60.0, 45.0, 28.0),),  # (start_s, duration_s, mmHg rise)
)
hardware = Hardware(sensors=("ac_belt", "capnogram", "mri_b0", "bold"), mri_tr_s=1.5)
sim = simulate(person, protocol, hardware, seed=1)

# Re-render the exact same breaths under a 0.8 s MRI TR and 250 Hz ECG
alt = render_sensors(
    sim["state"],
    Hardware(sensors=("ecg", "mri_b0", "bold"), ecg_fs=250.0, mri_tr_s=0.8),
    np.random.default_rng(2),
)
```

The optical fNIRS, pupil, cardiopulmonary, autonomic, and electrophysiology adapters all expose the same direct re-rendering pattern on `sim["state"]`: `fnirs_from_state` sweeps wavelengths, distances, DPF, sampling rate, HbR phase lag, and Mayer-wave scale (see [Optical fNIRS Sensor](fnirs.md)); `pupil_from_state` sweeps baseline diameter, coupling weights, sigh pulses, and blink rates (see [Pupil Sensor](pupil.md)); and `bp_from_state`, `spo2_from_state`, `imu_from_state`, `eda_from_state`, `resp_emg_from_state`, and `eeg_from_state` re-render the 6 opt-in sensors directly (see [Cardiopulmonary, Autonomic & EEG Sensors](sensors.md)).

## 2. Add a custom sensor

Each built-in sensor is a plain Python function that reads `PhysiologicalState`, `Hardware`, and a NumPy random generator and returns a dictionary of arrays. You can register a new sensor in a few lines without editing the lung or gas-exchange code. If you define the function at module top level so Python can pickle it, it also works inside parallel `simulate_batch(..., n_workers>1)` runs.

```python
from phrenic import Hardware, PhysiologicalState, register_sensor, simulate

def piezo_chest_band(state: PhysiologicalState, hw: Hardware, rng):
    n = len(state.time_s)
    sig = 1.4 * state.rip_chest[:n] + hw.noise_level * rng.standard_normal(n)
    return {"piezo_chest": sig}

register_sensor("piezo_chest", piezo_chest_band)
sim = simulate(hardware=Hardware(sensors=("ac_belt", "piezo_chest")), seed=0)
```

## 3. Priors and clinical profiles

Priors live outside the forward equations in `priors.py` so you can choose whether demographics enter at all.

- **`BlindPrior`** samples realistic adults across a wide range without using age, sex, or BMI. Use it when training or validating a waveform-only inverse model so that age priors cannot leak into your validation results.
- **`NormativePrior(age, sex, height_cm, bmi)`** encodes empirical resting reference curves from ages 6 to 88 (including paediatric body-size scaling when height is omitted). Use it to score a person's waveform estimates against peers of the same age and build, or to sample realistic age-stratified synthetic cohorts.
- **`clinical_deviant(name, **overrides)`** starts from a baseline physiology and applies named parameter shifts for `copd`, `ild`, `sleep_apnoea`, `rbd_autonomic`, or `dysfunctional_breathing`. Any parameter in the profile can be overridden directly to sweep severity.

```python
from phrenic import BlindPrior, NormativePrior, clinical_deviant

blind_bank = BlindPrior(include_closed_loop=True).sample_batch(200, seed=1)
ref_70f = NormativePrior(age=70, sex="female", height_cm=162, bmi=25)
mild_copd = clinical_deviant("copd", rate_bpm=17.5, resistance_cmh2o_s_l=7.5)
```

## 4. Infer hidden parameters with `SimulationPosterior`

Simulation-based inference works by running the forward model many times with known parameters, summarising each simulated recording into the same features you can compute on real data, and matching a new recording to its nearest simulations. `SimulationPosterior` implements a fast local-linear regression adjustment in pure NumPy and SciPy, with no `scikit-learn` or `torch` dependency.

```python
import numpy as np
from scipy.signal import find_peaks
from phrenic import BlindPrior, Hardware, NormativePrior, Protocol, SimulationPosterior, simulate_batch

def summarize_belt(sim: dict) -> dict:
    belt, fs = sim["ac_belt"], sim["fs"]
    pks, _ = find_peaks(belt, distance=int(1.4 * fs), prominence=0.35 * float(np.std(belt)))
    dt = np.diff(pks) / fs
    return {
        "obs_rate": float(60.0 / np.median(dt)) if len(dt) >= 5 else float("nan"),
        "obs_dt_sd": float(np.std(dt, ddof=1)) if len(dt) >= 5 else float("nan"),
    }

thetas, feats = simulate_batch(
    BlindPrior().sample_batch(250, seed=0),
    protocol=Protocol(duration_s=120.0, fs=40.0),
    hardware=lambda rng: Hardware(sensors=("ac_belt",), noise_level=float(rng.uniform(0.005, 0.025))),
    summarize=summarize_belt,
    n_workers=4,
    seed=0,
)

post = SimulationPosterior(n_neighbors=40).fit(feats, thetas[["rate_bpm", "ar1_phi", "vt_l"]])
est = post.predict({"obs_rate": 15.2, "obs_dt_sd": 0.45})

# Place the age-blind waveform estimate onto age and sex reference centiles
profile = post.deviation_profile({"obs_rate": 15.2, "obs_dt_sd": 0.45}, NormativePrior(age=45, sex="male"))

# Export aligned NumPy arrays if you prefer to train a neural posterior estimator (e.g. sbi)
X, Theta, feature_names, target_names = post.to_training_arrays()
```

### What `SimulationPosterior` handles out of the box

- **Missing sensors (`predict()` / `predict_one()`):** Predictions automatically restrict the lookup to whichever features are finite in the observed recording. When every informative channel for a parameter is missing, the estimate falls back to the prior bank rather than failing or guessing.
- **Calibration checks (`sbc_check()`):** Evaluates held-out simulations for empirical interval coverage, Pearson correlation, mean absolute error, and posterior rank balance. With `calibrate=True`, interval widths are adjusted separately for each observed subset of sensors.
- **Repeat-visit uncertainty (`fit_visit_variance()` and `predict_next_visit()`):** Within-scan posterior intervals are naturally narrower than day-to-day biological fluctuation. Passing paired repeat visits estimates the extra between-visit standard deviation and folds it into predictions for a future session.
- **Normative scoring (`deviation_profile()`):** Compares age-blind waveform estimates against a `NormativePrior` to return z-scores and centiles without using demographics during inference.
- **Neural SBI export (`to_training_arrays()`):** Returns aligned `(X, Theta)` NumPy arrays using raw parameter values (preserving exact zeros such as open-loop `chemo_gain = 0.0`) so you can swap in a neural density estimator later without changing the simulation pipeline.

