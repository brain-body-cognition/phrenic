# Sensors & Evidence Tiers

`phrenic` registers 19 forward sensor adapters in `SENSOR_REGISTRY`, each reading only the physical variables in `PhysiologicalState` that its real instrument responds to. This page is the master reference across all 19 adapters: how entry-point defaults behave, what empirical evidence backs each sensor, which `Hardware` parameters control it, and what limits remain open.

Deep-dive documentation with cohort tables and `neuroresp` integration examples lives on dedicated sub-pages for [Optical fNIRS](fnirs.md) and [Pupil Diameter](pupil.md).

---

## Entry points and defaults

Because `phrenic` provides a typed pipeline (`simulate()`), a convenience function (`simulate_respiration()`), and a CLI (`phrenic simulate`), the rendered sensor set depends on which entry point you call:

| Entry point | Default engine | Default sensors rendered | How to add or restrict sensors |
| :--- | :--- | :--- | :--- |
| `simulate(phys, prot, hw)` | Mechanics | **13 built-ins** when `Hardware(sensors=None)`: `airway`, `rip`, `ac_belt`, `capnogram`, `thermistor`, `impedance`, `ecg`, `ppg`, `meg`, `mri_b0`, `bold`, `fnirs`, `pupil` | Pass `Hardware(sensors=(...))` with any subset of the 19 registered names (including opt-in `bp`, `spo2`, `imu`, `eda`, `resp_emg`, `eeg`) |
| `simulate_respiration()` | `analytic` unless `preset` or `model="mechanics"` is set | **5 built-ins** in `analytic` (`airway`, `rip`, `ac_belt`, `ecg`, `mri_b0`); **11 built-ins** in `mechanics` (adds `capnogram`, `thermistor`, `impedance`, `ppg`, `meg`, `bold`) | Pass explicit boolean flags: `fnirs=True`, `pupil=True`, `bp=True`, `spo2=True`, `imu=True`, `eda=True`, `resp_emg=True`, `eeg=True` |
| `phrenic simulate` (CLI) | `analytic` unless `--preset` or `--model mechanics` is set | Same 5 (`analytic`) or 11 (`mechanics`) core sensors, written to CSV/BIDS/NPZ plus `metadata.json` | Pass `--fnirs`, `--pupil`, `--bp`, `--spo2`, `--imu`, `--eda`, `--resp-emg`, or `--eeg` |

Shared `Hardware.noise_level` (default `0.01`) scales measurement noise across adapters, and six opt-in recording-nuisance controls (`postural_drift_scale`, `pink_noise_scale`, `mri_head_drift_mm`, `polarity_flip`, `dual_rail_clip_quantile`, and `ppg_device_delay_s`) plus `Hardware.sample_stochastic(rng)` support realistic measurement-artefact sweeps and SBI domain randomisation. Every sensor adapter also supports direct re-rendering on an existing `sim["state"]` without regenerating the underlying breaths (see [Custom Sensors & Inference](sbi-and-extensibility.md)).

---

## Evidence tiers and provenance metadata

Empirical validation varies across the 19 adapters. `SENSOR_SPECS` assigns each built-in adapter one of four evidence tiers along with its calibration setting and main limits:

- **`waveform_checked`**: Mean breath contour or upstroke shape has been directly checked against real human recordings. Breath-to-breath variability and out-of-band noise spectra remain open targets.
- **`summary_calibrated`**: Selected summary statistics (such as band RMS, respiratory harmonic amplitude, cardiac ripple, or desaturation nadir lag) are anchored to human recordings from the [HARP archive](https://huggingface.co/datasets/brain-body-cognition/harp-public), while whole-waveform spectra and noise floors remain open.
- **`literature_mechanistic`**: Standard biophysical or textbook sensor equations (such as first-order thermal lag, AC high-pass clipping, pulse templates, or bi-exponential skin conductance responses) without direct HARP waveform calibration.
- **`illustrative`**: Idealised demonstration signals built for controlled testing of aliasing, polarity, or phase-coupling pipelines.

Every `simulate()` call returns `sim["sensor_metadata"]`, and `phrenic simulate` writes the exact same per-sensor provenance into `metadata.json["sensors"]`:

```python
from phrenic import Hardware, Physiology, Protocol, SENSOR_SPECS, simulate

sim = simulate(
    Physiology.from_preset("quiet_rest", rate_bpm=14.0),
    Protocol(duration_s=90.0, fs=50.0, sigh_times_s=(25.0,)),
    Hardware(sensors=("airway", "bp", "pupil", "eeg")),
    seed=1,
)
for name, info in sim["sensor_metadata"].items():
    print(name, info["evidence_tier"], "|", info["calibration_setting"])
```

---

## Master 19-sensor index

### Airway and chest wall

| Sensor | `simulate()` default | Outputs and units | Evidence tier | Calibration setting and primary limit |
| :--- | :--- | :--- | :--- | :--- |
| `airway` | Yes | `flow_l_s` (L/s), `nasal_pressure` (a.u.) | `waveform_checked` | HARP airflow spectra and breath intervals across rest, sleep, and loading (including held-out CPAP and PEEP participants); Canterbury CPAP pressure omitted, cannula gain/deadband uncalibrated |
| `rip` | Yes | `lung_volume_l`, `rip_volume`, `rip_chest_volume`, `rip_abdomen_volume` (L) | `waveform_checked` | HARP chest-wall RIP spectra and breath intervals across rest and sleep (including held-out participants and sealed BOAS site); BOAS overnight site shift (12.2 dB) and hardware-dependent strap drift |
| `ac_belt` | Yes | `ac_belt` (a.u.), `belt_clip_mask` (bool), `belt_upper_rail` | `waveform_checked` | HARP belt spectra and breath intervals across resting and task acquisitions (including sealed participants and sites); absolute belt gain, clipping, and loose-strap rates remain device-specific |
| `capnogram` | Yes | `capnogram_mmhg` (mmHg) | `waveform_checked` | CapnoBase upstroke checks plus HARP capnogram spectra and intervals across clinical and awake cohorts (including sealed GRIP site); washout and tubing delay cannot be separated without paired flow |
| `thermistor` | Yes | `thermistor` (a.u.) | `literature_mechanistic` | First-order 0.7 s thermal lag with HARP spectral and interval checks in sleep and task cohorts (including sealed BOAS and Shafiq sites); interval variability low in pooled dev and lag lacks paired-flow calibration |
| `impedance` | Yes | `thoracic_impedance` (ohm) | `waveform_checked` | HARP thoracic impedance spectra and cardiac ripple in Barcelona SICU and BIDMC (including held-out participants); simulated cardiac power fraction remains low, absolute ohm gain and awake rest uncalibrated |

### Cardiovascular

| Sensor | `simulate()` default | Outputs and units | Evidence tier | Calibration setting and primary limit |
| :--- | :--- | :--- | :--- | :--- |
| `ecg` | Yes | `ecg_time_s` (s), `ecg` (a.u.), `ecg_fs` (Hz) | `waveform_checked` | HARP ECG spectra, broadband VLF/LF HRV continuum, and RSA across rest, sleep, and clinical cohorts (including sealed Shafiq site); between-person RSA spread narrow, age-specific QRS depth uncalibrated |
| `ppg` | Yes | `ppg` (a.u.) | `waveform_checked` | HARP PPG spectra and pulse-height variability across rest, task, and clinical cohorts (including sealed participants and sites); stiffness-coupled O'Rourke pulse reflection, opt-in `ppg_device_delay_s`, between-person PWA IQR narrow |
| `bp` | Opt-in (`--bp`) | `bp_time_s` (s), `bp_mmhg`, `bp_sbp_mmhg`, `bp_dbp_mmhg`, `bp_map_mmhg` (mmHg) | `waveform_checked` | HARP arterial pressure spectra (with `< 0.05` Hz slow vasomotor drift) and pulse rate in Barcelona SICU, BIDMC, and resting Fantasia participants; no whole-site BP holdout and absolute pressure varies by device |
| `spo2` | Opt-in (`--spo2`) | `spo2_time_s` (s), `spo2_pct` (%), `spo2_true_pct` (%), `pao2_mmhg` (mmHg) | `waveform_checked` | HARP oximetry spectra (with 4 s probe smoothing) and slow-power fraction in CAP, UCDDB, and `ds000030` rest/task recordings; development cohorts only and single lung store omits V/Q shunt |

### Neuroimaging and head motion

| Sensor | `simulate()` default | Outputs and units | Evidence tier | Calibration setting and primary limit |
| :--- | :--- | :--- | :--- | :--- |
| `meg` | Yes | `meg_chpi_ap_mm` (mm), `meg_chpi_pitch_deg` (deg) | `literature_mechanistic` | Volume-coupled AP shift, lagged pitch nodding, and micro-BCG; gains, polarity, and fidget spectra await paired belt and head-coil validation |
| `mri_b0` | Yes | `mri_vol_time_s`, `mri_subtr_time_s` (s), `mri_vol_pe_mm`, `mri_subtr_pe_mm` (mm) | `waveform_checked` | HARP phase-encoding displacement spectra and respiratory power fraction across MRI cohorts (including held-out participants and sealed site `ds003974`); omits 3D registration noise and scanner-specific shim geometry |
| `bold` | Yes | `mri_vol_time_s` (s), `bold_rv_rrf` (%), `paco2_mmhg` (mmHg), `bold_co2_pct` (%) | `illustrative` | Idealised Birn et al. (2008) RRF and two-pool PaCO₂ trace; single global curve omitting regional CVR heterogeneity, thermal noise, and neural BOLD |
| `fnirs` | Yes (opt-in in CLI / `simulate_respiration`) | `fnirs_time_s` (s), `*_hbo_um`, `*_hbr_um` (µM), `*_od_<wl>`, `*_raw_<wl>` | `summary_calibrated` | Multi-cohort continuous-wave fNIRS (MULPA n = 57, von Lühmann n = 12 to 14, DOMRIBrain n = 25); short-to-long HbR phase is montage-dependent and 6.5 s CO₂ lag is parameterised ([details](fnirs.md)) |
| `imu` | Opt-in (`--imu`) | `imu_time_s` (s), `imu_acc_ap_m_s2`, `imu_acc_si_m_s2` (m/s²), `imu_gyro_pitch_deg_s` (deg/s) | `summary_calibrated` | Resting head-mounted IMU (40 MULPA adults; respiratory, ECG-locked BCG, and fidget bursts); head placement only (chest IMU uncalibrated), omits broadband MEMS background power |

### Eye, autonomic, and electrophysiology

| Sensor | `simulate()` default | Outputs and units | Evidence tier | Calibration setting and primary limit |
| :--- | :--- | :--- | :--- | :--- |
| `pupil` | Yes (opt-in in CLI / `simulate_respiration`) | `pupil_time_s` (s), `pupil_diameter_mm`, `pupil_true_mm` (mm), `pupil_blink_mask` (bool) | `summary_calibrated` | Direct-belt eye tracking (Synchrony n = 27, BBBD n = 34) and Tobii `ds007537` (n = 29 baseline); omits light reflex, cognitive responses, and realistic 1/f wander ([details](pupil.md)) |
| `eda` | Opt-in (`--eda`) | `eda_time_s` (s), `eda_us`, `eda_tonic_us`, `eda_phasic_us` (µS) | `literature_mechanistic` | Tonic level plus Bateman bi-exponential SCRs compared against HARP NKI-Rockland rest and task recordings; simulated slow-power fraction too high, site effects and thermal drift uncalibrated |
| `resp_emg` | Opt-in (`--resp-emg`) | `emg_time_s` (s), `resp_emg_uv`, `resp_emg_env_uv` (µV) | `literature_mechanistic` | Effort envelope `6 * sqrt(max(P_mus, 0))` on a 20 to 100 Hz carrier plus QRS bleed; multi-cohort paired EMG validation pending, single scalar channel omits diaphragm vs intercostal timing |
| `eeg` | Opt-in (`--eeg`) | `eeg_time_s` (s), `eeg_uv`, `eog_uv`, `ieeg_uv` (µV), `eeg_alpha_hz_inst` (Hz) | `summary_calibrated` (scalp/EOG); `illustrative` (`ieeg_uv`) | Awake scalp EEG/EOG spectrum and blinks (BOAS, n = 40), QRS bleed (PSG-IPA, n = 20); single-channel spectral generator, EOG lacks slow drift, both scalp and limbic phase-amplitude coupling default to `0.0` |

---

## Core airway, chest-wall, cardiac, and imaging adapters (`sensors.py`)

The original 11 adapters in `sensors.py` translate `PhysiologicalState` directly onto the physiology, ECG, and MRI clocks:

- **Airway and gas (`airway`, `capnogram`, `thermistor`):** Nasal cannula pressure follows quadratic `sign(Q) * Q^2 + 0.1` scaled by `(1 - oral_leak_frac)`; capnography advects alveolar CO₂ through a branched anatomical dead space with 0.20 s mixing and `capno_delay_s` tubing lag; the thermistor applies a first-order thermal low-pass (`thermistor_tau_s = 0.70` s).
- **Chest wall (`rip`, `ac_belt`, `impedance`):** Dual DC RIP outputs ribcage and abdominal bands whose sum conserves lung volume (with mild viscoelastic drift and ~3 mL cardiac ripple when `noise_level > 0`); the AC scanner belt high-passes the abdominal band (`ac_highpass_hz`) with optional upper-rail clipping (`belt_clip_quantile`) and loose-strap freezes (`loose_intervals_s`); thoracic impedance adds beat-locked cardiac ripple (0.025 ohm) to ribcage excursion.
- **Cardiac (`ecg`, `ppg`):** One shared beat clock (`state.beats_s`) carries RSA, ~0.10 Hz Mayer waves, and optional ectopic beats, driving QRS-modulated ECG (at `ecg_fs`) and finger PPG with `P_mus`-linked pulsus paradoxus, arterial-stiffness scaling, and dynamic pulse transit time.
- **Neuroimaging (`meg`, `mri_b0`, `bold`):** MEG head coils couple lung volume to AP shift and lagged pitch nodding plus micro-BCG; `mri_b0` samples idealised signed B0 phase-encoding shifts on volume (`1 / mri_tr_s`) and sub-TR shot clocks (`mri_shots_per_tr`); `bold` outputs both rolling 6 s RV convolved with the Birn et al. (2008) RRF and two-pool PaCO₂ BOLD.

For full optical fNIRS and pupil diameter mechanisms, parameters, and cohort calibration tables, see [Optical fNIRS](fnirs.md) and [Pupil Diameter](pupil.md).

---

## Cardiopulmonary and head-motion adapters (`cardiopulm.py`)

### Arterial blood pressure (`"bp"`, `bp_from_state`)

Renders a continuous arterial pressure waveform (`bp_mmhg`) plus systolic (`bp_sbp_mmhg`), diastolic (`bp_dbp_mmhg`), and mean arterial pressure (`bp_map_mmhg`) envelopes in mmHg at 100 Hz by default. Beat phase runs between consecutive anchors in `state.beats_s` through a smooth piecewise-cubic (PCHIP) arterial pulse template with a dicrotic notch. Shared ~0.10 Hz Mayer waves modulate SBP (`bp_mayer_mmhg = 0.67` mmHg RMS) and MAP (~0.37 mmHg RMS), lung expansion produces inspiratory systolic dips (`bp_resp_dip_mmhg = 3.3` mmHg extreme-to-extreme), and `Physiology.arterial_stiffness > 1` widens pulse pressure by `1 + 0.12 * (arterial_stiffness - 1)`.

**Calibration basis and limits:** Anchored to 29 perioperative VitalDB arterial-line cases (28 with paired capnography; medians 119/61 mmHg, MAP 84 mmHg). Because VitalDB is an operative-care cohort with unresolved ventilation mode, healthy awake resting mmHg baselines and slow non-Mayer pressure wander remain uncalibrated.

### Pulse oximetry (`"spo2"`, `spo2_from_state`)

Integrates a well-mixed alveolar O₂ store replenished by realised fresh alveolar airflow beyond `dead_space_l`, converts arterial PO₂ (`pao2_mmhg`) to oxygen saturation through the Severinghaus (1979) dissociation curve, applies 0.8 s arterial mixing and 4.0 s oximeter probe averaging, shifts by `spo2_delay_s = 12.0` s onto `spo2_time_s` (`spo2_true_pct`), and applies measurement noise before `spo2_quantize_pct = 1.0` pp display rounding (`spo2_pct`).

**Calibration basis and limits:** Anchored across six HARP cohorts covering awake rest (BOAS wake 97%, n = 21; MULPA), ICU bedside monitoring (BIDMC), and overnight polysomnography (PSG-IPA 1 pp step and 0.20 pp fluctuation, n = 20; UCDDB and PSG-IPA desaturation nadirs 11 to 12 s after event end; CAP). Baselines vary substantially by cohort (awake rest 97 to 100%, sleep cohorts 92.6 to 95.0%), and a single well-mixed lung store omits V/Q shunt and can over-deepen mild apnoea drops relative to trace medians.

### Head-mounted IMU (`"imu"`, `imu_from_state`)

Renders dynamic (gravity-baseline removed) AP and SI head acceleration (`imu_acc_ap_m_s2`, `imu_acc_si_m_s2`) and pitch angular velocity (`imu_gyro_pitch_deg_s`) at 50 Hz by default, combining tidal volume tilt (`imu_resp_acc_m_s2 = 0.016` m/s², `imu_resp_gyro_deg_s = 0.16` deg/s), ECG-locked biphasic BCG recoil (`imu_bcg_acc_m_s2 = 0.0074` m/s² RMS), and shared `motion_intervals_s` fidget bursts (`imu_fidget_peak_m_s2 = 0.27` m/s², 3.7 deg/s).

**Calibration basis and limits:** Calibrated to 40 resting head-mounted recordings in MULPA (36 with movement bursts). Chest-mounted IMU gains remain uncalibrated, and broadband non-locked MEMS/postural background power is currently much lower than in real recordings.

---

## Autonomic and electrophysiology adapters (`neuro_autonomic.py`)

### Electrodermal activity (`"eda"`, `eda_from_state`)

Renders observed (`eda_us`), tonic (`eda_tonic_us`), and phasic (`eda_phasic_us`) skin conductance in µS at 10 Hz by default. Tonic level follows `eda_tonic_us = 4.0` µS plus `eda_drift_us = 0.5` µS driven by the same smoothed `depth_drift` arousal process used by the pupil adapter. Realised sighs (`0.45` µS), breath holds (`0.35` µS), and task cues (`0.25` µS) trigger unit-peak Bateman bi-exponential SCRs (1.5 s rise, 8.0 s decay, peaking near 3.1 s). Literature-parameterised; omits site differences, thermal drift, and spontaneous non-specific SCRs.

### Respiratory muscle surface EMG (`"resp_emg"`, `resp_emg_from_state`)

Renders surface respiratory EMG (`resp_emg_uv`) and its effort envelope (`resp_emg_env_uv = emg_gain_uv_per_cmh2o * sqrt(max(P_mus, 0))`) on a 20 to 100 Hz motor-unit carrier at 250 Hz, with beat-locked QRS ECG bleed (`emg_ecg_bleed_uv = 40.0` µV). Effort is driven directly by inspiratory muscle pressure (`state.pmus`), so obstructive apnoeas keep clear EMG bursts while central apnoeas and breath holds drop effort to zero. Literature-parameterised; a single scalar channel omits diaphragm vs intercostal timing.

### Scalp EEG, EOG, and limbic iEEG (`"eeg"`, `eeg_from_state`)

Renders a single-channel spectral scalp EEG (`eeg_uv`), vertical EOG (`eog_uv`), illustrative limbic iEEG (`ieeg_uv`), and instantaneous alpha frequency (`eeg_alpha_hz_inst`) at 250 Hz by default.

- **Awake scalp spectrum and artefacts:** Clean 0.5 to 35 Hz activity combines a 1/f background (`eeg_1f_exponent = 1.1`), alpha (`3.3` µV RMS near `10.1` Hz), and beta (`3.4` µV RMS over 13 to 30 Hz) scaled to `10.0` µV total RMS (anchored to BOAS awake epochs, n = 40), plus QRS bleed (`18.0` µV, PSG-IPA awake epochs, n = 20) and Gaussian eye blinks (`51` µV on EOG, `32.0` µV on scalp).
- **Shared pupil and EOG blink timing:** When `"pupil"` and `"eeg"` are rendered together through `simulate()` or `simulate_respiration(..., pupil=True, eeg=True)`, both adapters share one Poisson blink onset stream (`PhysiologicalState.blink_onsets_s`), centring each EOG blink peak inside the corresponding closed-lid pupil gap.
- **Zero default respiratory coupling:** Both `eeg_nasal_pac_depth` and `ieeg_nasal_pac_depth` default to `0.0`. Pass a positive value (for example `ieeg_nasal_pac_depth=0.35` or `eeg_nasal_pac_depth=0.15`) to test nasal-airflow-gated phase-amplitude coupling; oral breathing (`oral_leak_frac = 1.0`) or occlusion zeroes the nasal drive cleanly.
- **Slow PaCO₂ alpha slowing:** `eeg_alpha_hz_inst` shifts with arterial CO₂ at `eeg_co2_alpha_shift_hz_per_mmhg = -0.08` Hz/mmHg (illustrative).

**Scope:** `eeg_from_state` is a single-channel spectral and artefact model for testing denoising, CO₂-drift, and phase-coupling pipelines against known breath timing. It omits multi-channel dipole geometry, volume conduction, neural-mass dynamics, and slow EOG drift between blinks, and its limbic `ieeg_uv` amplitudes and CO₂ alpha slope are illustrative.

---

## Configurable `Hardware` parameters (opt-in adapters)

Shared `Hardware.noise_level` (default `0.01`) scales measurement noise on `bp` (`10 * noise_level` mmHg SD), `spo2` (`20 * noise_level` pp SD), and `imu` (`0.1 * noise_level` m/s² on acceleration, `noise_level` deg/s on gyro). For `fnirs` and `pupil` parameters, see [Optical fNIRS](fnirs.md) and [Pupil Diameter](pupil.md).

### Recording-level nuisance and domain-randomisation controls

All six controls default to zero or off so deterministic unit-test traces stay clean, and `Hardware.sample_stochastic(rng, sensors=..., duration_s=...)` draws plausible joint combinations for simulation-based inference:

| Parameter | Default | Allowed range | Role |
| :--- | :--- | :--- | :--- |
| `postural_drift_scale` | `0.0` | Finite, `>= 0` | Slow `< 0.05` Hz postural drift RMS (units of clean signal SD) on belts, RIP, thermistor, and impedance |
| `pink_noise_scale` | `0.0` | Finite, `>= 0` | Broadband 1/f background noise RMS (units of clean signal SD) |
| `mri_head_drift_mm` | `0.0` | Finite, `>= 0` | Slow head-drift amplitude in mm plus 10 µm shot registration jitter on `mri_b0` |
| `polarity_flip` | `False` | `bool` | Invert sensor sign on belts, RIP, thermistor, and impedance |
| `dual_rail_clip_quantile` | `None` | `(0.5, 1.0)` or `None` | Symmetric upper (`q`) and lower (`1 - q`) monitor rail clipping on thoracic `impedance` |
| `ppg_device_delay_s` | `0.0` | Finite, `>= 0` | Extra optical device latency (s) added after physiological ECG-to-PPG transit |

### Cardiopulmonary and motion (`bp`, `spo2`, `imu`)

| Sensor | Parameter | Default | Allowed range | Role |
| :--- | :--- | :--- | :--- | :--- |
| `bp` | `bp_fs_hz` | `100.0` | Finite, `> 0` | Arterial pressure sampling rate in Hz |
| `bp` | `bp_sbp_mmhg` | `119.0` | `bp_dbp_mmhg < sbp < inf` | Baseline systolic blood pressure in mmHg |
| `bp` | `bp_dbp_mmhg` | `61.0` | `0 < dbp < bp_sbp_mmhg` | Baseline diastolic blood pressure in mmHg |
| `bp` | `bp_mayer_mmhg` | `0.67` | Finite, `>= 0` | Systolic ~0.10 Hz Mayer-wave RMS amplitude in mmHg |
| `bp` | `bp_resp_dip_mmhg` | `3.3` | Finite, `>= 0` | Extreme-to-extreme respiratory systolic pressure swing in mmHg |
| `spo2` | `spo2_fs_hz` | `1.0` | Finite, `> 0` | Oximeter sampling rate in Hz |
| `spo2` | `spo2_baseline_pct` | `97.0` | `[50, 100)` | Resting baseline arterial oxygen saturation in % |
| `spo2` | `spo2_delay_s` | `12.0` | Finite, `>= 0` | Peripheral probe transit delay in seconds |
| `spo2` | `spo2_quantize_pct` | `1.0` | Finite, `>= 0` | Monitor display increment in percentage points (`0` disables rounding) |
| `imu` | `imu_fs_hz` | `50.0` | Finite, `> 0` | Head IMU sampling rate in Hz |
| `imu` | `imu_resp_acc_m_s2` | `0.016` | Finite, `>= 0` | Respiratory head acceleration amplitude in m/s² |
| `imu` | `imu_resp_gyro_deg_s` | `0.16` | Finite, `>= 0` | Respiratory pitch angular velocity amplitude in deg/s |
| `imu` | `imu_bcg_acc_m_s2` | `0.0074` | Finite, `>= 0` | Beat-locked cardiac BCG head acceleration RMS in m/s² |
| `imu` | `imu_fidget_peak_m_s2` | `0.27` | Finite, `>= 0` | Peak dynamic acceleration during `motion_intervals_s` bursts in m/s² |

### Autonomic and electrophysiology (`eda`, `resp_emg`, `eeg`)

| Sensor | Parameter | Default | Allowed range | Role |
| :--- | :--- | :--- | :--- | :--- |
| `eda` | `eda_fs_hz` | `10.0` | Finite, `> 0` | Skin conductance sampling rate in Hz |
| `eda` | `eda_tonic_us` | `4.0` | Finite, `>= 0` | Baseline tonic skin conductance level in µS |
| `eda` | `eda_drift_us` | `0.5` | Finite, `>= 0` | Slow tonic arousal drift amplitude in µS |
| `eda` | `eda_sigh_scr_us` | `0.45` | Finite, `>= 0` | Peak phasic SCR amplitude on realised sighs in µS |
| `eda` | `eda_hold_scr_us` | `0.35` | Finite, `>= 0` | Peak phasic SCR amplitude on breath-hold onsets in µS |
| `eda` | `eda_cue_scr_us` | `0.25` | Finite, `>= 0` | Peak phasic SCR amplitude on protocol cues in µS |
| `resp_emg` | `emg_fs_hz` | `250.0` | Finite, `> 40` | Surface EMG sampling rate in Hz |
| `resp_emg` | `emg_gain_uv_per_cmh2o` | `6.0` | Finite, `>= 0` | Effort envelope gain in µV per sqrt(cmH₂O) |
| `resp_emg` | `emg_ecg_bleed_uv` | `40.0` | Finite, `>= 0` | Peak QRS cardiac contamination amplitude in µV |
| `eeg` | `eeg_fs_hz` | `250.0` | Finite, `> 70` | EEG/EOG/iEEG sampling rate in Hz |
| `eeg` | `eeg_broadband_uv` | `10.0` | Finite, `>= 0` | Total clean 0.5 to 35 Hz scalp EEG RMS in µV |
| `eeg` | `eeg_alpha_uv` | `3.3` | Finite, `>= 0` | Clean scalp alpha-band (8 to 12 Hz) RMS target in µV |
| `eeg` | `eeg_beta_uv` | `3.4` | Finite, `>= 0` | Clean scalp beta-band (13 to 30 Hz) RMS target in µV |
| `eeg` | `eeg_alpha_hz` | `10.1` | Finite, `>= 0` | Baseline scalp alpha centre frequency in Hz |
| `eeg` | `eeg_1f_exponent` | `1.1` | Finite, `>= 0` | Positive 1/f aperiodic power-law exponent |
| `eeg` | `eeg_nasal_pac_depth` | `0.0` | Finite, `>= 0` | Nasal-airflow amplitude modulation depth on scalp alpha/beta (default `0.0`) |
| `eeg` | `ieeg_nasal_pac_depth` | `0.0` | Finite, `>= 0` | Nasal-airflow amplitude modulation depth on limbic theta/gamma (default `0.0`) |
| `eeg` | `eeg_qrs_bleed_uv` | `18.0` | Finite, `>= 0` | Beat-locked cardiac QRS peak amplitude on scalp EEG in µV |
| `eeg` | `eeg_blink_uv` | `32.0` | Finite, `>= 0` | Concurrent blink artefact peak on scalp EEG in µV (EOG peak fixed at 51 µV; rate uses `pupil_blink_rate_per_min`) |
| `eeg` | `eeg_co2_alpha_shift_hz_per_mmhg` | `-0.08` | Finite | Linear shift in alpha frequency per mmHg change in arterial PaCO₂ |

---

## CLI flags and output files (opt-in adapters)

```sh
phrenic simulate --out demo --preset quiet_rest --duration-s 120 --bp --spo2 --imu --eda --resp-emg --eeg
```

| Sensor | CLI flag | Output CSV | Returned keys and units |
| :--- | :--- | :--- | :--- |
| `bp` | `--bp` | `bp.csv` | `bp_time_s` (`s`), `bp_mmhg` (`mmHg`), `bp_sbp_mmhg` (`mmHg`), `bp_dbp_mmhg` (`mmHg`), `bp_map_mmhg` (`mmHg`) |
| `spo2` | `--spo2` | `spo2.csv` | `spo2_time_s` (`s`), `spo2_pct` (`%`), `spo2_true_pct` (`%`), `pao2_mmhg` (`mmHg`) |
| `imu` | `--imu` | `imu.csv` | `imu_time_s` (`s`), `imu_acc_ap_m_s2` (`m/s²`), `imu_acc_si_m_s2` (`m/s²`), `imu_gyro_pitch_deg_s` (`deg/s`) |
| `eda` | `--eda` | `eda.csv` | `eda_time_s` (`s`), `eda_us` (`µS`), `eda_tonic_us` (`µS`), `eda_phasic_us` (`µS`) |
| `resp_emg` | `--resp-emg` | `resp_emg.csv` | `emg_time_s` (`s`), `resp_emg_uv` (`µV`), `resp_emg_env_uv` (`µV`) |
| `eeg` | `--eeg` | `eeg.csv` | `eeg_time_s` (`s`), `eeg_uv` (`µV`), `eog_uv` (`µV`), `ieeg_uv` (`µV`), `eeg_alpha_hz_inst` (`Hz`) |

---

## References

- Birn, R. M., Smith, M. A., Jones, T. B., & Bandettini, P. A. (2008). The respiration response function: The temporal dynamics of fMRI signal fluctuations related to changes in respiration. *NeuroImage*, 40(2), 644-654. https://doi.org/10.1016/j.neuroimage.2007.11.059
- Guy, E. F. S., Knopp, J., Lerios, T., & Chase, J. G. (2023). Pressure, flow, and dynamic thoraco-abdominal circumferences data for adults breathing under CPAP therapy (version 1.0.0). *PhysioNet*. https://doi.org/10.13026/25q9-y416
- Severinghaus, J. W. (1979). Simple, accurate equations for human blood O2 dissociation computations. *Journal of Applied Physiology*, 46(3), 599-602.
- Calibration cohorts from the [HARP archive](https://huggingface.co/datasets/brain-body-cognition/harp-public): [UCDDB](https://physionet.org/content/ucddb/1.0.0/), [BIDMC](https://physionet.org/content/bidmc/1.0.0/), [BOAS (`ds005555`)](https://github.com/OpenNeuroDatasets/ds005555), [CapnoBase](https://doi.org/10.5683/SP2/NLB8IT), and [von Lühmann Dataset I](https://pmc.ncbi.nlm.nih.gov/articles/PMC7550457/), alongside VitalDB, PSG-IPA, CAP, MULPA, Synchrony, BBBD, and Tobii `ds007537` recordings processed through [HARP](https://github.com/brain-body-cognition/harp).
