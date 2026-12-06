# Cardiopulmonary, Autonomic, and Electrophysiology Sensors

`phrenic` 0.5.0 adds six pure-Python, opt-in sensor adapters across two modules (`cardiopulm.py` and `neuro_autonomic.py`) driven by the same shared `PhysiologicalState` as the rest of the simulator:

- **Cardiopulmonary and motion (HARP-calibrated):** arterial blood pressure (`"bp"`), pulse oximetry (`"spo2"`), and head-mounted IMU (`"imu"`).
- **Autonomic and electrophysiology:** electrodermal activity (`"eda"`), respiratory muscle surface EMG (`"resp_emg"`), and phenomenological scalp EEG, EOG, and limbic iEEG (`"eeg"`).

All six sensors are registered in `SENSOR_REGISTRY` under `OPT_IN_SENSORS`. Leaving `Hardware.sensors=None` continues to render the 13 default sensors without changing existing pipelines or runtime, while listing any opt-in sensor in `Hardware.sensors`, passing its flag to `simulate_respiration()`, or passing its CLI flag enables it cleanly.

---

## Quickstart

### Python API

Pass the sensors you want in `Hardware.sensors` to render them from one shared breathing and cardiac trajectory:

```python
from phrenic import Hardware, Physiology, Protocol, simulate

person = Physiology.from_preset("quiet_rest", rate_bpm=14.0, oral_leak_frac=0.0)
protocol = Protocol(
    duration_s=120.0,
    fs=50.0,
    sigh_times_s=(30.0,),
    hold_intervals_s=((70.0, 15.0),),
    cue_times_s=(100.0,),
)
hardware = Hardware(
    sensors=("bp", "spo2", "imu", "eda", "resp_emg", "eeg"),
    motion_intervals_s=((50.0, 4.0),),
    eeg_nasal_pac_depth=0.0,   # strict null default on scalp EEG
    ieeg_nasal_pac_depth=0.35, # nasal-gated theta/gamma modulation on limbic iEEG
)

sim = simulate(person, protocol, hardware, seed=1)
```

For quick scripts using `simulate_respiration()`, pass any combination of `bp=True`, `spo2=True`, `imu=True`, `eda=True`, `resp_emg=True`, and `eeg=True`:

```python
from phrenic import simulate_respiration

sim = simulate_respiration(
    duration_s=120.0,
    preset="obstructive_apnoea",
    bp=True,
    spo2=True,
    resp_emg=True,
    eeg=True,
    seed=1,
)
```

To sweep hardware settings on the exact same underlying breaths without regenerating the physiology, call any adapter directly on `sim["state"]`:

```python
import numpy as np
from phrenic import Hardware, bp_from_state, eeg_from_state, spo2_from_state

rng = np.random.default_rng(2)
alt_bp = bp_from_state(sim["state"], Hardware(bp_sbp_mmhg=130.0, bp_dbp_mmhg=75.0), rng)
alt_spo2 = spo2_from_state(sim["state"], Hardware(spo2_baseline_pct=94.5, spo2_delay_s=15.0), rng)
alt_eeg = eeg_from_state(sim["state"], Hardware(eeg_nasal_pac_depth=0.15, eeg_qrs_bleed_uv=0.0), rng)
```

### Command-line interface

Pass one or more of `--bp`, `--spo2`, `--imu`, `--eda`, `--resp-emg`, and `--eeg` to `phrenic simulate`:

```sh
phrenic simulate --out demo --preset quiet_rest --duration-s 120 \
  --sigh-times 30 --hold 70:15 --motion 50:4 \
  --bp --spo2 --imu --eda --resp-emg --eeg
```

Each enabled flag writes its own CSV file (`bp.csv`, `spo2.csv`, `imu.csv`, `eda.csv`, `resp_emg.csv`, `eeg.csv`) on that sensor's native clock and records every channel unit inside `metadata.json["units"]`.

---

## Cardiopulmonary and motion sensors (`cardiopulm.py`)

### Arterial blood pressure (`"bp"`, `bp_from_state`)

Renders a continuous arterial pressure waveform (`bp_mmhg`) with a systolic upstroke and dicrotic notch on the descending limb, timed directly to `state.beats_s`, alongside interpolated beat envelopes (`bp_sbp_mmhg`, `bp_dbp_mmhg`, `bp_map_mmhg`). Beat-to-beat pressure carries three shared physiological modulations:

- **Mayer-band vasomotor waves:** Scaled from `state.mayer` by `bp_mayer_mmhg` (default `0.67` mmHg RMS on systolic pressure, with diastolic gain chosen so mean arterial pressure tracks the calibrated `0.37` mmHg target).
- **Inspiratory systolic dip (pulsus paradoxus):** Scaled from thoracic expansion at each beat by `-0.57 * bp_resp_dip_mmhg` (default `bp_resp_dip_mmhg = 3.3` mmHg extreme-to-extreme swing across expiration and inspiration, with diastolic dip at 20% of the systolic shift).
- **Arterial stiffness:** Pulse pressure widens by `1 + 0.12 * max(0, arterial_stiffness - 1)`, sharing `Physiology.arterial_stiffness` with finger PPG.

**Honest calibration caveat (VitalDB perioperative cohort):** Default arterial targets (`119/61` mmHg, mean `84` mmHg, pulse pressure `56` mmHg, Mayer RMS `0.67` systolic / `0.37` MAP mmHg, inspiratory dip `3.3` mmHg extreme-to-extreme) come from 29 perioperative arterial-line cases in VitalDB (28 with simultaneous capnography). Although cases with a recorded neuromuscular-blocker bolus were excluded, ventilation mode remains unresolved in the archive, so these targets reflect stable arterial lines under operative care rather than a healthy awake resting mmHg standard. Simultaneous thumb-pressure recordings in von Lühmann Dataset I (12 usable pulse trains) lack a physical mmHg calibration and therefore do not supply an awake mmHg conversion. Adjust `bp_sbp_mmhg` and `bp_dbp_mmhg` when simulating normotensive awake rest or hypertensive profiles.

### Pulse oximetry (`"spo2"`, `spo2_from_state`)

Models a well-mixed alveolar oxygen store replenished by realised fresh alveolar airflow (airway flow beyond `Physiology.dead_space_l`) against resting metabolic O₂ uptake (anchored to quiet resting ventilation of 4.9 L/min) and buffered by a 60 s blood-store exchange time constant. Because the oxygen balance depends strictly on realised airway flow, breath holds, central apnoeas, and obstructive efforts behind a closed airway all halt fresh oxygen delivery and cause arterial PO₂ (`pao2_mmhg`) to fall.

Arterial PO₂ passes through pulmonary mixing (0.8 s first-order lag), the Severinghaus standard oxygen-haemoglobin dissociation curve, and probe averaging (1.0 s lag) before being shifted by the peripheral transit delay `spo2_delay_s` (default `12.0` s, matching the empirical 11 to 12 s post-event nadir lag in UCDDB and PSG-IPA). `spo2_true_pct` stores the clean delayed saturation, while `spo2_pct` adds Gaussian sensor noise (`20 * noise_level` percentage points SD), rounds to the monitor display step `spo2_quantize_pct` (default `1.0` pp), and clips to `[50, 100]%`.

**Population baseline differences:** Empirical HARP baselines differ by setting: awake BOAS wake epochs sit at 97% (default `spo2_baseline_pct = 97.0`), MULPA awake rest often clips against 100%, BIDMC ICU sits around 97.5%, and overnight sleep-apnoea cohorts sit lower (CAP 95.0%, PSG-IPA 94.5%, UCDDB 92.6%). Set `spo2_baseline_pct` and `spo2_quantize_pct` to match your target recording environment.

### Head-mounted IMU (`"imu"`, `imu_from_state`)

Renders dynamic (gravity-baseline removed) head acceleration along anteroposterior (`imu_acc_ap_m_s2`) and superior-inferior (`imu_acc_si_m_s2`) axes together with pitch angular velocity (`imu_gyro_pitch_deg_s`) at 50 Hz by default. Three components combine cleanly:

- **Respiratory nodding:** Lung volume shifts the gravity projection primarily on the AP axis (unit vector `(0.96, 0.28)` in AP/SI, scaled by `imu_resp_acc_m_s2 = 0.016` m/s²), while airflow drives pitch rate (`imu_resp_gyro_deg_s = 0.16` deg/s).
- **Cardiac ballistocardiography (BCG):** Each beat in `state.beats_s` injects a biphasic ejection-and-recoil pulse oriented primarily along SI (unit vector `(0.28, 0.96)`), scaled to the MULPA ECG-locked target `imu_bcg_acc_m_s2 = 0.0074` m/s² RMS. Using the beat-locked RMS rather than the full 0.7 to 2.5 Hz band RMS (`0.023` m/s²) prevents an unrealistically prominent synthetic heartbeat.
- **Movement bursts:** Shared `state.motion_latent` (or `Hardware.motion_intervals_s`) injects fidget bursts scaled to MULPA's typical peak amplitude (`imu_fidget_peak_m_s2 = 0.27` m/s² and `3.7` deg/s pitch rate).

**Honest calibration caveat (head IMU only; chest IMU uncalibrated):** All IMU defaults are calibrated against 40 resting head-mounted recordings in MULPA (36 with detected movement bursts). The HARP archive contained no chest accelerometer or gyroscope recordings, so a chest-mounted IMU amplitude remains uncalibrated and requires placement-specific measurements rather than reusing head-IMU gains.

---

## Autonomic and electrophysiology sensors (`neuro_autonomic.py`)

### Electrodermal activity (`"eda"`, `eda_from_state`)

Renders skin conductance in microsiemens (`eda_us`) as the sum of a slow tonic level (`eda_tonic_us`), event-locked phasic skin conductance responses (`eda_phasic_us`), and small measurement noise (0.01 µS SD).

- **Tonic level:** Combines `eda_tonic_us` (default `4.0` µS) with `eda_drift_us` (`0.5` µS) driven by the same breathwise `state.depth_drift` arousal process used by the pupil adapter (low-pass filtered at 0.035 Hz, or a 0.025 Hz sinusoid in analytic runs), floored at `0` µS.
- **Phasic SCRs:** Realised sigh onsets (`eda_sigh_scr_us = 0.45` µS), breath-hold onsets (`eda_hold_scr_us = 0.35` µS), and task cues (`eda_cue_scr_us = 0.25` µS) each trigger a unit-peak Bateman bi-exponential response (`exp(-t / 8.0) - exp(-t / 1.5)`, peaking near 3.1 s after onset).

**Calibration status:** Literature-parameterised (standard tonic range and Bateman SCR time constants; not empirically calibrated from HARP cohorts).

### Respiratory muscle surface EMG (`"resp_emg"`, `resp_emg_from_state`)

Renders surface diaphragm or intercostal electromyography (`resp_emg_uv`) alongside its underlying muscular effort envelope (`resp_emg_env_uv`) at 250 Hz by default.

- **Direct mechanical effort coupling:** The clean envelope scales with inspiratory muscle pressure as `emg_gain_uv_per_cmh2o * sqrt(max(P_mus, 0))` and modulates a unit-RMS 20 to 100 Hz motor-unit noise carrier drawn directly on the EMG clock, plus 0.5 µV baseline noise.
- **Obstructive vs central apnoea separation:** Because `resp_emg` reads `state.pmus` rather than realised airway flow, obstructive apnoeas (where respiratory muscles keep pulling against a closed airway) preserve clear EMG bursts while airflow and SpO₂ drop, whereas central apnoeas (such as `cheyne_stokes` pauses or breath holds) drop EMG effort to zero. In `model="analytic"` runs where `P_mus` is not solved mechanically, `simulate_respiration(..., resp_emg=True)` estimates inspiratory effort from elastic recoil and resistive pressure on the same breath.
- **Cardiac QRS contamination:** Adds beat-locked ECG bleed (`emg_ecg_bleed_uv = 40.0` µV default; set to `0.0` for cardiac-free ground truth) so denoising and ECG-gating pipelines can be tested against known effort envelopes.

**Calibration status:** Literature-parameterised (surface diaphragm/parasternal amplitude scaling, 20 to 100 Hz band-limited carrier, and QRS bleed ratio; not empirically calibrated from HARP cohorts).

### Phenomenological scalp EEG, EOG, and limbic iEEG (`"eeg"`, `eeg_from_state`)

Renders a single-channel phenomenological scalp EEG trace (`eeg_uv`), a companion vertical EOG trace (`eog_uv`), a phenomenological limbic intracranial EEG trace (`ieeg_uv`), and the instantaneous alpha frequency (`eeg_alpha_hz_inst`) at 250 Hz by default.

- **Empirical HARP wake spectrum and artefacts (scalp EEG/EOG):** Clean 0.5 to 35 Hz scalp activity combines an aperiodic 1/f background (`eeg_1f_exponent = 1.1`), an alpha component (`eeg_alpha_uv = 3.3` µV RMS near `eeg_alpha_hz = 10.1` Hz), and a beta component (`eeg_beta_uv = 3.4` µV RMS over 13 to 30 Hz) scaled to `eeg_broadband_uv = 10.0` µV total RMS, anchored to BOAS human-scored wake recordings (40 adults). Beat-locked QRS contamination (`eeg_qrs_bleed_uv = 18.0` µV, anchored to mastoid-referenced PSG-IPA wake epochs, 20 adults) and shared Poisson eye-blink transients (`51` µV peak on EOG, `eeg_blink_uv = 32.0` µV on scalp, anchored to BOAS wake; rate set by `Hardware.pupil_blink_rate_per_min`, drawn as an independent event stream from `pupil.py`) are added on the observation clock.
- **Slow PaCO₂ alpha slowing:** Instantaneous alpha frequency shifts linearly with arterial CO₂ around baseline `etco2_mmhg` at `eeg_co2_alpha_shift_hz_per_mmhg = -0.08` Hz/mmHg, so hypercapnia during breath holds or inhaled CO₂ slows alpha slightly and hypocapnia speeds it up.
- **Tunable nasal-airflow-gated phase-amplitude coupling (PAC):** Nasal airflow `(1 - oral_leak_frac) * clip(flow / mean_insp_flow, -1, 1)` modulates oscillatory amplitude multiplicatively. Oral breathing (`oral_leak_frac = 1.0`) or airway occlusion drops the nasal drive cleanly to zero.
  - On **scalp EEG**, `eeg_nasal_pac_depth` defaults to `0.0`, giving a strict null testbed where respiratory artefacts can still enter through cardiac QRS bleed, blinks, or slow CO₂ alpha slowing without assuming direct scalp neural locking. Set a positive value (for example `0.10` to `0.20`) when explicitly running power or recovery simulations for respiratory-locked scalp modulation.
  - On **limbic iEEG**, `ieeg_uv` combines illustrative theta (4 to 8 Hz) and gamma (35 to 75 Hz) bands modulated by `ieeg_nasal_pac_depth = 0.35` by default to represent nasal-respiration-coupled olfactory and limbic activity.

**Honest scope warning (phenomenological model only):** `eeg_from_state` is an explicitly phenomenological single-channel spectral and artefact generator. It is **not** a multi-channel forward dipole model, volume-conduction head model, or biophysical neural-mass network, and its limbic `ieeg_uv` amplitudes and `eeg_co2_alpha_shift_hz_per_mmhg` slope are illustrative rather than HARP-calibrated. Use it to test spectral, PAC, CO₂-drift, and cardiac/ocular artefact pipelines against known respiratory ground truth rather than to infer cortical source localisation or scalp topography.

---

## Configurable `Hardware` parameters

All parameters for the six opt-in sensors live on `Hardware`. Shared `Hardware.noise_level` (default `0.01`) scales measurement noise on `bp` (`10 * noise_level` mmHg SD), `spo2` (`20 * noise_level` pp SD), and `imu` (`0.1 * noise_level` m/s² on acceleration and `noise_level` deg/s on gyro).

### Cardiopulmonary and motion (`bp`, `spo2`, `imu`)

| Sensor | Parameter | Default | Allowed range | Role |
| :--- | :--- | :--- | :--- | :--- |
| `bp` | `bp_fs_hz` | `100.0` | Finite, `> 0` | Arterial pressure sampling rate in Hz |
| `bp` | `bp_sbp_mmhg` | `119.0` | `bp_dbp_mmhg < sbp < inf` | Baseline systolic blood pressure in mmHg |
| `bp` | `bp_dbp_mmhg` | `61.0` | `0 < dbp < bp_sbp_mmhg` | Baseline diastolic blood pressure in mmHg |
| `bp` | `bp_mayer_mmhg` | `0.67` | Finite, `>= 0` | Systolic ~0.1 Hz Mayer-wave RMS amplitude in mmHg |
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
| `eeg` | `eeg_nasal_pac_depth` | `0.0` | Finite, `>= 0` | Nasal-airflow amplitude modulation depth on scalp alpha/beta (strict null default) |
| `eeg` | `ieeg_nasal_pac_depth` | `0.35` | Finite, `>= 0` | Nasal-airflow amplitude modulation depth on limbic theta/gamma |
| `eeg` | `eeg_qrs_bleed_uv` | `18.0` | Finite, `>= 0` | Beat-locked cardiac QRS peak amplitude on scalp EEG in µV |
| `eeg` | `eeg_blink_uv` | `32.0` | Finite, `>= 0` | Concurrent blink artefact peak on scalp EEG in µV (EOG peak fixed at 51 µV; rate uses `pupil_blink_rate_per_min`) |
| `eeg` | `eeg_co2_alpha_shift_hz_per_mmhg` | `-0.08` | Finite | Linear shift in alpha frequency per mmHg change in arterial PaCO₂ |

---

## Output keys, CLI flags, CSV files, and units

| Sensor | CLI flag | Output CSV | Returned keys and units |
| :--- | :--- | :--- | :--- |
| `bp` | `--bp` | `bp.csv` | `bp_time_s` (`s`), `bp_mmhg` (`mmHg`), `bp_sbp_mmhg` (`mmHg`), `bp_dbp_mmhg` (`mmHg`), `bp_map_mmhg` (`mmHg`) |
| `spo2` | `--spo2` | `spo2.csv` | `spo2_time_s` (`s`), `spo2_pct` (`%`), `spo2_true_pct` (`%`), `pao2_mmhg` (`mmHg`) |
| `imu` | `--imu` | `imu.csv` | `imu_time_s` (`s`), `imu_acc_ap_m_s2` (`m/s²`), `imu_acc_si_m_s2` (`m/s²`), `imu_gyro_pitch_deg_s` (`deg/s`) |
| `eda` | `--eda` | `eda.csv` | `eda_time_s` (`s`), `eda_us` (`µS`), `eda_tonic_us` (`µS`), `eda_phasic_us` (`µS`) |
| `resp_emg` | `--resp-emg` | `resp_emg.csv` | `emg_time_s` (`s`), `resp_emg_uv` (`µV`), `resp_emg_env_uv` (`µV`) |
| `eeg` | `--eeg` | `eeg.csv` | `eeg_time_s` (`s`), `eeg_uv` (`µV`), `eog_uv` (`µV`), `ieeg_uv` (`µV`), `eeg_alpha_hz_inst` (`Hz`) |

---

## Calibration basis and honest limits

| Sensor | Basis | Empirical targets [10th to 90th percentiles] | Primary limits |
| :--- | :--- | :--- | :--- |
| **`bp`** | HARP-calibrated (VitalDB, n = 29; capnography subset n = 28) | SBP 119 [103 to 137], DBP 61 [51 to 72], MAP 84 [70 to 92] mmHg; Mayer RMS 0.67 [0.31 to 1.25] SBP and 0.37 [0.20 to 0.86] MAP mmHg; inspiratory dip 3.3 [1.0 to 5.9] mmHg extreme-to-extreme | Perioperative operative-care cohort with unresolved ventilation mode; healthy awake mmHg baseline remains uncalibrated (von Lühmann thumb transducer lacks mmHg units) |
| **`spo2`** | HARP-calibrated (BOAS wake n = 21; PSG-IPA n = 20; UCDDB n = 25; CAP n = 28; BIDMC n = 40; MULPA n = 38) | Awake baseline 97% [96 to 99.6%]; 1 pp display step; stable 1 s fluctuation 0.20 [0.17 to 0.28] pp; apnoea nadir lag 12 [-10 to 16] s after event end (26 [7 to 35] s after onset); trace drop 2.5 [1.2 to 3.7] pp | Baseline varies substantially across awake rest (97 to 100%) and overnight sleep cohorts (92.6 to 95.0%); well-mixed single lung store omits ventilation-perfusion shunt and altitude effects |
| **`imu`** | HARP-calibrated (MULPA head rest n = 40; bursts n = 36) | Respiratory 0.016 [0.011 to 0.039] m/s² and 0.16 [0.11 to 0.35] deg/s; ECG-locked BCG 0.0074 [0.0050 to 0.0136] m/s² (vs 0.023 total cardiac band); burst peak 0.27 [0.18 to 0.60] m/s² and 3.7 [2.6 to 9.6] deg/s | Head-mounted IMU only; HARP had no chest accelerometer or gyroscope recordings, so chest-IMU placement remains uncalibrated |
| **`eda`** | Literature-parameterised | Tonic 4.0 µS; Bateman SCR kernel (1.5 s rise, 8.0 s decay); event SCRs 0.25 to 0.45 µS | Not empirically calibrated from HARP; omits palmar vs distal placement differences, temperature drift, and non-specific spontaneous SCR bursts |
| **`resp_emg`** | Literature-parameterised | Envelope `6.0 * sqrt(max(P_mus, 0))` µV on a 20 to 100 Hz carrier; 40 µV QRS bleed | Not empirically calibrated from HARP; single scalar effort channel omits diaphragm vs intercostal timing differences and electrode-motion artefacts |
| **`eeg` / `ieeg`** | Mixed: HARP-anchored scalp spectrum and artefacts (BOAS wake n = 40; PSG-IPA wake n = 20; Rybář n = 12 cross-check) + phenomenological neural/CO₂/PAC terms | Clean 0.5 to 35 Hz RMS 10 [6.4 to 16.8] µV, 1/f exponent 1.1 [0.68 to 1.39], alpha 10.1 [9.1 to 10.8] Hz / 3.3 [1.7 to 5.9] µV, beta 3.4 [2.2 to 5.4] µV; PSG-IPA QRS 18 [3.6 to 30] µV; EOG blink 51 [41 to 75] µV and scalp blink 32 [22 to 51] µV | Explicitly phenomenological single-channel model (not a multi-channel dipole, head-model, or neural-mass simulator); scalp PAC defaults to strict null `0.0`; limbic `ieeg_uv` amplitudes and `-0.08` Hz/mmHg CO₂ alpha slope are illustrative |

---

## References

- Severinghaus, J. W. (1979). Simple, accurate equations for human blood O2 dissociation computations. *Journal of Applied Physiology*, 46(3), 599-602.
- Calibration cohorts from the [HARP archive](https://huggingface.co/datasets/brain-body-cognition/harp-public): [UCDDB](https://physionet.org/content/ucddb/1.0.0/), [BIDMC](https://physionet.org/content/bidmc/1.0.0/), [BOAS (`ds005555`)](https://github.com/OpenNeuroDatasets/ds005555), and [von Lühmann Dataset I](https://pmc.ncbi.nlm.nih.gov/articles/PMC7550457/), alongside VitalDB, PSG-IPA, CAP, MULPA, and Rybář recordings processed through [HARP](https://github.com/brain-body-cognition/harp).
