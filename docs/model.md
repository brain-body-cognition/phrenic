# Respiratory Simulation Model

`phrenic` models breathing in the forward direction: it starts from one underlying physiological trajectory and generates paired recordings across airway, chest-wall, cardiac, and neuroimaging sensors on shared clocks. Known breath timing, volume, and mechanical state make it clear which waveform features come from the body and which come from measurement hardware.

This page covers the structure of the simulator and the mechanisms it models. You can also try the [interactive breathing simulator](https://brain-body-cognition.github.io/phrenic/) in a browser, read the [Optical fNIRS Sensor](fnirs.md), [Pupil Sensor](pupil.md), and [Cardiopulmonary, Autonomic & EEG Sensors](sensors.md) guides, or work through [Simulating lung mechanics and coupled breathing sensors](tutorials/lung-mechanics-and-sensors.md). For recovering breathing from recorded fMRI, fNIRS, MEG, ECG, belts, or spirometry, see the sister package [`neuroresp`](https://github.com/brain-body-cognition/neuroresp).

---

## Architecture

The package lives in `src/phrenic/` and keeps respiratory physiology strictly separate from measurement hardware. Every module runs in pure NumPy and SciPy (with no neuroimaging, `scikit-learn`, or `torch` dependencies), and each sensor adapter reads only the physical variable its real instrument responds to.

```mermaid
flowchart LR
    D["Breath drive<br/>analytic lobes, quiet-rest P_mus,<br/>or external P_mus"] --> C
    subgraph Core["Lung & chest-wall core (mechanics.py, drive.py)"]
        C["Nonlinear Rohrer-RC lung (1 or 2 units)<br/>+ Konno-Mead chest wall"]
    end
    C --> G["Two-pool gas exchange (gas.py)<br/>alveolar & arterial CO₂ -> BOLD"]
    G --> S["Shared PhysiologicalState<br/>flow (fast/slow), volume, P_mus,<br/>PaCO₂, heartbeats, chest-wall volumes"]
    R["Real calibrated airflow<br/>(simulate_sensors_from_flow)"] --> S
    subgraph Sensors["Forward sensor layer (sensors.py, fnirs.py, pupil.py, cardiopulm.py, neuro_autonomic.py, registry.py)"]
        S --> A["Airway & gas<br/>flow, pressure, CO₂ capnogram, thermistor"]
        S --> B["Chest wall<br/>dual DC RIP, AC belt, impedance"]
        S --> K["Cardiac<br/>shared beat clock → ECG & PPG"]
        S --> M["Neuroimaging<br/>MRI B0 shifts, BOLD RRF, MEG coils, fNIRS optics"]
        S --> P["Eye tracking<br/>pupil diameter, hippus, blinks"]
        S --> CP["Cardiopulmonary & motion (opt-in)<br/>arterial BP, SpO₂, head IMU"]
        S --> NA["Autonomic & electrophysiology (opt-in)<br/>EDA, resp EMG, EEG/EOG/iEEG"]
    end
```

Two waveform engines and five downstream entry points share this core:

- **`analytic` engine (default):** Builds smooth, volume-balanced flow lobes with exact zero-flow pauses. Useful for unit tests, quickstarts, and showing hardware artefacts against clean landmarks.
- **`mechanics` engine:** Drives a mechanical lung and two-compartment chest wall with inspiratory muscle effort, producing asymmetric flow, passive recoil, dynamic hyperinflation, and ribcage-abdomen phase lag.
- **External drive (`solve_lung_mechanics`):** Accepts any custom inspiratory effort curve directly, bypassing the built-in drive generator.
- **Real-airflow replay (`simulate_sensors_from_flow`):** Takes a recorded calibrated spirometry trace, optionally removes slow baseline drift, and passes it through the chest-wall split and sensor adapters.
- **Sensor-array replay (`replay_sensor_array`):** Anchors the breathing clock to one recorded sensor (airflow, belt, dual RIP, capnogram, or ECG) and draws 5th–95th percentile envelopes for the remaining sensors, with optional age, sex, height, and BMI priors (`replay.py`).
- **Two-pool CO₂ and BOLD model (`simulate_two_pool_co2`):** Tracks alveolar CO₂ and a slower blood-and-tissue store from airway flow beyond dead space, producing continuous arterial PaCO₂ and a delayed cortical BOLD trace (`gas.py`).
- **Typed pipeline and inverse modelling (`simulate`, `simulate_batch`, `register_sensor`, `SimulationPosterior`):** Separates `Physiology`, `Protocol`, and `Hardware` around a shared `PhysiologicalState`, adds custom sensor registration, and provides age-free and demographic priors (`priors.py`) alongside local-linear inverse inference (`inverse.py`). See [Custom Sensors & Inference](sbi-and-extensibility.md).

---

## How the lung and chest-wall core works

The mechanics engine models quiet resting tidal breathing with passive expiration through three linked steps: neural drive, airway mechanics, and chest-wall movement.

### 1. Quiet-rest drive and interruptions

During quiet breathing, the diaphragm and ribcage muscles contract smoothly to draw air in, then relax gradually over the start of expiration. In healthy adults, this post-inspiratory braking slows early elastic recoil so peak expiratory flow arrives partway through expiration, followed by pure passive emptying and a brief quiet pause before the next breath (Albanese et al., 2016; Bates, 2009).

Resting breathing also wanders from breath to breath and across minutes. Neighbouring breaths share modest timing persistence (`ar1_phi`, default 0.25) and stronger depth persistence (`ar1_phi_depth`, default 0.50), while a slow drift (`drift_amp_frac`) produces minute-scale waves in ventilation across longer runs. Inspiratory effort shape (`insp_drive_exp`, default 0.60) controls inspiratory peak timing (`tPTIF/Ti`) and plateau flatness separately from airway resistance.

Planted events follow simple physical rules. Sighs deepen one breath, lengthen its expiratory pause, and make the following breath slightly shallower. Peak breath holds and brief swallows (~0.6 s) close the glottis, holding flow at zero while lung volume stays trapped, then reopen smoothly so elastic recoil resumes without a step.

By default, peak inspiratory effort scales automatically to keep steady-state tidal volume at `vt_l`, as a controller defending ventilation under modest load would. Passing `peak_pmus_cmh2o` holds effort fixed so changes in resistance or compliance alter delivered tidal volume directly.

### 2. Airway resistance and lung compliance

Once inspiratory effort builds, airflow depends on two opposing physical forces: airway resistance slows air moving in and out, while the elastic recoil of the lungs and chest wall pulls volume back toward rest (Otis et al., 1956; Mead, 1961; Bates, 2009). Together, resistance and compliance set the passive emptying time constant of the lung. Stiff, low-compliance lungs hold less air for a given effort and empty quickly; high-resistance or highly compliant lungs empty slowly with a long tapering tail.

Small airways also narrow during expiration as lung volume falls toward rest. Raising expiratory resistance (`exp_resistance_ratio`) and low-volume narrowing (`volume_resistance_slope`) produces the main resting signs of mild-to-moderate bronchoconstriction: peak expiratory flow arrives earlier (lower `tPTEF/Te`), the flow-volume loop scoops inward near the bottom of the breath, and the end-expiratory pause shrinks. When passive emptying outlasts the gap before the next breath, air stays trapped at end expiration and resting lung volume climbs, producing dynamic hyperinflation (`end_exp_volume_l` > 0).

### 3. Ribcage and abdomen movement

A belt around the chest or abdomen tracks wall movement across one region, whereas a spirometer measures total air passing through the mouth and nose. Following the classic two-compartment Konno-Mead model (Konno & Mead, 1967), the simulator splits total lung volume into separate ribcage and abdominal bands whose sum equals total lung volume at every sample.

Posture shifts how much each compartment carries, from abdomen-heavier breathing when supine to ribcage-heavier breathing when seated. A small time lag between the two compartments (`rc_ab_lag_s`) opens a realistic Konno-Mead loop and shifts each individual band's peak slightly ahead of or behind airway zero-flow. Paired calibrated DC RIP bands cancel that exchange when summed and recover lung-volume timing, while a single belt keeps the chest-wall turnaround offset. During sustained glottic holds, the internal phase lag settles to zero so both bands stay flat.

---

## Forward sensor layer

The table below summarises how each layer turns lung and chest-wall state into an instrument signal.

| Layer | Observed signal feature | Mechanism in the simulator |
| :--- | :--- | :--- |
| **Lung & drive core** | Asymmetric emptying, lower tPTEF/Te, dynamic hyperinflation | Passive RC recoil, post-inspiratory braking, and expiratory or low-volume resistance |
| **Lung & drive core** | Post-sigh pause, swallows, minute-scale waves | Breath-to-breath persistence, slow drift, sigh recovery, and glottic closures |
| **Chest-wall core** | Single-belt turnaround offset against airway zero-flow | Ribcage-abdomen phase exchange whose sum conserves total lung volume |
| **Airway adapter** | Distorted nasal cannula shape, oral-leak drop, zero offset | Quadratic flow-to-pressure response on `(1 − oral_leak_frac) · Q` plus noise, leaving total flow and chest-wall movement unchanged |
| **Capnography adapter** | Square-wave CO2, EtCO2 level, tubing lag, shark-fin slope | Branched dead-space washout with tunable `etco2_mmhg`, two-unit emptying (`ventilation_heterogeneity`), and sidestream delay (`capno_delay_s`) |
| **Thermistor adapter** | Rounded sleep-lab trace with phase lag | First-order thermal lag (`thermistor_tau_s` ≈ 0.7 s) that smooths flow shape while keeping breath rate |
| **Belt adapter** | Hold decay, clipped sighs, flat dropouts | Single abdominal band through an AC high-pass filter, upper-rail clipping, and loose-strap freezes |
| **DC RIP & motion** | Slight strap creep on holds; fidget spikes on MRI, MEG, PPG | Mild viscoelastic drift and ~3 mL cardiac ripple on DC RIP when `noise_level > 0`; `motion_intervals_s` injects non-respiratory movement into MRI, MEG, PPG, and impedance |
| **Thoracic impedance adapter** | Bedside respiratory trace with cardiac ripple | Ribcage excursion plus beat-locked systolic dips from the shared cardiac clock |
| **Cardiac adapters** | RSA, ~0.1 Hz Mayer waves, inspiratory pulse-height dips | Shared beat clock modulated by lung volume and Mayer waves, driving QRS-modulated ECG (Moody et al., 1985; Yasuma & Hayano, 2004) and finger PPG with `ppg_pwa_scale` pulsus paradoxus, dynamic PTT, and baseline wander (Charlton et al., 2017) |
| **MEG head-coil adapter** | Small AP and pitch nodding with postural drift | Volume-coupled `meg_chpi_ap_mm` and lagged `meg_chpi_pitch_deg`, plus small ballistocardiographic pulses |
| **MRI adapter** | Slow-TR aliasing and scan-polarity sign flips | Total lung volume scaled to signed phase-encoding shift (Raj et al., 2001; Power et al., 2019), sampled on whole-volume (1/TR) and sub-TR shot clocks |
| **BOLD CO2 adapter** | Delayed cortical BOLD dip 8–15 s after deep sighs | Rolling 6 s respiratory variation (RV) convolved with the Birn et al. (2008) Respiration Response Function on the volume clock |
| **Optical fNIRS adapter** | Short/long HbO, HbR, natural-log OD, and relative intensity with cardiac pulse, Mayer waves, and slow CO2 | Two-layer scalp and cortical model driven by arterial beats, fast expansion, Mayer waves, and 6.5 s delayed PaCO2, mixed by `fnirs_short_mm / fnirs_long_mm` and projected through Prahl modified Beer-Lambert optics (`fnirs.py`; see [Optical fNIRS Sensor](fnirs.md)) |
| **Pupil adapter** | Clean and observed pupil diameter (mm) with expiration-peaking breath wave, hippus, slow drift, and blink dropouts | Normalised expansion plus flow lead, shared Mayer-wave hippus, and smoothed tidal-depth drift convolved with a Hoeks-Levelt gamma iris kernel (1.1 s peak), optional sigh pulse, and Poisson blinks with separate post-blink rebound (`pupil.py`; see [Pupil Sensor](pupil.md)) |
| **Arterial BP adapter (opt-in)** | Continuous arterial waveform with dicrotic notch plus SBP, DBP, and MAP envelopes (mmHg) | Beat-locked PCHIP pulse template driven by `state.beats_s`, shared Mayer waves, inspiratory systolic dip, and `arterial_stiffness` pulse-pressure scaling (`cardiopulm.py`; see [Cardiopulmonary, Autonomic & EEG Sensors](sensors.md)) |
| **Pulse oximetry adapter (opt-in)** | Arterial PO₂ (mmHg) plus clean and quantized delayed SpO₂ (%) | Well-mixed alveolar O₂ store replenished by realised fresh flow beyond dead space, Severinghaus dissociation curve, 0.8 s / 1.0 s mixing and probe lags, and peripheral transit delay (`spo2_delay_s = 12` s) |
| **Head IMU adapter (opt-in)** | Dynamic gravity-removed AP/SI head acceleration (m/s²) and pitch rate (deg/s) | Tidal volume tilt and airflow pitch rate combined with ECG-locked biphasic BCG pulses and shared `motion_intervals_s` fidget bursts (`cardiopulm.py`) |
| **EDA adapter (opt-in)** | Observed, tonic, and phasic skin conductance (µS) | Slow tonic level from smoothed `depth_drift` plus Bateman bi-exponential SCRs (1.5 s rise, 8.0 s decay) triggered by realised sighs, breath holds, and cues (`neuro_autonomic.py`) |
| **Respiratory EMG adapter (opt-in)** | Raw surface respiratory EMG and clean effort envelope (µV) | `emg_gain_uv_per_cmh2o * sqrt(max(P_mus, 0))` modulating a 20 to 100 Hz motor-unit carrier plus QRS ECG bleed; preserves effort during obstructive apnoea and drops during central apnoea |
| **Scalp EEG, EOG & iEEG adapter (opt-in)** | Phenomenological scalp EEG, EOG, limbic iEEG (µV), and instantaneous alpha frequency (Hz) | Single-channel 0.5 to 35 Hz 1/f + alpha + beta scalp spectrum with QRS bleed, shared EOG/scalp blinks, slow PaCO₂ alpha slowing, and tunable nasal-gated PAC (default `0.0` scalp, `0.35` limbic theta/gamma) |

`simulate_sensors_from_flow()` reuses these same adapters on recorded spirometry, passing real airflow straight through the Konno-Mead split and any chosen hardware artefacts.

---

## Physiological dimensions and simulator parameters

Parameters are grouped into five physiological domains so it is clear which sensors can observe each trait. Single belts, MRI field shifts, and ECG track pace, timing variability, slow depth waves, and cardiac coupling. Absolute tidal volume, direct airway flow shape, airway load, expired CO2, and nasal-versus-oral route mostly require airflow, dual RIP, or capnography.

| Domain | Physiological dimension | `phrenic` parameter(s) | Primarily observable in |
| :--- | :--- | :--- | :--- |
| **Rhythm & timing** | Breathing pace | `rate_bpm` | All respiratory sensors (within scanner TR Nyquist limits) |
| **Rhythm & timing** | Breath-to-breath timing irregularity | `rate_sd_bpm` | Airflow, belts, sub-TR MRI |
| **Rhythm & timing** | Adjacent-breath timing persistence | `ar1_phi` | Multi-minute airflow and unclipped belts |
| **Volume & depth** | Tidal volume and depth variability | `vt_l`, `vt_cv`, `ar1_phi_depth` | Calibrated airflow and DC RIP (relative variability in unclipped belts) |
| **Volume & depth** | Slow depth waves (0.01-0.05 Hz) | `drift_amp_frac` | Unclipped belts, DC RIP, airflow, BOLD RRF |
| **Volume & depth** | Sighs and post-sigh recovery | `sigh_times_s`, `sigh_scale`, `post_sigh_pause_s`, `post_sigh_scale` | Airflow, DC RIP, unclipped belts, BOLD RRF |
| **Airway contour & mechanics** | Inspiratory duty cycle and drive magnitude | `duty_cycle`, `peak_pmus_cmh2o` | Calibrated airflow and nasal pressure |
| **Airway contour & mechanics** | Inspiratory peak timing and flatness | `insp_drive_exp` | Direct airflow and nasal cannula pressure (largely belt-blind) |
| **Airway contour & mechanics** | Expiratory braking and airway load | `braking_tau_s`, `resistance_cmh2o_s_l`, `compliance_l_cmh2o`, `exp_resistance_ratio`, `volume_resistance_slope` | Calibrated airflow, flow-volume loops, and within-person load shifts |
| **Airway contour & mechanics** | Ribcage-abdomen sharing and phase | `rc_fraction`, `rc_ab_lag_s` | Dual-band DC RIP (paired with airflow for volume calibration) |
| **Gas & breathing route** | Expired gas level and dead space | `etco2_mmhg`, `dead_space_l` | Mainstream and sidestream capnography |
| **Gas & breathing route** | Ventilation heterogeneity | `ventilation_heterogeneity` | Capnography Phase III slope (weakly resolved by flow alone) |
| **Gas & breathing route** | Nasal vs oral breathing route | `oral_leak_frac` | Paired nasal cannula pressure versus chest-wall RIP or total flow |
| **Cardiorespiratory coupling** | Respiratory sinus arrhythmia (RSA) and Mayer waves | `heart_rate_bpm`, `rsa_amp_bpm`, `mayer_amp_bpm` | ECG, finger PPG, and optical fNIRS beat intervals paired with breathing |
| **Cardiorespiratory coupling** | Peripheral pulse-wave amplitude (PWA) | `ppg_pwa_scale` | Finger PPG and optical fNIRS arterial pulse height (distinct from heart-rate RSA) |

By default, quiet-rest runs stay open-loop (`chemo_gain = 0` and `cue_strength = 0`). When you want feedback or experimental perturbations, `Physiology` and `Protocol` also support closed-loop CO₂ chemoreflex control (`chemo_gain > 0`), inhaled CO₂ blocks (`inspired_co2_blocks_s`), active expiratory holds (`exp_active_hold_frac`), causal cue-coupled timing (`cue_times_s`, `cue_strength`), and arterial-stiffness scaling on finger PPG (`arterial_stiffness`).

---

## Comparison with real quiet-rest human recordings

To check how closely the simulator matches real resting breathing, we compared `model="analytic"`, `preset="quiet_rest"`, and `preset="mild_bronchoconstriction"` (matched to the cohort median rate of 12.5 breaths/min and 0.40 L tidal volume) against all 30 adults breathing normally at 0 cmH2O in the open-access PhysioNet CPAP dataset (Guy et al., 2023; 100 Hz calibrated Venturi airflow with simultaneous chest and abdominal circumference bands).

![Direct overlay of simulated and real quiet-rest breath shapes across 30 adults](figures/sim_vs_real_overlay.png)

*Figure 1. Phase-aligned average breath shapes across 30 real quiet-rest adults (blue median with 25–75% IQR and 10–90% envelope) overlaid with `analytic` (dashed grey), `mechanics: quiet_rest` (teal), and `mechanics: mild_bronchoconstriction` (orange). Panels show normalised airway flow (A), lung volume (B), tidal flow–volume loops (C), and normalised ribcage versus abdomen excursion (D).*

Across inspiration (0–40% of the cycle), `quiet_rest` tracks the real human median closely in both flow and volume, whereas the symmetric `analytic` wave peaks too late. On expiration, `quiet_rest` matches peak expiratory timing and the end-expiratory pause, but its passive recoil peak is sharper and taller than the CPAP cohort (−1.47 vs. −0.73 relative to the inspiratory peak). Two effects account for that difference: real subjects flatten quiet expiration through laryngeal and muscular braking, and the CPAP Venturi mask adds apparatus resistance and a low-flow deadband. In `mild_bronchoconstriction`, elevated low-volume resistance and two-unit heterogeneity pull peak expiratory flow earlier and scoop the low-volume tail.

![Empirical distribution check across six breath-shape and chest-wall metrics](figures/sim_vs_real_distributions.png)

*Figure 2. Six breath-shape and thoracoabdominal metrics extracted with `neuroresp.analyse_airflow()` across all 30 real CPAP adults (blue dots; open circles mark the two participants with self-reported controlled asthma) alongside `analytic`, `mechanics: quiet_rest`, and `mechanics: mild_bronchoconstriction`.*

Across the 30 adults, `quiet_rest` falls inside the empirical interquartile range for inspiratory and expiratory peak timing (`tPTIF/Ti` and `tPTEF/Te`), end-expiratory pause fraction, and chest–abdomen phase (abdomen leading ribcage). The main gap is expiratory contour flatness (0.54 vs. real median 0.70), which comes from the sharper passive recoil peak in Figure 1. Both participants with controlled asthma fall inside the healthy resting range on every metric, so presets label mechanical states directly.

### Calibration status across model components and sensors

| Component / sensor | Current basis | Open calibration TODO |
| :--- | :--- | :--- |
| **Quiet-rest airflow & dual RIP (`quiet_rest`)** | Checked against 30 quiet-rest adults in PhysioNet CPAP (`0cmH2O_norm`; Guy et al., 2023) on `tPTIF/Ti`, `tPTEF/Te`, flatness, pauses, and Konno-Mead phase | Check seated posture (`seated_rest`) and breath-to-breath AR(1) / OU slow drift against longer multi-minute rest and overnight recordings |
| **Bronchoconstriction presets (`mild/moderate`)** | Textbook tidal mechanics (Otis et al., 1956; Bates, 2009) reproducing lower `tPTEF/Te`, hyperinflation, and shark-fin emptying | Calibrate against paired tidal spirometry and RIP recordings from acutely bronchoconstricted participants |
| **Nasal cannula pressure & AC scanner belt** | Standard quadratic pressure law and first-order high-pass with rail clipping and loose-strap dropouts | Check cannula low-flow deadband, oral leak attenuation, and real belt noise and stiction spectra |
| **Capnogram (`capnogram_mmhg`)** | A 0.20 s mixing time gives 10–90% expiratory upstrokes of 0.50 s during spontaneous breathing and 0.58 s during controlled ventilation, close to 0.53 and 0.58 s across 42 [CapnoBase recordings](https://doi.org/10.5683/SP2/NLB8IT) | Separating airway washout from sampling-line delay requires synchronised flow |
| **Sleep thermistor (`thermistor`)** | Textbook ~0.7 s first-order thermal lag | Check thermal lag constant and amplitude distortion against paired polysomnography thermistor and nasal-pressure recordings |
| **Chest ECG (`ecg`)** | QRS tilt, RSA, and ~0.1 Hz Mayer waves checked against `neuroresp meg` (sister package) rate recovery | Calibrate age-stratified QRS-modulation depth and Mayer-wave variance against resting ECG across the adult lifespan |
| **Finger PPG (`ppg`)** | Textbook systolic/dicrotic template with RSA, `P_mus`-linked pulsus paradoxus, and dynamic PTT | Check pulse-amplitude modulation across instruments and recording conditions |
| **Thoracic impedance** | Beat-locked cardiac ripple coefficient (0.025 Ω) calibrated to a 6.6% median ripple across 18 usable [BIDMC bedside records](https://physionet.org/content/bidmc/1.0.0/) | The monitor gives a relative ripple target; absolute impedance gain depends on hardware and electrode placement |
| **MEG head coils (`meg_chpi_*`)** | Volume-coupled AP shift, lagged pitch nodding, micro-BCG, and slow postural drift | Calibrate displacement-per-litre gains, phase offsets, and fidget bursts against Elekta cHPI and CTF HLC MEG cohorts |
| **fMRI PE shift & delayed BOLD (`mri_*`, `bold_rv_rrf`)** | Ideal signed B0 PE displacement on dual clocks + rolling 6 s RV convolved with Birn et al. (2008) RRF | Uncalibrated idealised imaging traces; omit 3D registration noise, head-motion mixing, and regional BOLD heterogeneity |
| **Optical fNIRS (`fnirs_*`)** | Fast/slow HbO, HbR, and mOD ranges plus HbO-HbR phase shifts checked against MULPA (57 adults), von Lühmann Dataset I (12 to 14 adults), and DOMRIBrain (25 paired optical/CO2 runs); optical head-PPG recovery tested across 2 to 50 Hz resampling | Observed short-to-long HbR phase and amplitudes vary strongly by montage and wavelength (treat `fnirs_short_long_hbr_lag_deg` as a sweepable distribution rather than a universal constant); DOMRIBrain slow EtCO2 lag correlations were weak (`r = 0.06` to `0.15`), so the 6.5 s CO2 delay remains an explicit model parameterisation |
| **Pupil diameter (`pupil_*`)** | Expiration-peaking breath harmonic replicated across Synchrony 2 (0.49%, 27 adults) and BBBD 4 (0.42%, 34 adults; both > 199/199 circular-shift surrogates); physical baseline 4.06 mm [3.26-5.20 mm] from Tobii Glasses (`ds007537`, 29 adults); post-blink rebound from BBBD 4 | Sigh-specific dilation (Synchrony +2.44% at 1.25 s) did not replicate in BBBD, so `pupil_sigh_frac` defaults to `0.0`; conditioning pupil on breathing and heart rate did not improve held-out TEPR SNR (Synchrony 0.450 to 0.448; BBBD movie correlation 0.523 to 0.521); millimetre breath amplitude combines cohorts and omits luminance and task reflexes |
| **Arterial blood pressure (`bp_*`)** | HARP-calibrated against 29 perioperative VitalDB arterial-line cases (28 with simultaneous capnography): 119/61 mmHg (MAP 84, pulse pressure 56 mmHg), Mayer RMS 0.67 SBP / 0.37 MAP mmHg, inspiratory systolic dip 3.3 mmHg extreme-to-extreme | Perioperative operative-care cohort with unresolved ventilation mode; healthy awake resting mmHg baseline remains uncalibrated (von Lühmann thumb pressure lacks mmHg units) |
| **Pulse oximetry (`spo2_*`, `pao2_mmhg`)** | HARP-calibrated across BOAS wake (97%, n = 21), PSG-IPA (1 pp step, 0.20 pp stable fluctuation, n = 20), and UCDDB/PSG-IPA desaturation nadirs (11 to 12 s post-event lag, 2.0 to 2.5 pp trace drops); Severinghaus O₂ dissociation curve | Baseline differs markedly across awake rest (97 to 100%) and overnight sleep cohorts (92.6 to 95.0%); single well-mixed lung store omits V/Q shunt and altitude physiology |
| **Head IMU (`imu_*`)** | HARP-calibrated against 40 resting head-mounted recordings in MULPA (respiratory 0.016 m/s² and 0.16 deg/s; ECG-locked BCG 0.0074 m/s² vs 0.023 total cardiac band; 36-person movement bursts 0.27 m/s² and 3.7 deg/s) | Head-mounted placement only; HARP had no chest accelerometer or gyroscope recordings, so chest-IMU gains remain uncalibrated |
| **Electrodermal activity (`eda_*`)** | Literature-parameterised tonic level (4.0 µS), Bateman SCR kernel (1.5 s rise, 8.0 s decay), and event SCR amplitudes (0.25 to 0.45 µS) | Not empirically calibrated from HARP cohorts; omits site-specific scaling, thermal drift, and spontaneous non-specific SCR bursts |
| **Respiratory surface EMG (`resp_emg_*`)** | Literature-parameterised effort envelope (`6.0 * sqrt(max(P_mus, 0))` µV), 20 to 100 Hz motor-unit carrier, and 40 µV QRS bleed | Not empirically calibrated from HARP cohorts; single scalar effort channel omits diaphragm vs intercostal timing and electrode-motion artefacts |
| **Scalp EEG, EOG & limbic iEEG (`eeg_*`, `eog_uv`, `ieeg_uv`)** | Clean scalp wake spectrum (10 µV 0.5 to 35 Hz RMS, 1/f exponent 1.1, alpha 10.1 Hz / 3.3 µV, beta 3.4 µV) and blink peaks (51 µV EOG, 32 µV scalp) anchored to BOAS wake (n = 40; cross-checked on Rybář n = 12); QRS bleed (18 µV) anchored to PSG-IPA wake (n = 20) | Explicitly phenomenological single-channel model (not a multi-channel dipole, head-model, or neural-mass simulator); scalp nasal PAC defaults to strict null `0.0`; limbic `ieeg_uv` amplitudes and `-0.08` Hz/mmHg CO₂ alpha slope are illustrative |

---

## Where `phrenic` fits

In pure NumPy and SciPy, `phrenic` generates a two-minute multi-sensor recording in roughly 200 ms. That puts it between whole-body clinical engines (built for ICU ventilation and haemodynamics) and periodic psychophysiology signal generators (built for quick peak-detector tests without lung mechanics or imaging artefacts).

| Capability | `phrenic` | Clinical and ICU engines (e.g. Pulse, BioGears, SIMSPIRE) | Signal generators (e.g. NeuroKit2) | Anatomy and ventilator apps |
| :--- | :--- | :--- | :--- | :--- |
| Spontaneous lung, chest-wall, and CO₂ physics | Yes | Strong | No (periodic templates) | Varies |
| Coupled wearable, cardiopulmonary, autonomic, MRI/MEG/fNIRS, EEG, and pupil sensors with faults | Yes | Limited (clinical monitors) | Partial (no mechanics or imaging) | No |
| Fast Python batch runs, inverse inference, and sensor replay | Yes | Heavy (C++ or clinical focus) | Forward signals only | No |
| Free interactive browser companion | Yes | Rare | No | Paid or closed apps |
| ICU mechanical ventilation and full haemodynamics | Out of scope | Strong | No | Strong (ventilator apps) |

## Scope and limits

The mechanics engine is built for quiet resting breathing, with a few explicit boundaries:

- **Tidal rest with passive expiration:** Elevated-resistance presets represent mild-to-moderate resting tidal bronchoconstriction. Forced spirometry (FEV1/FVC dynamic airway collapse) and severe exacerbations with active abdominal expiration lie outside scope.
- **Mechanical regimes:** Presets label resting mechanical states (supine rest, seated rest, mild and moderate resting bronchoconstriction) directly, since well-controlled asthma often looks normal at quiet rest.
- **Open-loop sleep presets and passive Starling airway:** Sleep presets (`cheyne_stokes`, `obstructive_apnoea`) use prescribed rhythmic modulation and occlusion windows rather than collapsible-airway Starling dynamics, and closed-loop CO₂ chemoreflex feedback (`chemo_gain > 0`) omits hypoxic (O₂) drive.
- **Simplified imaging and vascular hardware:** Synthetic MRI, PPG, and fNIRS traces omit 3D image-registration noise, arterial-tree compliance, regional BOLD heterogeneity, wavelength-specific DPF differences, multi-channel cap geometry, and optode motion spikes. Optical phase and amplitude parameters represent montage-dependent ranges, and the 6.5 s optical CO2 delay is not yet empirically locked.
- **Resting pupil scope:** The pupil adapter models resting respiratory phase coupling (~0.45%), hippus, slow drift, optional sigh impulses (off by default), and blink dropouts, omitting pupillary light reflexes, accommodation, gaze-angle foreshortening, and cognitive evoked responses. Across held-out task and movie cohorts, conditioning pupil diameter on breathing and heart rate did not improve TEPR SNR.
- **Opt-in cardiopulmonary, autonomic, and electrophysiology boundaries:** Default arterial pressure targets reflect perioperative VitalDB arterial lines (unresolved ventilation mode) rather than a healthy awake mmHg standard; IMU calibration covers head placement only because HARP lacked chest IMU recordings; `eda` and `resp_emg` are literature-parameterised; and `eeg` / `ieeg` is an explicitly phenomenological single-channel spectral and artefact model (not a multi-channel dipole, volume-conduction, or neural-mass simulator) with scalp nasal PAC defaulting to `0.0`.

---

## Appendix: Equations and solver details

For reference, the exact expressions implemented in `mechanics.py`, `drive.py`, `gas.py`, `sensors.py`, `fnirs.py`, `pupil.py`, `cardiopulm.py`, `neuro_autonomic.py`, and `registry.py` are:

- **Inspiratory muscle pressure P_mus(t):** For normalised inspiratory time u = t / Ti in [0, 1], effort rises briskly and rounds smoothly into peak inspiration as 0.5 · P_max · (1 − cos(π · u^p)), where p = `insp_drive_exp` (default 0.60). Over early expiration s = t − Ti in [0, T_brake], where T_brake = min(Te, 2.5 · `braking_tau_s`), optional active hold (`exp_active_hold_frac`) maintains P_max over `hold_s = min(0.8 · T_brake, exp_active_hold_frac · T_brake)` before tapering as 0.5 · P_max · (1 + cos(π(s − hold_s) / (T_brake − hold_s))), then stays at zero for s ≥ T_brake.
- **Causal cue-coupled timing and closed-loop CO₂:** When `cue_strength > 0` and a cue falls in a breath, only post-braking expiration after cue onset is nudged toward `cue_target_phase`, leaving pre-cue muscle pressure untouched. When `chemo_gain > 0`, a causal two-pool alveolar/tissue CO₂ state (with baseline resting CO₂ production fixed from baseline ventilation) feeds delayed, first-order smoothed PaCO₂ back into breath amplitude; `Protocol.inspired_co2_blocks_s` raises inspired CO₂ in both the controller and capnogram.
- **Quiet-rest variability:** Breath-to-breath timing and depth innovations follow stationary AR(1) processes with coefficients `ar1_phi` (default 0.25) and `ar1_phi_depth` (default 0.50). Slow drift evolves across breaths as a stationary Ornstein-Uhlenbeck process with a 50 s correlation time, scaled by `drift_amp_frac` (inactive when `vt_cv` or `rate_sd_bpm` is zero).
- **Equation of motion:** P_mus(t) = R_eff(V, Q) · Q(t) + R2 · |Q(t)| · Q(t) + V(t) / C, with dV/dt = Q(t), where R_eff(V, Q) = R_phase · (1 + `volume_resistance_slope` · exp(−max(V, 0) / 0.22)) and R_phase equals R1 during inspiration (P_mus − V/C ≥ 0) and R1 · `exp_resistance_ratio` during expiration. When R2 = 0, `braking_tau_s` = 0, and R_eff is constant, passive expiration reduces to exact exponential decay with τ = R1 · C.
- **Numerical integration and glottic opening:** Volume is integrated using fourth-order Runge-Kutta sub-stepping scaled to at least 500 Hz and 20 steps per minimum R · C time constant. Glottic closures set a conductance factor g(t) = 0, reopening over a 60 ms raised-cosine ramp, and output flow is evaluated algebraically as g(t) · Q(P_mus − V/C).
- **Konno-Mead chest-wall split:** V_rc(t) = f_rc · V(t) + u(t) and V_ab(t) = (1 − f_rc) · V(t) − u(t), where u(t) relaxes toward f_rc · (1 − f_rc) · `rc_ab_lag_s` · Q(t) with time constant max(0.06 s, 0.5 · |`rc_ab_lag_s`|), ensuring V_rc + V_ab = V at every sample.
- **Two-unit parallel lung heterogeneity:** When `ventilation_heterogeneity` h > 0, compliance splits into two parallel units (C/2 each) sharing P_mus(t) and glottic conductance, with fast branch resistance 2·R1·(1 − 0.72·h) and slow branch resistance 2·R1·(1 + 2.20·h) plus weighted expiratory narrowing. As h → 0, total volume V_fast + V_slow and total flow Q_fast + Q_slow collapse identically to the single-unit equation.
- **Airway pressure and AC belt:** Nasal pressure is sign(Q) · Q² + 0.1 plus Gaussian noise; the AC belt passes the scaled abdominal compartment through a first-order high-pass filter with cutoff `ac_highpass_hz`, followed by optional upper-rail clipping and loose-strap flatlines.
- **Capnography, thermistor, impedance, MEG coils, and BOLD RRF:** Capnography advects CO₂ through a 1D branched anatomical dead space (`dead_space_l`: 40% shared trachea, 30% fast branch, 30% slow branch) with 0.20 s mixing and `capno_delay_s` tubing delay. The thermistor applies a first-order low-pass filter (`thermistor_tau_s`). Thoracic impedance scales V_rc with beat-locked systolic dips, MEG head coils couple V to AP shift and lagged pitch with gentle drift, and `bold_rv_rrf` convolves rolling 6 s RV with the Birn et al. (2008) RRF on `mri_vol_time_s`.
- **Two-layer optical fNIRS (`fnirs_from_state`):** Evaluates superficial (`shallow`) and cortical (`cortex`) HbO/HbR responses from beat-locked arterial pulses (peaking 0.19 s post-R-peak, 95% HbO / 5% HbR, pulse height scaled by `1 - 0.16 * ppg_pwa_scale * expansion`, 0.48× in cortex), analytic high-passed lung expansion, `fnirs_mayer_scale`-scaled Mayer waves, and 6.5 s delayed, 2 s Gaussian-smoothed `paco2_mmhg`. Cortical gains are calibrated from the 8/35 mm reference mixture with fast short-to-long HbR phase shift `fnirs_short_long_hbr_lag_deg`, re-mixed as `long = (short/long) * shallow + (1 - short/long) * cortex`, projected to natural-log `ΔOD` using Prahl decadic molar extinction coefficients multiplied by `ln(10) * 1e-6 * (distance_mm / 10) * fnirs_dpf`, and converted to relative intensities `exp(-ΔOD + noise)` with OD noise SD `noise_level * 0.001`.
- **Pupil diameter (`pupil_from_state`):** Forms a physiology-clock fractional drive from normalised expansion `e(t) = 2 * (V(t) - v_floor) / vt_l - 1` with a flow lead `r(t) = e(t) + 0.55 * 2 * Q(t) / vt_l` scaled by `pupil_resp_frac / 1.10`, plus `pupil_hippus_frac * mayer(t)` and `pupil_drift_frac * drift(t)` (breath-held `depth_drift` passed through a 0.035 Hz first-order low-pass filter, or a random-phase 0.025 Hz sinusoid in analytic runs). Convolves `drive - drive[0]` with a 5 s unit-area Hoeks-Levelt gamma kernel `h(u) = (u / 1.1)^10.1 * exp(10.1 * (1 - u / 1.1))`, resamples onto `pupil_time_s` at `pupil_fs_hz`, optionally adds `pupil_sigh_frac * h(t - (start + 0.15))` for each realised sigh window, and scales by `pupil_baseline_mm * (1 + fraction)` to produce `pupil_true_mm`. Homogeneous Poisson blinks (`pupil_blink_rate_per_min / 60` Hz) mask `pupil_diameter_mm` to `NaN` over `clip(N(0.15, 0.03), 0.08, 0.24)` s (stored in `pupil_blink_mask`) and add a post-blink rebound `pupil_baseline_mm * (0.009 * exp(-0.5 * ((age - 0.75) / 0.18)^2) - 0.010 * exp(-0.5 * ((age - 1.25) / 0.30)^2))` from lid reopening to 2.75 s post-onset.
- **Arterial blood pressure (`bp_from_state`):** Evaluates a unit-amplitude PCHIP arterial pulse template `_PULSE(u)` with a dicrotic notch on fractional beat phase between consecutive anchors in `state.beats_s`. Beat systolic envelopes combine `bp_dbp_mmhg + (bp_sbp_mmhg - bp_dbp_mmhg) * (1 + 0.12 * max(0, arterial_stiffness - 1))` with Mayer waves `bp_mayer_mmhg * mayer` and inspiratory dips `-0.57 * bp_resp_dip_mmhg * expansion`; diastolic envelopes receive `((0.37 / 0.67) - _PULSE_MEAN) / (1 - _PULSE_MEAN)` of the Mayer shift and `0.2` of the respiratory dip. Continuous pressure `diastolic + (systolic - diastolic) * _PULSE(phase)` receives Gaussian noise with SD `10 * noise_level` mmHg, and `bp_map_mmhg = diastolic + (systolic - diastolic) * _PULSE_MEAN`.
- **Pulse oximetry (`spo2_from_state`):** Inverts the Severinghaus curve `S(P) = 100 * (P^3 + 150*P) / (P^3 + 150*P + 23400)` to find resting arterial PO₂ matching `spo2_baseline_pct`. Integrates a well-mixed alveolar O₂ store (`v_alv_l`, inspired gradient 55 mmHg, quiet resting uptake from `(0.50 - 0.15) * 14 / 60` L/s, 60 s blood-store buffering) driven by realised fresh alveolar flow `_fresh_alveolar_flow(flow, fs, dead_space_l)`, applies 0.8 s arterial mixing and 1.0 s probe-averaging first-order lags, shifts saturation by `spo2_delay_s` onto `spo2_time_s` (`spo2_true_pct`), adds Gaussian noise (`20 * noise_level` pp SD), rounds to `spo2_quantize_pct`, and clips to `[50, 100]%`.
- **Head-mounted IMU (`imu_from_state`):** Combines tidal tilt `(V - median(V)) / 0.17` (unit vector `(0.96, 0.28)` in AP/SI scaled by `imu_resp_acc_m_s2`), biphasic beat-locked BCG recoil (`exp(-0.5 * ((age - 0.21) / 0.075)^2) - exp(-0.5 * ((age - 0.43) / 0.075)^2)`, unit vector `(0.28, 0.96)`, scaled by `imu_bcg_acc_m_s2 / 0.45`), and movement bursts (`motion_latent / 1.15`, unit vector `(0.8, 0.6)`, scaled by `imu_fidget_peak_m_s2`), plus Gaussian noise (`0.1 * noise_level` m/s²). Pitch angular velocity combines `imu_resp_gyro_deg_s * (Q / 0.26)` with `(3.7 / 0.27) * burst` and `noise_level` deg/s noise.
- **Electrodermal activity (`eda_from_state`):** Sums a nonnegative tonic level `max(0, eda_tonic_us + eda_drift_us * drift)` (using 0.035 Hz low-passed `depth_drift` or a 0.025 Hz sinusoid) with unit-peak Bateman SCR kernels `exp(-age / 8.0) - exp(-age / 1.5)` triggered at realised sighs (`eda_sigh_scr_us`), breath-hold onsets (`eda_hold_scr_us`), and cues (`eda_cue_scr_us`), plus 0.01 µS Gaussian noise.
- **Respiratory muscle EMG (`resp_emg_from_state`):** Computes the muscular effort envelope `emg_gain_uv_per_cmh2o * sqrt(max(P_mus, 0))` on `emg_time_s`, multiplies by a unit-RMS 20 to 100 Hz FFT band-limited noise carrier, adds 0.5 µV Gaussian noise, and injects beat-locked QRS complexes scaled by `emg_ecg_bleed_uv`.
- **Phenomenological scalp EEG, EOG & limbic iEEG (`eeg_from_state`):** Computes instantaneous alpha frequency `clip(eeg_alpha_hz + eeg_co2_alpha_shift_hz_per_mmhg * (paco2 - etco2_mmhg), 0, fs / 2)` and nasal airflow drive `(1 - oral_leak_frac) * clip(Q / mean_insp_flow, -1, 1)`. Synthesises 0.5 to 35 Hz scalp activity from a `1 / f^(eeg_1f_exponent / 2)` shaped noise spectrum split into background (`sqrt(max(0, broad^2 - alpha^2 - beta^2))`), alpha (`eeg_alpha_uv`), and beta (`eeg_beta_uv`) components with multiplicative nasal gating `max(0, 1 + eeg_nasal_pac_depth * nasal)` on alpha and beta; adds beat-locked QRS (`eeg_qrs_bleed_uv`) and shared Poisson Gaussian blinks (55 ms SD; 51 µV on `eog_uv`, `eeg_blink_uv` on `eeg_uv`). Synthesises `ieeg_uv` as `(8 * theta[4-8 Hz] + 4 * gamma[35-75 Hz]) * max(0, 1 + ieeg_nasal_pac_depth * nasal)`.

---

## References

- Albanese, A., Cheng, L., Ursino, M., & Chbat, N. W. (2016). An integrated mathematical model of the human cardiopulmonary system: model development. *American Journal of Physiology-Heart and Circulatory Physiology*, 310(7), H899–H921. https://doi.org/10.1152/ajpheart.00230.2014
- Bates, J. H. T. (2009). *Lung Mechanics: An Inverse Modeling Approach*. Cambridge University Press. https://doi.org/10.1017/CBO9780511627156
- Birn, R. M., Smith, M. A., Jones, T. B., & Bandettini, P. A. (2008). The respiration response function: The temporal dynamics of fMRI signal fluctuations related to changes in respiration. *NeuroImage*, 40(2), 644–654. https://doi.org/10.1016/j.neuroimage.2007.11.059
- Charlton, P. H., Bonnici, T., Tarassenko, L., Clifton, D. A., Beale, R., & Watkinson, P. J. (2017). Extraction of respiratory signals from the electrocardiogram and photoplethysmogram: technical and physiological determinants. *Physiological Measurement*, 38(5), 669–690. https://doi.org/10.1088/1361-6579/aa670e
- Guy, E. F. S., Knopp, J., Lerios, T., & Chase, J. G. (2023). Pressure, flow, and dynamic thoraco-abdominal circumferences data for adults breathing under CPAP therapy (version 1.0.0). *PhysioNet*. https://doi.org/10.13026/25q9-y416
- Hoeks, B., & Levelt, W. J. M. (1993). Pupillary dilation as a measure of attention: a quantitative system analysis. *Behavior Research Methods, Instruments, & Computers*, 25(1), 16–26. https://doi.org/10.3758/BF03204445
- Konno, K., & Mead, J. (1967). Measurement of the separate volume changes of rib cage and abdomen during breathing. *Journal of Applied Physiology*, 22(3), 407–422. https://doi.org/10.1152/jappl.1967.22.3.407
- Mead, J. (1961). Mechanical properties of lungs. *Physiological Reviews*, 41(2), 281–330. https://doi.org/10.1152/physrev.1961.41.2.281
- Moody, G. B., Mark, R. G., Zoccola, A., & Mantero, S. (1985). Derivation of respiratory signals from multi-lead ECGs. *Computers in Cardiology*, 12, 113–116.
- Otis, A. B., McKerrow, C. B., Bartlett, R. A., Mead, J., McIlroy, M. B., Selverstone, N. J., & Radford, E. P. (1956). Mechanical factors in distribution of pulmonary ventilation. *Journal of Applied Physiology*, 8(4), 427–443. https://doi.org/10.1152/jappl.1956.8.4.427
- Power, J. D., Lynch, C. J., Silver, B. M., Dubin, M. J., Martin, A., & Jones, R. M. (2019). Distinctions among real and apparent respiratory motions in human fMRI data. *NeuroImage*, 201, 116041. https://doi.org/10.1016/j.neuroimage.2019.116041
- Prahl, S. (1999). Tabulated molar extinction coefficient for hemoglobin in water. Oregon Medical Laser Center. https://omlc.org/spectra/hemoglobin/summary.html
- Raj, D., Anderson, A. W., & Gore, J. C. (2001). Respiratory effects in human functional magnetic resonance imaging due to bulk susceptibility changes. *Physics in Medicine and Biology*, 46(12), 3331–3340. https://doi.org/10.1088/0031-9155/46/12/318
- Schaefer, M., Mathôt, S., Lundqvist, M., Lundström, J. N., & Arshamian, A. (2025). The pupillary respiratory-phase response: pupil size is smallest around inhalation onset and largest during exhalation. *The Journal of Physiology*, 603(6), 1607–1625. https://doi.org/10.1113/JP287205
- Severinghaus, J. W. (1979). Simple, accurate equations for human blood O2 dissociation computations. *Journal of Applied Physiology*, 46(3), 599-602.
- Yasuma, F., & Hayano, J.-I. (2004). Respiratory sinus arrhythmia: Why does the heartbeat synchronize with respiratory rhythm? *Chest*, 125(2), 683–690. https://doi.org/10.1378/chest.125.2.683

