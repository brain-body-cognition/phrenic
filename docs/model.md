# Physiological Model

`phrenic` models breathing in the forward direction: it starts from one underlying physiological trajectory (neural drive, lung mechanics, chest-wall movement, blood gas exchange, and cardiac timing) and exposes that shared `PhysiologicalState` to 19 pluggable sensor adapters on synchronised clocks.

This page covers the physiological core, how simulated quiet rest compares against real human spirometry, and the solver equations. For all 19 sensor adapters, entry-point defaults, evidence tiers, parameters, and calibration limits, see [Sensors & Evidence Tiers](sensors.md) (plus the deep-dive guides for [Optical fNIRS](fnirs.md) and [Pupil Diameter](pupil.md)). You can also interact with the closed-loop model live in the [Architecture explainer](https://brain-body-cognition.github.io/phrenic/#mode=architecture) (part of [Phrenic Web](https://brain-body-cognition.github.io/phrenic/)) or work through [Simulating lung mechanics and coupled breathing sensors](tutorials/lung-mechanics-and-sensors.md).

---

## Architecture

The package lives in `src/phrenic/` and keeps respiratory physiology strictly separate from measurement hardware. Every module runs in pure NumPy and SciPy (with no neuroimaging, `scikit-learn`, or `torch` dependencies), and each sensor adapter reads only the physical variable its real instrument responds to.

```mermaid
flowchart LR
    D["Breath drive<br/>analytic lobes, quiet-rest P_mus,<br/>or external P_mus"] --> C
    subgraph Core["Lung & chest-wall core (mechanics.py, drive.py)"]
        C["Nonlinear Rohrer-RC lung (1 or 2 units)<br/>+ Konno-Mead chest wall"]
    end
    C --> G["Two-pool gas exchange (gas.py)<br/>alveolar & arterial CO₂, O₂/SpO₂, BOLD"]
    G -. "opt-in CO₂ chemoreflex<br/>(chemo_gain > 0)" .-> D
    G --> S["Shared PhysiologicalState<br/>flow, volume, P_mus, PaCO₂,<br/>heartbeats, vascular_tone, MAP"]
    S -. "opt-in baroreflex &<br/>CO₂ vasoconstriction" .-> S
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
    Sensors -. "inverse & detection<br/>(landmarks.py, detect.py, hypotheses.py)" .-> I["Landmarks, spontaneous events,<br/>Tier 2 scoring & SBI replay"]
```

Two waveform engines and five downstream entry points share this core:

- **`analytic` engine (default):** Builds smooth, volume-balanced flow lobes with exact zero-flow pauses. Useful for unit tests, quickstarts, and showing hardware artefacts against clean landmarks.
- **`mechanics` engine:** Drives a mechanical lung and two-compartment chest wall with inspiratory muscle effort, producing asymmetric flow, passive recoil, dynamic hyperinflation, and ribcage-abdomen phase lag.
- **External drive (`solve_lung_mechanics`):** Accepts any custom inspiratory effort curve directly, bypassing the built-in drive generator.
- **Real-airflow replay (`simulate_sensors_from_flow`):** Takes a recorded calibrated spirometry trace, optionally removes slow baseline drift, and passes it through the chest-wall split and sensor adapters.
- **Sensor-array replay (`replay_sensor_array`):** Anchors the breathing clock to one recorded sensor (airflow, belt, dual RIP, capnogram, or ECG) and draws 5th–95th percentile envelopes for the remaining sensors, with optional age, sex, height, and BMI priors (`replay.py`).
- **Two-pool CO₂ and BOLD model (`simulate_two_pool_co2`):** Tracks alveolar CO₂ and a slower blood-and-tissue store from airway flow beyond dead space, producing continuous arterial PaCO₂ and a delayed cortical BOLD trace (`gas.py`).
- **Typed pipeline and inverse modelling (`simulate`, `simulate_batch`, `register_sensor`, `SimulationPosterior`):** Separates `Physiology`, `Protocol`, and `Hardware` around a shared `PhysiologicalState`, adds custom sensor registration, and provides age-free and demographic priors (`priors.py`) alongside local-linear inverse inference (`inverse.py`). See [Custom Sensors & Inference](sbi-and-extensibility.md).
- **Landmarking, event detection, and Tier 2 hypothesis scoring (`extract_landmarks`, `annotate_respiration`, `refine_with_forward_model`):** Extracts breath landmarks and cardiac-RSA polarity (`landmarks.py`), detects voluntary holds, sighs, and tapering bursts (`detect.py`), and scores competing forward-model hypotheses on clipped breaths, AC-belt flats, and bursts (`hypotheses.py`). See [Detection & Landmarks](detection.md).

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

Once the lung, chest-wall, gas-exchange, and heartbeat core produces `PhysiologicalState`, every instrument signal is generated by an independent adapter registered in `SENSOR_REGISTRY`. `simulate_sensors_from_flow()` passes recorded calibrated spirometry through the same chest-wall split and core sensor adapters.

See [Sensors & Evidence Tiers](sensors.md) for the complete 19-sensor master table, entry-point defaults, evidence tiers, configurable `Hardware` parameters, and sensor-specific limits.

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

By default, quiet-rest runs stay open-loop (`chemo_gain = 0`, `cue_strength = 0`, `baroreflex_gain_bpm_per_mmhg = 0`, and `symp_vasoconstriction_gain = 0`). When you want closed-loop feedback or experimental perturbations, `Physiology` and `Protocol` support causal breath-by-breath CO₂ chemoreflex control (`chemo_gain > 0`), inhaled CO₂ blocks (`inspired_co2_blocks_s`), active expiratory holds (`exp_active_hold_frac`), causal cue-coupled timing (`cue_times_s`, `cue_strength`), arterial-stiffness scaling on finger PPG (`arterial_stiffness`), and an opt-in arterial baroreflex and sympathetic vasoconstriction loop (`baroreflex_gain_bpm_per_mmhg`, `symp_vasoconstriction_gain`) sharing `vascular_tone`, `map_mmhg`, and `pulse_pressure_mmhg` across ECG, BP, and PPG.

---

## Comparison with real quiet-rest human recordings

To check how closely the simulator matches real resting breathing, we compared `model="analytic"`, `preset="quiet_rest"`, and `preset="mild_bronchoconstriction"` (matched to the cohort median rate of 12.5 breaths/min and 0.40 L tidal volume) against all 30 adults breathing normally at 0 cmH2O in the open-access PhysioNet CPAP dataset (Guy et al., 2023; 100 Hz calibrated Venturi airflow with simultaneous chest and abdominal circumference bands).

![Direct overlay of simulated and real quiet-rest breath shapes across 30 adults](figures/sim_vs_real_overlay.png)

*Figure 1. Phase-aligned average breath shapes across 30 real quiet-rest adults (blue median with 25–75% IQR and 10–90% envelope) overlaid with `analytic` (dashed grey), `mechanics: quiet_rest` (teal), and `mechanics: mild_bronchoconstriction` (orange). Panels show normalised airway flow (A), lung volume (B), tidal flow–volume loops (C), and normalised ribcage versus abdomen excursion (D).*

Across inspiration (0–40% of the cycle), `quiet_rest` tracks the real human median closely in both flow and volume, whereas the symmetric `analytic` wave peaks too late. On expiration, `quiet_rest` matches peak expiratory timing and the end-expiratory pause, but its passive recoil peak is sharper and taller than the CPAP cohort (−1.47 vs. −0.73 relative to the inspiratory peak). Two effects account for that difference: real subjects flatten quiet expiration through laryngeal and muscular braking, and the CPAP Venturi mask adds apparatus resistance and a low-flow deadband. In `mild_bronchoconstriction`, elevated low-volume resistance and two-unit heterogeneity pull peak expiratory flow earlier and scoop the low-volume tail.

![Empirical distribution check across six breath-shape and chest-wall metrics](figures/sim_vs_real_distributions.png)

*Figure 2. Six breath-shape and thoracoabdominal metrics extracted with `neuroresp.analyse_airflow()` across all 30 real CPAP adults (blue dots; open circles mark the two participants with self-reported controlled asthma) alongside `analytic`, `mechanics: quiet_rest`, and `mechanics: mild_bronchoconstriction`.*

Across the 30 adults, `quiet_rest` falls inside the empirical interquartile range for inspiratory and expiratory peak timing (`tPTIF/Ti` and `tPTEF/Te`), end-expiratory pause fraction, and chest–abdomen phase (abdomen leading ribcage). The main gap is expiratory contour flatness (0.54 vs. real median 0.70), which comes from the sharper passive recoil peak in Figure 1. Both participants with controlled asthma fall inside the healthy resting range on every metric, so presets label mechanical states directly.

### Core calibration status

- **Quiet-rest airflow and dual RIP (`quiet_rest`):** Mean breath shape, peak timing (`tPTIF/Ti`, `tPTEF/Te`), end-expiratory pause, and Konno-Mead phase are checked against 30 resting adults in PhysioNet CPAP (`0cmH2O_norm`; Guy et al., 2023), and `quiet_rest` uses widened resting variability (`rate_sd_bpm = 2.0`, `vt_cv = 0.12`) matched to multi-cohort HARP breath-interval benchmarks. Seated posture (`seated_rest`) and longer-window AR(1) dynamics remain active calibration targets.
- **Bronchoconstriction presets (`mild/moderate`):** Parameterised from textbook tidal mechanics (Otis et al., 1956; Bates, 2009); paired tidal spirometry and RIP recordings from acutely bronchoconstricted participants remain an open calibration target.
- **All 19 sensor adapters:** Per-sensor evidence tiers, calibration settings, and open limits are maintained in [Sensors & Evidence Tiers](sensors.md) and stored in `SENSOR_SPECS`.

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
- **Prescribed sleep events and CO₂-only chemoreflex:** Sleep presets (`cheyne_stokes`, `obstructive_apnoea`) use prescribed rhythmic modulation and occlusion windows (omitting collapsible-airway Starling mechanics), and closed-loop CO₂ feedback (`chemo_gain > 0`) omits hypoxic (O₂) drive.
- **Sensor-level approximations:** Each forward sensor adapter has its own calibration scope and omissions (such as missing strap drift, perioperative blood-pressure baselines, montage-dependent fNIRS phase, or single-channel EEG spectra). See [Sensors & Evidence Tiers](sensors.md), [Optical fNIRS](fnirs.md), and [Pupil Diameter](pupil.md) for the full sensor-by-sensor breakdown.

---

## Appendix: Equations and solver details

For reference, the exact expressions implemented in `mechanics.py`, `drive.py`, `gas.py`, `sensors.py`, `fnirs.py`, `pupil.py`, `cardiopulm.py`, `neuro_autonomic.py`, and `registry.py` are:

- **Inspiratory muscle pressure P_mus(t):** For normalised inspiratory time u = t / Ti in [0, 1], effort rises briskly and rounds smoothly into peak inspiration as 0.5 · P_max · (1 − cos(π · u^p)), where p = `insp_drive_exp` (default 0.60). Over early expiration s = t − Ti in [0, T_brake], where T_brake = min(Te, 2.5 · `braking_tau_s`), optional active hold (`exp_active_hold_frac`) maintains P_max over `hold_s = min(0.8 · T_brake, exp_active_hold_frac · T_brake)` before tapering as 0.5 · P_max · (1 + cos(π(s − hold_s) / (T_brake − hold_s))), then stays at zero for s ≥ T_brake.
- **Causal cue-coupled timing, closed-loop CO₂, and opt-in vascular baroreflex:** When `cue_strength > 0` and a cue falls in a breath, only post-braking expiration after cue onset is nudged toward `cue_target_phase`, leaving pre-cue muscle pressure untouched. When `chemo_gain > 0`, a causal breath-by-breath two-pool alveolar/tissue CO₂ loop feeds delayed, smoothed PaCO₂ directly into each breath's inspiratory drive; `Protocol.inspired_co2_blocks_s` raises inspired CO₂ in both the controller and capnogram. When `symp_vasoconstriction_gain > 0` or `baroreflex_gain_bpm_per_mmhg > 0`, rising PaCO₂ elevates shared peripheral `vascular_tone` and `map_mmhg`, driving finger PPG vasoconstriction/PTT shortening and delayed baroreflex heart-rate slowing across ECG, BP, and PPG (leaving runs unchanged when both gains are `0.0`).
- **Quiet-rest variability:** Breath-to-breath timing and depth innovations follow stationary AR(1) processes with coefficients `ar1_phi` (default 0.25) and `ar1_phi_depth` (default 0.50). Slow drift evolves across breaths as a stationary Ornstein-Uhlenbeck process with a 50 s correlation time, scaled by `drift_amp_frac` (inactive when `vt_cv` or `rate_sd_bpm` is zero).
- **Equation of motion:** P_mus(t) = R_eff(V, Q) · Q(t) + R2 · |Q(t)| · Q(t) + V(t) / C, with dV/dt = Q(t), where R_eff(V, Q) = R_phase · (1 + `volume_resistance_slope` · exp(−max(V, 0) / 0.22)) and R_phase equals R1 during inspiration (P_mus − V/C ≥ 0) and R1 · `exp_resistance_ratio` during expiration. When R2 = 0, `braking_tau_s` = 0, and R_eff is constant, passive expiration reduces to exact exponential decay with τ = R1 · C.
- **Numerical integration and glottic opening:** Volume is integrated using fourth-order Runge-Kutta sub-stepping scaled to at least 500 Hz and 20 steps per minimum R · C time constant. Glottic closures set a conductance factor g(t) = 0, reopening over a 60 ms raised-cosine ramp, and output flow is evaluated algebraically as g(t) · Q(P_mus − V/C).
- **Konno-Mead chest-wall split:** V_rc(t) = f_rc · V(t) + u(t) and V_ab(t) = (1 − f_rc) · V(t) − u(t), where u(t) relaxes toward f_rc · (1 − f_rc) · `rc_ab_lag_s` · Q(t) with time constant max(0.06 s, 0.5 · |`rc_ab_lag_s`|), ensuring V_rc + V_ab = V at every sample.
- **Two-unit parallel lung heterogeneity:** When `ventilation_heterogeneity` h > 0, compliance splits into two parallel units (C/2 each) sharing P_mus(t) and glottic conductance, with fast branch resistance 2·R1·(1 − 0.72·h) and slow branch resistance 2·R1·(1 + 2.20·h) plus weighted expiratory narrowing. As h → 0, total volume V_fast + V_slow and total flow Q_fast + Q_slow collapse identically to the single-unit equation.
- **Airway pressure and AC belt:** Nasal pressure is sign(Q) · Q² + 0.1 plus Gaussian noise; the AC belt passes the scaled abdominal compartment through a first-order high-pass filter with cutoff `ac_highpass_hz`, followed by optional upper-rail clipping and loose-strap flatlines.
- **Capnography, thermistor, impedance, MEG coils, and BOLD RRF:** Capnography advects CO₂ through a 1D branched anatomical dead space (`dead_space_l`: 40% shared trachea, 30% fast branch, 30% slow branch) with 0.20 s mixing and `capno_delay_s` tubing delay. The thermistor applies a first-order low-pass filter (`thermistor_tau_s`). Thoracic impedance scales V_rc with beat-locked systolic dips, MEG head coils couple V to AP shift and lagged pitch with gentle drift, and `bold_rv_rrf` convolves rolling 6 s RV with the Birn et al. (2008) RRF on `mri_vol_time_s`.
- **Two-layer optical fNIRS (`fnirs_from_state`):** Evaluates superficial (`shallow`) and cortical (`cortex`) HbO/HbR responses from beat-locked arterial pulses (peaking 0.19 s post-R-peak, 95% HbO / 5% HbR, pulse height scaled by `1 - 0.16 * ppg_pwa_scale * expansion`, 0.48× in cortex), analytic high-passed lung expansion, `fnirs_mayer_scale`-scaled Mayer waves, and 6.5 s delayed, 2 s Gaussian-smoothed `paco2_mmhg`. Cortical gains are calibrated from the 8/35 mm reference mixture with fast short-to-long HbR phase shift `fnirs_short_long_hbr_lag_deg`, re-mixed as `long = (short/long) * shallow + (1 - short/long) * cortex`, projected to natural-log `ΔOD` using Prahl decadic molar extinction coefficients multiplied by `ln(10) * 1e-6 * (distance_mm / 10) * fnirs_dpf`, and converted to relative intensities `exp(-ΔOD + noise)` with OD noise SD `noise_level * 0.001`.
- **Pupil diameter (`pupil_from_state`):** Forms a physiology-clock fractional drive from normalised expansion `e(t) = 2 * (V(t) - v_floor) / vt_l - 1` with a flow lead `r(t) = e(t) + 0.55 * 2 * Q(t) / vt_l` scaled by `pupil_resp_frac / 1.10`, plus `pupil_hippus_frac * mayer(t)` and `pupil_drift_frac * drift(t)` (breath-held `depth_drift` passed through a 0.035 Hz first-order low-pass filter, or a random-phase 0.025 Hz sinusoid in analytic runs). Convolves `drive - drive[0]` with a 5 s unit-area Hoeks-Levelt gamma kernel `h(u) = (u / 1.1)^10.1 * exp(10.1 * (1 - u / 1.1))`, resamples onto `pupil_time_s` at `pupil_fs_hz`, optionally adds `pupil_sigh_frac * h(t - (start + 0.15))` for each realised sigh window, and scales by `pupil_baseline_mm * (1 + fraction)` to produce `pupil_true_mm`. Homogeneous Poisson blinks (`pupil_blink_rate_per_min / 60` Hz) mask `pupil_diameter_mm` to `NaN` over `clip(N(0.15, 0.03), 0.08, 0.24)` s (stored in `pupil_blink_mask`) and add a post-blink rebound `pupil_baseline_mm * (0.009 * exp(-0.5 * ((age - 0.75) / 0.18)^2) - 0.010 * exp(-0.5 * ((age - 1.25) / 0.30)^2))` from lid reopening to 2.75 s post-onset.
- **Arterial blood pressure (`bp_from_state`):** Evaluates a unit-amplitude piecewise-cubic (PCHIP) arterial pulse template `_PULSE(u)` with a dicrotic notch on fractional beat phase between consecutive anchors in `state.beats_s`. Baseline systolic envelopes combine `bp_dbp_mmhg + (bp_sbp_mmhg - bp_dbp_mmhg) * (1 + 0.12 * max(0, arterial_stiffness - 1))` with a 0.05 Hz sixth-order Butterworth slow peripheral-resistance drift (`6.0 * sosfilt(butter(6, 0.05), slow)`), Mayer waves (`(bp_mayer_mmhg / 0.67) * mayer`), and inspiratory dips (`-0.57 * bp_resp_dip_mmhg * expansion`); diastolic envelopes receive the same slow resistance drift, `((0.37 / 0.67) - _PULSE_MEAN) / (1 - _PULSE_MEAN)` of the Mayer shift, and `0.2` of the respiratory dip. When the autonomic vascular loop is active, `bp_from_state` reads the coupled `state.map_mmhg` and `state.pulse_pressure_mmhg` directly (`diastolic = map - _PULSE_MEAN * pulse_pressure`, `systolic = diastolic + pulse_pressure`). Continuous pressure `diastolic + (systolic - diastolic) * _PULSE(phase)` receives Gaussian noise with SD `10 * noise_level` mmHg.
- **Pulse oximetry (`spo2_from_state`):** Inverts the Severinghaus curve `S(P) = 100 * (P^3 + 150*P) / (P^3 + 150*P + 23400)` to find resting arterial PO₂ matching `spo2_baseline_pct`. Integrates a well-mixed alveolar O₂ store (`v_alv_l`, inspired gradient 55 mmHg, quiet resting uptake from `(0.50 - 0.15) * 14 / 60` L/s, 60 s blood-store buffering) driven by realised fresh alveolar flow `_fresh_alveolar_flow(flow, fs, dead_space_l)`, applies 0.8 s arterial mixing and 4.0 s oximeter probe-averaging first-order lags, shifts saturation by `spo2_delay_s` onto `spo2_time_s` (`spo2_true_pct`), filters Gaussian optical noise (`20 * noise_level` pp SD) through the same 4.0 s probe lag before rounding to `spo2_quantize_pct`, and clips to `[50, 100]%`.
- **Head-mounted IMU (`imu_from_state`):** Combines tidal tilt `(V - median(V)) / 0.17` (unit vector `(0.96, 0.28)` in AP/SI scaled by `imu_resp_acc_m_s2`), biphasic beat-locked BCG recoil (`exp(-0.5 * ((age - 0.21) / 0.075)^2) - exp(-0.5 * ((age - 0.43) / 0.075)^2)`, unit vector `(0.28, 0.96)`, scaled by `imu_bcg_acc_m_s2 / 0.45`), and movement bursts (`motion_latent / 1.15`, unit vector `(0.8, 0.6)`, scaled by `imu_fidget_peak_m_s2`), plus Gaussian noise (`0.1 * noise_level` m/s²). Pitch angular velocity combines `imu_resp_gyro_deg_s * (Q / 0.26)` with `(3.7 / 0.27) * burst` and `noise_level` deg/s noise.
- **Electrodermal activity (`eda_from_state`):** Sums a nonnegative tonic level `max(0, eda_tonic_us + eda_drift_us * drift)` (using 0.035 Hz low-passed `depth_drift` or a 0.025 Hz sinusoid) with unit-peak Bateman SCR kernels `exp(-age / 8.0) - exp(-age / 1.5)` triggered at realised sighs (`eda_sigh_scr_us`), breath-hold onsets (`eda_hold_scr_us`), and cues (`eda_cue_scr_us`), plus 0.01 µS Gaussian noise.
- **Respiratory muscle EMG (`resp_emg_from_state`):** Computes the muscular effort envelope `emg_gain_uv_per_cmh2o * sqrt(max(P_mus, 0))` on `emg_time_s`, multiplies by a unit-RMS 20 to 100 Hz FFT band-limited noise carrier, adds 0.5 µV Gaussian noise, and injects beat-locked QRS complexes scaled by `emg_ecg_bleed_uv`.
- **Scalp EEG, EOG & limbic iEEG (`eeg_from_state`):** Computes instantaneous alpha frequency `clip(eeg_alpha_hz + eeg_co2_alpha_shift_hz_per_mmhg * (paco2 - etco2_mmhg), 0, fs / 2)` and nasal airflow drive `(1 - oral_leak_frac) * clip(Q / mean_insp_flow, -1, 1)`. Synthesises 0.5 to 35 Hz scalp activity from a `1 / f^(eeg_1f_exponent / 2)` shaped noise spectrum split into background (`sqrt(max(0, broad^2 - alpha^2 - beta^2))`), alpha (`eeg_alpha_uv`), and beta (`eeg_beta_uv`) components with multiplicative nasal gating `max(0, 1 + eeg_nasal_pac_depth * nasal)` on alpha and beta (default `0.0`); adds beat-locked QRS (`eeg_qrs_bleed_uv`) and Poisson Gaussian blinks (55 ms SD; 51 µV on `eog_uv`, `eeg_blink_uv` on `eeg_uv`, sharing blink onsets with `pupil_from_state` whenever both are rendered together). Synthesises `ieeg_uv` as `(8 * theta[4-8 Hz] + 4 * gamma[35-75 Hz]) * max(0, 1 + ieeg_nasal_pac_depth * nasal)` (default `0.0`).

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

