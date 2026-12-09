# Changelog

All notable changes to `phrenic` are documented in this file.

## [Unreleased]

## [0.7.0] - 2026-12-09

### Added

- **Unified multi-channel detector, continuous spectral SQI, cohort QC dashboards, standalone cardiac respiration, and routine HTML QC reports (`src/phrenic/unified.py`, `src/phrenic/spectral_qc.py`, `src/phrenic/qc.py`, `src/phrenic/cohort_qc.py`, `src/phrenic/landmarks.py`, `src/phrenic/hypotheses.py`, `src/phrenic/cardiac_resp.py`, `src/phrenic/report.py`, `src/phrenic/cli.py`):**
  - Added continuous time-frequency SQI and spectral diagnostics (`compute_spectral_qc()`, `DetectionResult.spectral_qc`, `DetectionResult.plot_spectral()`), stacking the aligned primary breathing trace above a log-frequency (0.05–2.5 Hz) STFT spectrogram, continuous 0–1 SQI strip, and robust median vs. raw mean Welch PSD (with multi-channel spectral overlays and cross-channel coherence).
  - Added cohort-level QC and 5×5 contact sheets (`qc_record()`, `summarize_cohort_qc()`, `cohort_systemic_alerts()`, `cohort_qc_methods_summary()`, `render_cohort_contact_sheet()`, `save_cohort_qc_report()`) with lightweight per-run summaries, worst-first HTML triage dashboards, clean reference samples, and optional CSV/JSON provenance exports.
  - Added automatic signal quality control, physiological sense checks, `NormativePrior` resting advisories, per-breath `qc_pass` / `qc_flags`, arbitrary window inspection (`inspect_window()` / `WindowInspection` with local spectrogram + SQI), robust spike-clipped QC overview plots, and Schmitt-trigger hysteresis decoupled-belt masking.
  - Added `rsa_phase_lag_s`, `rsa_plv`, and `rsa_implied_ac_hp_hz` to `infer_polarity()` / `extract_landmarks()` evidence and summaries, plus an awake AC-belt phase-lead warning in `detect_respiration()` and `save_detection_report()` when belt peaks lead strong cardiac RSA by >200 ms.
  - Added `detect_respiration(channels, ...)` and `DetectionResult` orchestrating channel QC, dual-RIP triage, primary timing selection, cross-channel polarity/B0 rescue, cross-sensor timing disagreement, and plain-English warnings/abstentions.
  - Added per-breath Tier 1 timing intervals (nominal 90% target, coverage varies by sensor and reference) (`start_s_hdi_lo/hi`, `insp_end_s_hdi_lo/hi`) and Tobit clipped-sigh equal-tailed 90% depth intervals (`reconstructed_depth_hdi_lo/hi`).
  - Added opt-in standalone `ecg`/`ppg` derived respiration (`extract_cardiac_respiration`, `CardiacRespResult`) with explicit timing opt-in and spectral rate intervals.
  - Added `save_detection_report()` and `phrenic detect ... --report` generating self-contained visual QC HTML reports with full-run timelines, spectral diagnostics, auto-flagged waveform windows, and summary distributions.
- **Layer 3 mechanical stiction/backlash (`src/phrenic/sensors.py`, `types.py`, `registry.py`):** Added `apply_stiction_backlash()` and opt-in `Hardware.rip_stiction_fraction` (default `0.0`) to model spring-retracted rotary circumference tapes and friction belts.
- **Dual-belt fusion and clipped-belt rescue (`src/phrenic/fusion.py`, `src/phrenic/detect.py`):** Added quality-weighted Konno–Mead dual-strap fusion (`fuse_rip_straps`, `FusionResult`), MRI B0 depth rescue on clipped belt windows, and 5-fold CV human-consensus probability calibration with short-window abstention.
- **Optional ArviZ interop (`src/phrenic/inverse.py`):** Added `SimulationPosterior.to_arviz()` and top-level `phrenic.to_arviz()` supporting both ArviZ 0.x and 1.x (`DataTree`) with zero new hard dependencies.
- **Two-timescale autonomic pupil model with Watson–Yellott scaling, PLR, and 1/f wander (`src/phrenic/pupil.py`):** Replaced the single 1.1 s kernel and flow-lead term with separate fast parasympathetic respiratory timing (~0.50 s) and slow sympathetic/arousal dynamics (~1.1 s), exported `watson_yellott_diameter_mm()`, added asymmetric time-varying luminance PLR (`luminance_mode="linear"` or `"step"`), cue/arousal inputs, smooth anatomical bounds `[1.8, D_max(age)]` mm, preserved shared pupil/EOG blink onsets on `sim["state"]`, and added optional broadband 1/f spontaneous wander (`pupil_wander_frac`, `pupil_wander_exponent`).

### Changed

- **Real-trace detector hardening (`src/phrenic/fusion.py`, `src/phrenic/detect.py`):** Added an opposite-polarity guard to `fuse_rip_straps()` selecting one timing strap when the pair is opposed and preserving both inputs for review, hardened `sensor="rip"` swallow detection against ~1 Hz cardiogenic ripples, and refined quiet-pause detection on multi-second belt holds while rejecting shallow cycling segments.
- **Cardiogenic- and ripple-resistant belt & impedance landmarking (`src/phrenic/landmarks.py`):** Added two-stage cycle confirmation (0.18 s velocity smoothing plus sigh-resistant median-excursion persistence pruning, keeping the 0.035 s foot-elbow timing pass) for `belt`, `ac_belt`, `rip`, and `impedance`, eliminating cardiogenic/piezo over-segmentation while preserving shallow breaths beside sighs and fast breathing up to 45+ bpm.
- **Public documentation and reproducible QC figures:** Split detection docs into `docs/detection.md`, `docs/detection-qc.md`, `docs/detection-qc-reference.md`, `docs/detection-performance.md`, and `docs/detection-validation.md`, added executable `scripts/build_qc_docs_figures.py` regenerating real open-licence QC figures from BIDMC and PEEP, and updated `README.md`, `docs/pupil.md`, `docs/model.md`, and `docs/sensors.md`.

## [0.6.0] - 2026-12-07

### Added

- **Unified respiratory landmarking and event detection (`src/phrenic/landmarks.py`, `src/phrenic/detect.py`, `src/phrenic/hypotheses.py`):**
  - Added Tier 1 physiology-informed within-breath landmarking (`extract_landmarks`, `LandmarkResult`, `LANDMARK_COLUMNS`) and cardiac-RSA polarity inference (`infer_polarity`, `PolarityEstimate`) across eight respiratory sensor types (`airflow`, `capnogram`, `rip`, `belt`, `ac_belt`, `thermistor`, `impedance`, `mri_b0`).
  - Added Tier 1 5-family event annotation (`annotate_respiration`, `AnnotationResult`, `EVENT_COLUMNS`) and HARP table export (`to_harp_event_tables`), covering sighs/deep breaths, tapering bursts, peak/trough holds and pauses, periodic breathing, and motion/swallow transients.
  - Added opt-in Tier 2 forward-model hypothesis scoring (`score_clipped_breath`, `score_flat_belt`, `score_burst_window`, `refine_with_forward_model`, `HypothesisTestResult`) for inspecting ambiguous AC-belt candidates.
  - Added the `phrenic detect` CLI subcommand reading CSV, TSV, BIDS `_physio.tsv(.gz)`, and NPZ recordings (with optional `--ecg`, `--ppg`, `--spo2`, `--rip-chest`, `--rip-abdomen`, and `--tier2`) and writing `breaths.tsv`, `events.tsv`, `resp_events.tsv`, `sensor_events.tsv`, and `metadata.json`.
- **Opt-in arterial baroreflex and sympathetic vasoconstriction loop:** Added `Physiology.baroreflex_gain_bpm_per_mmhg` and `Physiology.symp_vasoconstriction_gain` (both defaulting to `0.0`), coupling rising PaCO₂ and breath-holds through shared `vascular_tone`, `map_mmhg`, and `pulse_pressure_mmhg` trajectories across ECG, BP, and PPG.
- **Hardware nuisance controls and stochastic sampling (`src/phrenic/types.py`, `src/phrenic/registry.py`):** Added opt-in `postural_drift_scale`, `pink_noise_scale`, `mri_head_drift_mm`, `polarity_flip`, `dual_rail_clip_quantile`, `ppg_device_delay_s`, and `Hardware.sample_stochastic()` for SBI domain randomisation.

### Changed

- **Core physiology and broadband sensor realism:** Implemented true causal breath-by-breath lung-CO₂ coupling in `drive.py`/`gas.py`, 4 s SpO₂ oximeter probe smoothing before 1% quantisation, a broadband VLF/LF autonomic HRV continuum, calibrated PPG Mayer baseline and stiffness-coupled pulse morphology, `< 0.05` Hz arterial BP slow vasomotor drift, and widened `quiet_rest` preset variability (`rate_sd_bpm = 2.0`, `vt_cv = 0.12`).
- **Evidence tiers synced to multi-cohort HARP benchmarks:** Updated `SENSOR_SPECS` in `registry.py` and `docs/sensors.md` to reflect multi-cohort HARP Stage B and sealed holdout spectral benchmarks across airway, RIP, AC belt, capnogram, impedance, ECG, PPG, MRI B0, BP, and SpO₂.
- **Documentation:** Added [Landmarks & Event Detection](docs/detection.md) under `mkdocs.yml`, and updated `README.md`, `docs/index.md`, `docs/model.md`, `docs/sensors.md`, and `docs/sbi-and-extensibility.md` for `0.6.0`.

## [0.5.1] - 2026-12-06

### Added

- **Per-sensor evidence tiers and provenance metadata (`src/phrenic/registry.py`):** Added `SensorSpec`, `SENSOR_SPECS`, `EVIDENCE_TIERS` (`waveform_checked`, `summary_calibrated`, `literature_mechanistic`, `illustrative`), and `sensor_metadata()` covering all 19 registered sensors. Every `simulate()` call now returns `sensor_metadata`, and `phrenic simulate` writes rendered sensor provenance into `metadata.json["sensors"]`.
- **Shared blink timing across pupil and EOG/EEG:** Rendering `"pupil"` and `"eeg"` together through `simulate()` or `simulate_respiration(..., pupil=True, eeg=True)` now shares one Poisson blink onset stream (`PhysiologicalState.blink_onsets_s`), centring the EOG/scalp blink pulse inside each closed-lid pupil gap while leaving core sensor RNG streams unchanged.

### Changed

- **Strict zero-coupling default for limbic iEEG:** Changed `Hardware.ieeg_nasal_pac_depth` default from `0.35` to `0.0` so both scalp EEG and limbic iEEG default to a strict null unless nasal modulation is explicitly requested.
- **Consolidated documentation and active-development status:** Added an upfront active-development notice in `README.md` and `docs/index.md`, separated `docs/model.md` (physiological core) from `docs/sensors.md` (canonical 19-sensor master index with entry-point rules, evidence tiers, and honest calibration limits), and grouped sensor pages under `Sensors` in `mkdocs.yml`. Core 11 sensor waveforms and `Physiology` defaults are unchanged.

## [0.5.0] - 2026-12-06

### Added

- **HARP-calibrated cardiopulmonary and motion sensors (`src/phrenic/cardiopulm.py`):**
  - Exported `bp_from_state(state, hardware, rng)` and registered opt-in `"bp"` in `SENSOR_REGISTRY`, rendering continuous arterial pressure with a dicrotic notch (`bp_mmhg`) plus `bp_sbp_mmhg`, `bp_dbp_mmhg`, and `bp_map_mmhg` envelopes driven by `state.beats_s`, shared ~0.1 Hz Mayer waves, inspiratory systolic dips, and `Physiology.arterial_stiffness` (`Hardware`: `bp_fs_hz`, `bp_sbp_mmhg=119.0`, `bp_dbp_mmhg=61.0`, `bp_mayer_mmhg=0.67`, `bp_resp_dip_mmhg=3.3`, anchored to 29 perioperative VitalDB arterial-line cases with unresolved ventilation mode noted explicitly).
  - Exported `spo2_from_state(state, hardware, rng)` and registered opt-in `"spo2"`, modelling a well-mixed alveolar O₂ store driven by realised fresh alveolar airflow through the Severinghaus dissociation curve, 0.8 s arterial mixing, 1.0 s probe averaging, peripheral transit delay, and display quantisation (`spo2_time_s`, `spo2_pct`, `spo2_true_pct`, `pao2_mmhg`; `Hardware`: `spo2_fs_hz=1.0`, `spo2_baseline_pct=97.0`, `spo2_delay_s=12.0`, `spo2_quantize_pct=1.0`, anchored to BOAS wake, PSG-IPA, and UCDDB post-event desaturation nadirs).
  - Exported `imu_from_state(state, hardware, rng)` and registered opt-in `"imu"`, rendering dynamic gravity-removed AP/SI head acceleration (`imu_acc_ap_m_s2`, `imu_acc_si_m_s2`) and pitch velocity (`imu_gyro_pitch_deg_s`) from tidal tilt, ECG-locked biphasic BCG pulses, and shared `motion_intervals_s` bursts (`Hardware`: `imu_fs_hz=50.0`, `imu_resp_acc_m_s2=0.016`, `imu_resp_gyro_deg_s=0.16`, `imu_bcg_acc_m_s2=0.0074`, `imu_fidget_peak_m_s2=0.27`, calibrated to 40 resting head recordings in MULPA; chest IMU remains uncalibrated).
- **Autonomic and electrophysiology sensors (`src/phrenic/neuro_autonomic.py`):**
  - Exported `eda_from_state(state, hardware, rng)` and registered opt-in `"eda"`, combining smoothed `depth_drift` tonic skin conductance (`eda_tonic_us`) with Bateman bi-exponential phasic SCRs (`eda_phasic_us`, 1.5 s rise / 8.0 s decay) on sighs, breath holds, and cues (`Hardware`: `eda_fs_hz=10.0`, `eda_tonic_us=4.0`, `eda_drift_us=0.5`, `eda_sigh_scr_us=0.45`, `eda_hold_scr_us=0.35`, `eda_cue_scr_us=0.25`; literature-parameterised).
  - Exported `resp_emg_from_state(state, hardware, rng)` and registered opt-in `"resp_emg"`, driving a 20 to 100 Hz motor-unit carrier from `emg_gain_uv_per_cmh2o * sqrt(max(P_mus, 0))` (`resp_emg_env_uv`) plus beat-locked QRS ECG bleed (`resp_emg_uv`; `Hardware`: `emg_fs_hz=250.0`, `emg_gain_uv_per_cmh2o=6.0`, `emg_ecg_bleed_uv=40.0`; literature-parameterised), cleanly separating obstructive apnoea effort from central apnoea silence.
  - Exported `eeg_from_state(state, hardware, rng)` and registered opt-in `"eeg"`, rendering single-channel phenomenological scalp EEG (`eeg_uv`), companion vertical EOG (`eog_uv`), phenomenological limbic iEEG (`ieeg_uv`), and instantaneous PaCO₂-shifted alpha frequency (`eeg_alpha_hz_inst`). Clean scalp wake spectrum and ocular peaks are anchored to BOAS wake (n = 40) and scalp QRS bleed to PSG-IPA wake (n = 20), with tunable nasal-airflow-gated PAC defaulting to a strict null `0.0` on scalp (`eeg_nasal_pac_depth`) and `0.35` on limbic theta/gamma (`ieeg_nasal_pac_depth`).
- **Opt-in registry, API, and CLI integration:** Added `OPT_IN_SENSORS` in `registry.py` (bringing `SENSOR_REGISTRY` to 19 built-in sensors while keeping `Hardware.sensors=None` on the 13 default sensors), added `bp`, `spo2`, `imu`, `eda`, `resp_emg`, and `eeg` flags to `simulate_respiration()`, and added `--bp`, `--spo2`, `--imu`, `--eda`, `--resp-emg`, and `--eeg` to `phrenic simulate` writing `<sensor>.csv` and recording channel units in `metadata.json`.
- **Documentation:** Added the dedicated [Cardiopulmonary, Autonomic & EEG Sensors](docs/sensors.md) guide wired into `mkdocs.yml`, and updated `README.md`, `docs/index.md`, `docs/model.md`, `docs/sbi-and-extensibility.md`, `docs/fnirs.md`, and `docs/pupil.md` with full parameter tables, equations, HARP calibration targets, and honest caveats.

## [0.4.0] - 2026-12-06

### Added

- **Pupil diameter sensor (`src/phrenic/pupil.py`):**
  - Exported `pupil_from_state(state, hardware, rng)` and registered `"pupil"` in `SENSOR_REGISTRY`, driving clean (`pupil_true_mm`) and blink-masked observed (`pupil_diameter_mm`, `pupil_blink_mask`) pupil diameter on the eye tracker's clock (`pupil_time_s`) from respiratory expansion and flow, shared ~0.10 Hz Mayer-wave hippus, slow tidal-depth drift, optional sigh impulses, and Poisson blinks with post-blink rebound through a Hoeks-Levelt gamma iris kernel.
  - Added 7 configurable parameters on `Hardware`: `pupil_fs_hz` (default `50.0`), `pupil_baseline_mm` (`4.06`), `pupil_resp_frac` (`0.0045`), `pupil_hippus_frac` (`0.015`), `pupil_drift_frac` (`0.04`), `pupil_sigh_frac` (`0.0`), and `pupil_blink_rate_per_min` (`15.0`).
  - Added `pupil=True` opt-in support to `simulate_respiration()` (preserving existing cardiac and belt channels identically) and the `--pupil` flag to `phrenic simulate`, writing `pupil.csv` with channel units in `metadata.json`.
  - Calibrated defaults to the expiration-peaking breath wave replicated across Synchrony (0.49%) and BBBD (0.42%, both > 199/199 surrogates) and the 29-person Tobii baseline (4.06 mm, 10th to 90th percentile 3.26 to 5.20 mm), leaving `pupil_sigh_frac=0.0` by default because Synchrony's +2.44% sigh peak at 1.25 s did not replicate in BBBD.
- **Documentation:** Added the dedicated [Pupil Sensor](docs/pupil.md) guide wired into `mkdocs.yml`, documented all Python, CLI, parameter, and output surfaces across `README.md`, `docs/index.md`, `docs/model.md`, and `docs/sbi-and-extensibility.md`, and stated honest empirical boundaries including the null effect of respiratory and heart-rate conditioning on held-out TEPR SNR.

## [0.3.0] - 2026-12-06

### Added

- **Two-layer continuous-wave fNIRS sensor (`src/phrenic/fnirs.py`):**
  - Exported `fnirs_from_state(state, hardware, rng)` and registered `"fnirs"` in `SENSOR_REGISTRY`, driving superficial scalp and deeper cortical compartments from the shared heartbeat clock (arterial RSA and thoracic pulse-height modulation), fast breath-by-breath expansion, ~0.1 Hz Mayer waves, and slow PaCO2 modulation.
  - Added configurable optical parameters on `Hardware`: `fnirs_fs_hz` (default `12.5`), `fnirs_wavelengths_nm` (default `(760.0, 850.0)`, interpolated from Prahl molar extinction spectra across 690 to 900 nm), `fnirs_short_mm` (`8.0`), `fnirs_long_mm` (`35.0`), `fnirs_dpf` (`6.0`), `fnirs_short_long_hbr_lag_deg` (`55.0`), and `fnirs_mayer_scale` (`1.0`).
  - Added `fnirs=True` opt-in support to `simulate_respiration()` and the `--fnirs` flag to `phrenic simulate`, writing `fnirs.csv` (`fnirs_time_s`, `*_hbo_um`, `*_hbr_um`, `*_od_*`, `*_raw_*`) with full channel units in `metadata.json`.
  - Kept the package strictly pure NumPy and SciPy with zero neuroimaging dependencies while producing raw intensities and apparent haemoglobin arrays that plug directly into `neuroresp.respiration_from_fnirs()` and `neuroresp.denoise_fnirs()`.
- **Documentation:** Added the dedicated [Optical fNIRS Sensor](docs/fnirs.md) guide, updated model and calibration tables with cross-cohort optical ranges and honest limits (montage-dependent phase distributions and unresolved CO2 transit lag), and documented the Python, CLI, and `neuroresp` integration workflows across `README.md` and `docs/`.

## [0.2.1] - 2026-12-06

### Fixed

- Hardened `phrenic replay` input handling for BIDS `_physio.tsv(.gz)` sidecar metadata, sampling-rate resolution, and clock alignment.
- Preserved `ecg_fs` in the registered ECG sensor adapter output.
- Updated `README.md` and documentation links for `neuroresp` CLI examples and the HARP archive.

## [0.2.0] - 2026-12-05

### Added

- Typed simulation architecture separating `Physiology`, `Protocol`, `Hardware`, and `PhysiologicalState` around `simulate()` and parallel `simulate_batch()`.
- Pluggable sensor registry (`SENSOR_REGISTRY`, `register_sensor()`, `render_sensors()`) so custom sensors attach without modifying lung or gas-exchange code.
- Age-free and lifespan priors (`BlindPrior`, `NormativePrior`, `demographic_prior_params()`, `clinical_deviant()`) and pure-SciPy local-linear inverse inference (`SimulationPosterior`) with missing-sensor handling, SBC calibration checks, repeat-visit variance, and neural SBI array export.
- Opt-in closed-loop two-pool CO2 chemoreflex control, inhaled CO2 protocol blocks, causal cue-coupled timing, and arterial-stiffness scaling on PPG.
- Recorded `phrenic_version` and channel units in CLI `metadata.json`.

## [0.1.0] - 2026-12-05

### Added

- Initial release of `phrenic`: analytic and nonlinear Rohrer-RC lung mechanics engines, two-compartment Konno-Mead chest wall, 13 named physiology and sleep presets, two-pool CO2 gas exchange, coupled airway/belt/capnography/thermistor/impedance/ECG/PPG/MEG/MRI/BOLD sensors, single-sensor replay (`replay_sensor_array()`, `phrenic replay`), CLI (`phrenic simulate`, `phrenic presets`, `phrenic replay`), and the interactive browser simulator.
