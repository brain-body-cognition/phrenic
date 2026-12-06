# Changelog

All notable changes to `phrenic` are documented in this file.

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
