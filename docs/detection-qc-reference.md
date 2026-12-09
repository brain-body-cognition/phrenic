# QC Technical Reference

This reference documents the signal-processing definitions, hysteresis fault-masking rules, multi-cohort calibration, warning thresholds, and Python API behind `phrenic`'s quality control layer. For a quick practical walkthrough, see the [Quality Control Guide](detection-qc.md).

## 1. Continuous Time–Frequency Signal Quality Index (SQI)

Computed by `compute_spectral_qc()` in `src/phrenic/spectral_qc.py` and attached automatically as `res.spectral_qc` on every `detect_respiration()` run (for recordings ≥ 12 s with `fs > 1.5 Hz`):

### Whole-run robust vs. raw Welch spectra

- Computes two Welch power spectral densities on the median-centred, linearly detrended primary signal using `nperseg = min(N, max(32, round(30 · fs)))`:
  - **Robust median Welch** (`average="median"`): suppresses isolated belt tugs and posture spikes, recovering clean respiratory fundamentals (`f0`), `2×f0` harmonics, and cardiac peaks.
  - **Raw mean Welch** (`average="mean"`): sensitive to transient broadband bursts.
- **Spectral fundamental (`f0_hz` & `f0_prominence_db`):** strongest genuine interior local peak of median-Welch power (searching `f ≥ 0.03 Hz` so the detrended `0 Hz` DC null cannot manufacture fake prominence) inside `[0.055, hi_resp] Hz`. Flat low-frequency AC-belt drift shelves (`< 1.5 dB` prominence below `0.14 Hz`) are skipped whenever a clearer respiratory peak exists above `0.14 Hz`. For standard belts and impedance `hi_resp = min(0.75, 0.45·fs) Hz`; for direct airway sensors (`airflow`, `nasal_pressure`, `capnogram`), which carry no cardiac pulse, `hi_resp` expands up to `min(2.40, 0.45·fs) Hz` to handle fast panting and hyperventilation cleanly.
- **Harmonic concentration (`harmonic_concentration`):** fraction of total median-Welch power in `[0.05, f_hi] Hz` (where `f_hi = min(2.5, 0.45·fs)`) lying within the fundamental band `f0 ± max(0.06, 0.22·f0)` or second-harmonic band `2·f0 ± max(0.08, 0.22·f0)`. Crediting `2×f0` avoids penalising naturally asymmetric waveforms (such as spirometry airflow or square-wave capnograms).
- **Mean/median HF spike lift (`spike_lift_db`):** `10 · log10(sum(P_mean[HF]) / sum(P_med[HF]))` across `[0.85, f_hi] Hz`. Clean recordings sit near `0–2 dB`, mildly bumped lab belts around `+5 dB`, and tug-corrupted belts exceed `+12–20 dB`.

### Time-resolved STFT and SQI trace

- **STFT grid:** Hann window of `win_s = min(16.0, max(6.0, duration_s / 3.0))` seconds, stepping every `2.0 s` (`1.0 s` on recordings under 60 s).
- **Local harmonic purity (`purity_trace`):** at each frame `k`, finds local `f0_k ∈ [0.08, 0.75] Hz` and computes the power fraction in `f0_k ± max(0.065, 0.25·f0_k)` plus `2·f0_k ± max(0.08, 0.25·f0_k)` relative to `[0.05, f_hi] Hz`.
- **Local respiratory log-gain (`gain_db_trace`):** `10 · log10(P_resp[k] / P_ref)`, where `P_ref` is the **60th percentile** of `P_resp` across frames with ≥ 70% valid (non-clipped, non-loose) samples. Using the 60th percentile keeps the clean breathing reference stable even when up to ~35% of a recording is flat or disconnected.
- **Continuous SQI (`sqi_trace ∈ [0, 1]`):** combines smooth linear ramps for purity (`c_purity = clip((purity - 0.25) / 0.55, 0, 1)`), gain stability (`c_gain = min(clip((gain_db + 18) / 12, 0, 1), clip((24 - gain_db) / 10, 0, 1))`), and local non-fault sample fraction (`valid_t`):
  - `sqi_t = valid_t · (0.55 · c_purity + 0.45 · c_gain) · min(1, c_gain / 0.25)`
- **Flatline handling:** signals with `ptp(x) ≤ 1e-9 · max(1, max(|x|))` return an explicit zero-SQI `SpectralQC` (`sqi_mean = 0.0`, `low_sqi_fraction = 1.0`), preventing tiny floating-point resampling dust from disguising dead channels.

## 2. Multi-channel spectra & cross-channel coherence

When `detect_respiration()` receives multiple channels, every usable companion channel is aligned onto the primary time grid and compared spectrally against the primary respiratory signal:

- **Respiratory companions** (`airflow`, `nasal_pressure`, `capnogram`, `rip`, `rip_chest`, `rip_abdomen`, `belt`, `ac_belt`, `impedance`, `thermistor`, `mri_b0`): robust median Welch PSD normalised to its peak in `0.08–0.75 Hz`, plus Welch magnitude-squared coherence (`coh_win_s = min(30, max(10, duration / 5))`).
- **Companion ECG (`ecg`):** bandpass filtered (`10–30 Hz`), squared, low-pass enveloped (`8 Hz`), peak-picked for physiological R–R intervals (`0.35–1.8 s`), and interpolated into a zero-centred instantaneous heart-rate tachogram (bpm) to measure cardiac respiratory sinus arrhythmia (RSA) coherence directly at `f0`.
- **Companion PPG (`ppg`):** raw waveform normalised to its overall `0.08–2.5 Hz` peak so both respiratory baseline modulation at `f0` and the cardiac pulse fundamental (`0.85–2.2 Hz`) remain visible on one axis alongside RESP–PPG coherence.

## 3. Fault masking, rail clipping, & motion guards

### Hysteresis decoupled-belt masking (`_faults()`)

In `src/phrenic/landmarks.py`, sustained decoupled stretches on belts and thoracic impedance carry analogue electrical noise (`diff(y) != 0`) while respiratory amplitude collapses. A single fixed amplitude cutoff is brittle when tiny ripples briefly cross threshold inside a long dropout.

`_faults()` therefore uses **Schmitt-trigger hysteresis** on the smoothed 4 s peak-to-peak envelope (`amp4_s`) for segments ≥ 60 s:

1. Compute clean baseline `base_amp = percentile(amp4[amp4 > tol], 60)` and log-envelope `gain_db = 20 · log10(max(amp4_s, tol) / base_amp)`.
2. Define `core = gain_db < -14.0 dB` (< 20% amplitude) and `shoulder = gain_db < -10.0 dB` (< 31.6% amplitude).
3. Bridge brief gaps ≤ 5.0 s inside `core` and `shoulder`.
4. Flag any `shoulder` span overlapping a `core` span lasting ≥ 26.0 s as `loose_mask = True`.

The 26 s core floor preserves bounded voluntary breath holds and clinical apnoeas (verified on 24/24 Szymański voluntary hold and pause traces with zero false masks), while shoulder expansion masks the full decoupled stretch without prematurely terminating on small ripples.

### Actual-extremum rail clipping & airway habitual-transition motion guard

- **Rail clipping (`_faults()`):** flat plateaux are flagged as voltage-rail clips only when they sit within `0.5%` of the segment's actual `min` or `max` ceiling (not merely the 99th percentile where neighbouring samples still rise higher) and persist for at least `max(3, round(0.05 · fs))` samples (`≥ 50 ms`; `≥ 3` samples on `ac_belt`). This catches true amplifier saturation on ICU impedance and belts without false-flagging quantized spirometry peaks.
- **Direct-airway motion guard (`_transients()`):** on `capnogram`, `airflow`, and `nasal_pressure`, broadband high-frequency energy is compared against `max(0.20 · scale, 2.5 · quantile(energy, 0.95))` so habitual CPAP blower flutter or brisk panting reversals do not trigger false motion censoring.

## 4. Nine-cohort empirical calibration & stress test (204 recordings)

Thresholds and fault masks were calibrated and visually audited via 5×5 worst-first contact sheets across nine real multi-sensor cohorts spanning seven sensor modalities (`10–400 Hz`):

| Cohort | Sensor / condition | Calibration & audit outcome |
| :--- | :--- | :--- |
| **HCP Clean (n = 10)** | 3T MRI AC belt + PPG | Median SQI `0.99`; **0 / 10** false signal-fault warnings |
| **HCP Known-Bad (n = 6)** | Official `bad_data` logs (flatline / rail) | Mean SQI `0.00`; **6 / 6** caught as `unusable` |
| **BIDMC ICU (n = 19 multi)** | Thoracic impedance + ECG + PPG | Median SQI `0.92`; **69.8%** `qc_pass` (genuine rail clipping & `bidmc_13` cardiac lock caught; 4 clean runs pass) |
| **CapnoBase (n = 42)** | Anaesthesia capnogram + ECG + PPG | Median SQI `1.00`; clinical CO2 disconnections (`0031`, `0332`, `0370`) sort #1–#3 worst-first |
| **Canterbury PEEP (n = 19)** | Spirometry airflow + chest & abdomen straps | **97.8%** `qc_pass`; **0 / 19** false motion/clip warnings; dead `Subject44` strap & `1025 s` tail dropout caught |
| **Canterbury CPAP (n = 30)** | Normal, deep, & fast panting (`30–145 bpm`) | Median SQI `0.99–1.00`; **95.4–100.0%** `qc_pass`; **0 / 30** false clip/motion warnings |
| **Szymański 2025 (n = 24)** | Voluntary breath holds, pauses, slow, shallow, cough | **0 / 24** runs falsely masked (> 5% loose) by the hysteresis decoupled-belt rule |
| **Schumann (n = 20)** | Awake DC belt + ECG (incl. 4.7 bpm slow breathing) | Median SQI `0.99`; **98.8%** `qc_pass`; **0 / 20** false rate-mismatch warnings |
| **Synchrony (n = 20)** | Awake spirometry + dual RIP | Median SQI `0.93`; all 4 broken/flatline runs sort #1–#4 worst-first |
| **BOAS Sleep PSG (n = 15)** | Overnight dual RIP + nasal thermistor | Median SQI `0.90`; **94.0%** `qc_pass`; electrical burst sorted #1, clinical sleep apnoeas preserved |
| **Awake lab belts (n = 78)** | Pneumotrace II piezo belts during cognitive tasks | Warnings dropped from **76 / 78 → 30 / 78** genuine-issue runs; rate-mismatch false alarms dropped **14 → 1 / 78** |

## 5. Full sense-check & threshold specification

### Hard warnings (`res.warnings`, amber `Check Warnings` badge)

| Check | Trigger condition | Action / notes |
| :--- | :--- | :--- |
| **Degraded time–frequency SQI** | `sqi_mean < 0.65` or `low_sqi_fraction > 0.12` (`SQI < 0.40`) | Auto-zooms worst low-SQI window if no worse anomaly exists |
| **Spectral vs. detector rate mismatch** | `sqi_mean ≥ 0.50`, `f0_hz ≥ 0.08`, `f0_prominence_db ≥ 4.0 dB`, `n_breaths ≥ 12`, `|med_rate - 60·f0| > 3.5 bpm`, and relative diff `> 28%` | Flags over-splitting, missed breaths, or cardiac lock while ignoring 1-bin slow-rate quantization |
| **Low respiratory cross-channel coherence** | Core companion respiratory channel `coh_at_f0 < 0.35` (secondary `thermistor < 0.25` emits a soft advisory) | Flags slipped, decoupled, or clock-offset secondary strap without false-alarming sleep mouth-breathing |
| **Loose strap / signal dropout** | `loose_mask.mean() > 1.0%` | Includes flatlines, dropouts, and hysteresis decoupled stretches |
| **Rail clipping** | `clip_mask.mean() > 0.1%` or any breath flagged `clipped` | Clipped peak depths censored; Tobit depth interval estimated where supported |
| **Extreme amplitude spike** | `max_amplitude_ratio ≥ 15.0×` median tidal excursion | Caps rolling velocity scale; auto-zooms spike timestamp |
| **Implausibly long cycles** | `max_duration_s ≥ 20.0 s` or (`n_gt15 ≥ 3` and `n_gt15 / n_breaths > 3%` uncovered by hold) | Auto-zooms longest cycle timestamp |
| **Motion & HF spike lift** | `motion_fraction > 4.0%`, or (`spike_lift_db ≥ +12.0 dB` & `motion_fraction > 1.5%`), or (`spike_lift_db ≥ +14.0 dB` & ≥ 1 burst) | Separates real motion bursts from rail-clipping breath censoring |
| **Cardiac-lock / ripple splitting** | Companion HR within 8% of breathing rate, or `> 10%` of cycles `< 1.2 s` when `med_rate < 30 bpm` | Flags cardiogenic lock or HF splitting |
| **Implausible rate / wrong `fs`** | Breathing rate `< 4.5` or `> 45 bpm`, or companion HR `< 38` or `> 135 bpm` | Flags sampling-rate mismatch or extreme non-resting protocol |
| **Polarity contradiction** | Explicit `polarity=±1` opposes strong cardiac RSA (`PLV ≥ 0.45`, `polarity · alignment < -0.45`) | Flags inverted belt wiring |
| **Awake AC-belt phase lead** | Belt peaks lead strong cardiac RSA by `> 200 ms` | Reports implied causal high-pass cutoff (Hz) |
| **Mechanical belt stiction** | Zero-step active sample fraction `> 65%` on `belt`, `ac_belt`, or `rip` | Scoped to mechanical belts so coarse-ADC ICU impedance is not false-flagged |
| **Calibrated airflow units** | Median airflow `vt_l < 0.12 L` or `> 1.8 L` | Catches mL/s or L/min passed instead of L/s |
| **Low respiratory-band SNR** | `resp_band_fraction < 0.25` when `med_rate < 35 bpm` | Flags heavy drift, mains hum, or uncoupled sensor |
| **Dual-strap disagreement** | Chest and abdomen breath counts differ by `> 20%` (with ≥ 5 breaths each) | Reports both counts for manual review |

### Soft advisories (`res.advisories`, blue `Check Advisories` badge)

- **Normative resting rate / volume:** `|z| > 2.5 SD` against `NormativePrior` (adjusted for optional `age`, `sex`, `height_cm`, `bmi`).
- **Inspiratory duty cycle:** median duty cycle `< 0.20` or `> 0.62`.
- **Moderate belt stiction:** `45–65%` zero-step active samples on mechanical belts.
- **Elevated deep-breath / sigh rate:** `> 2.5 /min` (with ≥ 30 breaths).
- **Uncalibrated capnogram units:** median end-tidal value outside `15–65` native units (typical human `28–45 mmHg`).

### Per-breath flags (`res.breaths["qc_flags"]` & `res.breaths["qc_pass"]`)

`qc_pass` is `True` when `qc_flags == ""`. Individual cycles are flagged independently of whole-run warnings:

- `clipped`: breath overlaps `clip_mask`.
- `motion_or_fault`: breath overlaps `event_censored`.
- `amplitude_outlier`: excursion `> 6.0×` or `< 0.12×` median clean tidal excursion.
- `long_cycle`: `duration_s > 15.0 s`.
- `short_cycle`: `duration_s < 1.0 s` when run median rate `< 30 bpm`.

## 6. Python API reference

- **`res.spectral_qc` (`SpectralQC | None`):** exposes `f_psd`, `psd_median_db`, `psd_mean_db`, `f0_hz`, `harmonic_concentration`, `resp_band_fraction`, `spike_lift_db`, `stft_time_s`, `stft_freq_hz`, `stft_power_db`, `sqi_trace`, `gain_db_trace`, `purity_trace`, `sqi_mean`, `sqi_median`, `sqi_p10`, `low_sqi_fraction`, and `cross_channels` (`dict[str, CrossChannelSpectrum]`).
- **`res.qc_summary` (`dict`):** flat JSON-serialisable dictionary combining breath counts, extremes, normative `z`, and all scalar `SpectralQC.summary_dict()` fields (including `cross_channel_coherence_at_f0`).
- **`res.plot_spectral(output_path=None, *, primary_label=None, dpi=150)`:** renders the 4-row aligned figure (primary waveform, spectrogram + breath-rate dots, continuous SQI, and log-frequency PSD / cross-channel coherence).
- **`res.inspect_window(start_s, end_s, *, output_path=None, show_states=True, show_spectral=True, title=None)`:** returns a `WindowInspection` (`stats`, `breaths`, `events`, `figure`, `.save()`); automatically adds a local spectrogram + SQI panel when `end_s - start_s ≥ 20 s` and `show_spectral=True`.
- **`res.save_report(output_path, *, title=None, windows=None)`:** writes the standalone HTML visual QC report with embedded PNG figures and zero external web dependencies.

## 7. Cohort-level QC & contact sheets (`cohort_qc.py`)

- **`qc_record(result, *, run_id=None, report_path=None, max_trace_window_s=60.0) -> CohortQCRecord`:** extracts scalar summary fields plus compact downsampled thumbnails (~15 KB per recording: `0.05–2.5 Hz` Welch PSDs, ≤ 120-frame STFT/SQI grid, and a capped `≤ max_trace_window_s` trace window auto-centred on `worst_anomaly_window`, lowest-SQI frame, or mid-run).
- **`summarize_cohort_qc(records) -> pd.DataFrame`:** returns a worst-first sorted table (`unusable → warning → advisory → pass`, then ascending `sqi_mean`), including `phrenic_version` and robust `cohort_rate_z` (SDs from cohort median ± 1.4826 × MAD).
- **`cohort_systemic_alerts(records) -> list[str]`:** flags study-wide patterns across *N* ≥ 3–5 runs: high unusable rate (≥ 10%), high breath-level QC attrition (> 20%), systematic rail clipping (≥ 35% of runs clipping > 1%), systematic inverted polarity (≥ 70% negative among RSA-confident runs), systematic AC-belt phase lead (median RSA lag > +180 ms), and multi-run spectral-vs.-detector rate mismatches (≥ 2 runs with `f0_prominence_db ≥ 4 dB`, `> 3.5 bpm`, and `> 28%` disagreement).
- **`cohort_qc_methods_summary(records) -> str`:** builds a deterministic, copy-ready Methods/provenance summary paragraph locked to the exact `phrenic` version and QC counts.
- **`render_cohort_contact_sheet(records, *, kind="trace" | "spectrogram" | "spectral", ncols=5, max_runs=25, title=None)`:** builds a compact small-multiples figure hiding any unused trailing cells cleanly.
- **`save_cohort_qc_report(records, output_path, *, title=None, max_contact_runs=25, include_clean_sample=True, save_csv=None, save_provenance_json=None)`:** generates a single standalone HTML triage dashboard with KPI chips, systemic alerts, 2×2 cohort summary scatters, all three 5×5 contact sheets (plus a clean spot-check sample when *N* > `max_contact_runs`), an offline filterable worst-first triage table, embedded Methods/provenance text, and optional CSV/JSON exports.

## 8. Reproducing the documentation figures

All six real open-licence QC figures in `docs/figures/` can be regenerated deterministically from PhysioNet's public `BIDMC` and `Canterbury PEEP` datasets via `scripts/build_qc_docs_figures.py`:

```bash
python scripts/build_qc_docs_figures.py \
    --bidmc-dir /path/to/bidmc_csv \
    --peep-dir /path/to/peep-development/1.0.0/Processed_Dataset
```

