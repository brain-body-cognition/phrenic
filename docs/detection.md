# Respiratory Landmarks & Event Detection

`phrenic` extracts within-breath landmarks, fuses dual chest/abdomen belts, infers unknown belt polarity and AC-belt phase lead from simultaneous heartbeats, annotates respiratory events and sensor faults, and renders self-contained HTML QC reports on real or simulated recordings.

## When to use `phrenic` vs. `neuroresp`

Use `phrenic` when you have a direct 1D respiratory waveform (spirometry airflow, nasal pressure, capnogram, single or dual chest/abdomen belts, thermistor, thoracic impedance, or MRI B0) and want within-breath landmarks, dual-strap fusion, cardiac-RSA polarity and AC phase-lead diagnostics, event annotation (sighs, tapering bursts, pauses/holds, periodic breathing, faults), routine visual QC, or forward-model checks.

Use [`neuroresp`](https://github.com/brain-body-cognition/neuroresp) when you need to extract breathing indirectly from neuroimaging or cardiac recordings (fMRI motion/BOLD, MEG head coils, fNIRS) or build respiratory nuisance regressors to denoise fMRI and fNIRS scans.

## Quick start: unified multi-channel detection and visual QC

Most callers should start with `detect_respiration()`. Hand it a dictionary mapping channel names to `(signal, fs)` or `(signal, fs, time_s)` tuples on whatever clocks were recorded. It performs per-channel QC, fuses dual chest/abdomen straps (guarding against opposed-polarity wiring), selects the strongest direct timing anchor, uses companion ECG/PPG for polarity and AC phase-lead checks, uses MRI B0 to rescue clipped belt sigh depth, and writes a self-contained HTML QC report via `save_detection_report()`.

```python
from phrenic import Hardware, Physiology, Protocol, detect_respiration, save_detection_report, simulate

sim = simulate(
    Physiology.from_preset("quiet_rest", rsa_amp_bpm=4.0),
    Protocol(duration_s=120.0, fs=50.0, sigh_times_s=(30.0,), hold_intervals_s=((75.0, 10.0),), hold_phase="trough"),
    Hardware(sensors=("rip", "ac_belt", "ecg")),
    seed=1,
)
ecg_fs = float(1.0 / (sim["ecg_time_s"][1] - sim["ecg_time_s"][0]))

res = detect_respiration(
    {
        "rip_chest": (sim["rip_chest_volume"], sim["fs"]),
        "rip_abdomen": (sim["rip_abdomen_volume"], sim["fs"]),
        "ecg": (sim["ecg"], ecg_fs, sim["ecg_time_s"]),
    },
    run_id="dual_belt_demo",
)
print(res.primary_channel, len(res.breaths), res.polarity.status, res.warnings)
save_detection_report(res, "demo_qc.html")
```

`save_detection_report()` renders a single self-contained HTML file (no external web dependencies, under a second warm) showing an at-a-glance status header, usable/clipped/loose/motion fractions, plain-English warnings and abstentions, a full-run overview with fault and event shading, three zoomed waveform windows with detected troughs, peaks, and timing interval ribbons (including an automatic zoom onto the widest-uncertainty or flagged segment), and summary distributions.

## How detection works

**Two-stage landmarking (`extract_landmarks`, `infer_polarity`):** Detects rail clipping and loose-strap flatlines, confirms alternating cycles with cardiogenic-resistant smoothing and median-excursion persistence pruning (adapting automatically when dominant breathing rate exceeds 0.65 Hz so fast panting survives without losing cardiogenic rejection at rest), and then backtracks to sharp physical transitions (interpolated zero-crossings on airflow, √-linearised flow on nasal pressure, Phase II curvature knees on capnograms, 3-point parabolic extrema on continuous belt turns, and plateau midpoints on rail-clipped peaks). Only calibrated `sensor="airflow"` populates physical tidal volume (`vt_l`).

**Dual-strap fusion (`fuse_rip_straps`):** Scores each strap across 0.08–3.0 Hz (up to 180 bpm, adapting Welch window length on recordings shorter than 40 s), checks for persistently opposed strap polarity so inverted or paradoxical wiring does not silently cancel tidal signal, and forms a quality-weighted instantaneous Konno–Mead sum (`align_phase=False` by default to preserve simultaneous volume conservation; pass `align_phase=True` to advance a lagging strap when spectral coherence is `>= 0.50`). Both raw straps remain attached for downstream pause and effort inspection.

**Cardiac RSA polarity and AC-belt phase-lead diagnostic:** When simultaneous ECG or PPG is supplied with a belt or RIP channel, `infer_polarity()` and `extract_landmarks()` compute the full circular HR-minus-belt phase vector. Alongside the signed polarity vote (`rsa_alignment`), they surface `rsa_plv` (phase-locking value), `rsa_phase_lag_s` (HR peak time minus oriented belt peak time; positive means belt peaks lead heart rate), and `rsa_implied_ac_hp_hz` (approximate 1-pole causal high-pass cutoff). In healthy awake spontaneous breathing, a DC belt typically peaks near or slightly after the HR peak, whereas a heavily AC-coupled belt shifts the belt peak hundreds of milliseconds early. When belt peaks lead strong, phase-locked cardiac RSA (`rsa_plv >= 0.45`, `rsa_sd_bpm >= 0.50`) by more than `+200 ms`, `detect_respiration()` and `save_detection_report()` emit a plain-English warning that downstream cross-correlations (such as pupil, EEG, or BOLD) will be phase-shifted. This warning abstains when RSA is weak and is disabled on ICU `impedance` channels where baroreflex or mechanical-ventilation effects can shift HR–volume phase by 90°–180°.

**Event annotation (`annotate_respiration`, `to_harp_event_tables`):** Annotates sighs and deep breaths, tapering bursts (3-scale log-RMS surge-and-taper kernels with soft pre-burst dip support and 5-fold participant-CV HCP consensus calibration), pauses and holds (separating peak vs. trough holds from AC decay slope when polarity is resolved), periodic breathing, and motion or airflow-swallow transients. Supports clipped-belt depth rescue from MRI B0 and desaturation confirmation from SpO₂, and exports HARP-schema `resp_events` and `sensor_events` tables.

**Optional Tier 2 forward-model checks (`phrenic.hypotheses`, opt-in):** Compares competing mechanistic forward models under an AR(1)-whitened generalised least-squares likelihood with Bartlett-weighted Tobit rail censoring on ambiguous AC-belt segments: clipped deep breaths (`score_clipped_breath`, including equal-tailed 90% reconstructed depth bounds `reconstructed_depth_hdi_lo/hi`), holds versus strap dropout (`score_flat_belt`), bursts versus slow waves (`score_burst_window`), and batch refinement (`refine_with_forward_model`).

## Timing intervals, clocks, and standalone cardiac mode

Pass each channel to `detect_respiration()` as `(signal, fs, time_s)` whenever recording origins differ; timestamps are seconds on a shared clock, and a 2-tuple `(signal, fs)` assumes `time_s = 0` at sample zero. Secondary straps and companion channels are aligned without bridging internal NaN gaps.

Tier 1 returns per-breath **heuristic timing intervals** with a nominal 90% target (`start_s_hdi_lo/hi`, `insp_end_s_hdi_lo/hi`), combining local high-frequency and ripple noise, flanking slope or turning-zone width, rail/staircase plateau span, sample-clock resolution, and phase-adjusted cross-strap residual disagreement. Actual empirical coverage depends on the sensor and whether you compare against on-waveform annotations or a remote airflow reference (where mechanical tape stiction or tubing delay adds a signed transfer lag). Reserve the term Bayesian posterior / HDI for Tier 2 forward-model tests (`phrenic.hypotheses`) and simulation-based inference (`SimulationPosterior`, `to_arviz()`).

Standalone cardiac-derived respiration requires `allow_cardiac_derived=True` in `detect_respiration()` when no direct respiratory channel is present. Calling `extract_cardiac_respiration()` directly returns a run-level spectral rate estimate and dispersion bounds (`rate_bpm`, `rate_bpm_hdi_lo/hi`) by default, abstaining cleanly when beat quality or pre-bandpass respiratory-band SNR is low (or on constant-rate zero-modulation PPG). Exploratory per-breath cycle timing is opt-in via `allow_timing=True`; because single-lead ECG/PPG phase relative to lung volume is anatomically unidentifiable without a respiratory anchor, standalone cardiac breaths are returned as `polarity="unknown"` with wide `±0.25 × period` phase uncertainty.

---

## Command-line interface (`phrenic detect`)

`phrenic detect` accepts CSV, TSV, BIDS `_physio.tsv(.gz)` (reading `SamplingFrequency` and `Columns` from the matching JSON sidecar), and NPZ files, and pairs directly with `phrenic simulate` outputs:

```sh
# Generate a coupled recording with a sigh and a 10 s peak hold
phrenic simulate --out demo --preset quiet_rest --duration-s 90 \
  --sigh-times 25 --hold 55:10 --hold-phase peak

# Extract landmarks, resolve polarity, annotate events, and write qc_report.html
phrenic detect demo/sub-sim_task-rest_desc-acbelt_physio.tsv.gz \
  --sensor ac_belt --ecg demo/ecg.npz --out demo-detect --report

# Optional: add AR(1)-whitened Tier 2 forward-model checks on AC belts
phrenic detect demo/sub-sim_task-rest_desc-acbelt_physio.tsv.gz \
  --sensor ac_belt --ecg demo/ecg.npz --tier2 --out demo-detect-t2 --report
```

Supported `--sensor` values are `airflow`, `nasal_pressure`, `capnogram`, `rip`, `belt`, `ac_belt`, `thermistor`, `impedance`, and `mri_b0`. Companion flags `--ecg`, `--ppg`, and `--spo2` supply cardiac RSA polarity/lag diagnostics and oximetry confirmation, `--rip-chest` and `--rip-abdomen` enable dual-band fusion and effort checks on tabular inputs, `--compensate-lag` shifts thermistor or capnogram landmarks for sensor lag, and `--report` writes `qc_report.html` alongside the five tabular/JSON outputs:

| File | Contents |
| :--- | :--- |
| `breaths.tsv` | Per-breath landmarks (`start_s`, `insp_peak_s`, `insp_end_s`, `exp_start_s`, `exp_peak_s`, `end_s`, `duration_s`, `ti_s`, `te_s`, `peak_dwell_s`, `trough_dwell_s`, `excursion`, `vt_l`, `clipped`, `polarity_known`, `start_s_hdi_lo/hi`, `insp_end_s_hdi_lo/hi`) |
| `events.tsv` | Detected respiratory and fault events (`onset_s`, `end_s`, `duration_s`, `event_type`, `subtype`, `confidence`, `evidence_tier`, `censored_reason`, `peak_ratio`, `n_breaths`) |
| `resp_events.tsv` | HARP-schema respiratory event records on the input sample clock |
| `sensor_events.tsv` | HARP-schema sensor fault records (clipping, loose straps, motion transients) |
| `metadata.json` | Version, `run_id`, sensor type, polarity and RSA lag diagnostics, run-level rates/scores, and summary metadata |
| `qc_report.html` | Self-contained routine visual QC report (written when `--report` is passed) |

---

## Python API examples

### Checking an AC-coupled belt for hidden phase lead

```python
from phrenic import Hardware, Physiology, Protocol, detect_respiration, simulate

sim = simulate(
    Physiology(rate_bpm=15.0, rsa_amp_bpm=4.0),
    Protocol(duration_s=160.0, fs=50.0),
    Hardware(sensors=("ac_belt", "ecg"), ac_highpass_hz=0.24),
    seed=7,
)
ecg_fs = float(1.0 / (sim["ecg_time_s"][1] - sim["ecg_time_s"][0]))
res = detect_respiration(
    {"ac_belt": (sim["ac_belt"], 50.0), "ecg": (sim["ecg"], ecg_fs, sim["ecg_time_s"])},
    polarity=1,
)
print(round(res.summary["rsa_phase_lag_s"] * 1000), "ms lead; implied HP:", round(res.summary["rsa_implied_ac_hp_hz"], 2), "Hz")
print(res.warnings)
```

### Low-level landmarks, polarity, and Tier 2 forward-model checks

```python
from phrenic import (
    annotate_respiration,
    extract_landmarks,
    infer_polarity,
    refine_with_forward_model,
    score_flat_belt,
    simulate_respiration,
    to_harp_event_tables,
)

sim = simulate_respiration(
    duration_s=120, preset="quiet_rest",
    sigh_times_s=(30.0,), hold_intervals_s=((70.0, 10.0),), hold_phase="peak",
    belt_clip_quantile=0.94, seed=2,
)

pol = infer_polarity(sim["ac_belt"], sim["fs"], sensor="ac_belt", ecg=sim["ecg"], ecg_fs=sim["ecg_fs"])
land = extract_landmarks(sim["ac_belt"], sim["fs"], sensor="ac_belt", ecg=sim["ecg"], ecg_fs=sim["ecg_fs"])

ann = annotate_respiration(
    sim["ac_belt"], sim["fs"],
    sensor="ac_belt",
    ecg=sim["ecg"], ecg_fs=sim["ecg_fs"],
    run_id="demo_run",
)
refined = refine_with_forward_model(ann, sim["ac_belt"], sim["fs"], ac_highpass_hz=0.05)
hold_test = score_flat_belt(sim["ac_belt"], sim["fs"], onset_s=70.0, end_s=80.0, ac_highpass_hz=0.05)
print(pol.polarity, len(land.breaths), hold_test.winning_hypothesis, round(hold_test.log_bf, 2))

resp_events, sensor_events = to_harp_event_tables(refined, run_id="demo_run", source_channel="ac_belt")
```

### Standalone ECG/PPG derived respiration

```python
from phrenic import extract_cardiac_respiration, simulate_respiration

sim = simulate_respiration(duration_s=120, preset="quiet_rest", rate_bpm=14.0, seed=5)
cr = extract_cardiac_respiration(sim["ecg"], sim["ecg_fs"], sensor="ecg", time_s=sim["ecg_time_s"])
print(cr.status, round(cr.rate_bpm, 1), (round(cr.rate_bpm_hdi_lo, 1), round(cr.rate_bpm_hdi_hi, 1)))
```

---

## Key functions and return objects

| Function | Key arguments | Main returned fields |
| :--- | :--- | :--- |
| `detect_respiration(channels, ...)` | `channels` mapping of `(sig, fs[, time_s])`, `polarity="auto"`, `compensate_lag=False`, `tier2=False`, `allow_cardiac_derived=False` | `DetectionResult`: `primary_channel`, `breaths`, `events`, `resp_events`, `sensor_events`, `polarity`, `summary`, `channel_qc`, `warnings`, `abstentions`, `save_report()` |
| `save_detection_report(result, path, ...)` | `DetectionResult` or `AnnotationResult` (+ `signal`, `fs`), `title` | Path to self-contained HTML visual QC report |
| `fuse_rip_straps(chest, abdomen, fs, ...)` | `time_s`, `weight`, `align_phase=False`, `calibrated=False` | `FusionResult`: `signal`, `time_s`, `fs`, `chest_weight`, `phase_lag_s`, `coherence`, `used_channels`, `strap_correlation`, `inverted_strap`, `notes` |
| `infer_polarity(signal, fs, ...)` | `sensor`, `ecg`, `ecg_fs`, `ecg_time_s`, `ppg`, `ppg_fs`, `ppg_time_s` | `PolarityEstimate`: `polarity` (`+1`/`-1`/`None`), `status`, `confidence`, `evidence` (includes `rsa_alignment`, `rsa_plv`, `rsa_phase_lag_s`, `rsa_implied_ac_hp_hz`) |
| `extract_landmarks(signal, fs, ...)` | `sensor`, `polarity="auto"`, `clip_mask`, `loose_mask`, `ecg`/`ppg`, `compensate_lag=False` | `LandmarkResult`: `breaths`, `states`, `state_runs`, `polarity`, `clip_mask`, `loose_mask`, `summary` |
| `annotate_respiration(signal, fs, ...)` | `signal` (1D array or `FusionResult`), `sensor`, `polarity`, `rip_chest`/`rip_abdomen`, `mri_b0`, `spo2`, `ecg`/`ppg`, `motion`, `run_id` | `AnnotationResult`: `landmarks`, `breaths`, `events`, `resp_events`, `sensor_events`, `scores`, `traces`, `polarity`, `summary` |
| `extract_cardiac_respiration(signal, fs, ...)` | `sensor="ecg"|"ppg"`, `time_s`, `allow_timing=False` | `CardiacRespResult`: `status`, `timing_abstained`, `abstention_reason`, `rate_bpm`, `rate_bpm_hdi_lo/hi`, `landmarks`, `snr` |

---

## Multi-cohort benchmark summary

Frozen multi-cohort evaluation across open-licence and HARP human datasets (`phrenic` v0.6 development freeze):

| Modality / Task | Benchmark cohort | `phrenic` performance | Notes |
| :--- | :--- | :--- | :--- |
| **Capnography onsets** | CapnoBase (42 patients) | **0.99 exp (47 ms)** · **0.96 inh (70 ms)** | Zero-centred curvature-knee errors |
| **Airflow onsets** | Canterbury (20 adults, 60 runs) | **0.78 F1 (10 ms)** | Interpolated balanced-flow zero-crossing |
| **Dual rotary circumference tapes vs. airflow** | CPAP (30) · PEEP (59 live) | **CPAP 0.948 F1 (80 ms)** · **PEEP 0.602 F1 (206 ms)** at ±500 ms (PEEP 0.978 count ratio, 0.938 med F1 at ±1.25 s) | Instantaneous Konno–Mead fusion; Canterbury tapes carry 150–440 ms Coulomb stiction lag |
| **ICU thoracic impedance** | BIDMC (53 rec.) · Barcelona SICU (51) | **BIDMC 0.896 mean / 0.966 med F1 (48 ms)** (human ceiling 0.937) · **Barcelona 0.803 med F1 (64 ms)** vs. CO₂ | Clipped-peak midpoint centering + ripple pruning |
| **4-state hold belt (10 Hz)** | Szymański et al. (12 runs) | **0.904 insp (153 ms)** · **0.898 exp (195 ms)** | Preserves multi-second holds; 0 polarity inversions under `auto` |
| **Voluntary breath-holds** | UCLA CNP (60) · NKI-Rockland (60) | **UCLA 0.931 F1** (99% prec) · **Rockland 0.651 F1** (100% prec) | AC-belt oscillation collapse + RSA polarity |
| **Tapering bursts & deep breaths** | HCP-YA (1,596 human-rated runs + 35 S1) | **Bursts 0.903 AUC** · **Sighs 0.781 AUC (83% S1 recall)** · **Motion specificity 94.3%** | Zero fMRI BOLD; matches Lynch belt burst AUC (0.914) and exceeds human JDP–CJL (0.877) |
| **Awake AC-belt RSA phase-lag check** | BBBD (60) · Schumann (51) · PsPM (60) · BIDMC (46) | **BBBD DC +3 ms** · **Schumann DC −181 ms** · **PsPM AC +395 ms (0.22 Hz implied HP)** · **BIDMC ICU 0/46 false warnings** | Hardware-free warning for causal AC belt phase lead |

---

## Practical limits and caveats

- **Strap polarity:** `fuse_rip_straps()` expects both straps to be expansion-positive. When two straps move persistently out of phase, `phrenic` keeps one strap for timing and retains both raw straps for review rather than asserting which strap is miswired. On a single belt with unknown sign, pass `polarity="auto"` with ECG or PPG; without cardiac support, unknown-polarity cycles retain valid timing in instrument orientation.
- **Sensor choice matters:** Pass `sensor="ac_belt"` for AC-coupled scanner belts (which decay exponentially during holds), `sensor="rip"` for DC-coupled inductance or circumference straps, `sensor="impedance"` for bedside thoracic impedance, and `sensor="belt"` for generic displacement belts.
- **Relative vs. physical depth:** Only calibrated `sensor="airflow"` (L/s) populates physical tidal volume (`vt_l`); belts report relative excursion units unless calibrated straps are fused with `calibrated=True`.
- **Clinical interpretation:** Event confidence and clinical pause subtypes (`central_apnoea`, `obstructive_apnoea`) depend on recording support and available auxiliary channels (dual RIP + SpO₂); inspect flagged events visually with `save_detection_report()` before clinical interpretation.
