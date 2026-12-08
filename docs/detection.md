# Respiratory Landmarks & Event Detection

`phrenic` extracts within-breath landmarks, fuses dual chest/abdomen belts, infers unknown belt polarity from simultaneous heartbeats, and annotates respiratory events and sensor faults on real or simulated recordings.

## When to use `phrenic` vs. `neuroresp`

- **Use `phrenic`** when you already have a direct respiratory waveform (spirometry airflow, capnogram, single or dual chest/abdomen belts, thermistor, thoracic impedance, or MRI B0) and want **within-breath landmarks, dual-belt quality-weighted fusion, cardiac-RSA polarity checks, event annotation (sighs, deep breaths, pauses/holds, bursts, periodic breathing, faults), or forward-model checks**.
- **Use [`neuroresp`](https://github.com/brain-body-cognition/neuroresp)** when you need to **extract breathing indirectly from neuroimaging or cardiac recordings** (fMRI motion/BOLD, MEG head coils, fNIRS, PPG) or build respiratory nuisance regressors to denoise fMRI and fNIRS scans.

## Timing and uncertainty

Pass each channel to `detect_respiration` as `(signal, fs, time_s)` when acquisition origins differ. Timestamps are seconds on a shared recording clock. A pair without timestamps starts at zero. Opposed RIP straps yield a single timing channel and both original waveforms for inspection. Relative opposition alone leaves wiring and physiological effort ambiguous.

Tier 1 returns heuristic timing intervals with a nominal 90% target. Coverage depends on the sensor and reference landmark. The existing `start_s_hdi_lo/hi` and `insp_end_s_hdi_lo/hi` column names remain available for callers. The Tobit depth bounds are equal-tailed intervals under the clipped-breath model.

Standalone cardiac-derived respiration requires `allow_cardiac_derived=True` in the unified detector. Calling `extract_cardiac_respiration` directly estimates rate by default. Request exploratory breath timing with `allow_timing=True`. Its run-level rate bounds describe spectral peak width and between-window variation. The legacy `rate_bpm_hdi_lo/hi` fields carry those bounds.

## How detection works

- **Dual-belt fusion (`fuse_rip_straps`):** Scores each strap by its respiratory-band (0.08–0.70 Hz) power fraction, estimates inter-strap phase lag and coherence, aligns the lagging strap when coherence is adequate (`>= 0.35`), and forms a quality-weighted Konno–Mead sum that down-weights or drops a degraded strap while keeping both raw straps attached for downstream effort checks.
- **Within-breath landmarking (`extract_landmarks`, `infer_polarity`):** Detects rail clipping and loose-strap flatlines, optionally resolves unknown belt polarity from simultaneous ECG or PPG respiratory sinus arrhythmia (`polarity="auto"`), and segments complete breaths into inspiration start, inspiratory/expiratory peaks, end-of-breath, dwell times, and excursions (with tidal volume `vt_l` populated only on calibrated airflow).
- **Event annotation (`annotate_respiration`, `to_harp_event_tables`):** Annotates sighs/deep breaths, tapering bursts, pauses/holds, periodic breathing, and motion/swallow transients, supports auxiliary dual RIP, SpO₂, cardiac, and MRI B0 channels (including clipped-belt depth rescue from MRI B0), and exports HARP-compatible event tables.
- **Optional forward-model checks (`phrenic.hypotheses`, opt-in):** Compares explicit forward models on ambiguous AC-belt segments—clipped breaths (`score_clipped_breath`), AC decay versus strap dropout on flat segments (`score_flat_belt`), bursts versus slow waves (`score_burst_window`), and batch refinement (`refine_with_forward_model`). Kept opt-in because real scanner belts exhibit non-Gaussian drift and strap creep.

---

## Command-line interface (`phrenic detect`)

`phrenic detect` accepts CSV, TSV, BIDS `_physio.tsv(.gz)` (reading `SamplingFrequency` and `Columns` from the matching JSON sidecar), and NPZ files, and pairs cleanly with `phrenic simulate` outputs:

```sh
# Generate a coupled recording with a sigh and a 10 s peak hold
phrenic simulate --out demo --preset quiet_rest --duration-s 90 \
  --sigh-times 25 --hold 55:10 --hold-phase peak

# Extract breath landmarks, resolve belt polarity, and annotate events
phrenic detect demo/sub-sim_task-rest_desc-acbelt_physio.tsv.gz \
  --sensor ac_belt --ecg demo/ecg.npz --out demo-detect

# Optional: add forward-model hypothesis checks on ambiguous AC-belt segments
phrenic detect demo/sub-sim_task-rest_desc-acbelt_physio.tsv.gz \
  --sensor ac_belt --ecg demo/ecg.npz --tier2 --out demo-detect-t2
```

Supported `--sensor` values are `airflow`, `capnogram`, `rip`, `belt`, `ac_belt`, `thermistor`, `impedance`, and `mri_b0`. Optional companion files `--ecg`, `--ppg`, and `--spo2` supply cardiac RSA polarity resolution and oximetry confirmation, `--rip-chest` and `--rip-abdomen` enable dual-band effort checks on tabular inputs, and `--compensate-lag` shifts thermistor or capnogram landmarks back for sensor lag.

Each run writes five files to `--out`:

| File | Contents |
| :--- | :--- |
| `breaths.tsv` | Per-breath landmarks (`start_s`, `insp_peak_s`, `exp_peak_s`, `end_s`, `duration_s`, `ti_s`, `te_s`, `peak_dwell_s`, `trough_dwell_s`, `excursion`, `vt_l`, `clipped`, `polarity_known`, `segment`) |
| `events.tsv` | Detected respiratory and fault events (`onset_s`, `end_s`, `duration_s`, `event_type`, `subtype`, `confidence`, `evidence_tier`, `censored_reason`, `peak_ratio`, `n_breaths`) |
| `resp_events.tsv` | HARP-schema respiratory event records on the input sample clock |
| `sensor_events.tsv` | HARP-schema sensor fault records (clipping, loose straps, motion transients) |
| `metadata.json` | Version, `run_id`, sensor type, polarity estimate, run-level rates/scores, and summary diagnostics |

---

## Python API

### Dual-belt fusion and event annotation

When you record two belts (chest and abdomen) where one strap is cleaner than the other, fuse them first with `fuse_rip_straps()` and pass the resulting `FusionResult` straight into `annotate_respiration()`:

```python
from phrenic import annotate_respiration, fuse_rip_straps, simulate_respiration

sim = simulate_respiration(
    duration_s=120, preset="quiet_rest",
    sigh_times_s=(30.0,), hold_intervals_s=((70.0, 10.0),), hold_phase="trough", seed=1,
)

# Both straps must be expansion-positive; noisier straps are automatically down-weighted
fused = fuse_rip_straps(sim["rip_chest_volume"], sim["rip_abdomen_volume"], sim["fs"])
print(round(fused.chest_weight, 2), fused.coherence, fused.used_channels)

# Annotate breaths, deep breaths/sighs, and pauses while retaining both raw straps for effort checks
ann = annotate_respiration(
    fused, fused.fs,
    sensor="rip",
    polarity=1,          # pass polarity="auto" with ecg/ppg when belt sign is unknown
    run_id="dual_belt_demo",
)
print(ann.breaths[["start_s", "duration_s", "ti_s", "te_s", "excursion"]].head())
print(ann.events[["onset_s", "end_s", "event_type", "subtype", "confidence"]])
```

### Single-sensor landmarks and polarity inference

```python
from phrenic import extract_landmarks, infer_polarity, simulate_respiration

sim = simulate_respiration(duration_s=120, preset="quiet_rest", seed=1)

# Infer unknown belt sign from simultaneous ECG (or PPG) respiratory sinus arrhythmia
pol = infer_polarity(sim["ac_belt"], sim["fs"], sensor="ac_belt", ecg=sim["ecg"], ecg_fs=sim["ecg_fs"])
print(pol.polarity, pol.status, round(pol.confidence, 2))

# Extract complete breaths, phase states, and clip/loose masks
land = extract_landmarks(
    sim["ac_belt"], sim["fs"],
    sensor="ac_belt",
    ecg=sim["ecg"], ecg_fs=sim["ecg_fs"],
)
print(land.breaths[["start_s", "duration_s", "ti_s", "te_s", "clipped"]].head())
```

### Event annotation and optional forward-model checks

```python
from phrenic import (
    annotate_respiration,
    refine_with_forward_model,
    score_clipped_breath,
    score_flat_belt,
    simulate_respiration,
    to_harp_event_tables,
)

sim = simulate_respiration(
    duration_s=120, preset="quiet_rest",
    sigh_times_s=(30.0,), hold_intervals_s=((70.0, 10.0),), hold_phase="peak",
    belt_clip_quantile=0.94, seed=2,
)

# Default event annotation
ann = annotate_respiration(
    sim["ac_belt"], sim["fs"],
    sensor="ac_belt",
    ecg=sim["ecg"], ecg_fs=sim["ecg_fs"],
    run_id="demo_run",
)
print(ann.events[["onset_s", "end_s", "event_type", "subtype", "confidence"]])

# Optional forward-model hypothesis refinement on AC belts
refined = refine_with_forward_model(ann, sim["ac_belt"], sim["fs"], ac_highpass_hz=0.05)

# Inspect a single flat segment directly
hold_test = score_flat_belt(sim["ac_belt"], sim["fs"], onset_s=70.0, end_s=80.0, ac_highpass_hz=0.05)
print(hold_test.winning_hypothesis, round(hold_test.log_bf, 2), hold_test.posteriors)

# Export HARP tables directly
resp_events, sensor_events = to_harp_event_tables(ann, run_id="demo_run", source_channel="ac_belt")
```

---

## Key parameters and return objects

| Function | Key arguments | Main returned fields |
| :--- | :--- | :--- |
| `fuse_rip_straps(chest, abdomen, fs, ...)` | `time_s`, `weight` (`None` = adaptive), `align_phase=True`, `calibrated=False` | `FusionResult`: `signal`, `time_s`, `fs`, `chest_weight`, `phase_lag_s`, `coherence`, `used_channels`, `notes` |
| `infer_polarity(signal, fs, ...)` | `sensor`, `ecg`, `ecg_fs`, `ppg`, `ppg_fs` | `PolarityEstimate`: `polarity` (`+1`/`-1`/`None`), `status`, `confidence`, `evidence` |
| `extract_landmarks(signal, fs, ...)` | `sensor`, `polarity="auto"`, `clip_mask`, `loose_mask`, `ecg`/`ppg`, `compensate_lag=False` | `LandmarkResult`: `breaths`, `states`, `state_runs`, `polarity`, `clip_mask`, `loose_mask`, `summary` |
| `annotate_respiration(signal, fs, ...)` | `signal` (1D array or `FusionResult`), `sensor`, `polarity`, `rip_chest`/`rip_abdomen`, `mri_b0`, `spo2`, `ecg`/`ppg`, `motion`, `run_id` | `AnnotationResult`: `landmarks`, `breaths`, `events`, `resp_events`, `sensor_events`, `scores`, `traces`, `polarity`, `summary` |

---

## Annotated event families

| `event_type` | Common `subtype` values | Primary cues and scope |
| :--- | :--- | :--- |
| `sigh` | `isolated_sigh`, `deep_breath` | Smoothed prominence, duration, and 6 s RMS elevation on unclipped or rail-preserving traces |
| `tapering_burst` | `tapering_burst` | Multi-scale log-RMS asymmetric surge-and-taper kernels (8, 16, 32 s) with soft pre-burst dip support |
| `pause_or_hold` | `peak_hold`, `trough_hold`, `hold_phase_unknown`, `central_pause`, `obstructive_apnoea`, `hypopnoea` | Respiratory-band oscillation collapse; AC-belt decay slope plus cardiac-RSA polarity separates peak from trough holds; dual RIP and SpO₂ separate central vs. obstructive events when available |
| `periodic_breathing` | `periodic_breathing` | Low-frequency cyclic waxing and waning in the breath-amplitude envelope |
| `swallow_or_motion` | `transient_motion`, `cough_exploratory` | Sharp transient spikes rejected as motion on single belts; sharp expiratory airflow/thermistor spikes tagged as exploratory coughs |

---

## Practical limits and caveats

- **Strap polarity:** `fuse_rip_straps()` expects both straps to be expansion-positive. When belt sign is unknown on a single belt, pass `polarity="auto"` alongside ECG or PPG so polarity is inferred from respiratory sinus arrhythmia; without a cardiac channel, unknown-polarity cycles keep valid timing but have no anatomical inhalation/exhalation sign.
- **Sensor choice matters:** Pass `sensor="ac_belt"` for AC-coupled scanner belts (which decay exponentially during holds), `sensor="rip"` for DC-coupled inductance straps (or `FusionResult`), and `sensor="belt"` for generic displacement belts.
- **Relative vs. physical depth:** Only calibrated `sensor="airflow"` (L/s) populates physical tidal volume (`vt_l`); belts report relative excursion units unless calibrated straps are fused with `calibrated=True`.
- **Short-window abstention and clinical events:** Event confidence and clinical pause subtypes (`central_pause`, `obstructive_apnoea`) depend on recording support and available auxiliary channels (dual RIP + SpO₂); inspect flagged events on real cohort traces before treating subtypes as clinical diagnoses.
