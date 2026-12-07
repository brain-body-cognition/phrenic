# Respiratory Landmarks & Event Detection

`phrenic` includes a pure-Python detection stack for extracting within-breath landmarks, resolving unknown breathing-belt polarity, and annotating spontaneous respiratory events and sensor faults on real or simulated recordings. Everything runs in NumPy, SciPy, and pandas with no external toolboxes or trained neural networks.

## Two-tier design

- **Tier 1 (`phrenic.landmarks` and `phrenic.detect`, default):** Fast, transparent physiology-informed rules covering breath onsets and dwells, cardiac-RSA polarity inference, spontaneous sighs and tapering bursts, voluntary or spontaneous holds, periodic breathing, motion/swallow transients, and HARP-compatible event table export.
- **Tier 2 (`phrenic.hypotheses`, opt-in diagnostic):** Local forward-model hypothesis scoring for ambiguous AC-belt candidates: Tobit rail-censored likelihood for clipped breaths (`score_clipped_breath`), competing AC-decay vs. strap-dropout models for flat segments (`score_flat_belt`), burst vs. slow-wave models (`score_burst_window`), and batch refinement (`refine_with_forward_model`).

In paired real-human benchmarks across 1,596 resting fMRI runs and 720 cued breath-holds, Tier 1 won as the default detector because real scanner belts contain non-Gaussian drift and strap creep. Tier 2 stays opt-in for inspecting individual clipped breaths or ambiguous holds. See [Benchmarks & Status](DETECTION_STATUS.md) for the full real-cohort validation tables.

---

## Command-line interface (`phrenic detect`)

`phrenic detect` accepts CSV, TSV, BIDS `_physio.tsv(.gz)` (reading `SamplingFrequency` and `Columns` from the matching JSON sidecar), and NPZ files, and pairs cleanly with `phrenic simulate` outputs:

```sh
# Generate a coupled recording with a sigh and a 10 s peak hold
phrenic simulate --out demo --preset quiet_rest --duration-s 90 \
  --sigh-times 25 --hold 55:10 --hold-phase peak

# Run Tier 1 landmarks, cardiac-RSA polarity resolution, and event annotation
phrenic detect demo/sub-sim_task-rest_desc-acbelt_physio.tsv.gz \
  --sensor ac_belt --ecg demo/ecg.npz --out demo-detect

# Optional: add Tier 2 forward-model hypothesis refinement on AC belts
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

### Breath landmarks and polarity inference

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

### Event annotation and optional Tier 2 scoring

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

# Tier 1 default annotation
ann = annotate_respiration(
    sim["ac_belt"], sim["fs"],
    sensor="ac_belt",
    ecg=sim["ecg"], ecg_fs=sim["ecg_fs"],
    run_id="demo_run",
)
print(ann.events[["onset_s", "end_s", "event_type", "subtype", "confidence"]])

# Optional Tier 2 forward-model refinement on AC belts
refined = refine_with_forward_model(ann, sim["ac_belt"], sim["fs"], ac_highpass_hz=0.05)

# Inspect a single flat segment directly
hold_test = score_flat_belt(sim["ac_belt"], sim["fs"], onset_s=70.0, end_s=80.0, ac_highpass_hz=0.05)
print(hold_test.winning_hypothesis, round(hold_test.log_bf, 2), hold_test.posteriors)

# Export HARP tables directly
resp_events, sensor_events = to_harp_event_tables(ann, run_id="demo_run", source_channel="ac_belt")
```

---

## Annotated event families

| `event_type` | Common `subtype` values | Primary cues and scope |
| :--- | :--- | :--- |
| `sigh` | `isolated_sigh`, `deep_breath` | Smoothed prominence, duration, and 6 s RMS elevation on unclipped or rail-preserving traces |
| `tapering_burst` | `tapering_burst` | Multi-scale log-RMS asymmetric surge-and-taper kernels (8, 16, 32 s) with soft pre-burst dip support |
| `pause_or_hold` | `peak_hold`, `trough_hold`, `hold_phase_unknown`, `central_pause`, `obstructive_apnoea`, `hypopnoea` | Respiratory-band oscillation collapse; AC-belt decay slope plus cardiac-RSA polarity separates peak from trough holds; dual RIP and SpO₂ separate central vs. obstructive events when available |
| `periodic_breathing` | `periodic_breathing` | Low-frequency cyclic waxing and waning in the breath-amplitude envelope |
| `swallow_or_motion` | `transient_motion`, `cough_exploratory` | Sharp transient spikes rejected as motion on single belts; sharp expiratory airflow/thermistor spikes tagged as exploratory coughs |

See [Benchmarks & Status](DETECTION_STATUS.md) for current real-cohort accuracy, cross-sensor transfer limits, and the Tier 1 vs. Tier 2 empirical comparison.
