# Landmarks & Event Detection

`phrenic` finds breath-by-breath landmarks, fuses dual chest and abdomen belts, checks belt orientation and hidden AC phase lag against simultaneous heartbeats, flags respiratory events and sensor faults, and writes a standalone HTML quality-control report.

See the [Quality Control Guide](detection-qc.md) for a practical walkthrough of `qc_pass`, spectral plots, and `inspect_window()` ([QC Technical Reference](detection-qc-reference.md) for full equations and thresholds); [How Accurate Is Detection?](detection-performance.md) for a plain-English accuracy overview; and [Technical Validation](detection-validation.md) for full multi-cohort tables.

## When to use `phrenic` vs. `neuroresp`

Use `phrenic` when you have a direct respiratory recording—airflow, nasal pressure, capnogram, belts, thermistor, thoracic impedance, or MRI B0—and want breath timing, event annotation, and visual QC. Use [`neuroresp`](https://github.com/brain-body-cognition/neuroresp) when you need to extract breathing indirectly from fMRI, MEG, or fNIRS signals or denoise brain scans.

## Quick start

Pass your recorded channels to `detect_respiration()` as `(signal, fs)` or `(signal, fs, time_s)` tuples. `phrenic` checks channel quality, picks the strongest timing channel, fuses dual belts automatically, uses companion ECG or PPG for polarity and AC phase-lead checks, and collects any warnings or abstentions in plain English.

```python
from phrenic import detect_respiration, save_detection_report, simulate_respiration

sim = simulate_respiration(
    duration_s=120, preset="quiet_rest",
    sigh_times_s=(32.0,), hold_intervals_s=((76.0, 10.0),), hold_phase="trough", seed=1,
)

res = detect_respiration(
    {
        "rip": (sim["rip_volume"], sim["fs"]),
        "ecg": (sim["ecg"], sim["ecg_fs"], sim["ecg_time_s"]),
    },
    run_id="demo_run",
)
print(res.breaths[["start_s", "insp_end_s", "duration_s", "ie_ratio"]].head(3))
print(res.events[["onset_s", "duration_s", "event_type", "subtype"]])
save_detection_report(res, "demo_qc.html")
```

`save_detection_report()` writes a self-contained HTML file (no internet or web stack required) with a status header, a full-recording overview, three zoomed trace windows including an automatic zoom onto the highest-uncertainty or flagged segment, breath distributions, and plain-English warnings.

![Routine visual QC overview and zoomed breath landmarks](figures/detection_qc_preview.png)

*Example HTML QC report on a fused dual-belt recording with a sigh and a 10 s hold (top), plus one of the three zoomed landmark windows showing detected breath starts, peaks, and nominal 90% timing intervals (bottom).*

## Command-line usage

`phrenic detect` reads CSV, TSV, BIDS `_physio.tsv(.gz)` (reading sampling rate and column names from the matching JSON sidecar), and NPZ files. Add `--report` to generate `qc_report.html` alongside the tabular outputs.

```sh
# Detect landmarks and events from a scanner belt with companion ECG, plus visual QC
phrenic detect sub-01_task-rest_desc-acbelt_physio.tsv.gz \
  --sensor ac_belt --ecg ecg.npz --out results_sub01 --report

# Add opt-in forward-model checks (Tier 2) on ambiguous AC-belt holds, sighs, and bursts
phrenic detect sub-01_task-rest_desc-acbelt_physio.tsv.gz \
  --sensor ac_belt --ecg ecg.npz --tier2 --out results_sub01_t2 --report
```

Supported `--sensor` values are `airflow`, `nasal_pressure`, `capnogram`, `rip`, `belt`, `ac_belt`, `thermistor`, `impedance`, and `mri_b0`. Each run writes `breaths.tsv`, `events.tsv`, HARP-compatible `resp_events.tsv` and `sensor_events.tsv`, `metadata.json`, and (with `--report`) `qc_report.html`.

## Common recipes

### Fuse dual chest and abdomen belts

Pass both straps to `detect_respiration()` as `rip_chest` and `rip_abdomen`. `phrenic` weights cleaner straps higher, guards against persistently opposed wiring so the straps do not cancel each other out, and retains both original waveforms for effort checks.

```python
from phrenic import Hardware, Physiology, Protocol, detect_respiration, simulate

sim = simulate(Physiology.from_preset("quiet_rest"), Protocol(duration_s=90.0, fs=50.0), Hardware(sensors=("rip",)), seed=3)
res = detect_respiration(
    {"rip_chest": (sim["rip_chest_volume"], 50.0), "rip_abdomen": (sim["rip_abdomen_volume"], 50.0)}
)
print(res.primary_channel, len(res.breaths), round(res.fusion.chest_weight, 2))
```

### Check an AC-coupled belt for hidden phase lead

Many lab and MRI breathing belts contain a high-pass filter that shifts belt peaks hundreds of milliseconds ahead of true lung expansion, quietly distorting lag analyses with pupil size, EEG, or fMRI. When you supply ECG or PPG alongside a belt during awake spontaneous breathing, `phrenic` measures the lag between belt peaks and cardiac respiratory sinus arrhythmia (RSA) and warns you automatically when the belt leads by more than 200 ms.

```python
from phrenic import Hardware, Physiology, Protocol, detect_respiration, simulate

sim = simulate(
    Physiology(rate_bpm=15.0, rsa_amp_bpm=4.0),
    Protocol(duration_s=160.0, fs=50.0),
    Hardware(sensors=("ac_belt", "ecg"), ac_highpass_hz=0.24, ecg_fs=250.0),
    seed=7,
)
res = detect_respiration(
    {"ac_belt": (sim["ac_belt"], 50.0), "ecg": (sim["ecg"], 250.0, sim["ecg_time_s"])},
    polarity=1,
)
print(round(res.summary["rsa_phase_lag_s"] * 1000), "ms lead; implied cutoff:", round(res.summary["rsa_implied_ac_hp_hz"], 2), "Hz")
print(res.warnings)
```

### Estimate breathing rate from standalone ECG or PPG

When no direct respiratory sensor was recorded, `extract_cardiac_respiration()` estimates run-level breathing rate with dispersion bounds and abstains cleanly when cardiac modulation is weak. Exploratory breath-by-breath cycles are opt-in via `allow_timing=True`; because single-lead cardiac phase relative to lung volume is anatomically unidentifiable on its own, those cycles are returned with `polarity="unknown"`.

```python
from phrenic import extract_cardiac_respiration, simulate_respiration

sim = simulate_respiration(duration_s=120, preset="quiet_rest", rate_bpm=14.0, seed=5)
cr = extract_cardiac_respiration(sim["ecg"], sim["ecg_fs"], sensor="ecg", time_s=sim["ecg_time_s"])
print(cr.status, round(cr.rate_bpm, 1), (round(cr.rate_bpm_hdi_lo, 1), round(cr.rate_bpm_hdi_hi, 1)))
```

### Run opt-in Tier 2 forward-model checks on AC belts

Default detection (Tier 1) uses fast physiology-informed rules. For ambiguous clipped sighs, flat holds, or bursts on AC-coupled scanner belts, opt-in Tier 2 (`tier2=True` or `phrenic.hypotheses`) compares explicit mechanistic forward models to compute hypothesis posteriors and credible depth bounds on rail-clipped sighs.

```python
from phrenic import annotate_respiration, refine_with_forward_model, score_flat_belt, simulate_respiration

sim = simulate_respiration(
    duration_s=120, preset="quiet_rest",
    sigh_times_s=(30.0,), hold_intervals_s=((70.0, 10.0),), hold_phase="peak",
    belt_clip_quantile=0.94, seed=2,
)
ann = annotate_respiration(sim["ac_belt"], sim["fs"], sensor="ac_belt", ecg=sim["ecg"], ecg_fs=sim["ecg_fs"])
refined = refine_with_forward_model(ann, sim["ac_belt"], sim["fs"], ac_highpass_hz=0.05)
print(refined.events[["onset_s", "event_type", "subtype", "confidence"]])

hold = score_flat_belt(
    sim["ac_belt"], sim["fs"], onset_s=70.0, end_s=80.0,
    polarity=ann.polarity.polarity, ac_highpass_hz=0.05,
)
print(hold.winning_hypothesis, round(hold.log_bf, 2), hold.posteriors)
```

## Quick API reference

| Function | Purpose | Key outputs |
| :--- | :--- | :--- |
| `detect_respiration(channels, ...)` | All-in-one multi-channel detector | `breaths`, `events`, `resp_events`, `sensor_events`, `polarity`, `warnings`, `abstentions`, `save_report()` |
| `save_detection_report(result, path)` | Standalone HTML visual QC report | Single HTML file with overview, zooms, distributions, and warnings |
| `fuse_rip_straps(chest, abdomen, fs)` | Quality-weighted dual-strap fusion | `signal`, `chest_weight`, `coherence`, `used_channels`, `inverted_strap` |
| `extract_landmarks(signal, fs, ...)` | Single-channel breath timing | `breaths` (with nominal 90% heuristic timing intervals), `states`, `clip_mask`, `loose_mask` |
| `annotate_respiration(signal, fs, ...)` | Single-channel landmarks + 5 event families | `breaths`, `events`, HARP tables, `scores`, `traces` |
| `extract_cardiac_respiration(signal, fs)` | Standalone ECG/PPG rate (opt-in timing) | `status`, `rate_bpm`, `rate_bpm_hdi_lo/hi`, `abstention_reason` |
| `refine_with_forward_model(...)` | Opt-in Tier 2 forward-model checks | Re-scored AC-belt holds, clipped sighs, and bursts with Bayesian posteriors |

## Good things to know before running

- **Independent clocks:** Pass `(signal, fs, time_s)` whenever channels start at different times; a 2-tuple assumes `time_s = 0` at sample zero.
- **Physical volume units:** Only calibrated `sensor="airflow"` (L/s) reports physical tidal volume (`vt_l`). Belts report relative excursion units.
- **Timing intervals:** Default per-breath intervals (`start_s_hdi_lo/hi`, `insp_end_s_hdi_lo/hi`) are fast heuristic uncertainty bands around the waveform landmark (nominal 90% target). Bayesian posterior intervals come from Tier 2 forward-model checks and `SimulationPosterior`.
- **Sensor labels matter:** Pass `ac_belt` for AC-coupled scanner belts, `rip` for DC-coupled chest/abdomen straps, `impedance` for hospital bedside impedance, and `belt` for general displacement belts.
