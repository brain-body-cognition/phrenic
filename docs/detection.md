# Landmarks & Event Detection

`phrenic` extracts breath-by-breath landmarks, fuses dual chest and abdomen belts, checks belt orientation and hidden AC phase lag against simultaneous heartbeats, annotates respiratory events, and generates a self-contained HTML quality-control report.

For accuracy numbers and real-data examples across sensors, see [How Accurate Is It?](detection-performance.md). For full multi-cohort benchmark tables and methods, see [Technical Validation](detection-validation.md).

## When to use `phrenic` vs. `neuroresp`

Use `phrenic` when you already have a direct respiratory signal—airflow, nasal pressure, capnogram, belts, thermistor, thoracic impedance, or MRI B0—and want breath timing, event detection, and visual QC. Use [`neuroresp`](https://github.com/brain-body-cognition/neuroresp) when you need to recover breathing indirectly from fMRI, MEG, or fNIRS recordings or denoise brain scans.

## Quick start

Pass whatever channels you recorded to `detect_respiration()` as `(signal, fs)` or `(signal, fs, time_s)` tuples. `phrenic` checks channel quality, selects the strongest timing channel, fuses dual belts automatically, uses companion ECG or PPG for polarity and AC phase-lead checks, and flags anything worth inspecting.

```python
from phrenic import Hardware, Physiology, Protocol, detect_respiration, save_detection_report, simulate

sim = simulate(
    Physiology.from_preset("quiet_rest", rsa_amp_bpm=4.0),
    Protocol(duration_s=120.0, fs=50.0, sigh_times_s=(32.0,), hold_intervals_s=((76.0, 10.0),), hold_phase="trough"),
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
    run_id="demo_run",
)
print(res.primary_channel, len(res.breaths), res.polarity.status, res.warnings)
save_detection_report(res, "demo_qc.html")
```

`save_detection_report()` writes a standalone HTML file with an overview of the full recording, three zoomed waveform windows (including an automatic zoom onto the highest-uncertainty or flagged segment), breath distributions, and plain-English warnings or abstentions.

![Routine visual QC overview and zoomed breath landmarks](figures/detection_qc_preview.png)

*Example output from `detect_respiration()` and `save_detection_report()`: full-run overview marking a sigh and a 10 s trough hold (top), and a zoomed window with detected breath starts, peaks, and nominal 90% timing intervals (bottom).*

## Command-line usage

`phrenic detect` reads CSV, TSV, BIDS `_physio.tsv(.gz)` (picking up sampling rate and columns from the JSON sidecar), and NPZ files. Pass `--report` to write `qc_report.html` alongside the TSV and JSON outputs.

```sh
# Detect landmarks and events from a BIDS scanner belt with companion ECG, plus visual QC
phrenic detect sub-01_task-rest_desc-acbelt_physio.tsv.gz \
  --sensor ac_belt --ecg ecg.npz --out results_sub01 --report

# Optional: add forward-model checks on ambiguous AC-belt holds, sighs, and bursts
phrenic detect sub-01_task-rest_desc-acbelt_physio.tsv.gz \
  --sensor ac_belt --ecg ecg.npz --tier2 --out results_sub01_t2 --report
```

Supported `--sensor` values are `airflow`, `nasal_pressure`, `capnogram`, `rip`, `belt`, `ac_belt`, `thermistor`, `impedance`, and `mri_b0`. Each run writes `breaths.tsv`, `events.tsv`, HARP-compatible `resp_events.tsv` and `sensor_events.tsv`, `metadata.json`, and (with `--report`) `qc_report.html`.

## Common recipes

### Check an AC-coupled belt for hidden phase lead

Many lab and MRI breathing belts contain a high-pass filter that shifts belt peaks hundreds of milliseconds ahead of real lung expansion, distorting cross-correlations with pupil size, EEG, or fMRI. When you supply ECG or PPG alongside a belt in awake spontaneous breathing, `phrenic` measures the phase lag between the belt peak and cardiac respiratory sinus arrhythmia (RSA) and warns you automatically if the belt leads by more than 200 ms.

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
print(round(res.summary["rsa_phase_lag_s"] * 1000), "ms lead; implied cutoff:", round(res.summary["rsa_implied_ac_hp_hz"], 2), "Hz")
print(res.warnings)
```

### Standalone ECG or PPG breathing rate

When no direct respiratory sensor was recorded, `extract_cardiac_respiration()` estimates run-level breathing rate with dispersion bounds and abstains cleanly when cardiac modulation is too weak. Exploratory breath-by-breath cycles are opt-in via `allow_timing=True` (returned without anatomical inhale/exhale sign because single-lead cardiac phase relative to lung volume is unidentifiable on its own).

```python
from phrenic import extract_cardiac_respiration, simulate_respiration

sim = simulate_respiration(duration_s=120, preset="quiet_rest", rate_bpm=14.0, seed=5)
cr = extract_cardiac_respiration(sim["ecg"], sim["ecg_fs"], sensor="ecg", time_s=sim["ecg_time_s"])
print(cr.status, round(cr.rate_bpm, 1), (round(cr.rate_bpm_hdi_lo, 1), round(cr.rate_bpm_hdi_hi, 1)))
```

### Forward-model checks on ambiguous AC-belt events

For clipped sighs, flat segments, or candidate bursts on AC-coupled scanner belts, pass `tier2=True` to `detect_respiration()` or call `refine_with_forward_model()` / `score_flat_belt()` / `score_clipped_breath()` directly to compare explicit physiological hypotheses and recover credible depth bounds on rail-clipped sighs.

```python
from phrenic import annotate_respiration, refine_with_forward_model, score_flat_belt, simulate_respiration

sim = simulate_respiration(
    duration_s=120, preset="quiet_rest",
    sigh_times_s=(30.0,), hold_intervals_s=((70.0, 10.0),), hold_phase="peak",
    belt_clip_quantile=0.94, seed=2,
)
ann = annotate_respiration(sim["ac_belt"], sim["fs"], sensor="ac_belt", ecg=sim["ecg"], ecg_fs=sim["ecg_fs"])
refined = refine_with_forward_model(ann, sim["ac_belt"], sim["fs"], ac_highpass_hz=0.05)
hold = score_flat_belt(sim["ac_belt"], sim["fs"], onset_s=70.0, end_s=80.0, ac_highpass_hz=0.05)
print(hold.winning_hypothesis, round(hold.log_bf, 2), hold.posteriors)
```

## Quick API reference

| Function | Purpose | Key outputs |
| :--- | :--- | :--- |
| `detect_respiration(channels, ...)` | All-in-one multi-channel detector | `breaths`, `events`, `resp_events`, `sensor_events`, `polarity`, `warnings`, `abstentions`, `save_report()` |
| `save_detection_report(result, path)` | Self-contained HTML visual QC report | Single HTML file with overview, zooms, distributions, and warnings |
| `fuse_rip_straps(chest, abdomen, fs)` | Quality-weighted dual-strap fusion | `signal`, `chest_weight`, `coherence`, `used_channels`, `inverted_strap` |
| `extract_landmarks(signal, fs, ...)` | Single-channel breath timing | `breaths` (with nominal 90% heuristic timing intervals), `states`, `clip_mask`, `loose_mask` |
| `annotate_respiration(signal, fs, ...)` | Single-channel landmarks + 5 event families | `breaths`, `events`, HARP tables, `scores`, `traces` |
| `extract_cardiac_respiration(signal, fs)` | Standalone ECG/PPG rate (opt-in timing) | `status`, `rate_bpm`, `rate_bpm_hdi_lo/hi`, `abstention_reason` |
| `refine_with_forward_model(...)` | Opt-in Tier 2 forward-model checks | Re-scored AC-belt holds, clipped sighs, and bursts with Bayesian posteriors |

## Good things to know before running

- **Independent clocks:** Pass `(signal, fs, time_s)` whenever channels start at different times; a 2-tuple assumes `time_s = 0` at sample zero.
- **Tidal volume units:** Only calibrated `sensor="airflow"` (L/s) reports physical tidal volume (`vt_l`). Belts report relative excursion units.
- **Timing intervals:** Default per-breath intervals (`start_s_hdi_lo/hi`, `insp_end_s_hdi_lo/hi`) are fast heuristic uncertainty bands around the waveform landmark (nominal 90% target); reserve Bayesian posterior / HDI claims for Tier 2 forward-model checks and `SimulationPosterior`.
- **Sensor labels matter:** Use `ac_belt` for AC-coupled scanner belts, `rip` for DC-coupled chest/abdomen straps, `impedance` for hospital bedside impedance, and `belt` for general displacement belts.
