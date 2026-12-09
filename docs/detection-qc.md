# Quality Control Guide

A breath table is only as trustworthy as the recording behind it. Normal-looking summary numbers—like a 15 bpm average breathing rate—can easily hide a 60-second slipped belt, a giant movement tug, a mouthpiece disconnection at the end of a session, or a strap wired upside down.

`phrenic` checks your recording automatically every time you run `detect_respiration()`. You do not need to configure thresholds by hand to get a clear read on whether a session is clean.

> Looking for the signal-processing definitions, STFT/SQI equations, cohort calibration numbers, or the full threshold table? See the [QC Technical Reference](detection-qc-reference.md).

## The 60-second QC workflow

Three lines cover most day-to-day studies:

```python
from phrenic import detect_respiration

res = detect_respiration({"ac_belt": (belt, 50.0), "ecg": (ecg, 250.0)})

# 1. Keep only clean breaths for downstream analysis
clean_breaths = res.breaths[res.breaths["qc_pass"]]

# 2. Check plain-English notices
print("Warnings:", res.warnings)
print("Advisories:", res.advisories)

# 3. Generate a single-file HTML visual report you can open in any browser
res.save_report("qc_report.html")
```

If you are running from the terminal, add `--report` to get the exact same HTML file automatically:

```bash
phrenic detect recording.csv --sensor ac_belt --fs 50 --report qc_report.html
```

## Reading the status badge

Every HTML report carries one badge in the top right corner so you can triage a batch of participants quickly:

- **`QC Pass` (green):** No hardware faults or signal-quality warnings fired. Your recording is clean and ready to analyse.
- **`Check Advisories` (blue):** The signal looks intact, but a summary metric sits outside typical quiet adult rest—for example, slow 6 bpm paced breathing or fast 30 bpm exercise. If that matches your protocol, you are good to go.
- **`Check Warnings` (amber):** Something in the signal or setup likely needs a look—a slipped belt, rail clipping, a big movement tug, a dropout, a wrong sampling rate, or an inverted strap. Open the plots below to see exactly where and why.

## Reading the plots at a glance

The spectral QC figure (included automatically inside `save_report()` and also available standalone via `res.plot_spectral("spectral.png")`) stacks three time-aligned tracks on top of a frequency summary:

1. **Primary breathing trace (top):** Your actual waveform, scaled so one giant movement spike never squashes the rest of the recording flat. Red triangles mark off-scale spikes; red shading marks clipped rails; grey shading marks loose or dropped-out stretches.
2. **Spectrogram + cyan breath-rate dots (second row):** Clean breathing shows up as a bright, steady horizontal band around `0.15–0.35 Hz` (9–21 bpm), with cyan `phrenic` dots riding straight down the middle of it. Vertical bright flashes are movement tugs; black holes mean breathing vanished from the signal.
3. **Continuous Signal Quality Index (third row):** A single `0–1` quality score over time. Staying near `1.0` means clean, periodic breathing; dipping into the red zone below `0.40` pinpoints the exact seconds where the sensor dropped out or went noisy.
4. **Frequency spectrum & cross-channel coherence (bottom):** Shows your dominant breathing frequency (`f0`) and its natural `2×f0` shape harmonic on a readable log scale (with breaths/min along the top). When you pass multiple channels—like dual belts, airflow, ECG, or PPG—the bottom-right panel shows whether those channels actually agree on the same breathing rhythm.

![Real open-licence PEEP Subject 01 multi-channel QC](figures/qc_spectral_peep_multichannel.png)

*What a dropout looks like on real data (Canterbury PEEP Subject 01, airflow plus chest and abdomen straps). Breathing is rock-solid for the first 17 minutes (SQI near 1.0, chest and abdomen coherence 0.95 and 0.90 at 12 bpm), then the mouthpiece comes off at 1025 s: the trace flattens into noise, the spectrogram goes black, and SQI drops straight to 0.*

![Real open-licence BIDMC15 cardiorespiratory QC](figures/qc_spectral_bidmc_cardiorespiratory.png)

*What a multi-sensor ICU recording looks like (BIDMC15, thoracic impedance plus ECG and PPG). Right at 380 s the impedance amplitude drops and SQI dips below 0.40, while across the whole run ECG heart-rate modulation (RSA, coherence 0.72) and PPG baseline (coherence 0.53) both line up right on the 16 bpm breathing peak—with the sharp 107 bpm heartbeat peak visible separately on the right.*

## Zooming into any suspicious moment

Whenever a warning points to a timestamp—or you want to check a specific experimental trial or task block—call `res.inspect_window(start_s, end_s)`. It gives you both the exact numbers for that slice (`win.stats`) and a two-row zoom pairing the raw trace and detected landmarks directly above the local spectrogram and SQI curve:

```python
win = res.inspect_window(980.0, 1060.0, output_path="dropout_zoom.png")
print(win.stats["window_sqi_mean"], win.stats["usable_pct"], win.stats["n_breaths"])
```

![Real open-licence window inspection showing clean breathing transitioning into a dropout](figures/qc_window_peep_dropout.png)

*Zooming into 980–1060 s of PEEP Subject 01 shows the exact second breathing stops at 1025 s, turning into quantization noise as the glowing 0.20 Hz ridge disappears and SQI falls from 1.0 to 0.0.*

You can also pin specific windows straight into the HTML report:

```python
res.save_report("qc_report.html", windows=[(40.0, 70.0), (980.0, 1060.0)])
```

## What to do when a warning appears

| What you see | What it usually means | What to do |
| :--- | :--- | :--- |
| **Loose strap / dropout** or a black hole in the spectrogram | The belt slipped off, a mouthpiece disconnected, or the amplifier flatlined | Exclude that window—`res.breaths[res.breaths["qc_pass"]]` already drops affected breaths; inspect with `res.inspect_window()` to confirm boundaries |
| **Rail clipping** (red bars on peaks or troughs) | Amplifier gain was set too high so deep breaths hit the voltage ceiling | Breathing **timing** is still usable; drop clipped rows if you are analysing breath depth or sigh amplitude |
| **Extreme amplitude spike** or vertical flash in the spectrogram | A participant coughed, shifted posture, or tugged the belt | Filter with `qc_pass` to drop the affected cycle; flanking breaths usually recover cleanly |
| **Implausible rate** or spectral vs. detector mismatch | Often a wrong sampling rate (`fs`) passed to `detect_respiration()`, or heavy noise splitting breaths | Double-check `fs` first (e.g. 100 Hz vs. 125 Hz vs. 50 Hz); if `fs` is right, inspect a 40 s window to check for noise |
| **Polarity opposes strong cardiac RSA** | You hardcoded `polarity=1` on a strap that records inhalation downwards | Switch to `polarity="auto"` (default) or flip the sign to `polarity=-1` |
| **Low cross-channel coherence** | One of two straps slipped, loosened, or sits on a different clock | Check the bottom-right coherence plot to see which channel lost the breathing peak and rely on the clean channel |

## Filtering breaths for analysis

For almost all cycle-by-cycle or respiratory-phase analyses (such as circular phase histograms, reaction-time locking, or HRV coupling), start with:

```python
clean = res.breaths[res.breaths["qc_pass"]]
```

Each rejected row carries a plain label in `res.breaths["qc_flags"]` (`clipped`, `motion_or_fault`, `amplitude_outlier`, `long_cycle`, or `short_cycle`) so you can report exact exclusion reasons in your Methods section or relax a single rule if your study explicitly targets prolonged breath holds.

## Checking a whole cohort (25 to 500+ participants)

Nobody wants to open 50 or 500 single-participant HTML files one by one. For multi-participant studies, collect one lightweight `qc_record()` per recording inside your processing loop—keeping memory tiny (~15 KB per run)—and generate a single worst-first cohort dashboard with **5×5 small-multiples contact sheets**:

```python
from phrenic import detect_respiration, qc_record, save_cohort_qc_report, summarize_cohort_qc

records = []
for sub, (sig, fs) in recordings:
    res = detect_respiration({"ac_belt": (sig, fs)}, run_id=sub)
    rpt = f"qc/{sub}.html" if res.warnings else None
    if rpt:
        res.save_report(rpt)
    records.append(qc_record(res, run_id=sub, report_path=rpt, max_trace_window_s=60.0))

summary_df = summarize_cohort_qc(records)        # worst-first table for CSV/Parquet
save_cohort_qc_report(records, "cohort_qc.html") # one standalone HTML triage dashboard
```

For *N* ≤ 25 runs, the 5×5 contact sheets show every recording together; for 50–500 runs, they show the **worst 25** first plus a **clean reference sample** so you can audit every borderline case and spot-check passing runs in a couple of minutes.

- **Capped-window breathing traces (`max_trace_window_s=60.0`):** Caps each trace panel to at most 60 seconds (auto-centred on each person's worst flagged or lowest-SQI window, or mid-run if clean) so you see individual breaths, clipping rails, and landmarks clearly rather than a compressed block of ink.
- **Full-run spectrograms + SQI:** Shows the entire recording length per participant so dropouts, motion flashes, and rate shifts across 20–60 minute sessions jump out immediately.
- **Log-frequency 1D spectra:** Puts spectral `f0` and `phrenic`'s detected rate side by side across all 25 panels, immediately exposing wrong sampling rates or cardiac-lock splitting (such as `bidmc_13` below).
- **Study-wide systemic alerts:** Automatically flags cohort-level patterns single-run QC cannot see, such as systematic rail clipping, a study-wide inverted belt, a hidden AC-belt phase lead, or high breath-level attrition.

![Cohort 5x5 contact sheet of capped-window breathing traces on real BIDMC ICU recordings](figures/qc_cohort_contact_traces.png)

*Real open-licence cohort contact sheet (19 BIDMC ICU runs, sorted worst-first by SQI, each capped to a 60 s window auto-centred on the worst segment). Heavy rail clipping (`bidmc_16`, `bidmc_17`), cardiac-lock splitting (`bidmc_13`), slow mechanical pauses (`bidmc_05`), and late amplitude collapse (`bidmc_15`) stand out immediately.*

![Cohort 5x5 contact sheet of full-run spectrograms and SQI on real BIDMC ICU recordings](figures/qc_cohort_contact_spectrogram.png)

*Full-run spectrogram + continuous SQI contact sheet across the same 19 recordings, showing when artefacts or amplitude drops occur across the entire 8-minute session.*

![Cohort 5x5 contact sheet of log-frequency spectra and rate SD flags on real BIDMC ICU recordings](figures/qc_cohort_contact_spectral.png)

*Log-frequency spectral contact sheet across the same 19 recordings: cardiac-lock splitting (`bidmc_13 · 58 bpm (+13.7SD)`) and slow mechanical breathing (`bidmc_05 · 6 bpm (-3.4SD)`) stand out immediately.*

## Reproducible QC for papers and sharing

Every step of `phrenic`'s detection and quality control is deterministic (no random seed required). To keep your manuscript Methods numbers locked to the exact QC table and software version, export the summary CSV and JSON provenance sidecar alongside the HTML dashboard:

```python
from phrenic import cohort_qc_methods_summary, save_cohort_qc_report

save_cohort_qc_report(
    records,
    "qc/cohort_qc.html",
    save_csv="qc/cohort_qc.csv",
    save_provenance_json="qc/cohort_qc_provenance.json",
)
print(cohort_qc_methods_summary(records))
```

The same deterministic summary paragraph is also embedded at the bottom of `cohort_qc.html`, and every row of `cohort_qc.csv` records `phrenic_version` alongside both normative (`rate_norm_z`) and cohort-relative (`cohort_rate_z`) breathing-rate z-scores.

For exact formulas, threshold values, empirical calibration across nine cohorts, and the full `SpectralQC` / `qc_summary` API specification, continue to the [QC Technical Reference](detection-qc-reference.md).

