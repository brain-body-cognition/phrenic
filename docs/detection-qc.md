# Quality Control & Diagnostics

A breath table is only as trustworthy as the recording behind it. Median summary numbers—like a normal 15 bpm breathing rate—can easily hide a 60-second slipped belt, a 25× motion tug, a dead tail at the end of a session, a wrong sampling frequency, or a belt wired upside down.

`phrenic` builds a continuous **Time–Frequency Signal Quality Index (SQI)**, **spectrogram and log-frequency PSD diagnostics**, **cross-channel coherence**, calibrated resting physiological norms, per-breath quality flags, and arbitrary time-window inspection directly into `detect_respiration()` and `save_detection_report()`.

## Filtering clean breaths in one line

Every `detect_respiration()` run adds two columns to `res.breaths`, plus a whole-run `res.spectral_qc` object:

- **`qc_pass`** (`bool`): `True` for clean breaths that passed every signal check.
- **`qc_flags`** (`str`): empty on clean breaths, or a comma-separated list of flags explaining why a cycle was marked (`clipped`, `motion_or_fault`, `amplitude_outlier`, `long_cycle`, or `short_cycle`).
- **`res.spectral_qc`** (`SpectralQC`): time-resolved SQI (`0–1`), robust median vs. raw mean Welch spectra (`0.05–2.5 Hz`), spectral fundamental `f0`, harmonic purity, mean/median high-frequency spike lift (dB), and cross-channel coherence whenever multiple channels are supplied.

```python
from phrenic import detect_respiration, simulate_respiration

sim = simulate_respiration(duration_s=120, preset="quiet_rest", sigh_times_s=(30.0,), seed=1)
res = detect_respiration({"rip": (sim["rip_volume"], sim["fs"]), "ecg": (sim["ecg"], sim["ecg_fs"], sim["ecg_time_s"])})

clean_breaths = res.breaths[res.breaths["qc_pass"]]
print(f"{len(clean_breaths)} / {len(res.breaths)} clean breaths | SQI {res.spectral_qc.sqi_mean:.2f}")
print("Warnings:", res.warnings)
print("Advisories:", res.advisories)
```

For downstream circular-phase or cycle-by-cycle analyses, filtering `res.breaths[res.breaths["qc_pass"]]` excludes clipped peaks, motion-corrupted cycles, extreme amplitude spikes, and implausibly long cycles in one step.

## Time–frequency spectrogram, continuous SQI, & log-frequency spectra

Time-domain thresholds alone struggle with real hardware: a slipped belt still carries electrical noise, while a single belt tug swamps an ordinary Welch spectrum. `phrenic` therefore pairs a **time–frequency spectrogram** (log frequency `0.05–2.5 Hz`) with a **continuous SQI strip (`0–1`)** and **robust median Welch spectra**.

- **Spectrogram + `phrenic` breath rate:** Clean breathing appears as a bright horizontal ridge tracked directly by cyan `phrenic` breath-rate dots (`1 / duration_s`), while motion tugs appear as vertical broadband pillars and disconnected/decoupled stretches appear as dark holes.
- **Log-frequency 1D spectrum (`0.05–2.5 Hz`):** Putting frequency on a log scale gives the breathing band (`0.08–0.75 Hz`) roughly 60% of the axis so the fundamental `f0` and its `2×f0` harmonic stay crisp and evenly spaced, while keeping the cardiac band (`0.85–2.2 Hz`) in frame on the right. Comparing raw mean Welch against robust median Welch turns transient motion tugs into a single spike-lift metric (dB).
- **Multi-channel overlaid spectra + cross-channel coherence:** When multiple sensors are passed to `detect_respiration()`, each channel's robust median spectrum is normalised onto the same log-frequency axis alongside its **magnitude-squared coherence (`0–1`)** against the primary channel—immediately confirming whether chest/abdomen straps, airflow, ECG heart-rate (RSA), and PPG share the same respiratory oscillator at `f0`.

![Real open-licence multi-channel spectral QC on PEEP Subject 01](figures/qc_spectral_peep_multichannel.png)

*Real open-licence multi-channel recording (Canterbury PEEP Subject 01: spirometry airflow + chest and abdomen straps). The spectrogram and SQI strip track clean breathing cleanly through 1025 s and immediately expose the signal dropout across the final three minutes, while chest and abdomen straps lock onto airflow with 0.95 and 0.90 coherence at f0 = 0.20 Hz (12 bpm).*

![Real open-licence cardiorespiratory spectral QC on BIDMC15](figures/qc_spectral_bidmc_cardiorespiratory.png)

*Real open-licence ICU recording (BIDMC15: thoracic impedance + ECG + PPG). Normalising each channel puts respiratory impedance, ECG-derived heart rate (RSA, coherence 0.72 at f0), and raw PPG (coherence 0.53 at f0 plus its sharp 1.79 Hz / 107 bpm cardiac pulse peak) onto one shared frequency axis.*

## Inspecting any time window

Whenever a warning points to a timestamp—or you want to check a specific task block or trial—call `res.inspect_window(start_s, end_s)`. It returns a `WindowInspection` object holding **window statistics** (`win.stats`, including `window_sqi_mean`, `window_f0_bpm`, `usable_pct`, and `loose_pct`), sliced `win.breaths` and `win.events`, and a **two-row diagnostic figure** (`win.figure` / `win.save("window.png")`) pairing the waveform, 4-state shading, and landmarks with the local spectrogram and SQI trace.

```python
win = res.inspect_window(980.0, 1060.0, output_path="window_qc.png")
print(win.stats["window_sqi_mean"], win.stats["usable_pct"], win.stats["n_breaths"])
```

![Real trace window inspection on PEEP Subject 01 showing clean breathing turning into a mouthpiece dropout](figures/qc_window_peep_dropout.png)

*Real open-licence `inspect_window()` output (PEEP Subject 01, 980–1060 s): clean breathing transitions sharply into quantization noise at 1025 s, where the 0.20 Hz spectral ridge vanishes and the cyan SQI curve drops from 1.0 to 0.0.*

You can also pin custom windows straight into the HTML report:

```python
res.save_report("qc_report.html", windows=[(40.0, 70.0), (980.0, 1060.0)])
```

## Warnings vs. normative advisories vs. abstentions

`phrenic` separates its quality notices into three distinct levels calibrated across six real multi-sensor cohorts (HCP clean vs. known-bad logs, BIDMC ICU, Canterbury PEEP/CPAP, Szymański voluntary holds, and awake lab belts) so normal recordings avoid alarm fatigue while genuine hardware problems stand out:

- **Warnings (`res.warnings`, amber `Check Warnings` badge):** Likely hardware, setup, or signal-integrity problems—degraded time-frequency SQI, decoupled belts, rail clipping, violent motion tugs, spectral-vs.-detector rate mismatch, low cross-channel coherence, wrong calibration units, inverted polarity against strong cardiac RSA, cardiac-lock splitting, or heavy AC-belt phase lead.
- **Normative advisories (`res.advisories`, blue `Check Advisories` badge):** Values that are physically possible but sit more than 2.5 SD outside `phrenic`'s five-cohort resting lifespan norms (`NormativePrior`)—for example, 6 bpm slow paced breathing or 32 bpm exercise—plus moderate belt quantization or elevated deep-breath rates. Pass optional `age`, `sex`, `height_cm`, or `bmi` to `detect_respiration()` to tailor resting norms to your participant.
- **Abstentions (`res.abstentions`):** Quantities the supplied hardware cannot identify—such as physical tidal volume without calibrated airflow, or clinical apnoea indices without oximetry or dual-strap effort.

## Full checklist of automatic sense checks

| Check | What it catches | What `phrenic` reports |
| :--- | :--- | :--- |
| **Time–frequency SQI** | Flatlines, loose belts, dropouts, or noise-dominated stretches | Continuous `0–1` SQI trace per frame; warns when mean SQI < 0.65 or > 12% of frames fall below 0.40 |
| **Spectral vs. detector rate** | Over-splitting, missed breaths, or harmonic locking | Warns when detected median rate disagrees with spectral `f0` by > 28% on a periodic trace |
| **Cross-channel coherence** | Secondary respiratory strap slip, decoupling, or clock drift | Computes coherence at `f0` across all companion channels; warns when a respiratory companion drops < 0.35 |
| **Hysteresis decoupled belt** | Belt slipped off while analogue noise keeps `diff != 0` | Masks core drops < −14 dB (≥ 26 s) expanding into −10 dB shoulders in `loose_mask` without masking voluntary holds |
| **Extreme amplitude spikes** | Violent belt tugs or posture shifts (≥ 15× median tidal excursion) | Caps rolling velocity scale so flanking breaths survive; warns with exact timestamp and auto-zooms |
| **Rail clipping** | Amplifier hitting its upper or lower voltage rail | Marks clipped breaths (`qc_flags="clipped"`), centers landmarks at plateau midpoints, and warns |
| **Implausibly long cycles** | Unflagged dropouts or prolonged holds (≥ 20 s, or > 3% of cycles > 15 s) | Marks `qc_flags="long_cycle"`, prints `Max Cycle` in the QC header, and warns with timestamp |
| **Motion & HF spike lift** | Heavy movement (> 4% of recording, or ≥ +12–14 dB mean/median HF lift) | Marks overlapping breaths `motion_or_fault` and reports burst count plus HF spike lift in dB |
| **Cardiac-lock / ripple splitting** | Belt detector locking onto heart rate or > 10% of cycles < 1.2 s at rest | Warns to inspect for cardiogenic pulsation or high-frequency noise |
| **Wrong sampling rate (`fs`)** | Passing e.g. `fs=50` on a 100 Hz file | Flags implausible breathing rate (< 4.5 or > 45 bpm) or companion heart rate (< 38 or > 135 bpm) |
| **Inverted polarity override** | Hardcoding `polarity=1` on a strap wired upside down | Warns when strong companion cardiac RSA opposes the supplied sign |
| **Awake AC-belt phase lead** | Hidden high-pass filter shifting belt peaks ahead of lung volume | Warns when belt peaks lead strong cardiac RSA by > 200 ms, with implied cutoff in Hz |
| **Mechanical stiction** | Rotary-tape static friction (> 65% warning; 45–65% advisory on belts) | Warns about mechanical timing lag without false-flagging normal coarse-ADC ICU impedance |
| **Wrong calibrated units** | Passing mL/s instead of L/s to `airflow`, or uncalibrated `capnogram` units | Warns when calibrated `vt_l` sits outside 0.12–1.8 L; advises when `etco2` sits outside 15–65 mmHg |
| **Resting normative check** | Breathing rate, tidal volume, or duty cycle > 2.5 SD from `NormativePrior` | Emits a blue advisory so paced, sleep, or active tasks are distinguished from setup errors |

## Reading the routine HTML QC report

Running `res.save_report("qc.html")` or `phrenic detect ... --report` puts everything on one screen:

1. **Header & sense-check chips:** Status badge (`QC Pass`, `Check Advisories`, or `Check Warnings`), usable/clipped/loose/motion percentages, **Spectral SQI / f0**, `Breaths (QC Pass)`, `Median Rate (Norm z)`, and `Max Cycle / Max Amp`.
2. **Full-run timeline:** Uses robust 1st–99th percentile y-limits with red edge triangles on off-scale spikes, so one giant belt tug never squashes a 20-minute recording flat.
3. **Time–Frequency & Spectral Diagnostics:** Full-run log-frequency spectrogram with overlaid `phrenic` breath-rate dots, continuous SQI strip, and log-frequency 1D Welch PSD (expanding automatically into overlaid channel spectra and cross-channel coherence for multi-channel recordings).
4. **Three zoomed trace windows:** Automatically shows one clean representative window, the worst sense-check anomaly (or widest timing interval), and a highlighted respiratory event—or any custom `windows=[(a, b), ...]` you pass in.
5. **Distributions & event table:** Breath-duration, timing-interval width, and I:E histograms plus the full list of detected sighs, holds, bursts, and faults.

