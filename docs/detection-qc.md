# Quality Control & Diagnostics

A breath table is only as trustworthy as the recording behind it. Median summary numbers—like a normal 15 bpm breathing rate—can easily hide a 40-second slipped belt, a 25× motion tug, a wrong sampling frequency, or a belt wired upside down.

`phrenic` builds automatic signal sense checks, resting physiological norms, per-breath quality flags, and arbitrary time-window inspection directly into `detect_respiration()` and `save_detection_report()`.

## Filtering clean breaths in one line

Every `detect_respiration()` run adds two columns to `res.breaths`:

- **`qc_pass`** (`bool`): `True` for clean breaths that passed every signal check.
- **`qc_flags`** (`str`): empty on clean breaths, or a comma-separated list of flags explaining why a cycle was marked (`clipped`, `motion_or_fault`, `amplitude_outlier`, `long_cycle`, or `short_cycle`).

```python
from phrenic import detect_respiration, simulate_respiration

sim = simulate_respiration(duration_s=120, preset="quiet_rest", sigh_times_s=(30.0,), seed=1)
res = detect_respiration({"rip": (sim["rip_volume"], sim["fs"]), "ecg": (sim["ecg"], sim["ecg_fs"], sim["ecg_time_s"])})

clean_breaths = res.breaths[res.breaths["qc_pass"]]
print(f"{len(clean_breaths)} / {len(res.breaths)} clean breaths")
print("Warnings:", res.warnings)
print("Advisories:", res.advisories)
```

For downstream circular-phase or cycle-by-cycle analyses, filtering `res.breaths[res.breaths["qc_pass"]]` excludes clipped peaks, motion-corrupted cycles, extreme amplitude spikes, and implausibly long cycles in one step.

## Inspecting any time window

Whenever a warning points to a timestamp—or you want to check a specific task block or trial—call `res.inspect_window(start_s, end_s)`. It returns a `WindowInspection` object holding both **window statistics** (`win.stats`, `win.breaths`, `win.events`) and a **focused diagnostic figure** (`win.figure` / `win.save("window.png")`) showing raw signal, 4-state shading, loose/clipped spans, and detected breath landmarks.

```python
import numpy as np
from phrenic import Hardware, Physiology, Protocol, detect_respiration, simulate

rng = np.random.default_rng(42)
sim = simulate(
    Physiology(rate_bpm=15.0, rsa_amp_bpm=4.0),
    Protocol(duration_s=160.0, fs=50.0),
    Hardware(sensors=("ac_belt", "ecg"), ecg_fs=250.0),
    seed=4,
)
belt = sim["ac_belt"].copy()
t = sim["time_s"]
amp = float(np.ptp(np.quantile(belt, [0.05, 0.95])))
belt[(t >= 95.0) & (t <= 130.0)] = 0.015 * amp * rng.standard_normal(int(((t >= 95.0) & (t <= 130.0)).sum()))

res = detect_respiration({"ac_belt": (belt, 50.0), "ecg": (sim["ecg"], 250.0, sim["ecg_time_s"])}, polarity=1)
win = res.inspect_window(88.0, 140.0, output_path="window_qc.png")
print(win.stats["usable_pct"], win.stats["loose_pct"], res.warnings)
```

![Window inspection catching a 35 s noisy decoupled belt stretch](figures/detection_qc_window.png)

*Example `inspect_window()` output: a 35-second noisy decoupled belt stretch (95–130 s) is shaded grey as loose/bad signal instead of being stitched into a single 35-second breath, with usable fraction and cycle counts printed directly in the header.*

You can also pin custom windows straight into the HTML report:

```python
res.save_report("qc_report.html", windows=[(40.0, 70.0), (88.0, 140.0)])
```

## Warnings vs. normative advisories vs. abstentions

`phrenic` separates its quality notices into three distinct levels so you can tell a broken sensor apart from a valid non-resting protocol:

- **Warnings (`res.warnings`, amber `Check Warnings` badge):** Likely hardware, setup, or signal-integrity problems—decoupled belts, rail clipping, extreme motion tugs, wrong calibration units, inverted polarity against strong cardiac RSA, cardiac-lock splitting, or heavy AC-belt phase lead.
- **Normative advisories (`res.advisories`, blue `Check Advisories` badge):** Values that are physically possible but sit more than 2.5 SD outside `phrenic`'s five-cohort resting lifespan norms (`NormativePrior`)—for example, 6 bpm slow paced breathing or 32 bpm exercise. Pass optional `age`, `sex`, `height_cm`, or `bmi` to `detect_respiration()` to tailor those resting norms to your participant.
- **Abstentions (`res.abstentions`):** Quantities the supplied hardware cannot identify—such as physical tidal volume without calibrated airflow, or clinical apnoea indices without oximetry or dual-strap effort.

## Full checklist of automatic sense checks

| Check | What it catches | What `phrenic` reports |
| :--- | :--- | :--- |
| **Noisy decoupled belt** | Belt slipped off while analogue electrical noise keeps the trace non-constant | Flags stretches ≥ 28 s below 22% of tidal baseline in `loose_mask` and warns |
| **Extreme amplitude spikes** | Belt tugs or posture shifts (≥ 8× median tidal excursion) | Caps rolling velocity scale so flanking breaths survive; warns with exact timestamp and auto-zooms |
| **Rail clipping** | Amplifier hitting its upper or lower voltage rail | Marks clipped breaths (`qc_flags="clipped"`), centers landmarks at plateau midpoints, and warns |
| **Implausibly long cycles** | Unflagged dropouts or prolonged holds (> 12–15 s) hidden behind a normal median | Marks `qc_flags="long_cycle"`, prints `Max Cycle` in the QC header, and warns with timestamp |
| **Frequent motion bursts** | Heavy movement (> 1.5% of recording, ≥ 5 bursts, or > 5% of breaths censored) | Marks overlapping breaths `motion_or_fault` and warns |
| **Cardiac-lock / ripple splitting** | Belt detector locking onto heart rate or > 10% of cycles < 1.2 s at rest | Warns to inspect for cardiogenic pulsation or high-frequency noise |
| **Wrong sampling rate (`fs`)** | Passing e.g. `fs=50` on a 100 Hz file | Flags implausible breathing rate (< 4.5 or > 45 bpm) or companion heart rate (< 38 or > 135 bpm) |
| **Inverted polarity override** | Hardcoding `polarity=1` on a strap wired upside down | Warns when strong companion cardiac RSA opposes the supplied sign |
| **Awake AC-belt phase lead** | Hidden high-pass filter shifting belt peaks ahead of lung volume | Warns when belt peaks lead strong cardiac RSA by > 200 ms, with implied cutoff in Hz |
| **Mechanical stiction / staircase** | Rotary-tape static friction or coarse quantization (> 40% zero-step samples) | Warns about potential mechanical timing lag |
| **Wrong calibrated units** | Passing mL/s instead of L/s to `airflow`, or uncalibrated `capnogram` units | Warns when calibrated `vt_l` sits outside 0.12–1.8 L; advises when `etco2` sits outside 15–65 mmHg |
| **Low respiratory-band SNR** | Mains hum, drift, or weak coupling (< 25% power in 0.08–0.70 Hz at rest) | Warns that breathing power is weak relative to noise |
| **Dual-strap opposition or slip** | Chest and abdomen straps moving out of phase or disagreeing > 20% on breath count | Selects cleaner strap for timing, retains raw pair for review, and warns |
| **Resting normative check** | Breathing rate, tidal volume, or duty cycle > 2.5 SD from `NormativePrior` | Emits a blue advisory so paced, sleep, or active tasks are distinguished from setup errors |

## Reading the routine HTML QC report

Running `res.save_report("qc.html")` or `phrenic detect ... --report` puts everything on one screen:

1. **Header & sense-check chips:** Status badge (`QC Pass`, `Check Advisories`, or `Check Warnings`), usable/clipped/loose/motion percentages, `Breaths (QC Pass)`, `Median Rate (Norm z)`, and `Max Cycle / Max Amp`.
2. **Full-run timeline:** Uses robust 1st–99th percentile y-limits with red edge triangles on off-scale spikes, so one giant belt tug never squashes a 20-minute recording flat.
3. **Three zoomed trace windows:** Automatically shows one clean representative window, the worst sense-check anomaly (or widest timing interval), and a highlighted respiratory event—or any custom `windows=[(a, b), ...]` you pass in.
4. **Distributions & event table:** Breath-duration, timing-interval width, and I:E histograms plus the full list of detected sighs, holds, bursts, and faults.
