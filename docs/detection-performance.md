# How Accurate Is Detection?

This page gives a plain-English overview of how `phrenic` performs on real human recordings across the sensors researchers actually use. For full multi-cohort denominators, error zoom galleries, timing calibration plots, and methods details, see [Technical Validation](detection-validation.md).

## What to expect by sensor

| Your sensor | Typical accuracy | Typical timing error | What to watch out for |
| :--- | :--- | :--- | :--- |
| **Capnogram (CO₂)** | Very high (0.96–0.99 F1) | 45–70 ms | Sidestream tubing adds a fixed delay unless calibrated |
| **Airflow (spirometry)** | High on quiet/loaded flow (0.78–0.99 F1) | ~10 ms | Only sensor that yields calibrated tidal volume (`vt_l`) |
| **Quiet or deep belts** | High (0.95–0.97 F1 fused) | 75–115 ms | Dual straps outperform either strap alone; unknown sign needs ECG/PPG |
| **Bedside ICU impedance** | Near human parity (0.90 mean / 0.97 med F1 vs. 0.94 human agreement) | ~48 ms | Heavy motion still causes artefacts; baroreflex shifts HR–volume phase |
| **Belts with breath-holds** | Strong (0.90 F1 at 10 Hz; 0.93 F1 on cued MRI holds) | ~150 ms on 10 Hz belt | Pass `ac_belt` for scanner belts so AC decay is not mistaken for a loose strap |
| **Fast panting (60–125 bpm)** | Good (0.75 mean / 0.90 med F1) | ~24 ms | Extreme panting still favours bare zero-crossing detectors like Physio |
| **Spontaneous MRI sighs & bursts** | Strong (0.90 burst AUC, 0.78 sigh AUC, 94% motion rejection) | — | Runs purely from belt physiology with zero fMRI BOLD |
| **Standalone ECG / PPG** | Accurate run-level rate (~0.3–0.6 bpm med error) | Wide (rate-only default) | Abstains when cardiac modulation is weak; single-lead inhale/exhale sign is unidentifiable |

## Real recordings across five modalities

All five panels below are real open-licence human recordings (no synthetic data). Blue and red shaded ribbons show `phrenic`'s nominal 90% timing intervals: they stay tight on sharp capnogram and bedside impedance peaks and widen automatically on slow 10 Hz hold elbows or pressure-loaded dual straps.

![phrenic landmarks across five real open-licence sensor modalities](figures/detection_trace_showcase.png)

*Real open-licence waveforms from CapnoBase (CO₂), Canterbury CPAP (dual circumference tapes vs. spirometry), BIDMC (ICU thoracic impedance vs. two independent human annotators), Szymański et al. (10 Hz belt with multi-second peak holds), and Canterbury PEEP (pressure-loaded tapes).*

## Comparison with established toolboxes

No single detector wins every extreme regime, so we benchmark `phrenic` side by side against BreathMetrics, NeuroKit2, ResPy, `neuroresp`, Physio, and human-vs.-human agreement across open-licence cohorts.

![Cross-modality breath detection accuracy compared with established toolboxes](figures/detection_competitor_scorecard.png)

Four practical takeaways from the chart:

- **Most consistent across sensors:** `phrenic` stays at or near the top across capnography, quiet and deep belts, ICU thoracic impedance, and breath-hold belts, without needing per-dataset parameter tuning.
- **Matches human bedside scoring:** On BIDMC ICU thoracic impedance (46 patients, 53 recordings), `phrenic` reaches 0.90 mean / 0.97 median F1 (48 ms error)—close to the 0.94 agreement between two human annotators—whereas fast bandpass detectors such as Physio drop to 0.63 from cardiogenic ripples.
- **Where specialist tools still edge it out:** On extreme 100+ bpm panting (`CPAP`), Physio scores higher (0.90 vs. `phrenic`'s 0.75 mean / 0.90 median) because it omits cardiogenic-ripple filtering. On pressure-loaded Canterbury `PEEP` rotary tapes at strict ±0.75 s windows, NeuroKit2 scores slightly higher (0.75 vs. 0.70) because its filter fires ~180 ms early and accidentally offsets mechanical tape stiction lag; at ±1.25 s `phrenic` reaches 0.94 median F1 and matches 98% of breaths.
- **Catches hidden hardware traps automatically:** In addition to breath timing, `phrenic` flags frozen tapes, opposed dual-strap wiring, clipped peaks, and hidden AC-belt phase lead.

## Catching hidden AC-belt phase lead automatically

When a lab or scanner belt has a hidden AC high-pass filter, the belt peak occurs hundreds of milliseconds before true lung expansion—quietly shifting any downstream pupil, EEG, or fMRI lag analysis. Using simultaneous ECG in healthy awake recordings, `phrenic` separates clean DC belts from AC-coupled belts with zero calibration:

- **Clean DC belts (`BBBD`, `Schumann`):** Heart rate peaks right on or slightly before the belt peak (median +3 ms on `BBBD`, −181 ms on `Schumann`).
- **Heavily AC-coupled belt (`PsPM`):** Belt peaks lead heart rate by a median of **+395 ms**, and `phrenic` automatically estimates a ~0.22 Hz high-pass cutoff and warns the user in `detect_respiration()` and the QC report.
- **Clinical ICU boundary (`BIDMC`):** The warning stays silent (0/46 false warnings) on bedside thoracic impedance, where baroreflex and ventilator mechanics shift heart-rate phase independently of belt electronics.

Ready for the full numbers, error zooms, and statistical checks? Continue to [Technical Validation](detection-validation.md).
