# How Accurate Is Detection?

This page shows how `phrenic` performs on real human recordings across common respiratory sensors, written to help you decide what to expect on your own data. For exact cohort denominators, error zooms, calibration checks, and methods, see [Technical Validation](detection-validation.md).

## What to expect on your sensor

| Your sensor | What to expect | Typical timing error | Good to know |
| :--- | :--- | :--- | :--- |
| **Capnogram (CO₂)** | Finds ~96–99% of breaths cleanly | 45–70 ms | Sidestream tubing adds a fixed delay unless calibrated |
| **Airflow (spirometry)** | Strong on quiet (0.93 F1) and loaded (0.78 F1) flow | ~10 ms | Only sensor that measures calibrated tidal volume (`vt_l`) |
| **Quiet or deep belts** | Finds ~95–97% of breaths when dual straps are fused | 75–115 ms | Dual straps outperform either strap alone; unknown sign needs ECG or PPG |
| **Bedside ICU impedance** | Matches ~90% mean / ~97% median of human-marked breaths (two-human agreement is 94%) | ~48 ms | Heavy motion still causes artefacts; ICU baroreflex shifts heart-rate phase |
| **Belts with breath-holds** | Tracks ~90% of onsets on 10 Hz hold belts and 93% of cued MRI holds | ~150 ms on 10 Hz belt | Pass `ac_belt` for scanner belts so exponential AC decay is recognised as a hold |
| **Fast panting (60–125 bpm)** | Recovers ~75% mean / ~90% median of cycles | ~24 ms | Extreme 100+ bpm panting still favours bare zero-crossing tools like Physio |
| **Spontaneous MRI sighs & bursts** | Matches human-rater agreement on burst runs (0.90 AUC) and rejects 94% of motion controls | — | Uses belt physiology alone with zero fMRI BOLD |
| **Standalone ECG or PPG** | Accurate run-level breathing rate (~0.3–0.6 bpm median error) | Rate-only default | Abstains when cardiac modulation is weak; single-lead inhale/exhale sign is unknown |

## Real recordings across five modalities

All five panels below come from real open-licence human datasets. Blue and red shaded ribbons show `phrenic`'s nominal 90% timing intervals: they stay tight on crisp capnogram and bedside impedance transitions and widen automatically on slow 10 Hz hold elbows or noisy dual straps.

![phrenic landmarks across five real open-licence sensor modalities](figures/detection_trace_showcase.png)

*Real open-licence waveforms from CapnoBase (CO₂), Canterbury CPAP (dual circumference tapes vs. spirometry), BIDMC (ICU thoracic impedance vs. two human annotators), Szymański et al. (10 Hz belt with multi-second peak holds), and Canterbury PEEP (pressure-loaded tapes).*

## Comparison with established toolboxes

No single detector wins every extreme regime, so we benchmark `phrenic` side by side against BreathMetrics, NeuroKit2, ResPy, `neuroresp`, Physio, and two-human bedside agreement across open-licence datasets.

![Cross-modality breath detection accuracy compared with established toolboxes](figures/detection_competitor_scorecard.png)

*Note: CapnoBase shows per-recording mean F1 (0.98 / 0.95); pooled breath-level F1 (0.985 / 0.965) is reported on [Technical Validation](detection-validation.md).*

Key takeaways:

- **Consistent across sensors:** `phrenic` stays near the top across capnography, quiet and deep belts, ICU thoracic impedance, and breath-hold belts without per-dataset parameter tuning.
- **Near human parity on ICU bedsides:** On BIDMC thoracic impedance (46 patients, 53 recordings), `phrenic` reaches 0.90 mean / 0.97 median F1 (48 ms error), close to the 0.94 agreement between two human annotators, while bandpass detectors like Physio drop to 0.63 from cardiogenic ripples.
- **Extreme panting favours simpler filters:** On 100+ bpm CPAP panting, Physio scores higher (0.90 vs. `phrenic`'s 0.75 mean / 0.90 median) because it skips cardiogenic-ripple filtering—the same tradeoff that hurts it on ICU traces.
- **Mechanical tape lag on stepped PEEP:** Canterbury's PEEP straps are spring-loaded rotary tape measures whose static friction lags real airflow by 150–440 ms. At a strict ±0.75 s cutoff, NeuroKit2 edges `phrenic` (0.75 vs. 0.70) because its filter fires ~180 ms early and partially cancels the friction lag; at ±1.25 s `phrenic` reaches 0.94 median F1 and matches 98% of breaths.

## Catching hidden AC-belt phase lead automatically

Many lab and scanner belts pass through a high-pass filter that makes the belt peak appear hundreds of milliseconds early, quietly biasing cross-correlations with pupil size, EEG, or fMRI. In healthy awake recordings with simultaneous ECG, `phrenic` detects that phase lead directly from the waveforms with no calibration run:

- **Clean DC belts (BBBD and Schumann awake resting cohorts):** Heart rate peaks near or slightly ahead of the belt peak (median lag +3 ms on BBBD; −181 ms on Schumann).
- **AC-coupled belt (PsPM fear-conditioning cohort):** Among the 23 of 60 participants with strong enough cardiac RSA to measure a lag, belt peaks led heart rate by a median of **+395 ms**, and `phrenic` automatically estimated a 0.22 Hz high-pass cutoff and flagged the phase lead.
- **Clinical ICU boundary (BIDMC):** On bedside thoracic impedance, where baroreflex and ventilator mechanics shift heart-rate phase independently of belt electronics, the awake AC-belt warning stays off (0 of 46 false warnings).

For full cohort tables, error zooms, and statistical checks, see [Technical Validation](detection-validation.md).
