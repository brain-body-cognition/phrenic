# Technical Validation

This page reports the frozen multi-cohort evaluation of `phrenic` (`v0.6` development freeze), combining local open-licence benchmarks and large-cohort HARP archive evaluations. All individual waveforms shown on this site come from open-licence datasets; restricted-access cohorts contribute aggregate statistics only.

## 1. Frozen multi-cohort benchmark summary

### Breath landmarking across modalities

CapnoBase and Canterbury values below are pooled across all breaths; BIDMC, Barcelona SICU, CPAP, PEEP, and Szymański values are per-recording or per-participant means alongside medians where distributions are skewed.

| Cohort | Modality and reference | Sample | `phrenic` F1 | Median abs. error | Comparator reference |
| :--- | :--- | :--- | ---: | ---: | :--- |
| **CapnoBase** | 300 Hz CO₂ vs. human rater (±500 ms, pooled) | 42 patients | **0.985 exp / 0.965 inh** | 47 / 70 ms | Per-recording mean: 0.982 / 0.953 |
| **Canterbury** | Loaded airflow vs. publisher index (±500 ms, pooled) | 20 adults (60 runs) | **0.783** | 10 ms | Publisher onsets |
| **BIDMC ICU** | Thoracic impedance vs. 2 human annotators | 46 patients (53 rec.) | **0.896 mean (0.966 med)** | 48 ms | Two-human 0.937; `neuroresp` 0.897; NeuroKit2 0.845; Physio 0.627 |
| **Barcelona SICU** | Bedside impedance vs. simultaneous CO₂ (±500 ms, per-run lag) | 51 ICU patients | **0.738 mean (0.803 med)** | 64 ms | Unseen hospital transfer |
| **CPAP normal** | Dual rotary tapes vs. spirometry (±750 ms; ±500 ms pooled) | 29–30 adults | **0.972** (pooled **0.948**) | 76–80 ms | `neuroresp` 0.953; NeuroKit2 0.949; BreathMetrics 0.948; Physio 0.945 |
| **CPAP deep** | Dual rotary tapes vs. spirometry (±750 ms) | 24 adults | **0.949** | 114 ms | BreathMetrics 0.898; NeuroKit2 0.889; Physio 0.867; `neuroresp` 0.866 |
| **CPAP panting** | Dual rotary tapes vs. native spirometry index (40–160 bpm) | 30 adults | **0.749 mean (0.901 med)** | 24 ms | Physio **0.898**; BreathMetrics 0.340; `neuroresp` 0.313; NeuroKit2 0.173 |
| **PEEP stepped** | Pressure-loaded rotary tapes vs. spirometry (live straps) | 39 live (1 frozen abstained) | **0.698** at ±0.75 s (**0.835 / 0.938 med** at ±1.25 s) | 299 ms | Breath-count ratio **0.978**; NeuroKit2 0.751; `neuroresp` 0.703; Physio 0.682; BreathMetrics 0.629 |
| **Szymański 2025** | 10 Hz 4-state hold belt vs. human labels (±500 ms) | 12 runs (3 participants) | **0.904 insp / 0.898 exp** | 153 / 195 ms | ResPy 0.834 / 0.877; NeuroKit2 0.819 / 0.919; Physio 0.724 / 0.748; BreathMetrics 0.665 / 0.779 |
| **BIDMC ECG (standalone)** | Single-lead ECG derived rate and opt-in timing (fixed phase) | 53 recordings (46 patients) | Rate **0.36 bpm med err**; timing 0.590 med F1 (n = 37) | — | Rate interval coverage 86.7%; abstains cleanly on weak or unmodulated cardiac signals |

*Hardware note on Canterbury CPAP and PEEP:* Acquisition code confirms these straps are spring-retracted rotary-encoder circumference tapes, not inductance coils. Across PEEP recordings, 70–95% of 100 Hz samples exhibit exact zero step change from Coulomb static friction, creating a 150–440 ms mechanical lag relative to simultaneous airflow and Electrical Impedance Tomography (EIT) aeration. One PEEP recording had two completely frozen tapes (zero variance); `phrenic` flagged both channels unusable and abstained.

### Spontaneous events, breath-holds, polarity, and clinical sleep cohorts

| Capability | Cohort and reference | Sample | `phrenic` result | Comparator or context |
| :--- | :--- | :--- | :--- | :--- |
| **Tapering bursts** | Human Connectome Project (HCP-YA) two-rater consensus (zero BOLD) | 399 adults (1,596 runs) | **0.903 ROC-AUC** (Tier 1 and Tier 2) | Lynch belt baseline 0.914; inter-rater human AUC 0.877 |
| **Isolated deep breaths** | HCP-YA timestamped events + 1,596 run ratings | 35 timestamps + 1,596 runs | **0.781 / 0.782 AUC** (Tier 1 / Tier 2), **83%** timestamp recall | MRI B0 rescued 44 clipped sighs across 96 paired runs |
| **Motion rejection** | HCP-YA marked motion controls | 35 motion events | **94.3% specificity** (33/35 rejected) | Lynch belt specificity 74.3% |
| **Cued breath-holds** | UCLA CNP and NKI-Rockland hold protocols | 60 + 60 participants | **UCLA 0.931 F1** (99% prec, 88% rec); **Rockland 0.651 / 0.652 F1** (Tier 1 / Tier 2, 100% prec) | AC-belt oscillation collapse plus cardiac RSA polarity |
| **Unknown-belt polarity** | Orientation accuracy (CPAP/PEEP) and ECG-assisted coverage (Schumann/Fantasia) | CPAP (21), PEEP (6–27), Schumann (51), Fantasia (40) | Accuracy: **CPAP abd 93%**, **PEEP ch 100%**; ECG coverage: **Schumann 90%**, **Fantasia 100%** | Szymański `auto` polarity: 0 inversions across 12 hold runs |
| **Sleep micro-arousals** | CAP sleep database cyclic alternating pattern phases `A1 → A2 → A3` (EEG-blind) | 31 overnight nights | Bursts **0.83 → 1.21 → 1.70×**; Sighs **0.48 → 0.82 → 1.11×**; Pauses **0.65 → 0.80 → 1.03×** | Monotonic enrichment without EEG |
| **Clinical sleep apnoea** | PSG-IPA consensus and UCDDB clinical scoring | 5 nights + 25 patients | PSG-IPA 9/12 **0.50** / 6/12 **0.47**; UCDDB central vs. obstructive acc **0.59** (651 events) | PSG-IPA inter-scorer human F1 0.84 |
| **Unlabelled stress checks** | BOAS sleep wake, Synchrony, Alfie piezo | 12 subjects, 15 subjects, 78 runs | BOAS F1 0.886 vs. `neuroresp` (9 swallows); Synchrony F1 0.965 (0% <1.5 s); Alfie breath-count ratio 1.027 (2.5% <1.5 s) | Confirms low cardiogenic false-split rates |

## 2. Detector disagreement and error zoom gallery

Side-by-side zooms on hard open-licence segments separate genuine detector errors (such as cardiogenic splits or missed fast panting cycles) from transducer physics (such as stepped-PEEP rotary-tape friction lag).

![Detector disagreement and error zoom gallery on open-licence cohorts](figures/detection_error_gallery.png)

*(a) Clipped ICU impedance peaks (`bidmc07`): `phrenic` centers peaks at the clipped plateau midpoint while Physio splits cardiogenic ripples. (b) Fast panting (`CPAP`): adaptive high-rate smoothing recovers 29 cycles in this window versus 4 for fixed-floor belt detection. (c) Pressure-loaded rotary tapes (`PEEP`): all detectors track the tape trough while airflow leads via friction lag. (d) Multi-second peak holds (`Szymański`): `phrenic` preserves holds cleanly without false splits.*

## 3. Timing-interval calibration and design rationale

Tier 1 computes fast heuristic timing intervals (`start_s_hdi_lo/hi`, `insp_end_s_hdi_lo/hi`) from local high-frequency and ripple noise, flanking slope or turning-zone width, rail/staircase plateau span, sampling-clock resolution, and phase-adjusted cross-strap residual disagreement.

![Heuristic timing interval coverage and width-error association across modalities](figures/detection_interval_calibration.png)

### Why Tier 1 stays heuristic

In participant-grouped shootouts comparing Tier 1 heuristic intervals, local AR(1) profile likelihoods, fixed development-set offsets, and local-window simulation-based inference (SBI via `SimulationPosterior` trained purely on `phrenic.simulate()` with Coulomb stiction), two distinct timing questions emerged:

- **On-waveform localization:** How tightly a transition is localised on the observed sensor trace itself. Repaired Tier 1 heuristic widths achieved strong held-out coverage on CapnoBase (87.2–98.4%), BIDMC ICU impedance (92.3%, Spearman `ρ = +0.33` with real timing error), and CPAP (98.4%, `ρ = +0.29`), matching or beating local-window SBI on 3 of 5 cohorts on proper 90% interval score with zero packaged model weights and negligible runtime.
- **Cross-modality transfer to airflow:** Mapping a remote belt or rotary tape back to mouth airflow adds a signed, instrument-specific transfer delay (such as PEEP's −350 ms stiction offset) that local waveform width alone cannot remove. Pairing local-window SBI with asymmetric conformal residual calibration improved signed interval scores on 3 of 5 cohorts (BIDMC, CPAP, PEEP) while trailing fixed offsets on Szymański (3 participants) and matching within 2 ms on CapnoBase.

Because local-window SBI did not deliver a uniform gain over simpler on-waveform intervals, `phrenic` keeps Tier 1 timing intervals fast, transparent, and explicitly labelled as heuristic uncertainty bands—reserving Bayesian posterior and HDI claims strictly for Tier 2 forward-model hypothesis tests (`phrenic.hypotheses`) and run-level `SimulationPosterior` inference (`phrenic.inverse`).

## 4. Awake AC-belt RSA phase-lag audit

Across four paired ECG cohorts (217 participants total) evaluated with `detect_respiration()`, circular heart-rate-minus-belt phase lag cleanly separated clean DC belts from AC-coupled belts while respecting the ICU clinical boundary:

| Cohort | Hardware class | Participants (with RSA lag) | Median RSA lag (IQR) | Median phase-locking value (PLV) | Implied 1-pole high-pass |
| :--- | :--- | ---: | :--- | ---: | ---: |
| **BBBD** | Awake DC belt + ECG | 60 (57) | **+3 ms** (−67 to +132 ms) | 0.81 | 0.01 Hz |
| **Schumann** | Awake DC belt + ECG | 51 (41) | **−181 ms** (−282 to −29 ms) | 0.74 | 0.00 Hz |
| **PsPM fer02** | Awake AC-coupled belt + ECG | 60 (23) | **+395 ms** (+279 to +464 ms) | 0.57 | **0.22 Hz** |
| **BIDMC ICU** | Bedside impedance + ECG | 46 (18) | −164 ms (−478 to +579 ms) | 0.29 | n/a (warning disabled on ICU impedance; 0/46) |

Based on the `BBBD` DC upper quartile (+132 ms) versus the `PsPM` AC lower quartile (+279 ms), `phrenic` sets the awake AC-belt phase-lead warning threshold at `+200 ms` (requiring strong phase locking `rsa_plv >= 0.45`, `rsa_sd_bpm >= 0.50`, and belt/RIP sensor classes only).
