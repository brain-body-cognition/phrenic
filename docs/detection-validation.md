# Technical Validation

This page documents the frozen multi-cohort evaluation of `phrenic` (`v0.6` development freeze, commit `c62ac8c`, with `+200 ms` AC phase-lead warning threshold in `a5dcc42`), combining local open-licence benchmarks and the Vardent HARP multi-cohort sweep. Individual waveforms shown on this public site come exclusively from open-licence datasets; DUA cohorts contribute aggregate statistics only, and `peep-reserved` remains sealed.

## 1. Frozen multi-cohort benchmark summary

### Breath landmarking across modalities

| Cohort | Modality & reference | Sample | `phrenic` F1 | Med |err| | Comparator reference |
| :--- | :--- | :--- | ---: | ---: | :--- |
| **CapnoBase** | 300 Hz CO₂ vs. human rater (±500 ms) | 42 patients | **0.985 exp / 0.965 inh** | 47 / 70 ms | Human rater standard |
| **Canterbury** | Loaded airflow vs. publisher index (±500 ms) | 20 adults (60 runs) | **0.783** | 10 ms | Publisher onsets |
| **BIDMC ICU** | Thoracic impedance vs. 2 human annotators | 46 patients (53 rec.) | **0.896 mean (0.966 med)** | 48 ms | Two-human 0.937; `neuroresp` 0.897; NK2 0.845; Physio 0.627 |
| **Barcelona SICU** | Bedside impedance vs. simultaneous CO₂ (±500 ms, per-run lag) | 51 ICU patients | **0.738 mean (0.803 med)** | 64 ms | Unseen hospital transfer |
| **CPAP normal** | Dual rotary tapes vs. spirometry (±750 ms / HARP ±500 ms) | 29–30 adults | **0.972** (HARP **0.948**) | 76–80 ms | `neuroresp` 0.953; NK2 0.949; BM 0.948; Physio 0.945 |
| **CPAP deep** | Dual rotary tapes vs. spirometry (±750 ms) | 24 adults | **0.949** | 114 ms | BM 0.898; NK2 0.889; Physio 0.867; `neuroresp` 0.866 |
| **CPAP panting** | Dual rotary tapes vs. native `InspInd` (40–160 bpm) | 30 adults | **0.749 mean (0.901 med)** | 24 ms | Physio **0.898**; BM 0.340; `neuroresp` 0.313; NK2 0.173 |
| **PEEP dev** | Stepped-pressure rotary tapes vs. spirometry (live 39) | 39 live (1 frozen abstained) | **0.698** @ ±0.75 s (**0.835 / 0.938 med** @ ±1.25 s) | 299 ms | Count ratio **0.978**; NK2 0.751; `neuroresp` 0.703; Physio 0.682; BM 0.629 |
| **Szymański 2025** | 10 Hz 4-state hold belt vs. human labels (±500 ms) | 12 runs (3 participants) | **0.904 insp / 0.898 exp** | 153 / 195 ms | ResPy 0.834 / 0.877; NK2 0.819 / 0.919; Physio 0.724 / 0.748; BM 0.665 / 0.779 |
| **BIDMC ECG (standalone)** | Single-lead ECG derived rate & opt-in timing (fixed phase) | 53 patients | Rate **0.36 bpm med err**; timing 0.590 med F1 (n = 37) | — | Rate interval cov 86.7%; abstains cleanly on weak/constant PPG |

*Hardware note on Canterbury CPAP and PEEP:* Acquisition scripts confirm these straps are spring-retracted rotary-encoder circumference tapes rather than inductance coils. Across PEEP, 70–95% of 100 Hz samples show exact zero step change from Coulomb static friction, producing a 150–440 ms mechanical lag relative to simultaneous airflow and EIT aeration. `ProcessedData_Subject44` has two completely frozen tapes (SD = 0); `phrenic` flags both channels unusable and abstains.

### Spontaneous events, holds, polarity, and clinical PSG (Vardent HARP freeze)

| Capability | Cohort & reference | Sample | `phrenic` result | Comparator / context |
| :--- | :--- | :--- | :--- | :--- |
| **Tapering bursts** | HCP-YA Figure 4 consensus (zero BOLD) | 399 people (1,596 runs) | **0.903 ROC-AUC** (Tier 1 & Tier 2) | Lynch belt 0.914; human JDP–CJL 0.877 |
| **Isolated deep breaths** | HCP-YA Table S1 + Figure 4 consensus | 35 S1 + 1,596 runs | **0.781 / 0.782 AUC**, **83%** S1 recall | MRI B0 rescues 44 clipped sighs across 96 paired runs |
| **Motion rejection** | HCP-YA marked motion controls | 35 events | **94.3% specificity** (33/35) | Lynch belt 74.3% |
| **Cued breath-holds** | UCLA CNP & NKI-Rockland | 60 + 60 participants | **UCLA 0.931 F1** (99% prec, 88% rec); **Rockland 0.651 / 0.652 F1** (100% prec) | AC-belt oscillation collapse + RSA polarity |
| **Unknown-belt polarity** | ECG-assisted orientation | CPAP, PEEP, Schumann (51), Fantasia (40) | **CPAP abd 93%**, **PEEP ch 100%**, **Schumann 90%**, **Fantasia 100%** | Szymański `auto`: 0 polarity inversions across 12 hold runs |
| **Sleep micro-arousals** | CAP `MCAP-A1 → A2 → A3` (EEG-blind) | 31 overnight nights | Bursts **0.83 → 1.21 → 1.70×**; Sighs **0.48 → 0.82 → 1.11×**; Pauses **0.65 → 0.80 → 1.03×** | Monotonic enrichment without EEG |
| **Clinical sleep apnoea** | PSG-IPA & UCDDB | 5 nights + 25 patients | PSG-IPA 9/12 **0.50** / 6/12 **0.47**; UCDDB central vs. obstructive acc **0.59** (651 events) | PSG-IPA 66-pair human F1 0.84 |
| **Lab/sleep stress checks** | BOAS (12), Synchrony (15), Alfie DUA (78) | 105 participants | BOAS F1 0.886 vs. `neuroresp` (9 swallows); Synchrony F1 0.965 (0% <1.5 s); Alfie ratio 1.027 (2.5% <1.5 s) | Confirms low false-split rates without ground-truth flow |

## 2. Detector disagreement and error zoom gallery

Side-by-side zooms on hard open-licence segments help separate genuine detector failures (such as missed panting cycles or cardiogenic splits) from physical transducer ambiguity (such as stepped-PEEP tape stiction lag).

![Detector disagreement and error zoom gallery on open-licence cohorts](figures/detection_error_gallery.png)

*(a) Clipped ICU impedance peaks (`bidmc07`): `phrenic` centers peaks on the clipped plateau midpoint while Physio splits cardiogenic ripples. (b) Fast panting (`CPAP`): adaptive high-rate smoothing recovers 29 of 32 cycles where fixed-floor detectors miss almost everything. (c) Pressure-loaded rotary tapes (`PEEP`): all detectors track the tape trough while airflow leads via stiction. (d) Multi-second peak holds (`Szymański`): `phrenic` preserves holds cleanly without false splits.*

## 3. Timing-interval calibration and design choice

Tier 1 computes fast heuristic timing intervals (`start_s_hdi_lo/hi`, `insp_end_s_hdi_lo/hi`) combining local high-frequency and ripple noise, flanking slope or turning-zone width, rail/staircase plateau span, clock resolution, and phase-adjusted cross-strap residual disagreement.

![Tier 1 timing interval coverage and error-width association across modalities](figures/detection_interval_calibration.png)

### Why Tier 1 stays heuristic (Frame A vs. Frame B)

In private `phrenic-lab` participant-grouped shootouts comparing Tier 1 heuristic intervals, local AR(1) profile likelihoods, fixed development-set offsets, and local-window Simulation-Based Inference (`SimulationPosterior` trained purely on `phrenic.simulate()` with Coulomb stiction), two distinct reference frames emerged:

- **Frame A (on-waveform landmark localization):** Where the transition sits on the observed sensor waveform. Here, repaired Tier 1 heuristic widths achieved strong held-out coverage on CapnoBase (87.2–98.4%), BIDMC ICU impedance (92.3%, Spearman `ρ = +0.33` with real error), and CPAP (98.4%, `ρ = +0.29`), outperforming or matching local-window SBI on 3 of 5 cohorts with zero packaged model files and negligible runtime.
- **Frame B (cross-modality transfer to airflow):** Mapping a remote belt or rotary tape back to mouth airflow adds a signed, instrument-specific transfer delay (such as PEEP's −350 ms stiction offset) that local waveform width alone cannot eliminate. Asymmetric Conformalized Quantile Regression paired with local-window SBI improved Frame B Winkler scores on 3 of 5 cohorts (BIDMC, CPAP, PEEP) while trailing fixed offsets on Szymański (3 participants) and matching within 2 ms on CapnoBase.

Because local-window SBI did not deliver a uniform win over simpler Frame A intervals, `phrenic` keeps Tier 1 timing intervals fast, transparent, and explicitly labelled as heuristic uncertainty estimates—reserving Bayesian posterior and HDI claims strictly for Tier 2 forward-model hypothesis tests (`phrenic.hypotheses`) and run-level `SimulationPosterior` inference (`phrenic.inverse`).

## 4. Awake AC-belt RSA phase-lag audit

Across 240 HARP participants evaluated with `detect_respiration()` (frozen `c62ac8c`, Vardent Job `15681`), circular HR-minus-belt phase lag cleanly separated DC belts from AC-coupled belts while respecting the ICU clinical boundary:

| Cohort | Hardware class | Participants (with RSA lag) | Median RSA lag (IQR) | Median PLV | Implied 1-pole HP |
| :--- | :--- | ---: | :--- | ---: | ---: |
| **BBBD** | Awake DC belt + ECG | 60 (57) | **+3 ms** (−67 to +132 ms) | 0.81 | 0.01 Hz |
| **Schumann** | Awake DC belt + ECG | 51 (41) | **−181 ms** (−282 to −29 ms) | 0.74 | 0.00 Hz |
| **PsPM fer02** | Awake AC-coupled belt + ECG | 60 (23) | **+395 ms** (+279 to +464 ms) | 0.57 | **0.22 Hz** |
| **BIDMC ICU** | Bedside impedance + ECG | 46 (18) | −164 ms (−478 to +579 ms) | 0.29 | Disabled (0/46 warnings) |

Based on the `BBBD` DC upper quartile (+132 ms) versus `PsPM` AC lower quartile (+279 ms), `phrenic` sets the awake AC-belt phase-lead warning threshold at `+200 ms` (gated on `rsa_plv >= 0.45`, `rsa_sd_bpm >= 0.50`, and belt/RIP sensor classes only).
