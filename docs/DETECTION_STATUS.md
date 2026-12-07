# Respiratory Landmark & Event Detection — Living Status Note

*Living scientific map of where `phrenic`'s detection and landmarking stand against real human ground truth. Updated when our physical understanding or visual evidence actually changes—never a software test-pass checklist.*

## Two-Tier Architecture & Empirical Verdict

- **Tier 1 — Fast physiology-informed detection (`phrenic.landmarks`, `phrenic.fusion`, `phrenic.detect` — DEFAULT):** Two-stage breath landmark localisation (confirm cycle, then backtrack to the physical transition corner), complete native flow-shape and capnogram Phase III features, Konno–Mead dual-strap fusion, 3-scale `log RMS` asymmetric surge-and-taper kernels with soft pre-burst dip support, smoothed prominence+duration belt deep-breath scoring, respiratory-band AC-belt hold detection + AC decay-slope peak/trough classification, cardiac RSA polarity alignment, and 5-fold participant-CV human-consensus probability calibration.
- **Tier 2 — Correlated-noise forward-model hypothesis scoring (`phrenic.hypotheses` — OPT-IN DIAGNOSTIC):** AR(1)-whitened generalised least-squares and Bartlett-adjusted Tobit rail-censored forward-model hypothesis scoring (`score_clipped_breath`, `score_flat_belt`, `score_burst_window`, `refine_with_forward_model`, ~0.02 s per 15-min scan).
- **Paired real-human shootout verdict (private `phrenic-lab@9e69c66`):** Replacing white-Gaussian likelihoods with AR(1)/GLS whitening completely cured Tier 2's first-pass collapse—bringing Tier 2 into tight parity with Tier 1 across HCP deep breaths (**0.785** vs 0.785 AUC), bursts (**0.883** vs 0.883 AUC), motion rejection (**91.4%**), `UCLA CNP` holds (**0.932** F1), and `NKI-Rockland` holds (**0.635** vs 0.632 F1). Tier 1 stays the fast default, with whitened Tier 2 available opt-in for explicit generative hypothesis testing and clipped-breath depth reconstruction.

---

## Where We Stand After Phases 1–4 (`phrenic@799cf61+`, Vardent `15102–15104`)

### Natural Breathing Landmarks, Multi-Sensor Fusion, Holds, & Spontaneous Events (Ring 1 Focus)

| What we are testing | Where we stand | Verified real-human evidence | Key scientific finding |
| :--- | :--- | :--- | :--- |
| **Capnogram onsets & Phase III** (`CapnoBase`, 42 people) | **Solved** | Exhalation **0.99 F1 (47 ms)** · Inhalation **0.97 F1 (70 ms)**; native `etco2` & `phase3_slope` | Two-stage curvature-knee backtracking centered both inspiration and expiration right on 0 ms |
| **Airflow onsets & flow shape** (`Canterbury` 240 runs, `CPAP` 30 runs) | **Strong** | `Canterbury` **0.79 F1 (10 ms median error)**; `CPAP` **0.93 F1 (4 ms median error)**; native `nasal_pressure` √-linearisation & `tPTEF/tE`, `tPTIF/tI`, flatness | Separating cycle confirmation from interpolated zero-crossing cut airflow error to 4–10 ms |
| **Konno–Mead dual-RIP fusion** (`CPAP` 30 · `PEEP` 59) | **Clear win** | `CPAP`: chest 0.805 · abdomen 0.907 → **Fused 0.931 F1** (95.6% recall; burst-score `r` with airflow doubled to **0.48**); `PEEP`: chest 0.427 · abdomen 0.493 → **Fused 0.555 F1** | Phase-aligned Konno–Mead fusion beats either individual strap on both cohorts and handles dead straps gracefully |
| **Unknown-belt polarity** (`CPAP`, `PEEP`, `Schumann`, `Fantasia`) | **Cardiac RSA works** | `CPAP` abd **83%**, `PEEP` chest **89%**; ECG/PPG RSA lifts resolved coverage (`Schumann` 57% → **73%**, `Fantasia` **95%**, `UCLA` **43%** with PPG) | Cardiac RSA is the reliable polarity cue; waveform shape alone remains unreliable on pressure-loaded chest straps |
| **Voluntary breath-holds & peak/trough phase** (`UCLA CNP` · `NKI-Rockland`) | **Strong hit** | `UCLA`: **0.93 F1** (99% prec, 88% rec, 1.85 s); `Rockland`: **0.63 F1** (98% prec, 47% rec, 1.51 s); **118 / 118 (100%)** of PPG-RSA-resolved `UCLA` holds called **inspiratory peak holds** | AC-belt oscillation-collapse + PPG RSA polarity unlocks both high hold recall and exact AC decay-slope peak-hold classification |
| **Tapering breathing bursts** (HCP 35 timestamps + 1,596 runs) | **Human-rater parity** | **0.884 run AUC** (matches JDP–CJL human AUC **0.877**); **80% timestamp recall** (28/35 vs 46% `lynch_belt`); calibrated **κ = 0.621** (F1 0.776, ECE 0.070, Brier 0.139), zero fMRI BOLD | 3-scale `log RMS` asymmetric kernels + soft pre-burst dip + 5-fold participant-CV Platt calibration reaches near-human run agreement purely from physiology |
| **Isolated deep breaths / sighs** (HCP 35 timestamps + 1,596 runs) | **Strong / calibrated** | **0.785 run AUC** (83% recall on ADC rails, 74% anti-aliased); calibrated **κ = 0.446** (F1 0.764, ECE 0.085, Brier 0.198); sex-neutral (+3.2–3.9 pp vs human +1.9 pp) | Smoothed prominence+duration eliminated burst bleed; `log1p` Platt calibration turns raw scores into honest probabilities with `< 60 s` abstention |
| **Motion rejection** (HCP 35 marked motion controls) | **Strong** | **91.4% specificity** (32/35 rejected, vs 74% for `lynch_belt`) | Only 3 of 35 marked motion controls leak |
| **Belt + MRI B0 fusion** (`HCP` 96 paired clipped runs · `WAND`) | **Honest boundary** | Rescued **44 clipped deep breaths** (0.46/run, `mri_b0_rescued`) and nudged burst AUC `0.883 → 0.886`; deep-breath AUC unchanged (`0.776 → 0.775`) | Useful targeted depth rescue on clipped rails; global run ranking is already saturated by smoothed belt timing+prominence |
| **Coughs & swallows** | **Exploratory only** | Airflow/thermistor sharp expiratory spikes tagged `unvalidated_exploratory`; single-belt spikes kept as transient motion | Zero human-labelled cough/swallow ground truth in HARP yet (candidate prospective targets for `Hull BreathLab` with chest IMU + submental EMG) |
| **EEG-blind arousal check** (`CAP`, 34 nights) | **Confirmed** | Bursts (**0.79 → 1.02 → 1.28×**) and sighs (**0.68 → 0.88 → 1.07×**) step cleanly across `MCAP-A1 → A2 → A3` | Confirms physiology-only events track cortical micro-arousals |

---

## Are Tapering Bursts & Deep Breaths Stable Day-to-Day Traits? (HCP `n = 399`, Day 1 `REST1` vs. Day 2 `REST2`)

| Phenotype & measure | All runs (`n = 399`) Day 1–Day 2 `r` / ICC | Unclipped runs (`n = 45`) Day 1–Day 2 `r` / ICC | Sex difference (Male − Female, 1,596 runs) |
| :--- | :---: | :---: | :---: |
| **Human consensus · Bursts** (JDP + CJL) | 0.47 / 0.47 | 0.42 / 0.42 | **+12.7 pp** higher in males |
| **`phrenic` · Burst rate** *(0.884 AUC, 80% recall)* | **0.53 / 0.53** | **0.40 / 0.41** | **+14.8 pp** higher in males |
| **Human consensus · Deep breaths** (JDP + CJL) | 0.47 / 0.47 | 0.26 / 0.25 | **+1.9 pp** (sex-neutral) |
| **`phrenic` · Sigh score / rate** *(0.785 AUC, 83% recall)* | **0.58 / 0.59** | **0.43 / 0.29** | **+3.9–4.2 pp** (sex-neutral) |

---

## Visual Evidence Archive (Private `shanelindsay/phrenic-lab`)

- Baseline sniff sheets (Vardent `15061`): `012ac17` (`results/sl1286_sniff_v2/`).
- Ring 1 pass sniff sheets (Vardent `15064`): `6ce3f5f` (`results/sl1286_sniff_v3/`).
- Spontaneous-events v4–v5 & HCP Day 1–2 stability (`15074`, `15080`): `17deecc`, `57ac812`.
- Step 1 holds + cross-sensor transfer (`15083`): `b45576a`.
- Step 2 white-noise Tier 1 vs. Tier 2 (`15085`): `6271f74`.
- **Phases 1 & 3** (two-stage landmarks + AR(1)-whitened Tier 2, `15102`): `9e69c66` (`results/sl1286_p1_p3/`).
- **Phase 2** (Konno–Mead dual-RIP + belt/B0 fusion, `15103`): `c923ecc` (`results/sl1286_phase2_fusion/`).
- **Phase 4A** (5-fold participant-CV Platt calibration, `15104`): coefficients embedded in `src/phrenic/detect.py`.

