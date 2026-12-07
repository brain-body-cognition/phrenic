# Respiratory Landmark & Event Detection — Living Status Note

*Living scientific map of where `phrenic`'s detection and landmarking stand against real human ground truth. Updated when our physical understanding or visual evidence actually changes—never a software test-pass checklist.*

## Two-Tier Architecture (Keeping Claims Honest)

- **Tier 1 — Fast physiology-informed detection (current `landmarks.py` & `detect.py`):** Transparent, zero-training signal rules guided by physical knowledge of sensors and physiology (multi-scale `log RMS` asymmetric surge-and-taper kernels with soft pre-burst dip support, smoothed prominence+duration belt deep-breath scoring, respiratory-band AC-belt hold detection + AC decay-slope peak/trough classification, cardiac RSA polarity alignment). Fast enough to run across thousands of hours of HARP recordings and inspect directly on Visual Sniff Sheets. Named honestly as physiology-informed detection—not forward-model inference.
- **Tier 2 — True forward-model hypothesis scoring (next domain milestone):** Explicitly scoring competing `phrenic` forward-model hypotheses (clipped deep breath vs. normal breath, peak/trough hold vs. post-sigh AC filter decay vs. loose strap, burst vs. slow wave) under `phrenic`'s generative sensor physics on ambiguous single-sensor blind spots where Tier 1 rules hit a ceiling.

### Decoupling Fast Neural/Arousal Events from CO₂ Feedback

- Isolated sighs and arousal-triggered bursts (such as task-release tapers or `MCAP-A3` micro-arousals) can launch directly from baseline with zero preceding hypoventilation. Isolated sighs never require a prior dip, and any ~10 s shallow pre-burst dip acts strictly as soft supporting evidence boosting burst confidence—never a mandatory gate.

## Focus Rings

Natural awake and resting breathing (spontaneous events and breath landmarks) is our core scientific focus. Sleep PSG cohorts serve only as out-of-domain stress tests—we are not competing with clinical PSG scorers.

---

## Where We Stand Right Now (`phrenic@63b595f`, private `phrenic-lab@b45576a`)

### Tier 1 Spontaneous Events, Holds, & Landmarks (Ring 1 Focus)

| What we are testing | Where we stand | Current evidence (`phrenic` vs. human / baseline) | What the waveforms & checks tell us |
| :--- | :--- | :--- | :--- |
| **Voluntary breath-holds & peak/trough phase** (`UCLA CNP` & `NKI-Rockland`) | **Strong hit** | `UCLA`: **0.92 F1** (98.5% precision, 86% recall, 1.80 s error); `Rockland`: **0.61 F1** (97.9% precision, 44% recall, 1.46 s error); **118 / 118 (100%)** of RSA-resolved `UCLA` holds classified as **inspiratory peak holds** | Running respiratory-band oscillation-collapse on AC belts + wiring PPG RSA polarity unlocked both high hold recall and exact AC-decay-slope peak-hold classification |
| **Tapering breathing bursts** (HCP 35 timestamps + 1,596 runs) | **Human-rater parity** | **0.881 run AUC** (matches JDP–CJL human AUC **0.877**, vs 0.914 `lynch_belt` using published template); **80% timestamp recall** (28/35, vs 46% for `lynch_belt`), zero fMRI BOLD | 3-scale L2-normalised `log RMS` asymmetric kernels (8, 16, 32 s) with soft pre-burst dip support cleanly separate burst runs without any cohort-specific template |
| **Isolated deep breaths / sighs** (HCP 35 timestamps + 1,596 runs) | **Strong / near parity** | **0.781 run AUC** (vs 0.847 `lynch_belt`); **74% timestamp recall** (26/35); male–female gap **+3.2 pp** (matching human +1.9 pp) | Smoothed prominence + duration + 6 s RMS scoring eliminated burst bleed; the remaining 9 missed Table S1 events are prime candidates for Tier 2 clipped-breath hypothesis scoring |
| **Motion rejection** (HCP 35 marked motion controls) | **Strong** | **89% specificity** (31/35 rejected, vs 74% for `lynch_belt`) | Only 4 of 35 non-respiratory motion controls trigger a false call |
| **Capnogram onsets** (`CapnoBase`, 42 people) | **Solved** | Exhalation **0.99 F1** (47 ms) · Inhalation **0.97 F1** (120 ms) | Clean match to human raters across 42 recordings |
| **Airflow breath onsets** (`Canterbury`, 20 people) | **Strong** | **0.79 F1**, **20 ms** median onset error | Zero-flow chatter resolved; remaining misses sit near ±500 ms on slow loaded breaths |
| **Belt-to-airflow & polarity** (`CPAP`, `PEEP`, `Schumann`, `Fantasia`) | **Understood** | `CPAP` abdomen **0.89 F1** (80 ms); ECG/PPG RSA lifts polarity resolution (47% → 70% `Schumann`, 43% `UCLA` with PPG, 95% `Fantasia`) | Waveform shape alone fails under positive pressure; cardiac RSA is the reliable polarity cue |
| **Cross-sensor event transfer** (`HCP`, `WAND`, `PEEP`) | **Honest boundary mapped** | Run-level scores correlate moderately across sensors (`HCP` belt vs. MRI B0: burst `r = 0.59`, sigh `r = 0.53`; `WAND` belt vs. capnogram: burst `r = 0.49`), while discrete event-level F1 is modest (`0.18–0.24` belt vs. B0; near zero belt vs. capnogram/stepped-PEEP airflow) | Continuous event propensity transfers across sensors better than exact individual timestamps—a core physical limit that Tier 2 multi-sensor hypothesis scoring can directly test |
| **Coughs & swallows** | **Exploratory only** | Airflow/thermistor sharp expiratory spikes tagged `unvalidated_exploratory`; single-belt spikes kept as transient motion | Zero human-labelled cough/swallow ground truth in HARP yet |
| **EEG-blind arousal check** (`CAP`, 34 nights) | **Confirmed** | Bursts (**0.79 → 1.02 → 1.28×**) and sighs (**0.68 → 0.88 → 1.07×**) step cleanly across `MCAP-A1 → A2 → A3` | Confirms physiology-only event calls track cortical micro-arousals |

---

## Are Tapering Bursts & Deep Breaths Stable Day-to-Day Traits? (HCP `n = 399`, Day 1 `REST1` vs. Day 2 `REST2`)

| Phenotype & measure | All runs (`n = 399`) Day 1–Day 2 `r` / ICC | Unclipped runs (`n = 45`) Day 1–Day 2 `r` / ICC | Sex difference (Male − Female, 1,596 runs) |
| :--- | :---: | :---: | :---: |
| **Human consensus · Bursts** (JDP + CJL) | 0.47 / 0.47 | 0.42 / 0.42 | **+12.7 pp** higher in males |
| **`phrenic` · Burst rate** *(0.881 AUC, 80% recall)* | **0.53 / 0.53** | **0.40 / 0.41** | **+14.8 pp** higher in males |
| **Human consensus · Deep breaths** (JDP + CJL) | 0.47 / 0.47 | 0.26 / 0.25 | **+1.9 pp** (sex-neutral) |
| **`phrenic` · Sigh score / rate** *(0.781 AUC, 74% recall)* | **0.53 / 0.56** | **0.36 / 0.32** | **+3.0 / +3.2 pp** (sex-neutral) |

---

## Visual Evidence Archive

- Baseline sniff sheets (Vardent `15061`): private `phrenic-lab@012ac17` (`results/sl1286_sniff_v2/figures/`).
- Ring 1 pass sniff sheets (Vardent `15064`): private `phrenic-lab@6ce3f5f` (`results/sl1286_sniff_v3/figures/`).
- Spontaneous-events v4 (Vardent `15074`): private `phrenic-lab@17deecc` (`results/sl1286_spontaneous_v4/`).
- Spontaneous-events v5 (Vardent `15080`): private `phrenic-lab@57ac812` (`results/sl1286_spontaneous_v5/`).
- Step 1 holds + cross-sensor transfer v6 (Vardent): private `phrenic-lab@b45576a` (`results/sl1286_step1_v6/`).

