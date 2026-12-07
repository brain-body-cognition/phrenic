# Respiratory Landmark & Event Detection — Living Status Note

*Living scientific map of where `phrenic`'s detection and landmarking stand against real human ground truth. Updated when our physical understanding or visual evidence actually changes—never a software test-pass checklist.*

## Two-Tier Architecture (Keeping Claims Honest)

- **Tier 1 — Fast physiology-informed detection (current `landmarks.py` & `detect.py`):** Transparent, zero-training signal rules guided by physical knowledge of sensors and physiology (multi-scale `log RMS` asymmetric surge-and-taper kernels with soft pre-burst dip support, smoothed prominence+duration belt deep-breath scoring, AC high-pass decay direction, cardiac RSA phase alignment). Fast enough to run across thousands of hours of HARP recordings and inspect directly on Visual Sniff Sheets. Named honestly as physiology-informed detection—not forward-model inference.
- **Tier 2 — True forward-model hypothesis scoring (future, targeted generative inference):** Scoring competing `phrenic` forward-model hypotheses (such as true breath-hold vs. post-sigh AC-filter decay vs. loose strap, or clipped-sigh reconstruction) under `phrenic`'s generative likelihood or an amortised posterior, strictly on ambiguous sensor blind spots where Tier 1 rules hit a ceiling.

### Decoupling Fast Neural/Arousal Events from CO₂ Feedback

- Isolated sighs and arousal-triggered bursts (such as task-release tapers or `MCAP-A3` micro-arousals) can launch directly from baseline with zero preceding hypoventilation. Isolated sighs never require a prior dip, and any ~10 s shallow pre-burst dip acts strictly as soft supporting evidence boosting burst confidence—never a mandatory gate.

## Focus Rings

Natural awake and resting breathing (spontaneous events and breath landmarks) is our core scientific focus. Sleep PSG cohorts serve only as out-of-domain stress tests—we are not competing with clinical PSG scorers.

---

## Where We Stand Right Now (`phrenic@1c29b25`, private `phrenic-lab@57ac812`)

### Spontaneous Natural Breathing Events & Landmarks (Ring 1 Focus)

| What we are testing | Where we stand | Current evidence (`phrenic` vs. human / baseline) | What the waveforms & checks tell us |
| :--- | :--- | :--- | :--- |
| **Tapering breathing bursts** (HCP 35 timestamps + 1,596 runs) | **Human-rater parity** | **0.881 run AUC** (matches JDP–CJL human AUC **0.877**, vs 0.914 `lynch_belt` using published template); **80% timestamp recall** (28/35, vs 46% for `lynch_belt`), zero fMRI BOLD | 3-scale L2-normalised `log RMS` asymmetric kernels (8, 16, 32 s) with soft pre-burst dip support cleanly separate burst runs from quiet runs without any cohort-specific template |
| **Isolated deep breaths / sighs** (HCP 35 timestamps + 1,596 runs) | **Strong / near parity** | **0.781 run AUC** (up from 0.65; vs 0.847 `lynch_belt`); **74% timestamp recall** (26/35); male–female gap dropped +8.2 → **+3.2 pp** (matching human +1.9 pp) | Smoothed prominence + duration + 6 s RMS scoring collapsed the Absent-run upper tail and eliminated burst-irregularity bleed into sighs |
| **Motion rejection** (HCP 35 marked motion controls) | **Strong** | **89% specificity** (31/35 rejected, vs 74% for `lynch_belt`) | Only 4 of 35 non-respiratory motion controls leak |
| **Capnogram onsets** (`CapnoBase`, 42 people) | **Solved** | Exhalation **0.99 F1** (47 ms) · Inhalation **0.97 F1** (120 ms) | Clean match to human raters across 42 recordings |
| **Airflow breath onsets** (`Canterbury`, 20 people) | **Strong** | **0.79 F1**, **20 ms** median onset error | Baseline zero-flow chatter resolved; remaining misses sit near the ±500 ms boundary on slow loaded breaths |
| **Belt-to-airflow & polarity** (`CPAP`, `PEEP`, `Schumann`, `Fantasia`) | **Understood** | `CPAP` abdomen **0.89 F1** (80 ms); ECG RSA lifts resolved polarity coverage 47% → 70% (`Schumann`) and 95% (`Fantasia`) | Waveform shape alone fails under positive pressure; cardiac RSA is the reliable polarity cue |
| **Voluntary breath-holds** (`UCLA CNP` / `NKI-Rockland`) | **Strong on clean belts** | `UCLA` **0.82 F1** (93% precision, 74% recall); `Rockland` 0.48 F1 | Misses holds with shallow drift ripples; peak vs. trough phase requires known or RSA-inferred polarity |
| **Coughs & swallows** | **Exploratory only** | Airflow/thermistor sharp expiratory spikes tagged `unvalidated_exploratory`; single-belt spikes kept as transient motion | Zero human-labelled cough/swallow ground truth in HARP yet; kept honest to avoid overclaiming |
| **EEG-blind arousal check** (`CAP`, 34 nights) | **Confirmed** | Both bursts (**0.79 → 1.02 → 1.28×**) and sighs (**0.65 → 0.86 → 1.09×**) step cleanly across `MCAP-A1 → A2 → A3` | Confirms physiology-only event calls track cortical micro-arousals cleanly |

---

## Are Tapering Bursts & Deep Breaths Stable Day-to-Day Traits? (HCP `n = 399`, Day 1 `REST1` vs. Day 2 `REST2`)

Evaluated across all 399 Lynch & Power HCP participants (1,596 runs), with a strict **low-clipping guardrail** (`< 1%` native-belt clipping on both days, `n = 45`) so repeatable strap clipping cannot masquerade as biology:

| Phenotype & measure | All runs (`n = 399`) Day 1–Day 2 `r` / ICC | Unclipped runs (`n = 45`) Day 1–Day 2 `r` / ICC | Sex difference (Male − Female, 1,596 runs) |
| :--- | :---: | :---: | :---: |
| **Human consensus · Bursts** (JDP + CJL) | 0.47 / 0.47 | 0.42 / 0.42 | **+12.7 pp** higher in males |
| **`phrenic` · Burst rate** *(0.881 AUC, 80% recall)* | **0.53 / 0.53** | **0.40 / 0.41** | **+14.8 pp** higher in males |
| `lynch_belt` · Burst score *(published template)* | 0.55 / 0.55 | 0.44 / 0.43 | — |
| **Human consensus · Deep breaths** (JDP + CJL) | 0.47 / 0.47 | 0.26 / 0.25 | **+1.9 pp** (sex-neutral) |
| **`phrenic` · Sigh score / rate** *(0.781 AUC, 74% recall)* | **0.53 / 0.56** | **0.36 / 0.32** | **+3.0 / +3.2 pp** (sex-neutral) |
| `lynch_belt` · Deep-breath score | 0.50 / 0.49 | 0.35 / 0.33 | — |

**Key scientific conclusion:** Both spontaneous event types are **moderately repeatable day-to-day individual traits** that survive strictly on unclipped belts—and they cleanly dissociate biologically:
1. **Tapering bursts** are repeatable (`r = 0.53` all / `0.40` unclipped) and **strongly male-biased (+13–15 pp)**, closely matching human raters and correlating between people (`r = 0.45`) yet barely within person (`r = 0.10`) with event-excised 0.01–0.05 Hz slow depth waves.
2. **Isolated deep breaths (sighs)** are repeatable (`r = 0.53–0.56` all / `0.32–0.36` unclipped, matching `lynch_belt`'s `0.50 / 0.35`) and **sex-neutral (+2–3 pp)**.

---

## Visual Evidence Archive

- Baseline sniff sheets (Vardent `15061`): private `phrenic-lab@012ac17` (`results/sl1286_sniff_v2/figures/`).
- Ring 1 pass sniff sheets (Vardent `15064`): private `phrenic-lab@6ce3f5f` (`results/sl1286_sniff_v3/figures/`).
- Spontaneous-events v4 (Vardent `15074`): private `phrenic-lab@17deecc` (`results/sl1286_spontaneous_v4/`).
- Spontaneous-events v5 deep-breath parity (Vardent): private `phrenic-lab@57ac812` (`results/sl1286_spontaneous_v5/`).

