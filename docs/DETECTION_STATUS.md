# Respiratory Landmark & Event Detection — Living Status Note

*Living scientific map of where `phrenic`'s detection and landmarking stand against real human ground truth. Updated when our physical understanding or visual evidence actually changes—never a software test-pass checklist.*

## Two-Tier Architecture (Keeping Claims Honest)

- **Tier 1 — Fast physiology-informed detection (current `landmarks.py` & `detect.py`):** Transparent, zero-training signal rules guided by physical knowledge of sensors and physiology (multi-scale `log RMS` asymmetric surge-and-taper kernels with soft pre-burst dip support, AC high-pass decay direction, cardiac RSA phase alignment). Fast enough to run across thousands of hours of HARP recordings and inspect directly on Visual Sniff Sheets. Named honestly as physiology-informed detection—not forward-model inference.
- **Tier 2 — True forward-model hypothesis scoring (future, targeted generative inference):** Scoring competing `phrenic` forward-model hypotheses (such as true breath-hold vs. post-sigh AC-filter decay vs. loose strap, or clipped-sigh reconstruction) under `phrenic`'s generative likelihood or an amortised posterior, strictly on ambiguous sensor blind spots where Tier 1 rules hit a ceiling.

### Decoupling Fast Neural/Arousal Events from CO₂ Feedback

- Isolated sighs and arousal-triggered bursts (such as task-release tapers or `MCAP-A3` micro-arousals) can launch directly from baseline with zero preceding hypoventilation. Isolated sighs never require a prior dip, and any ~10 s shallow pre-burst dip acts strictly as soft supporting evidence boosting burst confidence—never a mandatory gate.

## Focus Rings

Natural awake and resting breathing (spontaneous events and breath landmarks) is our core scientific focus. Sleep PSG cohorts serve only as out-of-domain stress tests—we are not competing with clinical PSG scorers.

---

## Where We Stand Right Now (`phrenic@2c70066`, Vardent `15074`, private `phrenic-lab@17deecc`)

### Spontaneous Natural Breathing Events & Landmarks (Ring 1 Focus)

| What we are testing | Where we stand | Current evidence (`phrenic` vs. human / baseline) | What the waveforms & checks tell us |
| :--- | :--- | :--- | :--- |
| **Tapering breathing bursts** (HCP 35 timestamps + 1,596 runs) | **Human-rater parity reached** | **0.88 run AUC** (matches JDP–CJL human inter-rater AUC **0.88**, vs 0.91 `lynch_belt` using published template); **74% timestamp recall** (nearly double `lynch_belt`'s 46%), zero fMRI BOLD | 3-scale L2-normalised `log RMS` asymmetric kernels (8, 16, 32 s) with soft pre-burst dip support cleanly separate burst scans from quiet scans without any cohort-specific template |
| **Motion rejection** (HCP 35 marked motion controls) | **Strong** | **91% specificity** (32/35 rejected, vs 74% for `lynch_belt`) | Only 3 of 35 non-respiratory motion controls trigger a false respiratory call |
| **Isolated deep breaths / sighs** (HCP 35 timestamps + 1,596 runs) | **Not at parity yet** | **0.65 run AUC** / 66% recall (vs 0.85 / 97% for `lynch_belt`) | Absent scans still show an upper tail from mild irregular slow breaths (`expansion >= 1.15`)—still needs tighter amplitude/prominence separation before trusting belt-only sigh traits |
| **Capnogram onsets** (`CapnoBase`, 42 people) | **Solved** | Exhalation **0.99 F1** (47 ms) · Inhalation **0.97 F1** (120 ms) | Clean match to human raters across 42 recordings |
| **Airflow breath onsets** (`Canterbury`, 20 people) | **Strong** | **0.79 F1**, **20 ms** median onset error | Baseline zero-flow chatter resolved; remaining misses sit near the ±500 ms boundary on slow loaded breaths |
| **Belt-to-airflow & polarity** (`CPAP`, `PEEP`, `Schumann`, `Fantasia`) | **Understood** | `CPAP` abdomen **0.89 F1** (80 ms); ECG RSA lifts resolved polarity coverage 47% → 70% (`Schumann`) and 95% (`Fantasia`) | Waveform shape alone fails under positive pressure; cardiac RSA is the reliable polarity cue |
| **Voluntary breath-holds** (`UCLA CNP` / `NKI-Rockland`) | **Strong on clean belts** | `UCLA` **0.81 F1** (93% precision, 71% recall); `Rockland` 0.43 F1 | Misses holds with shallow drift ripples; peak vs. trough phase requires known or RSA-inferred polarity |
| **Coughs & swallows** | **Exploratory only** | Airflow/thermistor sharp expiratory spikes tagged `unvalidated_exploratory`; single-belt spikes kept as transient motion | Zero human-labelled cough/swallow ground truth in HARP yet; kept honest to avoid overclaiming |
| **EEG-blind arousal check** (`CAP`, 34 nights) | **Confirmed** | Bursts step cleanly across `MCAP-A1 → A2 → A3` (0.79 → 1.01 → 1.29×) | Confirms physiology-only burst calls track cortical micro-arousals |

---

## Are Tapering Bursts & Deep Breaths Stable Day-to-Day Traits? (HCP `n = 399`, Day 1 `REST1` vs. Day 2 `REST2`)

Evaluated across all 399 Lynch & Power HCP participants (1,596 runs), with a strict **low-clipping guardrail** (`< 1%` native-belt clipping on both days, `n = 45`) so repeatable strap clipping cannot masquerade as biology:

| Phenotype & measure | All runs (`n = 399`) Day 1–Day 2 `r` / ICC | Low-clipping (`n = 45`) Day 1–Day 2 `r` / ICC | Sex difference (Male − Female, 1,596 runs) |
| :--- | :---: | :---: | :---: |
| **Human consensus · Bursts** (JDP + CJL) | 0.47 / 0.47 | 0.42 / 0.42 | **+12.7 pp** higher in males |
| **`phrenic` · Burst rate** (parity reached: 0.88 AUC) | **0.53 / 0.53** | **0.40 / 0.41** | **+14.5 pp** higher in males |
| `lynch_belt` · Burst score (published template) | 0.55 / 0.55 | 0.44 / 0.43 | — |
| **Human consensus · Deep breaths** (JDP + CJL) | 0.47 / 0.47 | 0.26 / 0.25 | +1.9 pp (near zero) |
| `phrenic` · Sigh rate *(below parity: 0.65 AUC)* | 0.54 / 0.54 | 0.53 / 0.53 | +8.2 pp *(caution: likely artefacts/depth bleed)* |

**Takeaway:** Tapering breathing bursts are a **genuinely moderate, day-to-day repeatable individual trait** (`r ≈ 0.40–0.53`) with a reproducible **male sex bias (~12–15 percentage points)**—verified identically by human raters and physiology-only `phrenic` (zero BOLD) and surviving strictly on unclipped recordings. Isolated deep breaths also show moderate human repeatability overall (`r = 0.47`) with no sex bias, weakening on low-clipping runs (`r = 0.26`), and `phrenic` still needs deep-breath parity before its belt-only sigh score can be interpreted as a clean deep-breath trait.

---

## Visual Evidence Archive

- Baseline sniff sheets (Vardent `15061`): private `phrenic-lab@012ac17` (`results/sl1286_sniff_v2/figures/`).
- Ring 1 pass sniff sheets (Vardent `15064`): private `phrenic-lab@6ce3f5f` (`results/sl1286_sniff_v3/figures/`).
- Spontaneous-events v4 & HCP Day 1–Day 2 stability (Vardent `15074`): private `phrenic-lab@17deecc` (`results/sl1286_spontaneous_v4/`).

