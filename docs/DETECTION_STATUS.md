# Respiratory Landmark & Event Detection — Living Status Note

*Living scientific map of where `phrenic`'s detection and landmarking stand against real human ground truth. Updated when our physical understanding or visual evidence actually changes—never a software test-pass checklist.*

## Two-Tier Architecture (Keeping Claims Honest)

- **Tier 1 — Fast physiology-informed detection (current `landmarks.py` & `detect.py`):** Transparent, zero-training signal rules guided by physical knowledge of sensors and physiology (AC high-pass decay direction, surge-and-taper envelope shape with soft pre-burst dip support, recovery-breath + SpO₂ confirmation, and cardiac RSA phase alignment). Fast enough to run across thousands of hours of HARP recordings and inspect directly on Visual Sniff Sheets. We name this honestly as physiology-informed detection—not forward-model inference.
- **Tier 2 — True forward-model hypothesis scoring (future, targeted generative inference):** Scoring competing `phrenic` forward-model hypotheses (such as true breath-hold vs. post-sigh AC-filter decay vs. loose strap, or clipped-sigh reconstruction) under `phrenic`'s generative likelihood or an amortised posterior, strictly on ambiguous sensor blind spots where Tier 1 rules hit a ceiling.

### Decoupling Fast Neural/Arousal Events from CO₂ Feedback

- Isolated sighs and arousal-triggered bursts (such as task-release tapers or `MCAP-A3` micro-arousals) can launch directly from baseline with zero preceding hypoventilation. Isolated sighs never require a prior dip, and any ~10 s shallow pre-burst dip acts strictly as soft supporting evidence boosting burst confidence—never a mandatory gate.

## Focus Rings

Natural awake and resting breathing is our core scientific problem. Clinical sleep recordings serve as **out-of-domain stress tests** for our physics and failure modes—we are not building a clinical PSG scorer to compete with hospital sleep software.

- **Ring 1 — Primary Scientific Focus (natural breathing landmarks & spontaneous events):**
  1. Within-breath landmarks (inhalation vs. exhalation, peaks, troughs, peak/trough dwells) and cardiac-assisted polarity on unknown belts.
  2. Spontaneous events along the CO₂ chemoreflex stability continuum: isolated deep breaths / sighs (including rail-clipped belts), tapering breathing bursts (pre-burst dip → surge → taper), voluntary peak/trough holds, and non-respiratory motion rejection.
  3. Periodic breathing strictly as the high-loop-gain extreme of the same CO₂ feedback loop linking slow depth waves and tapering bursts.
- **Ring 2 — Out-of-Domain Clinical Stress Tests:**
  - `PSG-IPA` (12 human scorers): stress-tests physical separation of real prolonged apnoeas from unplugged/dead sensors.
  - `UCDDB`: stress-tests dual-strap phase-paradox physics (obstructive vs. central) and cyclic periodic breathing.
  - `CAP` (`MCAP-A1/A2/A3`): independent EEG-blind validation that spontaneous respiratory bursts track cortical micro-arousals.

---

## Where We Stand Right Now (Baseline: `phrenic@5f59c4b`, Vardent `15061`)

| Ring | What we want to detect | Current state | What works right now | What broke (seen directly on the sniff sheets) |
| :--- | :--- | :--- | :--- | :--- |
| **1** | **Capnogram onsets** (`CapnoBase`, 42 people) | Strong | Tracks human raters closely (~0.94–0.95 F1; ~47 ms median error on exhalation) | Inhalation triggers ~130 ms early on the plateau shoulder; cardiogenic ripples on long plateaus add extra cycles |
| **1** | **Airflow onsets** (`Canterbury`, 20 people) | Split | Clean recordings hit 0.96 F1 with 10–20 ms median error | Long flat zero-flow gaps contain baseline chatter that triggers phantom tiny breaths |
| **1** | **Belt-to-airflow alignment** (`CPAP` / `PEEP`) | Understood | Clean straps track calibrated airflow tightly (`CPAP` abdomen 0.89 F1, 80 ms) | Two physical/data causes lowered raw scores: real ~1 s thoracoabdominal phase lag in `CPAP`, and dead flatline RIP hardware channels in several `PEEP` recordings |
| **1** | **Unknown-belt polarity** (`CPAP`/`PEEP`/`Schumann`/`Fantasia`) | Needs cardiac RSA | Simultaneous ECG heart-rate RSA rides cleanly in phase with belt expansion and lifts coverage (47% → 70% in `Schumann`) | Waveform shape alone drops to chance under positive airway pressure |
| **1** | **Isolated deep breaths / sighs** (HCP 35 timestamps + 1,596 double-rated runs) | Easy fix visible | Catches 83% of Lynch & Power's timestamped HCP deep breaths | Run-level ranking sat near chance (0.55 AUC vs 0.85 `lynch_belt`) because a nonzero noise floor (~0.14) swamped deep-breath-free scans |
| **1** | **Tapering breathing bursts** (HCP 35 timestamps + 1,596 double-rated runs) | Real discovery | Continuous burst probability peaks cleanly at `t = 0` on bursts (0.80 AUC) without touching fMRI BOLD | Aligned HCP envelopes revealed a ~10 s shallow **pre-burst dip** before the surge and taper; our discrete rule missed that dip and missed 74% of timestamps (vs 0.91 AUC for `lynch_belt`) |
| **1** | **Non-respiratory motion rejection** (HCP 35 motion controls) | Decent start | Rejects 80% of Lynch & Power's marked motion controls (ahead of `lynch_belt` 74%) | Still leaks on 7 of 35 motion jolts |
| **1** | **Voluntary breath-holds** (`UCLA CNP` / `NKI-Rockland`) | Strong on clean belts | Very few false alarms on scanner AC belts (`UCLA` 0.81 F1, 95% precision; plotted "false alarm" was a participant starting their hold 8 s late) | Misses holds with shallow drift ripples; phase stays unclassified without belt polarity |
| **1–2** | **Periodic breathing** (`UCDDB`, Cheyne–Stokes continuum) | Not working yet | — | Two stacked bugs: benchmark required a 180 s bout to overlap a single 15 s clinical bar (`IoU ≥ 0.30`), and the detector ignored RIP envelopes and excluded <30 s cycles |
| **2** | **Clinical apnoeas & hypopnoeas** (`PSG-IPA` 12 scorers · `UCDDB`) | Major physics bug found | Hits clean cyclic events in `PSG-IPA` (0.39 F1 vs 0.84 human pairwise F1) | Our sensor-fault flatline mask threw out genuine 40–60 s apnoeas with 15% SpO₂ drops as "unplugged sensors" |
| **2** | **Obstructive vs central** (`UCDDB` dual RIP) | Partial | Dual-strap effort and phase lag gets 59% accuracy on matched events | Needs cleaner strap-quality gating and subtler effort transitions |
| **2** | **Cortical arousal coupling** (`CAP`, 34 nights, EEG blind) | Confirmed signal | Detected bursts double around fast `MCAP-A3` micro-arousals (2.03×) and stay suppressed during slow-wave `A1` (0.57×) | Prolonged arousal bouts split into chains of separate sigh calls |

---

## Visual Evidence Archive

- Baseline real-human sniff sheets (6 PNGs, Vardent job `15061`): private `phrenic-lab` commit `012ac17` (`results/sl1286_sniff_v2/figures/`).

## Active Scientific Priorities

1. **Crack Ring 1 spontaneous events (`HCP` + `CAP`):** Eliminate the nonzero baseline floor in `sigh_score`, model the real **pre-burst dip → surge → chemoreflex taper** signature (grounded in `phrenic`'s CO₂ feedback loop, zero BOLD), and group sustained arousal breaths rather than fragmenting them into isolated sighs.
2. **Tighten Ring 1 natural landmarks (`Canterbury` + `CapnoBase`):** Add a clean zero-flow chatter deadband on airflow, align capnogram inspiration onset to the steep downstroke (~50% drop from plateau) while ignoring cardiogenic plateau ripples, and keep cardiac RSA as the primary polarity cue.
3. **Fix the two blatant physical bugs on the Ring 2 stress tests:** Separate genuine prolonged apnoeas (flanked by recovery breaths / SpO₂ drops) from dead hardware flatlines, and evaluate periodic breathing across 20–90 s cycles on airflow + RIP at the bout level.
