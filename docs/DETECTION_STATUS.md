# Respiratory Landmark & Event Detection — Living Status Note

*Living scientific map of where `phrenic`'s detection and landmarking stand against real human ground truth. Updated when our physical understanding or visual evidence actually changes—never a software test-pass checklist.*

## Two-Tier Architecture (Keeping Claims Honest)

- **Tier 1 — Fast physiology-informed detection (current `landmarks.py` & `detect.py`):** Transparent, zero-training signal rules guided by physical knowledge of sensors and physiology (AC high-pass decay direction, surge-and-taper envelope shape with soft pre-burst dip support, recovery-breath + SpO₂ confirmation, and cardiac RSA phase alignment). Fast enough to run across thousands of hours of HARP recordings and inspect directly on Visual Sniff Sheets. We name this honestly as physiology-informed detection—not forward-model inference.
- **Tier 2 — True forward-model hypothesis scoring (future, targeted generative inference):** Scoring competing `phrenic` forward-model hypotheses (such as true breath-hold vs. post-sigh AC-filter decay vs. loose strap, or clipped-sigh reconstruction) under `phrenic`'s generative likelihood or an amortised posterior, strictly on ambiguous sensor blind spots where Tier 1 rules hit a ceiling.

### Decoupling Fast Neural/Arousal Events from CO₂ Feedback

- Isolated sighs and arousal-triggered bursts (such as task-release tapers or `MCAP-A3` micro-arousals) can launch directly from baseline with zero preceding hypoventilation. Isolated sighs never require a prior dip, and any ~10 s shallow pre-burst dip acts strictly as soft supporting evidence boosting burst confidence—never a mandatory gate.

## Focus Rings

Natural awake and resting breathing is our core scientific problem. Clinical sleep recordings serve as **out-of-domain stress tests** for our physics and failure modes—we are not building a clinical PSG scorer to compete with hospital sleep software.

- **Ring 1 — Primary Scientific Focus:** Within-breath landmarks, cardiac-assisted unknown-belt polarity, isolated deep breaths / sighs, tapering breathing bursts, voluntary peak/trough holds, non-respiratory motion rejection, and periodic breathing as the high-loop-gain extreme of the CO₂ feedback loop.
- **Ring 2 — Out-of-Domain Clinical Stress Tests:** `PSG-IPA` (12 human scorers), `UCDDB` (dual-RIP obstructive vs. central & periodic breathing), and `CAP` (`MCAP-A1/A2/A3` EEG-blind arousal validation).

---

## Where We Stand Right Now (`phrenic@78cedba`, Vardent `15064`, private `phrenic-lab@6ce3f5f`)

| Ring | What we are testing | Where we stand | What moved in the Ring 1 pass | What the waveforms show next |
| :--- | :--- | :--- | :--- | :--- |
| **1** | **Capnogram onsets** (`CapnoBase`, 42 people) | **Solved** | Exhalation 0.95 → **0.99 F1** (47 ms); inhalation 0.94 → **0.97 F1** (120 ms); cardiogenic plateau ripples eliminated | Minor residual positive shift on slow downstrokes |
| **1** | **Airflow breath onsets** (`Canterbury`, 20 people) | **Major jump** | **0.52 → 0.79 F1**; median onset error **50 → 20 ms**; baseline chatter phantom breaths cleared | Remaining misses are slow loaded breaths landing ~500 ms outside the tight match window |
| **1** | **Belt-to-airflow alignment** (`CPAP` / `PEEP`) | **Understood** | `CPAP` abdomen 0.89 F1 (80 ms); `PEEP` improved modestly (0.40 → 0.46) | Remaining low scores are real ~1 s thoracoabdominal phase lag (`CPAP`) and dead flatline RIP channels (`PEEP`) |
| **1** | **Unknown-belt polarity** (`CPAP`/`PEEP`/`Schumann`/`Fantasia`) | **Cardiac RSA works** | ECG RSA lifts resolved coverage cleanly (`Schumann` 47% → 70%, `Fantasia` 95%) | Waveform shape alone remains unreliable under positive airway pressure |
| **1** | **Tapering breathing bursts** (HCP 35 timestamps + 1,596 runs) | **Major jump** | Event recall tripled: **26% → 80%** (nearly double `lynch_belt`'s 46%), holding **0.80 run AUC** (vs 0.91 `lynch_belt`, zero BOLD) | Surge-and-taper with soft dip support nails event timing cleanly; closing 0.80 → ~0.88 run AUC is purely run-level aggregation |
| **1** | **Non-respiratory motion rejection** (HCP 35 motion controls) | **Strong** | Specificity rose **80% → 86%** (30/35 rejected, 12 points ahead of `lynch_belt`'s 74%) | Only 5 of 35 motion controls leak |
| **1** | **Isolated deep breaths / sighs** (HCP 35 timestamps + 1,596 runs) | **Improving** | Absent-run noise floor collapsed (0.14 → 0.005); run AUC rose **0.55 → 0.65** (event recall 69%) | Still lags `lynch_belt` (0.85 AUC) because mild amplitude-only sighs on quiet runs create an upper tail on Absent scans |
| **1** | **Voluntary breath-holds** (`UCLA CNP` / `NKI-Rockland`) | **Strong on clean belts** | `UCLA` 0.80 F1 (93% precision); `Rockland` 0.43 F1 | Misses holds with shallow drift ripples; peak vs. trough phase requires known or RSA-inferred belt polarity |
| **1–2** | **Periodic breathing** (`UCDDB`, Cheyne–Stokes continuum) | **Early signal** | Fixed bout-level evaluation & RIP envelopes (0.00 → **0.07 F1**) | Real `UCDDB` periodic bouts have flat apnoea troughs rather than pure sine envelopes, so the cosine-template gate still rejects them |
| **2** | **Clinical apnoeas** (`PSG-IPA` 12 scorers · `UCDDB`) | **Major jump** | `PSG-IPA` 9/12 consensus jumped **0.39 → 0.51 F1** (6/12: 0.36 → 0.47); 50-second flat apnoeas are no longer discarded as unplugged sensors | Sniff sheets show we now hit every 50 s apnoea, but our rolling baseline drops mid-apnoea and clips the call to ~15–20 s (failing IoU ≥ 0.30) |
| **2** | **Obstructive vs. central** (`UCDDB` dual RIP) | **Steady** | 59% accuracy on matched events | Needs cleaner strap-quality gating |
| **2** | **Cortical arousal coupling** (`CAP`, 34 nights, EEG blind) | **Confirmed** | Clean `A1 → A2 → A3` gradient (0.80 → 1.07 → 1.29×) with burst chains preserved | Some long 50 s `A3` arousals still emit individual sighs alongside bursts |

---

## Visual Evidence Archive

- Baseline sniff sheets (Vardent `15061`): private `phrenic-lab@012ac17` (`results/sl1286_sniff_v2/figures/`).
- Ring 1 pass sniff sheets (Vardent `15064`): private `phrenic-lab@6ce3f5f` (`results/sl1286_sniff_v3/figures/`).
