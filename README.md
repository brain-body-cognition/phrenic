<p align="center">
  <img src="https://raw.githubusercontent.com/brain-body-cognition/phrenic/main/docs/assets/logo.png" alt="phrenic logo" width="440">
</p>

<p align="center">
  <strong>Mechanistic modelling of human breathing across physiological sensors.</strong>
</p>

<p align="center">
  <a href="https://brain-body-cognition.github.io/phrenic/">Interactive Simulator</a> ·
  <a href="https://brain-body-cognition.github.io/phrenic/docs/">Documentation</a> ·
  <a href="docs/model.md">Model &amp; Calibration</a> ·
  <a href="docs/sbi-and-extensibility.md">SBI &amp; Extensibility</a> ·
  <a href="https://github.com/brain-body-cognition/neuroresp">neuroresp (Sister Package)</a>
</p>

> [!NOTE]
> **Sister package (measuring and denoising real recordings):** `phrenic` works forward from lung and chest-wall physiology to coupled sensor signals. To recover breathing from real fMRI, MEG, ECG, belts, or spirometry and clean neuroimaging scans, see [**`neuroresp`**](https://github.com/brain-body-cognition/neuroresp) and its [**interactive respiratory motion explainer**](https://brain-body-cognition.github.io/neuroresp/explainers/respiratory-motion/).

`phrenic` models a breathing human in pure NumPy and SciPy and projects one shared physiological trajectory simultaneously onto airway, chest-wall, cardiac, and neuroimaging sensors.

Existing tools split across separate worlds: whole-body engines such as Pulse, BioGears, and SIMSPIRE target clinical haemodynamics and ICU ventilation; psychophysiology generators such as NeuroKit2 synthesize periodic template waves without lung mechanics or scanner physics; and 3D anatomy apps are closed teaching tools with no reproducible Python API. `phrenic` bridges spontaneous respiratory mechanics, realistic multi-sensor physics and artefacts, cross-sensor replay and simulation-based inference, and an open browser companion in one lightweight package (leaving ICU mechanical ventilation and full clinical haemodynamics to dedicated clinical engines).

- **Lung and chest-wall mechanics:** One- and two-unit nonlinear Rohrer-RC lung mechanics with post-inspiratory braking, dynamic hyperinflation, Konno-Mead ribcage-abdomen phase lag, and 13 named resting, airway-narrowing, restrictive, ageing, and sleep presets.
- **Typed SBI pipeline & pluggable sensors:** Explicit `Physiology`, `Protocol`, `Hardware`, and `PhysiologicalState` separation, selective and custom sensor adapters (`register_sensor`, `render_sensors`), parallel `simulate_batch()`, age-blind and demographic priors (`BlindPrior`, `NormativePrior`, `clinical_deviant`), and a lightweight SciPy `SimulationPosterior`.
- **Closed-loop CO₂ & experimental perturbations:** Optional breath-by-breath two-pool CO₂ chemoreflex feedback, inhaled CO₂ blocks, active expiratory hold shaping, causal cue-coupled breath timing, and arterial-stiffness scaling on finger PPG.
- **Coupled multi-sensor forward models:** Calibrated airway flow, quadratic nasal cannula pressure with oral leak, branched dead-space capnography, thermal thermistor lag, dual DC RIP, AC scanner belt (with rail clipping and loose-strap freezes), thoracic impedance, QRS-modulated ECG, finger PPG with pulsus paradoxus, MEG head-coil nodding, sub-TR and whole-volume MRI B0 shifts, and two-pool CO₂ BOLD waves.
- **Cross-sensor replay:** Anchor the breathing clock to one recorded sensor (airflow, belt, dual RIP, capnogram, or ECG) and generate 5th–95th percentile envelopes across the unobserved sensors, with optional demographic lifespan priors.
- **Interactive browser companion:** Explore the same mechanics live with 3D anatomy, 2D cutaway, and bell-jar views in the [interactive breathing simulator](https://brain-body-cognition.github.io/phrenic/).

![Interactive browser simulator across 13 resting, airway-narrowing, stiff-lung, and sleep states](docs/figures/readme_simulator_live.gif)

*Live browser companion to `phrenic` across resting, airway-narrowing, stiff-lung, and sleep regimes.*

---

## Install

```sh
python -m pip install phrenic
```

`phrenic` requires Python 3.11+ and depends only on `numpy`, `scipy`, `pandas`, and `matplotlib`.

## Quickstart

### Command line

```sh
# List all 13 named physiological and sleep presets
phrenic presets

# Generate coupled recordings with a sigh, a peak breath hold, rail clipping, and a loose strap
phrenic simulate --out demo --preset quiet_rest --duration-s 90 \
  --sigh-times 18 --hold 42:6 --hold-phase peak \
  --belt-clip-quantile 0.92 --loose 68:5

# Moderate resting bronchoconstriction (lower tPTEF/Te, shark-fin capnogram, dynamic hyperinflation)
phrenic simulate --out demo-narrow --preset moderate_bronchoconstriction --duration-s 90

# Project a recorded belt or airflow file across unobserved sensors with 90% envelopes
phrenic replay demo/flow.csv --source airflow --fs 100 --age 35 --sex female --out demo-replay
```

![Five coupled sensor views of the same simulated breaths](docs/figures/readme_simulator_coupled.png)

*Five coupled sensor views of one simulated breathing trace: airway flow, DC RIP vs. AC scanner belt (clipping at the sigh, decaying during the 6 s peak hold, and freezing during a loose-strap window), nasal cannula pressure, sub-TR vs. whole-volume MRI sampling, and chest ECG.*

### Python API

```python
from phrenic import (
    BlindPrior,
    Hardware,
    Physiology,
    Protocol,
    clinical_deviant,
    simulate,
    simulate_respiration,
    simulate_sensors_from_flow,
    simulate_two_pool_co2,
    replay_sensor_array,
)

# 1. Typed forward simulation selecting only the sensors you need
phys = Physiology.from_preset("quiet_rest", rate_bpm=14.0, chemo_gain=0.04)
prot = Protocol(duration_s=90.0, fs=50.0, sigh_times_s=(25.0,))
hw = Hardware(sensors=("ac_belt", "capnogram", "mri_b0", "bold"), belt_clip_quantile=0.92)
sim = simulate(phys, prot, hw, seed=1)

# 2. Named clinical profiles and priors (age-blind or demographic)
copd = clinical_deviant("copd", rate_bpm=18.0)
prior_draws = BlindPrior().sample_batch(64, seed=0)

# 3. Run recorded spirometry through the Konno-Mead chest wall and sensor models
full = simulate_respiration(duration_s=90, preset="mild_bronchoconstriction", sigh_times_s=(25,))
replayed = simulate_sensors_from_flow(full["flow_l_s"], fs=full["fs"], mri_tr_s=1.8)

# 4. Two-pool alveolar and arterial CO2 kinetics -> delayed cortical BOLD
gas = simulate_two_pool_co2(full["flow_l_s"], fs=full["fs"])

# 5. Project one recorded sensor across unobserved sensors with 90% intervals
env = replay_sensor_array(full["ac_belt"], fs=full["fs"], source="belt", age=42, sex="female")
```

## Working with `neuroresp`

`phrenic` is the sister package to [`neuroresp`](https://github.com/brain-body-cognition/neuroresp). `phrenic` runs forward from respiratory physiology to coupled sensor signals; `neuroresp` works backwards from recorded fMRI, MEG, ECG, belts, and airflow to recover breathing and clean neuroimaging scans. The CSV, BIDS-physio TSV/JSON, and NPZ files written by `phrenic simulate` plug directly into `neuroresp airflow`, `neuroresp belt`, `neuroresp meg`, and `neuroresp fuse`.

## Documentation

The documentation site is at [brain-body-cognition.github.io/phrenic/docs](https://brain-body-cognition.github.io/phrenic/docs/).

- [Model & Calibration](docs/model.md): architecture, lung and chest-wall equations, physiological parameter map, 30-adult quiet-rest validation figures, and sensor calibration status.
- [SBI & Extensibility](docs/sbi-and-extensibility.md): typed `Physiology`/`Protocol`/`Hardware` pipeline, custom sensor registration, priors, clinical deviants, and `SimulationPosterior`.
- [Interactive breathing simulator](https://brain-body-cognition.github.io/phrenic/): browser-based version of the lung and sensor core.

## References

- Albanese, A., Cheng, L., Ursino, M., & Chbat, N. W. (2016). An integrated mathematical model of the human cardiopulmonary system: model development. *American Journal of Physiology-Heart and Circulatory Physiology*, 310(7), H899–H921. https://doi.org/10.1152/ajpheart.00230.2014
- Bates, J. H. T. (2009). *Lung Mechanics: An Inverse Modeling Approach*. Cambridge University Press. https://doi.org/10.1017/CBO9780511627156
- Birn, R. M., Smith, M. A., Jones, T. B., & Bandettini, P. A. (2008). The respiration response function: The temporal dynamics of fMRI signal fluctuations related to changes in respiration. *NeuroImage*, 40(2), 644–654. https://doi.org/10.1016/j.neuroimage.2007.11.059
- Charlton, P. H., Bonnici, T., Tarassenko, L., Clifton, D. A., Beale, R., & Watkinson, P. J. (2017). Extraction of respiratory signals from the electrocardiogram and photoplethysmogram: technical and physiological determinants. *Physiological Measurement*, 38(5), 669–690. https://doi.org/10.1088/1361-6579/aa670e
- Konno, K., & Mead, J. (1967). Measurement of the separate volume changes of rib cage and abdomen during breathing. *Journal of Applied Physiology*, 22(3), 407–422. https://doi.org/10.1152/jappl.1967.22.3.407
- Otis, A. B., McKerrow, C. B., Bartlett, R. A., Mead, J., McIlroy, M. B., Selverstone, N. J., & Radford, E. P. (1956). Mechanical factors in distribution of pulmonary ventilation. *Journal of Applied Physiology*, 8(4), 427–443. https://doi.org/10.1152/jappl.1956.8.4.427
- Power, J. D., Lynch, C. J., Silver, B. M., Dubin, M. J., Martin, A., & Jones, R. M. (2019). Distinctions among real and apparent respiratory motions in human fMRI data. *NeuroImage*, 201, 116041. https://doi.org/10.1016/j.neuroimage.2019.116041
- Raj, D., Anderson, A. W., & Gore, J. C. (2001). Respiratory effects in human functional magnetic resonance imaging due to bulk susceptibility changes. *Physics in Medicine and Biology*, 46(12), 3331–3340. https://doi.org/10.1088/0031-9155/46/12/318

## Citation and licence

MIT Licence (see [LICENSE](LICENSE)). Citation metadata is provided in [CITATION.cff](CITATION.cff).
