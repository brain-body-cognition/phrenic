/* Extra Explore domains. Merge PRESETS and SHARED_DEFAULTS into BreathSim,
 * append PRESET_GROUPS to catalog BREATHING, and use each story's montage
 * in catalog MONTAGES. Pass shared defaults explicitly to simulate().
 */
(function (root) {
  "use strict";
  var S = typeof module !== "undefined" && module.exports
    ? require("./sim.js") : root.BreathSim;

  // Complete mechanics presets: preserve the engine's neutral defaults.
  function mechanics(changes) {
    return Object.assign({}, S.PRESETS.quiet_rest, changes);
  }

  var PRESETS = {
    exercise_cpet: mechanics({
      resistance_cmh2o_s_l: 3.0, rohrer_k2: 2.4,
      braking_tau_s: 0.12, rc_fraction: 0.60, rc_ab_lag_s: 0.04,
      drift_amp_frac: 0.025
    }),
    hyperventilation: mechanics({
      braking_tau_s: 0.16, rc_fraction: 0.55, rc_ab_lag_s: 0.04
    }),
    paced_01hz: mechanics({
      braking_tau_s: 0.65, rc_fraction: 0.35, rc_ab_lag_s: -0.18,
      drift_amp_frac: 0
    }),
    sedation_opioid: mechanics({
      braking_tau_s: 0.12, rc_fraction: 0.35, rc_ab_lag_s: -0.16
    }),
    speech_breathing: mechanics({
      braking_tau_s: 1.20, rc_fraction: 0.55, rc_ab_lag_s: 0.04,
      ar1_phi: 0.15
    })
  };

  var SHARED_DEFAULTS = {
    exercise_cpet: {
      rate_bpm: 32, vt_l: 1.70, rate_sd_bpm: 1.0, vt_cv: 0.06,
      duty_cycle: 0.48, heart_rate_bpm: 135, rsa_amp_bpm: 3.0
    },
    hyperventilation: {
      rate_bpm: 25, vt_l: 0.72, rate_sd_bpm: 2.5, vt_cv: 0.12,
      duty_cycle: 0.40, heart_rate_bpm: 92, rsa_amp_bpm: 4.5
    },
    paced_01hz: {
      rate_bpm: 6.0, rate_sd_bpm: 0.2, vt_l: 0.95, vt_cv: 0.04,
      duty_cycle: 0.42, rsa_amp_bpm: 11.0, mayer_amp_bpm: 3.0
    },
    sedation_opioid: {
      rate_bpm: 7.5, vt_l: 0.40, rate_sd_bpm: 0.6, vt_cv: 0.08,
      duty_cycle: 0.34, heart_rate_bpm: 58, rsa_amp_bpm: 3.0
    },
    speech_breathing: {
      rate_bpm: 11.0, duty_cycle: 0.22, vt_l: 0.85,
      rate_sd_bpm: 2.0, vt_cv: 0.15
    }
  };

  // Same row format as catalog.BREATHING: id, label, menu group.
  var PRESET_GROUPS = [
    ["exercise_cpet", "Exercise / CPET", "Exercise and breathing tasks"],
    ["hyperventilation", "Breathlessness / Hyperventilation", "Exercise and breathing tasks"],
    ["paced_01hz", "Slow paced (0.1 Hz)", "Exercise and breathing tasks"],
    ["sedation_opioid", "Sedation / Opioid depression", "Clinical breathing"],
    ["speech_breathing", "Speech / Phrased exhalation", "Exercise and breathing tasks"]
  ];

  // Same span/state tuple format as Explore STORIES, plus the associated
  // recording montage (catalog.MONTAGES format).
  var EXPLORE_STORIES = {
    exercise: {
      span: 16,
      montage: { label: "Exercise / CPET", short: "Exercise", keys: ["flow", "capno", "ecg"], hidden: ["volume", "effort"] },
      note: "Illustrative exercise mechanics; metabolic gas production and exercise oxygen uptake are not modelled by the current engine.",
      states: {
        rest: ["Quiet rest", "quiet_rest", "Observe the resting pattern before increasing ventilation."],
        exercise: ["Exercise / CPET", "exercise_cpet", "Larger, faster breaths increase minute ventilation and the muscle pressure required to move air at high flow."]
      }
    },
    breathlessness: {
      span: 30,
      montage: { label: "Breathlessness / Hyperventilation", short: "Breathlessness", keys: ["flow", "capno", "bold"], hidden: ["volume", "effort"] },
      note: "In real hyperventilation, ventilation in excess of metabolic demand lowers arterial CO₂. The current capnogram uses fixed alveolar CO₂, and BOLD models respiratory variation rather than absolute PaCO₂.",
      states: {
        rest: ["Quiet rest", "quiet_rest", "Compare the resting airflow and breath depth."],
        hyperventilation: ["Hyperventilation", "hyperventilation", "Faster, deeper breathing raises ventilation; hypocapnia and a delayed vascular BOLD decrease are expected physiologically."]
      }
    },
    paced: {
      span: 60,
      montage: { label: "Slow paced breathing", short: "Paced breathing", keys: ["ecg", "ppg", "bands"], hidden: ["flow", "volume"] },
      note: "Breathing is prescribed near 0.1 Hz; the independent Mayer-wave oscillator shares this frequency range, but closed-loop baroreflex phase locking is not simulated.",
      states: {
        rest: ["Quiet rest", "quiet_rest", "Compare spontaneous resting breathing and heart-rate variation."],
        paced: ["Slow paced (0.1 Hz)", "paced_01hz", "Six breaths per minute and stronger RSA bring respiratory and slow cardiovascular oscillations into the same frequency range."]
      }
    },
    sedation: {
      span: 30,
      montage: { label: "Sedation / Opioid depression", short: "Sedation", keys: ["capno", "imped", "ecg"], hidden: ["flow", "volume"] },
      note: "Stylised depressed respiratory drive, not a pharmacokinetic or clinical risk prediction model.",
      states: {
        rest: ["Quiet rest", "quiet_rest", "Compare typical resting respiratory cycles."],
        sedation: ["Depressed breathing", "sedation_opioid", "Slow shallow breaths leave a longer low-flow interval after exhalation and reduce ventilation."]
      }
    },
    speech: {
      span: 24,
      montage: { label: "Speech / Phrased exhalation", short: "Speech", keys: ["flow", "bands"], hidden: ["volume", "effort"] },
      note: "A mechanical approximation to speech breathing; phonation and vocal-tract articulation are not simulated.",
      states: {
        rest: ["Quiet rest", "quiet_rest", "Compare relatively balanced inspiration and expiration."],
        speech: ["Phrased exhalation", "speech_breathing", "Short inspirations replenish air for prolonged, braked expirations resembling spoken phrases."]
      }
    }
  };

  var api = {
    PRESETS: PRESETS, SHARED_DEFAULTS: SHARED_DEFAULTS,
    PRESET_GROUPS: PRESET_GROUPS, EXPLORE_STORIES: EXPLORE_STORIES
  };
  if (typeof module !== "undefined" && module.exports) module.exports = api;
  else root.PhrenicExtraDomains = api;
})(typeof window !== "undefined" ? window : globalThis);
