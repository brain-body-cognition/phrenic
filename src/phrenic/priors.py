"""Blind priors, normative lifespan priors, and named clinical deviant profiles.

Priors live strictly outside the forward physics so inference can switch cleanly
between age-blind validation (BlindPrior) and demographic norming (NormativePrior),
and clinical regimes enter as transparent Physiology parameter deltas.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

from .types import Physiology

# Smooth five-cohort empirical lifespan resting priors (ages 6-85, scaled around age 40 / 50 y).
_AGE_OFFSET = 40.0
_AGE_DIV = 50.0
_RATE_BETA = (16.844, -2.655, 2.424, -2.642, 0.575)
_RATE_SD = 3.03
_TTI_LOG_BETA = (-0.246, 0.969, 1.178, -2.273, -0.248)
_TTI_LOG_SD = 0.58
_AR1_BETA = (0.159, -0.202, -0.281, 0.501, 0.034)
_AR1_SD = 0.185
_HR_BETA = (63.85, 0.152, 13.11, -22.97, 3.095)
_HR_SD = 10.1
_RSA_LOG_BETA = (0.1510, -0.8302, 0.4599, -0.7955, 0.2163)
_RSA_LOG_SD = 0.55
_PWA_LOG_BETA = (1.0437, 0.4075, 0.6691, -1.9728, 0.0613)
_PWA_LOG_SD = 0.49

# Clinical deviant profiles represented strictly as Physiology parameter deltas.
CLINICAL_DEVIANTS: dict[str, dict[str, float]] = {
    "copd": {
        "rate_bpm": 19.0, "rate_sd_bpm": 0.65, "resistance_cmh2o_s_l": 9.5,
        "rohrer_k2": 2.5, "compliance_l_cmh2o": 0.15, "exp_resistance_ratio": 1.55,
        "volume_resistance_slope": 2.0, "ventilation_heterogeneity": 0.60,
        "braking_tau_s": 0.18, "rc_fraction": 0.56, "rc_ab_lag_s": -0.26,
    },
    "ild": {
        "rate_bpm": 22.0, "rate_sd_bpm": 0.70, "vt_l": 0.34,
        "resistance_cmh2o_s_l": 3.5, "compliance_l_cmh2o": 0.042,
        "braking_tau_s": 0.20, "rc_fraction": 0.54, "rc_ab_lag_s": -0.08,
    },
    "sleep_apnoea": {
        "rate_bpm": 14.0, "resistance_cmh2o_s_l": 6.2, "exp_resistance_ratio": 1.25,
        "obstructive_period_s": 40.0, "obstructive_duration_s": 14.0,
        "drift_amp_frac": 0.12,
    },
    "rbd_autonomic": {
        "rsa_amp_bpm": 0.55, "mayer_amp_bpm": 2.2, "ppg_pwa_scale": 0.75,
    },
    "dysfunctional_breathing": {
        "rate_bpm": 18.5, "rate_sd_bpm": 2.6, "vt_cv": 0.22,
        "rc_fraction": 0.68, "rc_ab_lag_s": -0.25, "oral_leak_frac": 0.45,
        "etco2_mmhg": 33.5, "drift_amp_frac": 0.12,
    },
}


def _parse_female(sex: str | None) -> float | None:
    if sex is None:
        return None
    token = str(sex).strip().lower()
    if token in ("f", "female"):
        return 1.0
    if token in ("m", "male"):
        return 0.0
    raise ValueError(f"sex must be 'female', 'male', 'F', 'M', or None; got {sex!r}")


def _eval_cubic(beta: tuple[float, float, float, float, float], age: float, fem: float) -> float:
    a = (age - _AGE_OFFSET) / _AGE_DIV
    return beta[0] + beta[1] * a + beta[2] * (a ** 2) + beta[3] * (a ** 3) + beta[4] * fem


def demographic_prior_params(
    age: float | None = None,
    sex: str | None = None,
    height_cm: float | None = None,
    bmi: float | None = None,
) -> dict[str, float]:
    """Resolve age-, sex-, height-, and BMI-indexed prior locations and spreads."""
    fem = _parse_female(sex)
    if age is not None and (not np.isfinite(age) or not 6.0 <= float(age) <= 100.0):
        raise ValueError("age must be finite and between 6 and 100 years")
    if height_cm is not None and (not np.isfinite(height_cm) or not 90.0 <= float(height_cm) <= 230.0):
        raise ValueError("height_cm must be finite and between 90 and 230 cm")
    if bmi is not None and (not np.isfinite(bmi) or not 12.0 <= float(bmi) <= 65.0):
        raise ValueError("bmi must be finite and between 12 and 65 kg/m^2")

    fem_val = 0.5 if fem is None else fem
    if height_cm is not None:
        base_kg = 45.5 if fem == 1.0 else (50.0 if fem == 0.0 else 47.8)
        pbw_kg = max(18.0, base_kg + 0.91 * (float(height_cm) - 152.4))
        vt_mu = float(np.clip(0.0068 * pbw_kg, 0.18, 0.85))
        vt_log_sd = 0.18
        dead_mu = float(np.clip(0.0022 * pbw_kg, 0.06, 0.22))
        dead_sd = 0.018
    elif age is not None and float(age) < 18.0:
        # Paediatric stature/PBW scaling when height is omitted (matches SL-1280 growth curve).
        age_c = float(np.clip(float(age), 6.0, 18.0))
        pbw_kg = max(20.0, 20.0 + 2.8 * (age_c - 6.0)) if age_c < 16.0 else (
            (45.5 if fem == 1.0 else (50.0 if fem == 0.0 else 47.8))
            + 0.91 * max(0.0, (110.0 + 3.6 * (age_c - 6.0)) - 152.4)
        )
        vt_mu = float(np.clip(0.0068 * pbw_kg, 0.18, 0.85))
        vt_log_sd = 0.22 if fem is not None else 0.25
        dead_mu = float(np.clip(0.0022 * pbw_kg, 0.06, 0.22))
        dead_sd = 0.022
    else:
        vt_mu = 0.43 if fem == 1.0 else (0.53 if fem == 0.0 else 0.48)
        vt_log_sd = 0.22 if fem is not None else 0.28
        dead_mu = 0.135 if fem == 1.0 else (0.165 if fem == 0.0 else 0.15)
        dead_sd = 0.022 if fem is not None else 0.025
    if bmi is not None:
        vt_mu *= float(np.clip(1.0 + 0.008 * (float(bmi) - 24.0), 0.88, 1.20))

    if age is not None:
        age_c = float(np.clip(float(age), 6.0, 88.0))
        rate_mu = float(np.clip(_eval_cubic(_RATE_BETA, age_c, fem_val), 8.0, 28.0))
        tti_log_mu = float(_eval_cubic(_TTI_LOG_BETA, age_c, fem_val))
        ar1_mu = float(np.clip(_eval_cubic(_AR1_BETA, age_c, fem_val), 0.02, 0.65))
        hr_mu = float(np.clip(_eval_cubic(_HR_BETA, age_c, fem_val), 48.0, 105.0))
        rsa_log_mu = float(_eval_cubic(_RSA_LOG_BETA, age_c, fem_val))
        pwa_log_mu = float(_eval_cubic(_PWA_LOG_BETA, age_c, fem_val))
        if bmi is not None:
            bmi_step = (float(bmi) - 25.0) / 5.0
            rate_mu = float(np.clip(rate_mu + 0.65 * bmi_step, 8.0, 28.0))
            hr_mu = float(np.clip(hr_mu + 1.17 * bmi_step, 48.0, 105.0))
        rsa_log_sd, pwa_log_sd = _RSA_LOG_SD, _PWA_LOG_SD
        stiff_mu = float(1.0 + 0.65 * np.clip((age_c - 30.0) / 55.0, 0.0, 1.0))
    else:
        rate_mu, tti_log_mu, ar1_mu, hr_mu = 16.5, math.log(0.75), 0.20, 66.0
        rsa_log_mu, rsa_log_sd = math.log(2.0), 0.65
        pwa_log_mu, pwa_log_sd = math.log(3.5), 0.55
        stiff_mu = 1.0

    return {
        "rate_mu": rate_mu, "rate_sd": _RATE_SD,
        "tti_log_mu": tti_log_mu, "tti_log_sd": _TTI_LOG_SD,
        "ar1_mu": ar1_mu, "ar1_sd": _AR1_SD,
        "hr_mu": hr_mu, "hr_sd": _HR_SD,
        "vt_mu": vt_mu, "vt_log_sd": vt_log_sd,
        "dead_mu": dead_mu, "dead_sd": dead_sd,
        "rsa_log_mu": rsa_log_mu, "rsa_log_sd": rsa_log_sd,
        "pwa_log_mu": pwa_log_mu, "pwa_log_sd": pwa_log_sd,
        "stiff_mu": stiff_mu,
        "etco2_mu": 37.2 if fem == 1.0 else (38.8 if fem == 0.0 else 38.0),
        "etco2_sd": 2.8 if fem is not None else 3.2,
    }


def clinical_deviant(name: str, *, base: str | Physiology = "quiet_rest", **overrides: float | None) -> Physiology:
    """Build a named clinical deviant Physiology profile on top of a baseline."""
    if name not in CLINICAL_DEVIANTS:
        names = ", ".join(CLINICAL_DEVIANTS)
        raise ValueError(f"Unknown clinical deviant {name!r}; expected one of: {names}")
    p0 = Physiology.from_preset(base) if isinstance(base, str) else base
    merged = {**CLINICAL_DEVIANTS[name], **overrides}
    return p0.with_updates(**merged)


@dataclass(frozen=True)
class BlindPrior:
    """Age-free, wide physiological prior for leak-free SBI training and validation."""

    base_preset: str = "quiet_rest"
    include_closed_loop: bool = False

    def sample(self, rng: np.random.Generator) -> Physiology:
        rate = float(rng.uniform(8.0, 24.0))
        tti_sd = float(np.exp(rng.uniform(math.log(0.20), math.log(2.2))))
        rate_sd = float(np.clip((rate ** 2 / 60.0) * tti_sd, 0.25, 0.42 * rate))
        ar1 = float(rng.uniform(0.0, 0.65))
        ar1_depth = float(rng.uniform(0.10, 0.80))
        drift = float(rng.uniform(0.01, 0.16))
        vt = float(np.exp(rng.uniform(math.log(0.28), math.log(0.85))))
        vt_cv = float(rng.uniform(0.04, 0.22))
        hr = float(rng.uniform(50.0, 95.0))
        rsa = float(np.exp(rng.uniform(math.log(0.30), math.log(9.0))))
        pwa_scale = float(np.exp(rng.uniform(math.log(0.35), math.log(2.2))))
        stiff = float(rng.uniform(0.75, 1.85))
        chemo = float(rng.uniform(0.015, 0.065)) if self.include_closed_loop else 0.0
        delay = float(rng.uniform(2.0, 12.0)) if self.include_closed_loop else 4.0
        return Physiology.from_preset(
            self.base_preset,
            rate_bpm=rate, rate_sd_bpm=rate_sd, vt_l=vt, vt_cv=vt_cv,
            ar1_phi=ar1, ar1_phi_depth=ar1_depth, drift_amp_frac=drift,
            heart_rate_bpm=hr, rsa_amp_bpm=min(rsa, 0.35 * hr),
            ppg_pwa_scale=pwa_scale, arterial_stiffness=stiff,
            chemo_gain=chemo, chemo_delay_s=delay,
        )

    def sample_batch(self, n: int, *, seed: int = 0) -> list[Physiology]:
        rng = np.random.default_rng(seed)
        return [self.sample(rng) for _ in range(n)]


@dataclass(frozen=True)
class NormativePrior:
    """Age-, sex-, height-, and BMI-conditioned healthy reference prior."""

    age: float | None = None
    sex: str | None = None
    height_cm: float | None = None
    bmi: float | None = None
    base_preset: str = "quiet_rest"
    include_closed_loop: bool = False

    def params(self) -> dict[str, float]:
        return demographic_prior_params(self.age, self.sex, self.height_cm, self.bmi)

    def reference_mean_sd(self) -> dict[str, tuple[float, float, str]]:
        """Return (location, scale, link) for computing normative z-scores."""
        p = self.params()
        return {
            "rate_bpm": (p["rate_mu"], p["rate_sd"], "linear"),
            "tti_sd_s": (p["tti_log_mu"], p["tti_log_sd"], "log"),
            "ar1_phi": (p["ar1_mu"], p["ar1_sd"], "linear"),
            "heart_rate_bpm": (p["hr_mu"], p["hr_sd"], "linear"),
            "rsa_amp_bpm": (p["rsa_log_mu"], p["rsa_log_sd"], "log"),
            "ppg_pwa_scale": (p["pwa_log_mu"] - math.log(11.5), p["pwa_log_sd"], "log"),
            "vt_l": (math.log(p["vt_mu"]), p["vt_log_sd"], "log"),
        }

    def sample(self, rng: np.random.Generator) -> Physiology:
        p = self.params()
        rate = float(np.clip(rng.normal(p["rate_mu"], p["rate_sd"]), 7.0, 30.0))
        tti_sd = float(np.clip(math.exp(rng.normal(p["tti_log_mu"], p["tti_log_sd"])), 0.15, 3.0))
        rate_sd = float(np.clip((rate ** 2 / 60.0) * tti_sd, 0.25, 0.42 * rate))
        ar1 = float(np.clip(rng.normal(p["ar1_mu"], p["ar1_sd"]), 0.0, 0.75))
        ar1_depth = float(np.clip(rng.normal(0.50, 0.14), 0.05, 0.85))
        vt = float(np.clip(math.exp(rng.normal(math.log(p["vt_mu"]), p["vt_log_sd"])), 0.18, 1.05))
        hr = float(np.clip(rng.normal(p["hr_mu"], p["hr_sd"]), 44.0, 110.0))
        rsa = float(np.clip(math.exp(rng.normal(p["rsa_log_mu"], p["rsa_log_sd"])), 0.20, 12.0))
        pwa = float(np.clip(math.exp(rng.normal(p["pwa_log_mu"], p["pwa_log_sd"])), 0.5, 14.0))
        # Empirically calibrated: ppg_pwa_scale=1.0 yields ~11.5 %/SD on finger PPG at unit stiffness.
        pwa_scale = float(np.clip(pwa / 11.5, 0.06, 2.0))
        etco2 = float(np.clip(rng.normal(p["etco2_mu"], p["etco2_sd"]), 30.0, 48.0))
        chemo = float(np.clip(rng.normal(0.036, 0.012), 0.01, 0.07)) if self.include_closed_loop else 0.0
        return Physiology.from_preset(
            self.base_preset,
            rate_bpm=rate, rate_sd_bpm=rate_sd, vt_l=vt, ar1_phi=ar1, ar1_phi_depth=ar1_depth,
            dead_space_l=p["dead_mu"], etco2_mmhg=etco2,
            heart_rate_bpm=hr, rsa_amp_bpm=min(rsa, 0.35 * hr),
            ppg_pwa_scale=pwa_scale, arterial_stiffness=p["stiff_mu"],
            chemo_gain=chemo,
        )

    def sample_batch(self, n: int, *, seed: int = 0) -> list[Physiology]:
        rng = np.random.default_rng(seed)
        return [self.sample(rng) for _ in range(n)]
