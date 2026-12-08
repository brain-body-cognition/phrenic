"""Zero-bloat simulation-based inference (SBI), SBC, hierarchical visits, and norming.

Pure NumPy + SciPy (scipy.spatial.cKDTree) with zero scikit-learn, PyTorch, or
neuroresp hard dependencies. Accepts any pluggable summary-feature dictionary
(e.g. extracted by neuroresp.clean_belt / summarize_respiration / analyse_airflow),
projects cleanly onto whatever subset of sensors is observed, and exports raw
(X, theta) arrays for optional neural posterior estimators.
"""

from __future__ import annotations

import importlib
import inspect
import math
from collections.abc import Iterable, Mapping

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.special import expit, logit
from scipy.stats import norm

from .priors import NormativePrior

_DEFAULT_TRANSFORMS: dict[str, tuple[str, float, float]] = {
    "rate_bpm": ("log", 0.0, 0.0),
    "rate_sd_bpm": ("log", 0.0, 0.0),
    "tti_sd_s": ("log", 0.0, 0.0),
    "vt_l": ("log", 0.0, 0.0),
    "vt_cv": ("log", 0.0, 0.0),
    "heart_rate_bpm": ("log", 0.0, 0.0),
    "rsa_amp_bpm": ("log", 0.0, 0.0),
    "ppg_pwa_scale": ("log", 0.0, 0.0),
    "resistance_cmh2o_s_l": ("log", 0.0, 0.0),
    "compliance_l_cmh2o": ("log", 0.0, 0.0),
    "chemo_gain": ("logit", 0.0, 0.15),
    "ar1_phi": ("logit", -0.2, 0.95),
    "ar1_phi_depth": ("logit", -0.2, 0.95),
    "drift_amp_frac": ("logit", 0.0, 0.40),
    "rc_fraction": ("logit", 0.05, 0.95),
    "oral_leak_frac": ("logit", 0.0, 1.0),
}


def _to_unconstrained(vals: np.ndarray, spec: tuple[str, float, float]) -> np.ndarray:
    kind, lo, hi = spec
    x = np.asarray(vals, dtype=float)
    if kind == "log":
        return np.log(np.maximum(x, 1e-6))
    if kind == "logit":
        u = np.clip((x - lo) / max(1e-9, hi - lo), 1e-4, 1.0 - 1e-4)
        return logit(u)
    return x


def _from_unconstrained(vals: np.ndarray, spec: tuple[str, float, float]) -> np.ndarray:
    kind, lo, hi = spec
    z = np.asarray(vals, dtype=float)
    if kind == "log":
        return np.exp(np.clip(z, -12.0, 6.0))
    if kind == "logit":
        return lo + (hi - lo) * expit(np.clip(z, -12.0, 12.0))
    return z


class SimulationPosterior:
    """Amortised local-linear ABC posterior with missing-sensor projection, SBC, and visit variance."""

    def __init__(
        self,
        *,
        n_neighbors: int = 90,
        ridge: float = 2e-3,
        transforms: Mapping[str, tuple[str, float, float]] | None = None,
    ) -> None:
        self.n_neighbors = int(n_neighbors)
        self.ridge = float(ridge)
        self.transforms = dict(_DEFAULT_TRANSFORMS)
        if transforms:
            self.transforms.update(transforms)
        self._x: dict[str, np.ndarray] = {}
        self._y: dict[str, np.ndarray] = {}
        self._y_raw: dict[str, np.ndarray] = {}
        self._feature_names: tuple[str, ...] = ()
        self._target_names: tuple[str, ...] = ()
        self._index_cache: dict[tuple[str, ...], tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, cKDTree]] = {}
        self.calibration_scale: dict[tuple[tuple[str, ...], str], float] = {}
        self.visit_sd: dict[str, float] = {}

    def fit(self, features: pd.DataFrame | Mapping[str, np.ndarray], targets: pd.DataFrame | Mapping[str, np.ndarray]) -> SimulationPosterior:
        """Store simulation bank (S(x), theta) with zero real-data contamination."""
        f_df = pd.DataFrame(features)
        t_df = pd.DataFrame(targets)
        if len(f_df) != len(t_df) or len(f_df) < 10:
            raise ValueError("features and targets must have matching length >= 10")
        self._feature_names = tuple(f_df.columns)
        self._x = {c: f_df[c].to_numpy(dtype=float) for c in self._feature_names}
        self._y = {}
        self._y_raw = {}
        kept_targets = []
        for c in t_df.columns:
            raw = pd.to_numeric(t_df[c], errors="coerce").to_numpy(dtype=float)
            if not np.isfinite(raw).any():
                continue
            kept_targets.append(c)
            self._y_raw[c] = raw
            self._y[c] = _to_unconstrained(raw, self.transforms.get(c, ("linear", 0.0, 0.0)))
        if not kept_targets:
            raise ValueError("targets must contain at least one numeric column with finite values")
        self._target_names = tuple(kept_targets)
        self._index_cache.clear()
        self.calibration_scale.clear()
        self.visit_sd.clear()
        return self

    def _get_tree(self, keys: tuple[str, ...]):
        if keys not in self._index_cache:
            mat = np.column_stack([self._x[k] for k in keys])
            valid = np.flatnonzero(np.isfinite(mat).all(axis=1))
            if len(valid) < 5:
                raise ValueError(f"Too few finite simulation rows for feature subset {keys}")
            mat = mat[valid]
            centre = np.median(mat, axis=0)
            iqr = np.quantile(mat, 0.75, axis=0) - np.quantile(mat, 0.25, axis=0)
            scale = np.where(iqr > 1e-6, iqr, np.maximum(np.std(mat, axis=0), 1e-5))
            z = (mat - centre) / scale
            self._index_cache[keys] = (valid, centre, scale, z, cKDTree(z))
        return self._index_cache[keys]

    def predict_one(
        self,
        obs: Mapping[str, float],
        target: str,
        *,
        feature_keys: Iterable[str] | None = None,
        alpha: float = 0.10,
        return_draws: bool = False,
    ) -> dict | tuple[dict, np.ndarray, np.ndarray]:
        """Infer posterior summary (mean, sd, lo, hi) for one target from available features."""
        if target not in self._y:
            raise KeyError(f"Unknown target {target!r}; expected one of {self._target_names}")
        cand = tuple(self._feature_names if feature_keys is None else feature_keys)
        keys = tuple(sorted(k for k in cand if k in self._x and np.isfinite(obs.get(k, np.nan))))
        y_all = self._y[target]
        spec = self.transforms.get(target, ("linear", 0.0, 0.0))

        if keys:
            valid, centre, scale, z_mat, tree = self._get_tree(keys)
            q = (np.array([float(obs[k]) for k in keys]) - centre) / scale
            k_use = min(self.n_neighbors, len(valid))
            dist, loc = tree.query(q, k=k_use)
            loc = np.atleast_1d(loc)
            dist = np.atleast_1d(dist)
            y_loc = y_all[valid[loc]]
            z_loc = z_mat[loc]
            # Clamp query to local neighbourhood box to prevent runaway linear extrapolation.
            q_clamped = np.clip(q, z_loc.min(axis=0), z_loc.max(axis=0))
            dx = z_loc - q_clamped
            bw = max(float(dist[-1]), 1e-6)
            w = np.exp(-1.5 * (dist / bw) ** 2)
            w /= w.sum()
            dx_c = dx - np.average(dx, axis=0, weights=w)
            lhs = dx_c.T @ (w[:, None] * dx_c) + self.ridge * np.eye(len(keys))
            beta = np.linalg.solve(lhs, dx_c.T @ (w * y_loc))
            adjusted = y_loc - dx @ beta
        else:
            # No finite features observed: fall back honestly to the unconditional prior bank.
            adjusted = y_all
            w = np.full(len(y_all), 1.0 / len(y_all))

        c_scale = self.calibration_scale.get((keys, target), 1.0)
        centre_z = float(np.sum(w * adjusted))
        adjusted = centre_z + c_scale * (adjusted - centre_z)
        draws = _from_unconstrained(adjusted, spec)
        order = np.argsort(draws)
        cdf = np.cumsum(w[order]) - 0.5 * w[order]
        lo, hi = np.interp([0.5 * alpha, 1.0 - 0.5 * alpha], cdf, draws[order])
        mean = float(np.sum(w * draws))
        sd = float(np.sqrt(max(0.0, float(np.sum(w * (draws - mean) ** 2)))))
        out = {"mean": mean, "sd": sd, "lo": float(lo), "hi": float(hi), "n_features": len(keys)}
        return (out, draws, w) if return_draws else out

    def predict(
        self,
        obs: Mapping[str, float],
        *,
        targets: Iterable[str] | None = None,
        feature_keys: Iterable[str] | None = None,
        alpha: float = 0.10,
    ) -> dict[str, dict[str, float]]:
        """Infer posterior summaries for all (or selected) targets from one recording."""
        t_list = self._target_names if targets is None else tuple(targets)
        return {t: self.predict_one(obs, t, feature_keys=feature_keys, alpha=alpha) for t in t_list}

    def sbc_check(
        self,
        val_features: pd.DataFrame,
        val_targets: pd.DataFrame,
        *,
        feature_keys: Iterable[str] | None = None,
        alpha: float = 0.10,
        calibrate: bool = False,
    ) -> pd.DataFrame:
        """Run Simulation-Based Calibration (coverage, r, MAE, mean rank) on held-out runs."""
        keys = tuple(sorted(self._feature_names if feature_keys is None else feature_keys))
        rows = []
        for target in self._target_names:
            if target not in val_targets.columns:
                continue
            truths = val_targets[target].to_numpy(dtype=float)
            means, los, his, ranks, used_keys = [], [], [], [], []
            for i in range(len(val_features)):
                obs = {k: float(val_features[k].iloc[i]) for k in keys if k in val_features.columns}
                obs_keys = tuple(sorted(k for k in keys if k in self._x and np.isfinite(obs.get(k, np.nan))))
                res, draws, w = self.predict_one(obs, target, feature_keys=keys, alpha=alpha, return_draws=True)
                means.append(res["mean"])
                los.append(res["lo"])
                his.append(res["hi"])
                ranks.append(float(np.sum(w[draws <= truths[i]])))
                used_keys.append(obs_keys)
            means_a, los_a, his_a = np.asarray(means), np.asarray(los), np.asarray(his)
            cov = float(np.mean((truths >= los_a) & (truths <= his_a)))
            r_val = float(np.corrcoef(truths, means_a)[0, 1]) if np.std(means_a) > 1e-9 else float("nan")
            mae = float(np.mean(np.abs(means_a - truths)))
            width = float(np.mean(his_a - los_a))
            if calibrate:
                # Calibrate per actually-observed finite sensor subset so missing-sensor banks stay separate.
                z_nom = float(norm.ppf(1.0 - 0.5 * alpha))
                for g_keys in set(used_keys):
                    idx_g = np.array([j for j, uk in enumerate(used_keys) if uk == g_keys], dtype=int)
                    if len(idx_g) < 5:
                        continue
                    cov_g = float(np.mean((truths[idx_g] >= los_a[idx_g]) & (truths[idx_g] <= his_a[idx_g])))
                    if 0.05 < cov_g < 0.99:
                        z_obs = float(norm.ppf(0.5 + 0.5 * np.clip(cov_g, 0.05, 0.99)))
                        prev = self.calibration_scale.get((g_keys, target), 1.0)
                        self.calibration_scale[(g_keys, target)] = float(
                            np.clip(prev * z_nom / max(0.25, z_obs), 0.6, 2.2)
                        )
            rows.append({
                "target": target, "n": len(truths), "pearson_r": r_val,
                "mae": mae, "coverage": cov, "mean_width": width,
                "mean_rank": float(np.mean(ranks)),
            })
        return pd.DataFrame(rows)

    def fit_visit_variance(self, visit1_means: Mapping[str, np.ndarray], visit2_obs: Mapping[str, np.ndarray],
                           visit1_sds: Mapping[str, np.ndarray]) -> dict[str, float]:
        """Estimate day-to-day biological state SD beyond within-scan SBI uncertainty."""
        for target in visit1_means:
            if target not in visit2_obs:
                continue
            diff = np.asarray(visit2_obs[target], float) - np.asarray(visit1_means[target], float)
            s1 = np.asarray(visit1_sds[target], float)
            ok = np.isfinite(diff) & np.isfinite(s1)
            if ok.sum() < 5:
                continue
            # Excess variance beyond within-scan posterior variance represents day-to-day state wobble.
            excess_var = max(0.0, float(np.var(diff[ok], ddof=1) - 2.0 * np.mean(s1[ok] ** 2)))
            self.visit_sd[target] = math.sqrt(excess_var)
        return dict(self.visit_sd)

    def predict_next_visit(
        self,
        obs: Mapping[str, float],
        target: str,
        *,
        feature_keys: Iterable[str] | None = None,
        alpha: float = 0.10,
    ) -> dict[str, float]:
        """Predict a future visit combining within-scan SBI uncertainty and day-to-day state SD."""
        scan = self.predict_one(obs, target, feature_keys=feature_keys, alpha=alpha)
        v_sd = self.visit_sd.get(target, 0.0)
        tot_sd = math.hypot(scan["sd"], v_sd)
        z = float(norm.ppf(1.0 - 0.5 * alpha))
        lo = scan["mean"] - z * tot_sd
        hi = scan["mean"] + z * tot_sd
        kind, bound_lo, bound_hi = self.transforms.get(target, ("linear", 0.0, 0.0))
        if kind == "log":
            lo = max(0.0, lo)
        elif kind == "logit":
            lo = max(bound_lo, lo)
            hi = min(bound_hi, hi)
        return {
            "mean": scan["mean"], "scan_sd": scan["sd"], "visit_sd": v_sd,
            "total_sd": tot_sd, "lo": lo, "hi": hi,
        }

    def deviation_profile(
        self,
        obs: Mapping[str, float],
        prior: NormativePrior,
        *,
        feature_keys: Iterable[str] | None = None,
    ) -> dict[str, dict[str, float]]:
        """Compare age-blind inferred parameters against an age/sex/BMI NormativePrior."""
        ref = prior.reference_mean_sd()
        profile: dict[str, dict[str, float]] = {}
        for target, (mu, sd, link) in ref.items():
            if target not in self._y:
                continue
            post = self.predict_one(obs, target, feature_keys=feature_keys)
            val = post["mean"]
            val_t = math.log(max(val, 1e-6)) if link == "log" else val
            z = (val_t - mu) / max(1e-6, sd)
            profile[target] = {
                "inferred_mean": val,
                "inferred_sd": post["sd"],
                "z_score": float(z),
                "centile": float(100.0 * norm.cdf(z)),
            }
        return profile

    def to_training_arrays(
        self,
        feature_keys: Iterable[str] | None = None,
        target_keys: Iterable[str] | None = None,
    ) -> tuple[np.ndarray, np.ndarray, tuple[str, ...], tuple[str, ...]]:
        """Export aligned (X, Theta) NumPy arrays for optional neural SBI backends (e.g. PyTorch/sbi)."""
        f_keys = tuple(self._feature_names if feature_keys is None else feature_keys)
        t_keys = tuple(self._target_names if target_keys is None else target_keys)
        X = np.column_stack([self._x[k] for k in f_keys])
        T = np.column_stack([self._y_raw[k] for k in t_keys])
        ok = np.isfinite(X).all(axis=1) & np.isfinite(T).all(axis=1)
        return X[ok], T[ok], f_keys, t_keys

    def to_arviz(
        self,
        obs: Mapping[str, float],
        *,
        targets: Iterable[str] | None = None,
        feature_keys: Iterable[str] | None = None,
        n_draws: int = 1000,
        include_prior: bool = True,
        seed: int = 0,
    ):
        """Export resampled i.i.d. posterior draws for one recording to an ArviZ InferenceData.

        Requires the optional ``arviz`` package. Draws are independent simulation-based
        inference (SBI) samples on one chain, not MCMC chains; use ArviZ for posterior
        summaries, HDIs, pair/corner plots, rank plots, and posterior predictive checks
        rather than MCMC convergence diagnostics (R-hat / ESS).
        """
        if n_draws < 1:
            raise ValueError("n_draws must be positive")
        t_list = self._target_names if targets is None else tuple(targets)
        rng = np.random.default_rng(seed)
        post_draws: dict[str, np.ndarray] = {}
        prior_draws: dict[str, np.ndarray] = {}
        for target in t_list:
            _, draws, weights = self.predict_one(
                obs, target, feature_keys=feature_keys, return_draws=True
            )
            post_draws[target] = rng.choice(draws, size=n_draws, replace=True, p=weights)
            if include_prior:
                raw_prior = self._y_raw[target]
                raw_prior = raw_prior[np.isfinite(raw_prior)]
                prior_draws[target] = rng.choice(raw_prior, size=n_draws, replace=True)
        cand = tuple(self._feature_names if feature_keys is None else feature_keys)
        observed = {
            k: np.asarray(float(obs[k]))
            for k in cand
            if k in self._x and np.isfinite(obs.get(k, np.nan))
        }
        return to_arviz(
            post_draws,
            prior_draws=prior_draws if include_prior else None,
            observed_data=observed or None,
        )


def _as_chain_draw(arr: np.ndarray) -> np.ndarray:
    """Promote 1D (draw,) arrays to ArviZ (1, draw) single-chain shape."""
    a = np.asarray(arr, dtype=float)
    if a.ndim == 0:
        return a.reshape(1, 1)
    return a[None, :] if a.ndim == 1 else a


def to_arviz(
    posterior_draws: Mapping[str, np.ndarray],
    *,
    prior_draws: Mapping[str, np.ndarray] | None = None,
    observed_data: Mapping[str, np.ndarray | float] | None = None,
    posterior_predictive: Mapping[str, np.ndarray] | None = None,
    coords: Mapping[str, Iterable] | None = None,
    dims: Mapping[str, Iterable[str]] | None = None,
):
    """Convert phrenic SBI posterior draws into an optional ArviZ ``InferenceData`` object.

    1D arrays ``(draw,)`` are promoted to ``(1, draw)`` (one chain of i.i.d. SBI draws);
    arrays of shape ``(chain, draw, ...)`` are passed through directly. Use ArviZ for
    HDI summaries, pair plots, rank/ECDF calibration, and posterior predictive checks
    rather than MCMC R-hat/ESS diagnostics.
    """
    try:
        az = importlib.import_module("arviz")
    except ImportError as exc:
        raise ImportError("Install arviz (`pip install arviz`) to export ArviZ InferenceData.") from exc
    if not posterior_draws:
        raise ValueError("posterior_draws must contain at least one parameter")
    groups: dict[str, object] = {
        "posterior": {k: _as_chain_draw(v) for k, v in posterior_draws.items()},
    }
    if prior_draws:
        groups["prior"] = {k: _as_chain_draw(v) for k, v in prior_draws.items()}
    if observed_data:
        groups["observed_data"] = {k: np.asarray(v) for k, v in observed_data.items()}
    if posterior_predictive:
        groups["posterior_predictive"] = {k: _as_chain_draw(v) for k, v in posterior_predictive.items()}
    meta_kwargs: dict[str, object] = {}
    if coords is not None:
        meta_kwargs["coords"] = coords
    if dims is not None:
        meta_kwargs["dims"] = dims
    params = inspect.signature(az.from_dict).parameters
    if "data" in params:
        idata = az.from_dict(groups, **meta_kwargs)
    else:
        idata = az.from_dict(**groups, **meta_kwargs)
    if hasattr(idata, "posterior") and hasattr(idata.posterior, "attrs"):
        idata.posterior.attrs.setdefault("inference_library", "phrenic")
        idata.posterior.attrs.setdefault("sampling_type", "iid_sbi_draws")
    return idata
