"""Two-pool alveolar/blood CO2 kinetics and arterial-CO2 cortical BOLD coupling.

Zero neuroimaging imports: maps any airway flow trace (L/s) through a fast
alveolar gas compartment buffered by a larger venous/tissue CO2 store into
continuous arterial PaCO2 (mmHg) and a delayed cortical BOLD response (%).
"""

from __future__ import annotations

import math

import numpy as np
from scipy.signal import lfilter

_PB_DRY_MMHG = 713.0  # Dry barometric pressure at BTPS (760 - 47 mmHg).
_BETA_CO2_L_PER_L_MMHG = 0.0055  # Linearised blood CO2 dissociation slope near 40 mmHg.


def _inspired_co2_series(time_s: np.ndarray, blocks: tuple[tuple[float, float, float], ...]) -> np.ndarray | None:
    if not blocks:
        return None
    arr = np.zeros(len(time_s), dtype=float)
    for start_s, dur_s, rise_mmhg in blocks:
        if dur_s <= 0 or rise_mmhg < 0:
            raise ValueError("inspired_co2_blocks_s entries must have positive duration and nonnegative rise")
        mask = (time_s >= start_s) & (time_s < start_s + dur_s)
        arr[mask] += float(rise_mmhg)
    return arr


def _fresh_alveolar_flow(flow: np.ndarray, fs: float, dead_space_l: float) -> np.ndarray:
    """Inspiratory airflow (L/s) entering alveoli after clearing anatomical dead space."""
    return _fresh_flow_chunk(flow, fs, dead_space_l, 0.0)[0]


def _fresh_flow_chunk(flow, fs, dead_space_l, v_inh):
    """Carry inspired volume across chunks, resetting at expiration or closure."""
    dt = 1.0 / fs
    n = len(flow)
    q_fresh = np.zeros(n, dtype=float)
    for i in range(n):
        qi = float(flow[i])
        if qi > 0.0:
            v_next = v_inh + qi * dt
            if v_next > dead_space_l:
                fresh_dv = v_next - max(v_inh, dead_space_l)
                q_fresh[i] = fresh_dv / dt
            v_inh = v_next
        else:
            v_inh = 0.0
    return q_fresh, v_inh


class _CO2Balance:
    """Two mixed CO2 stores and arterial transit state, advanced on the airway clock."""

    def __init__(self, fs, v_alv_l, v_store_l, cardiac_output_l_min, vco2_l_s, initial):
        self.dt = 1.0 / fs
        self.inv_va = _PB_DRY_MMHG / v_alv_l
        self.inv_vs = 1.0 / (v_store_l * _BETA_CO2_L_PER_L_MMHG)
        self.g_blood = cardiac_output_l_min / 60 * _BETA_CO2_L_PER_L_MMHG
        self.vco2_l_s = vco2_l_s
        self.pa = self.arterial = initial
        self.pv = initial + vco2_l_s / self.g_blood

    def advance(self, fresh, inspired):
        """Return end-of-sample alveolar, venous and arterial partial pressures."""
        dt = self.dt
        n = len(fresh)
        pa, pv = self.pa, self.pv
        g_blood, vco2_l_s = self.g_blood, self.vco2_l_s
        inv_va, inv_vs = self.inv_va, self.inv_vs
        pa_arr, pv_arr = np.empty(n), np.empty(n)
        qf_list = fresh.tolist()
        pinsp_list = None if inspired is None else inspired.tolist()
        # Limit each Euler step to 20 ms on slower acquisition clocks.
        sub = max(1, math.ceil(dt / 0.02))
        h = dt / sub
        for i in range(n):
            qf = qf_list[i]
            p_in = 0.0 if pinsp_list is None else pinsp_list[i]
            for _ in range(sub):
                flux = g_blood * (pv - pa)
                dpa = inv_va * (flux - qf * ((pa - p_in) / _PB_DRY_MMHG))
                dpv = inv_vs * (vco2_l_s - flux)
                pa = max(10.0, pa + h * dpa)
                pv = max(15.0, pv + h * dpv)
            pa_arr[i], pv_arr[i] = pa, pv
        decay = math.exp(-dt / 1.5)
        arterial, _ = lfilter([1 - decay], [1, -decay], pa_arr, zi=[decay * self.arterial])
        self.pa, self.pv, self.arterial = pa, pv, arterial[-1]
        return pa_arr, pv_arr, arterial


def simulate_two_pool_co2(
    flow_l_s: np.ndarray,
    fs: float,
    *,
    v_alv_l: float = 2.8,
    v_store_l: float = 18.0,
    cardiac_output_l_min: float = 5.0,
    vco2_l_min: float | None = None,
    dead_space_l: float = 0.15,
    paco2_init_mmhg: float = 40.0,
    inspired_co2_mmhg: np.ndarray | None = None,
    cvr_pct_per_mmhg: float = 0.45,
    bold_lag_s: float = 5.0,
    bold_tau_s: float = 3.5,
    bold_time_s: np.ndarray | None = None,
) -> dict[str, np.ndarray]:
    """Integrate two-pool alveolar and tissue CO2 balance plus delayed cortical BOLD.

    When vco2_l_min is None, resting metabolic CO2 production is anchored to the
    recording's mean alveolar ventilation so PaCO2 starts in steady state around
    paco2_init_mmhg without artificial startup drift.
    """
    flow = np.asarray(flow_l_s, dtype=float)
    if flow.ndim != 1 or len(flow) < 4 or not np.isfinite(flow).all():
        raise ValueError("flow_l_s must be a finite 1D array with at least 4 samples")
    fs = float(fs)
    if not np.isfinite(fs) or fs <= 0.0:
        raise ValueError("fs must be finite and positive")
    if any(not np.isfinite(v) or v <= 0.0 for v in (v_alv_l, v_store_l, cardiac_output_l_min, dead_space_l, paco2_init_mmhg)):
        raise ValueError("Lung volumes, cardiac output, dead space and initial PaCO2 must be finite and positive")
    if vco2_l_min is not None and (not np.isfinite(vco2_l_min) or vco2_l_min <= 0.0):
        raise ValueError("vco2_l_min must be finite and positive when provided")
    if not np.isfinite(cvr_pct_per_mmhg) or not np.isfinite(bold_lag_s) or bold_lag_s < 0.0 or not np.isfinite(bold_tau_s) or bold_tau_s <= 0.0:
        raise ValueError("Expected finite CVR, nonnegative bold_lag_s, and positive bold_tau_s")

    n = len(flow)
    dt = 1.0 / fs
    time_s = np.arange(n, dtype=float) / fs
    q_fresh = _fresh_alveolar_flow(flow, fs, float(dead_space_l))

    if vco2_l_min is None:
        va_mean = max(1e-4, float(np.mean(q_fresh)))
        vco2_l_s = va_mean * (float(paco2_init_mmhg) / _PB_DRY_MMHG)
    else:
        vco2_l_s = float(vco2_l_min) / 60.0

    inspired = None
    if inspired_co2_mmhg is not None:
        inspired = np.asarray(inspired_co2_mmhg, dtype=float)
        if inspired.shape != flow.shape or not np.isfinite(inspired).all():
            raise ValueError("inspired_co2_mmhg must be a finite 1D array matching flow_l_s")
    balance = _CO2Balance(fs, v_alv_l, v_store_l, cardiac_output_l_min, vco2_l_s, paco2_init_mmhg)
    pv_init = balance.pv
    pa, pv, arterial = balance.advance(q_fresh[:-1], None if inspired is None else inspired[:-1])
    pa_arr = np.r_[paco2_init_mmhg, pa]
    pv_arr = np.r_[pv_init, pv]
    paco2 = np.r_[paco2_init_mmhg, arterial]

    # Delayed vascular BOLD response driven directly by arterial PaCO2 deviations.
    delta_co2 = paco2 - float(np.median(paco2))
    shift = max(0, round(float(bold_lag_s) * fs))
    delayed = np.zeros_like(delta_co2)
    if shift < n:
        delayed[shift:] = delta_co2[:n - shift]
    a_b = math.exp(-dt / float(bold_tau_s))
    # Second-order cascade produces a smooth, physiologically rounded hemodynamic rise/fall.
    bold_native = float(cvr_pct_per_mmhg) * lfilter(
        [1.0 - a_b], [1.0, -a_b], lfilter([1.0 - a_b], [1.0, -a_b], delayed),
    )
    if bold_time_s is not None:
        bt = np.asarray(bold_time_s, dtype=float)
        bold_out = np.interp(bt, time_s, bold_native)
    else:
        bt = time_s
        bold_out = bold_native

    return {
        "time_s": time_s,
        "bold_time_s": bt,
        "p_alv_co2_mmhg": pa_arr,
        "p_ven_co2_mmhg": pv_arr,
        "paco2_mmhg": paco2,
        "bold_co2_pct": bold_out,
        "vco2_l_min": float(vco2_l_s * 60.0),
    }
