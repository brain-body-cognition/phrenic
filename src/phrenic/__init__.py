"""Mechanistic lung, chest-wall, and multi-sensor modelling of human breathing."""

__version__ = "0.5.0"

from .api import simulate_respiration, simulate_sensors_from_flow
from .drive import simulate_mechanics_core
from .gas import simulate_two_pool_co2
from .inverse import SimulationPosterior
from .mechanics import solve_lung_mechanics
from .pipeline import simulate, simulate_batch
from .plot import save_simulation_figure
from .presets import (
    MECHANICS_PRESETS,
    PRESET_SHARED_DEFAULTS,
    resolve_mechanics_params,
)
from .priors import (
    CLINICAL_DEVIANTS,
    BlindPrior,
    NormativePrior,
    clinical_deviant,
    demographic_prior_params,
)
from .registry import SENSOR_REGISTRY, register_sensor, render_sensors
from .replay import replay_sensor_array
from .cardiopulm import bp_from_state, imu_from_state, spo2_from_state
from .neuro_autonomic import eda_from_state, eeg_from_state, resp_emg_from_state
from .fnirs import fnirs_from_state
from .pupil import pupil_from_state
from .sensors import (
    apply_dc_rip_realism,
    bold_rrf_from_volume,
    capnogram_from_flow,
    meg_head_coils_from_volume,
    motion_artifact_wave,
    thermistor_from_flow,
    thoracic_impedance_from_chest,
)
from .types import Hardware, PhysiologicalState, Physiology, Protocol

__all__ = [
    "CLINICAL_DEVIANTS",
    "MECHANICS_PRESETS",
    "PRESET_SHARED_DEFAULTS",
    "SENSOR_REGISTRY",
    "BlindPrior",
    "Hardware",
    "NormativePrior",
    "PhysiologicalState",
    "Physiology",
    "Protocol",
    "SimulationPosterior",
    "__version__",
    "apply_dc_rip_realism",
    "bold_rrf_from_volume",
    "capnogram_from_flow",
    "clinical_deviant",
    "demographic_prior_params",
    "bp_from_state",
    "spo2_from_state",
    "imu_from_state",
    "eda_from_state",
    "resp_emg_from_state",
    "eeg_from_state",
    "fnirs_from_state",
    "meg_head_coils_from_volume",
    "motion_artifact_wave",
    "pupil_from_state",
    "register_sensor",
    "render_sensors",
    "replay_sensor_array",
    "resolve_mechanics_params",
    "save_simulation_figure",
    "simulate",
    "simulate_batch",
    "simulate_mechanics_core",
    "simulate_respiration",
    "simulate_sensors_from_flow",
    "simulate_two_pool_co2",
    "solve_lung_mechanics",
    "thermistor_from_flow",
    "thoracic_impedance_from_chest",
]
