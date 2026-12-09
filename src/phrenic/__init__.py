"""Mechanistic lung, chest-wall, and multi-sensor modelling of human breathing."""

__version__ = "0.7.0"

from .api import simulate_respiration, simulate_sensors_from_flow
from .cardiac_resp import CardiacRespResult, extract_cardiac_respiration
from .cardiopulm import bp_from_state, imu_from_state, spo2_from_state
from .cohort_qc import (
    CohortQCRecord,
    cohort_qc_methods_summary,
    cohort_systemic_alerts,
    qc_record,
    render_cohort_contact_sheet,
    save_cohort_qc_report,
    summarize_cohort_qc,
)
from .detect import (
    EVENT_COLUMNS,
    AnnotationResult,
    annotate_respiration,
    calibrate_consensus_probability,
    to_harp_event_tables,
)
from .drive import simulate_mechanics_core
from .fnirs import fnirs_from_state
from .fusion import FusionResult, fuse_rip_straps
from .gas import simulate_two_pool_co2
from .hypotheses import (
    HypothesisTestResult,
    refine_with_forward_model,
    score_burst_window,
    score_clipped_breath,
    score_flat_belt,
)
from .inverse import SimulationPosterior, to_arviz
from .landmarks import (
    LANDMARK_COLUMNS,
    LandmarkResult,
    PolarityEstimate,
    extract_landmarks,
    infer_polarity,
)
from .mechanics import solve_lung_mechanics
from .neuro_autonomic import eda_from_state, eeg_from_state, resp_emg_from_state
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
from .pupil import luma_to_cd_m2, pupil_from_state, watson_yellott_diameter_mm
from .qc import WindowInspection, inspect_window, run_detection_qc
from .registry import (
    EVIDENCE_TIERS,
    OPT_IN_SENSORS,
    SENSOR_REGISTRY,
    SENSOR_SPECS,
    SensorSpec,
    register_sensor,
    render_sensors,
    sensor_metadata,
)
from .replay import replay_sensor_array
from .report import save_detection_report
from .sensors import (
    apply_dc_rip_realism,
    apply_stiction_backlash,
    bold_rrf_from_volume,
    capnogram_from_flow,
    meg_head_coils_from_volume,
    motion_artifact_wave,
    thermistor_from_flow,
    thoracic_impedance_from_chest,
)
from .spectral_qc import (
    CrossChannelSpectrum,
    SpectralQC,
    compute_spectral_qc,
    render_spectral_figure,
)
from .types import Hardware, PhysiologicalState, Physiology, Protocol
from .unified import DetectionResult, detect_respiration

__all__ = [
    "CLINICAL_DEVIANTS",
    "EVENT_COLUMNS",
    "EVIDENCE_TIERS",
    "LANDMARK_COLUMNS",
    "MECHANICS_PRESETS",
    "OPT_IN_SENSORS",
    "PRESET_SHARED_DEFAULTS",
    "SENSOR_REGISTRY",
    "SENSOR_SPECS",
    "AnnotationResult",
    "BlindPrior",
    "CardiacRespResult",
    "CohortQCRecord",
    "CrossChannelSpectrum",
    "DetectionResult",
    "FusionResult",
    "Hardware",
    "HypothesisTestResult",
    "LandmarkResult",
    "NormativePrior",
    "PhysiologicalState",
    "Physiology",
    "PolarityEstimate",
    "Protocol",
    "SensorSpec",
    "SimulationPosterior",
    "SpectralQC",
    "WindowInspection",
    "__version__",
    "annotate_respiration",
    "apply_dc_rip_realism",
    "apply_stiction_backlash",
    "bold_rrf_from_volume",
    "bp_from_state",
    "calibrate_consensus_probability",
    "capnogram_from_flow",
    "clinical_deviant",
    "cohort_qc_methods_summary",
    "cohort_systemic_alerts",
    "compute_spectral_qc",
    "demographic_prior_params",
    "detect_respiration",
    "eda_from_state",
    "eeg_from_state",
    "extract_cardiac_respiration",
    "extract_landmarks",
    "fnirs_from_state",
    "fuse_rip_straps",
    "imu_from_state",
    "infer_polarity",
    "inspect_window",
    "luma_to_cd_m2",
    "meg_head_coils_from_volume",
    "motion_artifact_wave",
    "pupil_from_state",
    "qc_record",
    "refine_with_forward_model",
    "register_sensor",
    "render_cohort_contact_sheet",
    "render_sensors",
    "render_spectral_figure",
    "replay_sensor_array",
    "resolve_mechanics_params",
    "resp_emg_from_state",
    "run_detection_qc",
    "save_cohort_qc_report",
    "save_detection_report",
    "save_simulation_figure",
    "score_burst_window",
    "score_clipped_breath",
    "score_flat_belt",
    "sensor_metadata",
    "simulate",
    "simulate_batch",
    "simulate_mechanics_core",
    "simulate_respiration",
    "simulate_sensors_from_flow",
    "simulate_two_pool_co2",
    "solve_lung_mechanics",
    "spo2_from_state",
    "summarize_cohort_qc",
    "thermistor_from_flow",
    "thoracic_impedance_from_chest",
    "to_arviz",
    "to_harp_event_tables",
    "watson_yellott_diameter_mm",
]
