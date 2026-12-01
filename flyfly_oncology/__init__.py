"""
flyfly_oncology: Neuromorphic Connectome-Driven Cancer Boolean Network Solver
Integrating Drosophila Melanogaster Brain SNN with Precision Oncology Systems Biology.
"""

from .fly_oncology_solver import (
    FlyOncologySolver,
    OncologySolverConfig,
    FlyBrainSNN,
    OncologyClauseEvaluator
)
from .temporal_cell_simulator import TemporalCellSimulator
from .coupled_dual_simulator import CoupledDualCellSimulator
from .normal_tissue_grn_generator import NormalTissueGRNGenerator
from .clinical_lab_parser import ClinicalLabParser
from .telemetry_logger import OncologyTelemetryLogger
from .master_ledger import record_experiment_result, BENCHMARKS_INFO
from .oncology_analysis import analyze_and_plot_oncology

__version__ = "2.0.0"
__all__ = [
    "FlyOncologySolver",
    "OncologySolverConfig",
    "FlyBrainSNN",
    "OncologyClauseEvaluator",
    "TemporalCellSimulator",
    "CoupledDualCellSimulator",
    "NormalTissueGRNGenerator",
    "ClinicalLabParser",
    "OncologyTelemetryLogger",
    "record_experiment_result",
    "BENCHMARKS_INFO",
    "analyze_and_plot_oncology",
]
