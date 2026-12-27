"""Simulation of guided supermodes and tapered optical components."""

from ._version import version as __version__
from .cross_section import CrossSection, DomainAlignment, StructureType, TransverseStructure
from .modes import ModeSet
from .ports import Port, PortTransfer
from .optimization import TaperOptimizer
from .sweeps import WavelengthSweep, Spectrum
from .validation import ValidationReport
from .propagation import ModalTransfer, Propagation
from .solver import Boundaries, BoundaryValue, ConvergencePoint, ConvergenceReport, ModeSolver
from .taper import Taper
from .units import ureg
from ._convergence import Convergence
from ._reduction import ReducedBasis

__all__ = [
    "WavelengthSweep", "Spectrum", "TaperOptimizer", "ValidationReport",
    "Port", "PortTransfer", "Convergence", "ReducedBasis", "Boundaries", "BoundaryValue", "ConvergencePoint", "ConvergenceReport",
    "CrossSection", "DomainAlignment", "ModalTransfer", "ModeSet", "ModeSolver",
    "Propagation", "StructureType", "Taper", "TransverseStructure", "__version__", "ureg",
]
