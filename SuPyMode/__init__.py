"""Simulation of guided supermodes and tapered optical components."""

from ._version import version as __version__
from .cross_section import CrossSection, DomainAlignment, StructureType, TransverseStructure
from .modes import ModeSet
from .propagation import ModalTransfer, Propagation
from .solver import Boundaries, BoundaryValue, ConvergencePoint, ConvergenceReport, ModeSolver
from .taper import Taper
from .units import ureg

__all__ = [
    "Boundaries", "BoundaryValue", "ConvergencePoint", "ConvergenceReport",
    "CrossSection", "DomainAlignment", "ModalTransfer", "ModeSet", "ModeSolver",
    "Propagation", "StructureType", "Taper", "TransverseStructure", "__version__", "ureg",
]
