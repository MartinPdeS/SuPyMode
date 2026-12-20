"""Cartesian finite-difference configuration."""

from dataclasses import dataclass
from FiberFusing import FiberBundle
from .base import Grid


@dataclass(frozen=True, kw_only=True)
class FiniteDifference(Grid):
    """Specify Cartesian sampling and a centered difference stencil.

    Parameters
    ----------
    padding : Quantity, optional
        Extra length on each side of a FiberBundle, default zero.
    resolution : int
        Transverse sampling resolution.
    accuracy : int, optional
        Positive even stencil accuracy, default 2.
    """

    accuracy: int = 2

    def __post_init__(self):
        """Validate the centered stencil order."""
        super().__post_init__()
        if type(self.accuracy) is not int or self.accuracy <= 0 or self.accuracy % 2:
            raise ValueError("accuracy must be a positive even integer.")

    def prepare(self, *, section, wavelength):
        """Return Cartesian samples at the vacuum wavelength and no triangle mesh."""
        if isinstance(section, FiberBundle):
            return section.rasterize(wavelength=wavelength, padding=self.padding, resolution=self.resolution, method="conservative"), None
        return section.build_mesh(resolution=self.resolution), None
