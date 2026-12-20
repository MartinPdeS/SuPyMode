"""Triangular mesh generation for scalar waveguides."""

from dataclasses import dataclass
import numpy
from scipy.ndimage import distance_transform_edt, map_coordinates, maximum_filter, minimum_filter
from FiberFusing import FiberBundle
from SuPyMode.units import Quantity, ureg, validate_quantity
from .base import Grid


@dataclass(frozen=True, kw_only=True)
class FiniteElement(Grid):
    """Specify triangular elements and optional transverse mesh refinement.

    Parameters
    ----------
    padding : Quantity, optional
        Extra length on each side of a FiberBundle, default zero.
    resolution : int
        Sampling resolution of the index map and exported fields.
    minimum_element_size : Quantity, optional
        Target interface edge length. Geometry and field refinement can
        require smaller edges. A physical size decouples the mesh from
        the display resolution for a FiberBundle.
    maximum_element_size : Quantity, optional
        Upper bound on background triangle edge length for a FiberBundle.
    boundary_tolerance : Quantity, optional
        Polygon simplification tolerance for a FiberBundle, relative to
        the supplied polygon, not an ideal curve.
    element_order : {1, 2}, optional
        Linear or quadratic FEM triangles. Resolution counts output grid points.
    refinement_levels : int, optional
        FEM only. Zero keeps uniform background spacing. Each level doubles the target
        spacing away from index changes while preserving fine sampling near
        interfaces. The same mesh is used for every taper slice.
    field_refinement_steps : int, optional
        Maximum field-driven triangle bisection passes, default zero. Each
        pass samples the leading modes at the two endpoint ratios and midpoint.
    field_refinement_fraction : float, optional
        Fraction in (0, 1] of squared gradient jumps to mark per pass.
    field_refinement_tolerance : float, optional
        Stop before splitting when the dimensionless relative jump indicator
        is at most this value. This does not bound the effective-index error.
    """

    resolution: int = 81
    minimum_element_size: Quantity | None = None
    maximum_element_size: Quantity | None = None
    boundary_tolerance: Quantity | None = None
    element_order: int = 2
    refinement_levels: int = 0
    field_refinement_steps: int = 0
    field_refinement_fraction: float = 0.5
    field_refinement_tolerance: float = 0.0

    def __post_init__(self):
        """Check mesh order and refinement controls."""
        super().__post_init__()
        for name in ("minimum_element_size", "maximum_element_size", "boundary_tolerance"):
            value = getattr(self, name)
            if value is not None:
                validate_quantity(value, name=name, registry=ureg, unit="meter", positive=True, shape=())
        if self.minimum_element_size is not None and self.maximum_element_size is not None:
            if self.minimum_element_size > self.maximum_element_size:
                raise ValueError("minimum_element_size cannot exceed maximum_element_size.")
        if type(self.element_order) is not int or self.element_order not in (1, 2):
            raise ValueError("element_order must be 1 or 2.")
        if type(self.refinement_levels) is not int or self.refinement_levels < 0:
            raise ValueError("refinement_levels must be a nonnegative integer.")
        if type(self.field_refinement_steps) is not int or self.field_refinement_steps < 0:
            raise ValueError("field_refinement_steps must be a nonnegative integer.")
        for name in ("field_refinement_fraction", "field_refinement_tolerance"):
            value = getattr(self, name)
            if isinstance(value, bool) or not isinstance(value, (int, float)) or not numpy.isfinite(value):
                raise ValueError(f"{name} must be a finite number.")
        if not 0 < self.field_refinement_fraction <= 1:
            raise ValueError("field_refinement_fraction must be in (0, 1].")
        if self.field_refinement_tolerance < 0:
            raise ValueError("field_refinement_tolerance must be nonnegative.")

    def prepare(self, *, section, wavelength):
        """Return output samples and a linear OptiFEM mesh at the vacuum wavelength."""
        if isinstance(section, FiberBundle):
            from ._interfaces import fit_interfaces

            return fit_interfaces(bundle=section, wavelength=wavelength, grid=self)
        if any(value is not None for value in (self.minimum_element_size, self.maximum_element_size, self.boundary_tolerance)):
            raise ValueError("Physical mesh sizing requires a FiberBundle with material boundaries.")
        geometry = section.build_mesh(resolution=self.resolution)
        return geometry, self.triangulate(geometry=geometry)

    def triangulate(self, *, geometry):
        """Build the linear triangle mesh before enrichment and field solves.

        Parameters
        ----------
        geometry : object
            Sampled index geometry with Cartesian axes in metres.

        Returns
        -------
        OptiFEM.FunctionSpace
            Linear mesh in metres relative to the lower left corner.
        """
        try:
            import OptiFEM
        except ImportError as error:
            raise ImportError("Install SuPyMode[fem] to use FiniteElement.") from error

        mesh = geometry.mesh
        x = geometry.coordinate_system.x_vector
        y = geometry.coordinate_system.y_vector
        spacing = numpy.abs([x[1] - x[0], y[1] - y[0]])
        size = spacing * [len(x) - 1, len(y) - 1]
        shape = tuple((length - 2) // self.element_order + 1 for length in (len(x), len(y)))
        refinement_levels = self.refinement_levels
        if refinement_levels >= min(shape).bit_length():
            raise ValueError("Too many refinement_levels for this FEM resolution.")
        if refinement_levels:
            # Detect interfaces before coarsening so small sampled cores survive.
            contrast = maximum_filter(mesh, size=3) - minimum_filter(mesh, size=3)
            interface = contrast > 32 * numpy.finfo(float).eps * mesh.max()
            if interface.any():
                distance = distance_transform_edt(~interface, sampling=spacing[::-1])
                factor = 2**refinement_levels
                shape = tuple((count + factor - 1) // factor for count in shape)
            else:
                refinement_levels = 0

        space = OptiFEM.rectangle_mesh(size=size, shape=shape)
        for level in range(refinement_levels):
            # Two longest-edge bisections halve the spacing of a right triangle.
            # Keep a buffer for the evanescent field on both sides of the jump.
            radius = 1.5 * numpy.max(size / shape) / 2**level
            for _ in range(2):
                centres = space.points[space.cells].mean(axis=1) / spacing
                distances = map_coordinates(distance, centres.T[::-1], order=1, mode="nearest")
                space = space.refine(marked=distances <= radius)

        return space

    def function_space(self, *, linear):
        """Apply the requested element order to an OptiFEM linear mesh."""
        return linear.quadratic() if self.element_order == 2 else linear
