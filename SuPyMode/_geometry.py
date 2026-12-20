"""Convert physical inputs at the FiberFusing geometry boundary."""

from numbers import Real
import numpy
from FiberFusing.fiber.generic_fiber import GenericFiber as FiberGeometry
from FiberFusing.geometries.point import Point
from FiberFusing.profile import Profile, StructureType
from SuPyMode.units import Quantity, ureg, validate_quantity


def _scalar(*, value, name: str, unit: str = "meter", positive: bool = False) -> float:
    """Return one finite coordinate, radius or angle in the backend's units."""
    if not isinstance(value, Real):
        validate_quantity(value, name=name, unit=unit, registry=ureg, shape=())
        if unit == "degree" and ureg.get_base_units(value.units)[1] != ureg.radian:
            raise ValueError(f"{name} requires an angle.")
        value = value.m_as(unit)
    if isinstance(value, bool) or numpy.iscomplexobj(value) or not numpy.isfinite(value):
        raise ValueError(f"{name} must be finite and real.")
    if positive and value <= 0:
        raise ValueError(f"{name} must be positive.")
    return float(value)


def _coordinates(*, value, name: str) -> tuple[float, float]:
    """Accept a core point, a length vector or two individual coordinates."""
    if isinstance(value, Point):
        return value.x, value.y
    if isinstance(value, Quantity):
        validate_quantity(value, name=name, unit="meter", registry=ureg, shape=(2,))
        value = value.m_as("meter")
    if isinstance(value, numpy.ndarray):
        if value.shape != (2,):
            raise ValueError(f"{name} requires two coordinates.")
    elif not isinstance(value, (tuple, list)) or len(value) != 2:
        raise ValueError(f"{name} requires two coordinates.")
    return _scalar(value=value[0], name=name), _scalar(value=value[1], name=name)


class TransverseStructure(Profile):
    """Build a transverse profile with length quantities and angular rotations."""

    def add_center_fiber(self, fiber_radius: Quantity | float):
        """Add a centered fiber with the specified length radius."""
        return self.add_single_fiber(fiber_radius=fiber_radius)

    def add_center_structure(self, fiber_radius: Quantity | float):
        """Add a centered circular region with the specified length radius."""
        return self.add_single_fiber(fiber_radius=fiber_radius)

    def add_single_fiber(self, fiber_radius: Quantity | float, position=(0, 0)):
        """Place one fiber of positive radius at an (x, y) length pair."""
        return super().add_single_fiber(
            fiber_radius=_scalar(value=fiber_radius, name="fiber_radius", positive=True),
            position=_coordinates(value=position, name="position"),
        )

    def add_structure(
        self, structure_type: StructureType, number_of_fibers: int, fiber_radius: Quantity | float,
        fusion_degree: float = 0.0, scale_position: float = 1.0, position_shift=(0, 0),
        angle_shift: Quantity | float = 0.0,
    ):
        """Add a ring or line with a length radius, (x, y) shift and angular offset."""
        return super().add_structure(
            structure_type=structure_type, number_of_fibers=number_of_fibers,
            fiber_radius=_scalar(value=fiber_radius, name="fiber_radius", positive=True),
            fusion_degree=fusion_degree, scale_position=scale_position,
            position_shift=_coordinates(value=position_shift, name="position_shift"),
            angle_shift=_scalar(value=angle_shift, name="angle_shift", unit="degree"),
        )

    def rotate(self, angle: Quantity | float):
        """Rotate the profile and cores by an angle, returning this profile."""
        return super().rotate(_scalar(value=angle, name="angle", unit="degree"))

    def translate(self, shift):
        """Move the profile and cores by an (x, y) length vector."""
        return super().translate(_coordinates(value=shift, name="shift"))


class GenericFiber(FiberGeometry):
    """Build concentric optical layers at a core point or an (x, y) length pair."""

    def __init__(self, position=(0, 0)):
        super().__init__(position=_coordinates(value=position, name="position"))

    def create_and_add_new_structure(self, refractive_index=None, NA=None, *, radius: Quantity | float, **kwargs):
        """Add a layer with positive length radius and either an index or numerical aperture."""
        super().create_and_add_new_structure(
            refractive_index=refractive_index, NA=NA,
            radius=_scalar(value=radius, name="radius", positive=True), **kwargs,
        )

    def set_position(self, position):
        """Move existing layers and the center for subsequent layers together."""
        coordinates = _coordinates(value=position, name="position")
        super().set_position(coordinates)
        self.position = coordinates

    def update_position(self, new_value):
        """Move the fiber to an (x, y) length pair."""
        self.set_position(new_value)

    def shift_coordinates(self, coordinate_system, x_shift, y_shift):
        """Return flattened coordinates in metres relative to the given offsets."""
        return super().shift_coordinates(
            coordinate_system, _scalar(value=x_shift, name="x_shift"), _scalar(value=y_shift, name="y_shift"),
        )
