"""Transverse fiber geometry used by the mode solver."""

from copy import deepcopy
from dataclasses import field
import numpy
from FiberFusing import BackGround, DomainAlignment, Geometry
from FiberFusing.fiber import FiberLoader
from FiberFusing.fiber.generic_fiber import GenericFiber
from FiberFusing.graded_index import GradedIndex
from FiberFusing.profile import Profile as TransverseStructure
from FiberFusing.profile import StructureType
from pydantic import ConfigDict, model_validator
from pydantic.dataclasses import dataclass
from pydantic_core import ArgsKwargs
from SuPyMode.units import Finite, Length, NoUnit, Positive, Quantity, Scalar, unit_validator, ureg, validate_annotation, validate_quantity

__all__ = ["CrossSection", "DomainAlignment", "GenericFiber", "GradedIndex", "StructureType", "TransverseStructure"]

_fiber_loader = FiberLoader()
_configuration = ConfigDict(extra="forbid", strict=True, arbitrary_types_allowed=True, kw_only=True)


@dataclass(config=_configuration)
class CrossSection:
    """Fiber structures, background, and transverse domain settings.

    Parameters
    ----------
    fibers : list of GenericFiber, optional
        Fiber structures to add in order.
    cladding, capillary : TransverseStructure, optional
        Outer structures drawn before the fibers.
    background_index : float, optional
        Refractive index of the surrounding medium.
    x_bounds, y_bounds : DomainAlignment or Quantity, optional
        Domain alignment or a two-element length vector on each axis.
    cladding_rotation : Quantity, optional
        Angular rotation of the cladding structure.
    air_padding_factor : float, optional
        Domain padding factor.
    gaussian_filter_factor : float, optional
        Gaussian smoothing factor passed to the geometry sampler.
    core_position_scrambling, index_scrambling : float, optional
        Random geometry and index perturbation amplitudes.
    """

    fibers: list[GenericFiber] = field(default_factory=list)
    cladding: TransverseStructure | None = None
    capillary: TransverseStructure | None = None
    background_index: float = 1.0
    x_bounds: DomainAlignment | Quantity = DomainAlignment.CENTERING
    y_bounds: DomainAlignment | Quantity = DomainAlignment.CENTERING
    cladding_rotation: Quantity | None = None
    air_padding_factor: float = 1.2
    gaussian_filter_factor: float | None = None
    core_position_scrambling: float = 0.0
    index_scrambling: float = 0.0

    @model_validator(mode="before")
    @classmethod
    def _validate_inputs(cls, data):
        """Check quantities before numerical geometry conversion."""
        values = data.kwargs or {} if isinstance(data, ArgsKwargs) else data
        for name in ("background_index", "air_padding_factor", "gaussian_filter_factor", "core_position_scrambling", "index_scrambling"):
            value = values.get(name)
            if value is not None:
                annotation = NoUnit[Scalar, Finite, Positive] if name in {"background_index", "air_padding_factor"} else NoUnit[Scalar, Finite]
                validate_annotation(value, annotation=annotation, name=name)
        rotation = values.get("cladding_rotation")
        if rotation is not None:
            validate_quantity(rotation, unit="radian", registry=ureg, name="cladding_rotation", shape=())
            if ureg.get_base_units(rotation.units)[1] != ureg.radian or numpy.iscomplexobj(rotation.magnitude):
                raise ValueError("cladding_rotation requires a real angle quantity.")
        for name in ("x_bounds", "y_bounds"):
            value = values.get(name)
            if value is not None and not isinstance(value, DomainAlignment):
                validate_quantity(value, unit="meter", name=name, registry=ureg, shape=(2,))
                if numpy.iscomplexobj(value.magnitude):
                    raise ValueError(f"{name} must contain real coordinates.")
        return data

    @unit_validator
    def add_fused_cladding(
        self,
        *,
        number_of_fibers: int,
        fiber_radius: Length[Scalar, Finite, Positive],
        fusion_degree: NoUnit[Scalar, Finite],
        refractive_index: NoUnit[Scalar, Finite, Positive],
        structure_type: StructureType = StructureType.CIRCULAR,
    ) -> None:
        """Create fused cladding and its core positions.

        Parameters
        ----------
        number_of_fibers : int
            Number of fiber positions.
        fiber_radius : Quantity
            Outer radius of each fiber as a length quantity.
        fusion_degree : float
            Dimensionless fusion parameter.
        refractive_index : float
            Refractive index of the cladding.
        structure_type : StructureType, optional
            Fiber arrangement.
        """
        structure = TransverseStructure()
        structure.add_structure(
            structure_type=structure_type,
            number_of_fibers=number_of_fibers,
            fusion_degree=fusion_degree,
            fiber_radius=fiber_radius.m_as("meter"),
        )
        structure.refractive_index = refractive_index
        self.cladding = structure

    @unit_validator
    def add_capillary(
        self,
        *,
        radius: Length[Scalar, Finite, Positive],
        refractive_index: NoUnit[Scalar, Finite, Positive],
    ) -> None:
        """Add a centered capillary region with the specified radius and index.

        Parameters
        ----------
        radius : Quantity
            Capillary radius as a length quantity.
        refractive_index : float
            Refractive index of the capillary region.
        """
        structure = TransverseStructure()
        structure.add_center_fiber(fiber_radius=radius.m_as("meter"))
        structure.refractive_index = refractive_index
        self.capillary = structure

    @unit_validator
    def add_fiber(
        self,
        *,
        name: str,
        clad_refractive_index: NoUnit[Scalar, Finite, Positive],
        core: int | None = None,
        remove_cladding: bool = False,
    ) -> None:
        """Add a catalog fiber at the origin or a fused-cladding core position.

        Parameters
        ----------
        name : str
            Fiber catalog name.
        clad_refractive_index : float
            Refractive index used for the fiber cladding.
        core : int, optional
            Zero-based position in the fused cladding.
        remove_cladding : bool, optional
            Remove the catalog fiber's outer cladding region.
        """
        options = {}
        if core is not None:
            if self.cladding is None or core < 0 or core >= len(self.cladding.cores):
                raise ValueError("Select an existing core from the fused cladding.")
            options["position"] = self.cladding.cores[core]
        self.fibers.append(
            _fiber_loader.load_fiber(
                name,
                clad_refractive_index=clad_refractive_index,
                remove_cladding=remove_cladding,
                **options,
            )
        )

    def build_mesh(self, *, resolution: int) -> Geometry:
        """Sample the transverse geometry.

        Parameters
        ----------
        resolution : int
            Resolution used by the geometry sampler.

        Returns
        -------
        Geometry
            Sampled refractive indices and coordinates in metres.
        """
        if type(resolution) is not int or resolution < 2:
            raise ValueError("resolution must be an integer of at least 2.")
        if not self.fibers and self.cladding is None and self.capillary is None:
            raise ValueError("Add a fiber, cladding, or capillary before building a mesh.")
        cladding = self.cladding
        fibers = self.fibers
        if cladding is not None and (self.cladding_rotation is not None or self.core_position_scrambling):
            cladding = deepcopy(cladding)
            cladding.randomize_core_positions(random_factor=self.core_position_scrambling)
            if self.cladding_rotation is not None:
                cladding.rotate(self.cladding_rotation.m_as("degree"))
        if self.index_scrambling:
            fibers = deepcopy(fibers)
            for fiber in fibers:
                fiber.randomize_refractive_index(factor=self.index_scrambling)
        structures = [BackGround(refractive_index=self.background_index)]
        structures.extend(structure for structure in (self.capillary, cladding) if structure is not None)
        structures.extend(fibers)
        geometry = Geometry(
            x_bounds=tuple(self.x_bounds.m_as("meter")) if isinstance(self.x_bounds, Quantity) else self.x_bounds,
            y_bounds=tuple(self.y_bounds.m_as("meter")) if isinstance(self.y_bounds, Quantity) else self.y_bounds,
            resolution=resolution,
            index_scrambling=self.index_scrambling,
            boundary_pad_factor=self.air_padding_factor,
            gaussian_filter=self.gaussian_filter_factor,
        )
        geometry.add_structure(*structures)
        geometry.initialize()
        return geometry
