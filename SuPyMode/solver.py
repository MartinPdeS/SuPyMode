"""Public mode solver and one-parameter refinement studies."""

from dataclasses import fields, dataclass, field, replace
from typing import Literal, Sequence
import sys
import numpy
from SuPyMode._longitudinal import BundleProfile, BundleTaper
from FiberFusing import FiberBundle
from SuPyMode.grid.stencil import Boundaries, BoundaryValue
from SuPyMode._adaptive import solve_adaptive
from SuPyMode._reduction import ReducedBasis
from SuPyMode._convergence import Convergence
from SuPyMode.validation import reliable
from SuPyMode._solver import _EigenmodeSolver
from SuPyMode.cross_section import CrossSection
from SuPyMode.grid import FiniteDifference, FiniteElement, Mesh
from SuPyMode.modes import ModeSet
from SuPyMode.taper import Taper
from SuPyMode.units import Finite, NoUnit, Positive, Quantity, Scalar, ureg, validate_annotation, validate_quantity

__all__ = ["Boundaries", "BoundaryValue", "ConvergencePoint", "ConvergenceReport", "ModeSolver"]


@dataclass(frozen=True, kw_only=True)
class ConvergencePoint:
    """One refinement measurement for a named launch and output mode.

    Powers and changes are fractions of the unit launch power. The weakest
    match is the minimum overlap among weak assignments on that solve, when
    such assignments were recorded.
    """

    parameter: str
    value: int | float
    output_power: float
    total_power: float
    change: float
    weakest_match: float | None
    reliable: bool = True


@dataclass(frozen=True, kw_only=True)
class ConvergenceReport:
    """Baseline output power and independent mesh, slice, and mode sweeps.

    The tolerance applies to the absolute changes at the last two settings
    tested for each parameter.
    """

    launch_label: str
    output_label: str
    baseline_power: float
    points: tuple[ConvergencePoint, ...]
    power_tolerance: float
    baseline_reliable: bool = True

    @property
    def within_tolerance(self) -> bool:
        """Whether the last observed change of each sweep meets the tolerance."""
        final_changes = {point.parameter: point.change for point in self.points}
        return (
            self.baseline_reliable
            and all(point.reliable and point.weakest_match is None for point in self.points)
            and all(change <= self.power_tolerance for change in final_changes.values())
        )


@dataclass(frozen=True, kw_only=True)
class ModeSolver:
    """Configure a transverse mode solve at a single vacuum wavelength.

    Parameters
    ----------
    cross_section : CrossSection or FiberFusing.FiberBundle
        Geometry evaluated at the solver wavelength using the selected grid.
    wavelength : Quantity
        Positive vacuum wavelength as a length quantity.
    boundaries : sequence of Boundaries
        Boundary conditions for each independent symmetry solve.
    grid : FiniteDifference or FiniteElement, optional
        Defaults to scalar FEM on Python 3.12+ and finite differences on Python 3.11.
    auto_convergence : Convergence, optional
        Refine the transverse grid until successive observables stabilize.
    accelerated : bool, optional
        Use two OptiFEM assembly workers on full-domain solves.
    reduction : ReducedBasis, optional
        Reuse FEM snapshots with a full-space residual check.
    n_modes : int, optional
        Number of retained modes per boundary solve.
    n_extra_candidates : int, optional
        Additional eigenvectors available for tracking at each slice.
    slice_algorithm : {"adaptive", "linear"}, optional
        Refine intervals with large midpoint errors or weak mode continuity.
        Use "linear" for a uniform inverse taper ratio grid.
    n_slices : int, optional
        Initial slice count for adaptive sampling, or exact slice count for
        linear sampling. Defaults to 9 for adaptive and 500 for linear.
    adaptive_beta_tolerance : Quantity, optional
        Maximum midpoint interpolation error in propagation constants and
        same-sector propagation constant gaps. Defaults to 50 inverse metres.
    adaptive_min_overlap : float, optional
        Minimum field or near-degenerate subspace overlap, default 0.99.
    adaptive_max_slices : int, optional
        Maximum distinct coordinates evaluated per boundary, including discarded
        midpoint probes. Defaults to at least 257, with enough probes to check
        each initial interval once.
    inverse_taper_ratio_start, inverse_taper_ratio_end : float, optional
        Distinct positive inverse taper ratios defining the sweep.
    extrapolation_order : int, optional
        Eigenvalue extrapolation order for finite differences.
    auto_label : bool, optional
        Assign physical mode labels based on boundary symmetry and ordering.
    debug_mode : int, optional
        Native solver verbosity.
    """

    cross_section: CrossSection | FiberBundle
    wavelength: Quantity
    boundaries: Sequence[Boundaries]
    grid: FiniteDifference | FiniteElement = field(default_factory=lambda: (FiniteElement if sys.version_info >= (3, 12) else FiniteDifference)(resolution=81))
    auto_convergence: Convergence | None = None
    accelerated: bool = True
    reduction: ReducedBasis | None = None
    n_modes: int = 4
    n_extra_candidates: int = 4
    slice_algorithm: Literal["adaptive", "linear"] = "adaptive"
    n_slices: int | None = None
    adaptive_beta_tolerance: Quantity = field(default_factory=lambda: 50 / ureg.meter)
    adaptive_min_overlap: float = 0.99
    adaptive_max_slices: int | None = None
    inverse_taper_ratio_start: float = 1.0
    inverse_taper_ratio_end: float = 0.05
    extrapolation_order: int = 2
    auto_label: bool = True
    debug_mode: int = 0

    def __post_init__(self):
        """Check quantities and discrete solver settings."""
        if self.auto_convergence is not None and not isinstance(self.auto_convergence, Convergence):
            raise TypeError("auto_convergence must be a Convergence configuration.")
        if type(self.accelerated) is not bool:
            raise TypeError("accelerated must be a boolean.")
        if self.reduction is not None:
            if not isinstance(self.reduction, ReducedBasis) or not isinstance(self.grid, FiniteElement):
                raise TypeError("reduction requires ReducedBasis and FiniteElement.")
            if self.reduction.maximum_basis_size < self.n_modes + self.n_extra_candidates:
                raise ValueError("maximum_basis_size must accommodate all mode candidates.")
        if not isinstance(self.cross_section, (CrossSection, FiberBundle)):
            raise TypeError("cross_section must be a CrossSection or FiberBundle.")
        validate_quantity(
            self.wavelength,
            unit="meter",
            name="wavelength",
            registry=ureg,
            shape=(),
            positive=True,
        )
        for name in ("inverse_taper_ratio_start", "inverse_taper_ratio_end"):
            validate_annotation(
                getattr(self, name),
                annotation=NoUnit[Scalar, Finite, Positive],
                name=name,
            )
        if self.inverse_taper_ratio_start == self.inverse_taper_ratio_end:
            raise ValueError("The start and end inverse taper ratios must differ.")
        boundaries = tuple(self.boundaries)
        if not boundaries or any(not isinstance(boundary, Boundaries) for boundary in boundaries):
            raise ValueError("Supply at least one valid boundary condition.")
        supported = (BoundaryValue.ZERO, BoundaryValue.SYMMETRIC, BoundaryValue.ANTI_SYMMETRIC)
        for boundary in boundaries:
            if any(face not in supported for pair in boundary.pairs[:2] for face in pair):
                raise ValueError("The mode solver requires zero exterior or reflection boundaries.")
            if boundary.pairs[2] != (BoundaryValue.ZERO, BoundaryValue.ZERO):
                raise ValueError("The transverse mode solver has no longitudinal boundary faces.")
        if not isinstance(self.grid, (FiniteDifference, FiniteElement)):
            raise TypeError("grid must be a FiniteDifference or FiniteElement configuration.")
        if isinstance(self.cross_section, CrossSection) and self.grid.padding.m_as("meter"):
            raise ValueError("Grid padding is only supported for FiberBundle.")
        if isinstance(self.grid, FiniteElement):
            for boundary in boundaries:
                for axis, pair in zip(("x_bounds", "y_bounds"), boundary.pairs[:2]):
                    bounds = getattr(self.cross_section, axis, None)
                    for side, face in enumerate(pair):
                        if face == BoundaryValue.ZERO:
                            continue
                        if isinstance(self.cross_section, FiberBundle) or (isinstance(bounds, Quantity) and bounds.m_as("meter")[side] != 0):
                            raise ValueError("Use zero boundaries except at a mirror through the origin on a reduced CrossSection.")
        object.__setattr__(self, "boundaries", boundaries)
        if self.slice_algorithm not in ("adaptive", "linear"):
            raise ValueError("slice_algorithm must be 'linear' or 'adaptive'.")
        if self.n_slices is None:
            object.__setattr__(self, "n_slices", 9 if self.slice_algorithm == "adaptive" else 500)
        if self.slice_algorithm == "adaptive":
            validate_quantity(self.adaptive_beta_tolerance, unit="1 / meter", name="adaptive_beta_tolerance", registry=ureg, shape=(), positive=True)
            validate_annotation(self.adaptive_min_overlap, annotation=NoUnit[Scalar, Finite, Positive], name="adaptive_min_overlap")
            if self.adaptive_min_overlap > 1:
                raise ValueError("adaptive_min_overlap must be at most one.")
        for name, minimum in (
            ("n_slices", 2),
            ("n_modes", 1),
            ("n_extra_candidates", 0),
        ):
            value = getattr(self, name)
            if type(value) is not int or value < minimum:
                raise ValueError(f"{name} must be an integer of at least {minimum}.")

        if self.slice_algorithm == "adaptive" and self.adaptive_max_slices is not None and (type(self.adaptive_max_slices) is not int or self.adaptive_max_slices < self.n_slices):
            raise ValueError("adaptive_max_slices must be an integer at least as large as n_slices.")

    def build_grid(self) -> Mesh:
        """Construct the initial grid without solving any modes.

        Returns
        -------
        Mesh
            Grid before field refinement. A subsequent solve samples the
            geometry again, so random perturbations can produce a new grid.
        """
        geometry, linear = self.grid.prepare(section=self.cross_section, wavelength=self.wavelength)
        space = self.grid.function_space(linear=linear) if linear is not None else None
        return Mesh.from_geometry(geometry=geometry, space=space, element_index=getattr(geometry, "element_index", None))

    def solve(self, *, storage="full", storage_path=None, checkpoint_stride=10, on_slice=None) -> ModeSet:
        """Solve for tracked modes on a fresh transverse mesh.

        Parameters
        ----------
        storage : str, optional
            Full fields by default. FEM also supports observables, checkpoints,
            disk and streaming with fixed transverse settings.
        storage_path : path-like, optional
            New directory for raw disk-backed fields.
        checkpoint_stride : int, optional
            Keep every nth accepted field and both endpoints.
        on_slice : callable, optional
            Streaming callback receiving sector, step, ratio, fields (nodes,
            tracked modes) in inverse metres and beta in inverse metres.
        """
        store = None
        if storage != "full":
            from SuPyMode.storage import SliceStore
            if not isinstance(self.grid, FiniteElement) or self.auto_convergence is not None:
                raise ValueError("Incremental storage requires FEM with a fixed transverse refinement configuration.")
            store = SliceStore(policy=storage, directory=storage_path, stride=checkpoint_stride, callback=on_slice)
        if self.auto_convergence is not None:
            return self.auto_convergence.run(solver=self)
        section = self.cross_section
        geometry, linear = self.grid.prepare(section=section, wavelength=self.wavelength)
        if isinstance(self.grid, FiniteElement):
            from SuPyMode._fem import FiniteElementSolver
            solver_type = FiniteElementSolver
            options = {"reduction": self.reduction, "accelerated": self.accelerated, "grid": self.grid, "linear": linear, "element_index": getattr(geometry, "element_index", None)}
            stencil = {}
        else:
            solver_type = _EigenmodeSolver
            options = {}
            stencil = {"accuracy": self.grid.accuracy}

        def create_solver():
            """Set up the transverse grid for a native eigensolver."""
            native = solver_type(
                mesh=geometry.mesh,
                x=geometry.coordinate_system.x_vector * ureg.meter,
                y=geometry.coordinate_system.y_vector * ureg.meter,
                tolerance=1e-20,
                max_iteration=5000,
                **stencil,
                debug_mode=self.debug_mode,
                extrapolation_order=self.extrapolation_order,
            )
            native.initialize_modes(
                wavelength=self.wavelength,
                n_step=self.n_slices,
                itr_initial=self.inverse_taper_ratio_start,
                itr_final=self.inverse_taper_ratio_end,
            )
            return native

        if self.slice_algorithm == "linear" and isinstance(self.grid, FiniteDifference):
            native = create_solver()
            for boundary in self.boundaries:
                native.add_modes(
                    n_sorted_mode=self.n_modes,
                    n_added_mode=self.n_extra_candidates,
                    boundaries=boundary,
                    auto_label=self.auto_label,
                )
            result = native.mode_set
            result.solve_settings["eigensolver_calls"] = self.n_slices * len(self.boundaries)
        else:
            solvers = []
            grid = numpy.linspace(self.inverse_taper_ratio_start, self.inverse_taper_ratio_end, self.n_slices)
            for boundary in self.boundaries:
                native = create_solver()
                native.prepare_boundary(boundaries=boundary, n_modes=self.n_modes, n_candidates=self.n_modes + self.n_extra_candidates, **options)
                solvers.append(native)
            max_slices = self.adaptive_max_slices if self.adaptive_max_slices is not None else max(257, 2 * self.n_slices - 1)
            result = solve_adaptive(
                solvers=solvers, store=store,
                adaptive=self.slice_algorithm == "adaptive",
                wavelength=self.wavelength,
                seed_grid=grid,
                n_modes=self.n_modes,
                beta_tolerance=self.adaptive_beta_tolerance.m_as("1 / meter"),
                min_overlap=self.adaptive_min_overlap,
                max_slices=max_slices,
                auto_label=self.auto_label,
            )
            if self.slice_algorithm == "adaptive":
                result.solve_settings.update(
                    adaptive_beta_tolerance_per_meter=self.adaptive_beta_tolerance.m_as("1 / meter"),
                    adaptive_min_overlap=self.adaptive_min_overlap,
                    adaptive_max_slices=max_slices,
                )
        result.solve_settings.update(
            {
                "grid_type": type(self.grid).__name__,
                **{item.name + "_meter" if isinstance(value, Quantity) else item.name:
                   value.m_as("meter") if isinstance(value, Quantity) else value
                   for item in fields(self.grid) for value in [getattr(self.grid, item.name)] if value is not None},
                "n_slices": self.n_slices,
                "retained_slices": len(result.model_parameters.itr_list),
                "slice_algorithm": self.slice_algorithm,
                "n_modes": self.n_modes,
                "n_extra_candidates": self.n_extra_candidates,
                "auto_label": self.auto_label,
                "inverse_taper_ratio_start": self.inverse_taper_ratio_start,
                "inverse_taper_ratio_end": self.inverse_taper_ratio_end,
                "core_position_scrambling": getattr(section, "core_position_scrambling", 0),
                "index_scrambling": getattr(section, "index_scrambling", 0),
            }
        )
        if isinstance(self.grid, FiniteDifference):
            result.solve_settings.update(
                extrapolation_order=self.extrapolation_order,
                eigenvalue_tolerance=1e-20, maximum_eigenvalue_iterations=5000,
            )
        else:
            result.solve_settings.update(
                eigenvalue_tolerance=1e-11, interior_nodes=len(native.interior),
                triangle_count=len(native.space.cells),
            )
            result.solve_settings.update(accelerated=self.accelerated, full_solves=sum(item.full_solves for item in solvers))
            if self.reduction is not None:
                projections = [item.projection for item in solvers]
                result.solve_settings.update(reduced_solves=sum(item.accepted for item in projections),
                                             rejected_projections=sum(item.rejected for item in projections),
                                             maximum_residual=max(item.worst for item in projections),
                                             basis_size=max(item.vectors.shape[1] for item in projections),
                                             reduction_tolerance=self.reduction.tolerance)
            if self.grid.field_refinement_steps:
                pilot_calls = sum(solver.pilot_calls for solver in solvers)
                result.solve_settings.update(
                    field_refinement_history=native.refinement_history,
                    field_refinement_calls=pilot_calls,
                )
                result.solve_settings["eigensolver_calls"] += pilot_calls
        result.grid = Mesh.from_geometry(geometry=geometry, space=native.space if linear is not None else None,
                                         element_index=native.element_index if linear is not None else None)
        if store is not None:
            result.solve_settings["storage"] = storage
        result._bundle = section if isinstance(section, FiberBundle) else None
        return result

    def convergence(
        self,
        *,
        taper: Taper | BundleTaper,
        launch_label: str,
        output_label: str,
        resolutions: Sequence[int] = (),
        paddings: Sequence[Quantity] = (),
        slice_counts: Sequence[int] = (),
        mode_counts: Sequence[int] = (),
        power_tolerance: float = 1e-3,
    ) -> ConvergenceReport:
        """Measure output power while refining one numerical setting at a time.

        Parameters
        ----------
        taper : Taper or FiberFusing.taper.Taper
            Longitudinal taper held fixed in every solve.
        launch_label, output_label : str
            Unique labels present in every solve. Assign meaningful physical
            labels before comparing results across discretizations.
        paddings : sequence of Quantity, optional
            Increasing FiberBundle margins. Reported values are metres.
        resolutions, slice_counts, mode_counts : sequence of int, optional
            Increasing settings above the configured baseline.
        power_tolerance : float, optional
            Absolute tolerance in fractions of the unit launch power.

        Returns
        -------
        ConvergenceReport
            Baseline power, per-refinement changes, and tracking diagnostics.
        """
        sweeps = {
            "resolution": tuple(resolutions),
            "padding": tuple(paddings),
            "n_slices": tuple(slice_counts),
            "n_modes": tuple(mode_counts),
        }
        if sweeps["resolution"] and isinstance(self.grid, FiniteElement) and (
            self.grid.minimum_element_size is not None or self.grid.maximum_element_size is not None
        ):
            raise ValueError("Physical mesh sizes fix the FEM mesh. Use auto_convergence for transverse refinement.")
        if not any(sweeps.values()):
            raise ValueError("Supply at least one refinement setting.")
        section = self.cross_section
        if isinstance(section, CrossSection) and (section.core_position_scrambling or section.index_scrambling):
            raise ValueError("Disable random perturbations for a fixed-geometry convergence study.")
        validate_annotation(power_tolerance, annotation=NoUnit[Scalar, Finite, Positive], name="power_tolerance")
        for parameter, values in sweeps.items():
            if parameter == "padding":
                previous = self.grid.padding
                for padding in values:
                    validate_quantity(padding, unit="meter", name="padding", registry=ureg, shape=(), positive=True)
                    if padding <= previous or not isinstance(section, FiberBundle):
                        raise ValueError("Use increasing paddings with FiberBundle.")
                    previous = padding
                continue
            ordered = (self.grid.resolution if parameter == "resolution" else getattr(self, parameter), *values)
            if any(type(value) is not int for value in values) or any(lower >= upper for lower, upper in zip(ordered, ordered[1:])):
                raise ValueError(f"Refinements for {parameter} must increase from the baseline.")

        if isinstance(taper, BundleProfile):
            length = taper.distance[-1]
        elif isinstance(taper, BundleTaper):
            length = taper.length
        else:
            taper.initialize()
            length = taper.distance[-1]
        endpoint = ureg.Quantity([length], "meter")

        def measure(modes):
            """Sample output power at the same physical endpoint in each solve."""
            launch = modes.by_label(launch_label)
            output = modes.by_label(output_label)
            result = modes.propagate(taper=taper, launch=launch, t_eval=endpoint)
            return float(result.power_for(output)[-1]), float(result.total_power[-1])

        starting = self.solve()
        baseline, total = measure(starting)
        baseline_reliable = reliable(modes=starting) and abs(total - 1) <= 1e-5
        del starting
        points = []
        for parameter, values in sweeps.items():
            previous = baseline
            for value in values:
                changes = {"grid": replace(self.grid, **{parameter: value})} if parameter in ("resolution", "padding") else {parameter: value}
                modes = replace(self, **changes).solve()
                power, total = measure(modes)
                points.append(
                    ConvergencePoint(
                        parameter=parameter,
                        value=value.m_as("meter") if parameter == "padding" else value,
                        reliable=reliable(modes=modes) and abs(total - 1) <= 1e-5,
                        output_power=power,
                        total_power=total,
                        change=abs(power - previous),
                        weakest_match=min((match.overlap for match in modes.weak_mode_matches), default=None),
                    )
                )
                previous = power
        return ConvergenceReport(
            launch_label=launch_label,
            output_label=output_label,
            baseline_power=baseline,
            baseline_reliable=baseline_reliable,
            points=tuple(points),
            power_tolerance=power_tolerance,
        )
