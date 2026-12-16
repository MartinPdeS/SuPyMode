"""Public mode solver and one-parameter refinement studies."""

from dataclasses import dataclass, field, replace
from typing import Literal, Sequence
import numpy
from FiberFusing.taper import Taper as BundleTaper
from FiberFusing import FiberBundle
from PyFinitDiff import BoundaryValue
from PyFinitDiff.finite_difference_2D import Boundaries
from SuPyMode._adaptive import solve_adaptive
from SuPyMode._solver import _EigenmodeSolver
from SuPyMode.cross_section import CrossSection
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
    value: int
    output_power: float
    total_power: float
    change: float
    weakest_match: float | None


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

    @property
    def within_tolerance(self) -> bool:
        """Whether the last observed change of each sweep meets the tolerance."""
        final_changes = {point.parameter: point.change for point in self.points}
        return all(change <= self.power_tolerance for change in final_changes.values())


@dataclass(frozen=True, kw_only=True)
class ModeSolver:
    """Configure a transverse mode solve at a single vacuum wavelength.

    Parameters
    ----------
    cross_section : CrossSection or FiberFusing.FiberBundle
        Geometry to sample for each solve. Bundles use conservative sampling
        at the solver wavelength with zero additional padding.
    wavelength : Quantity
        Positive vacuum wavelength as a length quantity.
    boundaries : sequence of Boundaries
        Boundary conditions for each independent symmetry solve.
    resolution : int
        Transverse mesh resolution.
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
    accuracy, extrapolation_order : int, optional
        Finite difference stencil accuracy and eigenvalue extrapolation order.
    auto_label : bool, optional
        Assign physical mode labels based on boundary symmetry and ordering.
    debug_mode : int, optional
        Native solver verbosity.
    """

    cross_section: CrossSection | FiberBundle
    wavelength: Quantity
    boundaries: Sequence[Boundaries]
    resolution: int
    n_modes: int = 4
    n_extra_candidates: int = 4
    slice_algorithm: Literal["adaptive", "linear"] = "adaptive"
    n_slices: int | None = None
    adaptive_beta_tolerance: Quantity = field(default_factory=lambda: 50 / ureg.meter)
    adaptive_min_overlap: float = 0.99
    adaptive_max_slices: int | None = None
    inverse_taper_ratio_start: float = 1.0
    inverse_taper_ratio_end: float = 0.05
    accuracy: int = 2
    extrapolation_order: int = 2
    auto_label: bool = True
    debug_mode: int = 0

    def __post_init__(self):
        """Check quantities and discrete solver settings."""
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
            ("resolution", 2),
            ("n_slices", 2),
            ("n_modes", 1),
            ("n_extra_candidates", 0),
        ):
            value = getattr(self, name)
            if type(value) is not int or value < minimum:
                raise ValueError(f"{name} must be an integer of at least {minimum}.")

        if self.slice_algorithm == "adaptive" and self.adaptive_max_slices is not None and (type(self.adaptive_max_slices) is not int or self.adaptive_max_slices < self.n_slices):
            raise ValueError("adaptive_max_slices must be an integer at least as large as n_slices.")

    @property
    def resolved_cross_section(self) -> CrossSection:
        """Return the mesh builder for the current solver wavelength.

        Returns
        -------
        CrossSection
            The supplied section or a FiberFusing adapter bound to the
            vacuum wavelength. Changing the wavelength with dataclasses.replace
            therefore resamples a directly supplied bundle at the new wavelength.
        """
        if isinstance(self.cross_section, FiberBundle):
            return self.cross_section.to_supymode(wavelength=self.wavelength)
        return self.cross_section

    def solve(self) -> ModeSet:
        """Solve on a fresh mesh and return the tracked modes."""
        section = self.resolved_cross_section
        geometry = section.build_mesh(resolution=self.resolution)

        def create_solver():
            """Set up the transverse grid for a native eigensolver."""
            native = _EigenmodeSolver(
                mesh=geometry.mesh,
                x=geometry.coordinate_system.x_vector * ureg.meter,
                y=geometry.coordinate_system.y_vector * ureg.meter,
                tolerance=1e-20,
                max_iteration=5000,
                accuracy=self.accuracy,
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

        if self.slice_algorithm == "linear":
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
                native.prepare_boundary(boundaries=boundary, n_modes=self.n_modes, n_candidates=self.n_modes + self.n_extra_candidates)
                solvers.append(native)
            max_slices = self.adaptive_max_slices if self.adaptive_max_slices is not None else max(257, 2 * self.n_slices - 1)
            result = solve_adaptive(
                solvers=solvers,
                wavelength=self.wavelength,
                seed_grid=grid,
                n_modes=self.n_modes,
                beta_tolerance=self.adaptive_beta_tolerance.m_as("1 / meter"),
                min_overlap=self.adaptive_min_overlap,
                max_slices=max_slices,
                auto_label=self.auto_label,
            )
            result.solve_settings.update(
                adaptive_beta_tolerance_per_meter=self.adaptive_beta_tolerance.m_as("1 / meter"),
                adaptive_min_overlap=self.adaptive_min_overlap,
                adaptive_max_slices=max_slices,
            )
        result.solve_settings.update(
            {
                "resolution": self.resolution,
                "n_slices": self.n_slices,
                "retained_slices": len(result.model_parameters.itr_list),
                "slice_algorithm": self.slice_algorithm,
                "n_modes": self.n_modes,
                "n_extra_candidates": self.n_extra_candidates,
                "accuracy": self.accuracy,
                "extrapolation_order": self.extrapolation_order,
                "auto_label": self.auto_label,
                "eigenvalue_tolerance": 1e-20,
                "maximum_eigenvalue_iterations": 5000,
                "inverse_taper_ratio_start": self.inverse_taper_ratio_start,
                "inverse_taper_ratio_end": self.inverse_taper_ratio_end,
                "core_position_scrambling": section.core_position_scrambling,
                "index_scrambling": section.index_scrambling,
            }
        )
        result._bundle = getattr(section, "bundle", None)
        return result

    def convergence(
        self,
        *,
        taper: Taper | BundleTaper,
        launch_label: str,
        output_label: str,
        resolutions: Sequence[int] = (),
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
            "n_slices": tuple(slice_counts),
            "n_modes": tuple(mode_counts),
        }
        if not any(sweeps.values()):
            raise ValueError("Supply at least one refinement setting.")
        section = self.resolved_cross_section
        if section.core_position_scrambling or section.index_scrambling:
            raise ValueError("Disable random perturbations for a fixed-geometry convergence study.")
        validate_annotation(power_tolerance, annotation=NoUnit[Scalar, Finite, Positive], name="power_tolerance")
        for parameter, values in sweeps.items():
            ordered = (getattr(self, parameter), *values)
            if any(type(value) is not int for value in values) or any(lower >= upper for lower, upper in zip(ordered, ordered[1:])):
                raise ValueError(f"Refinements for {parameter} must increase from the baseline.")

        if isinstance(taper, BundleTaper):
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

        baseline, _ = measure(self.solve())
        points = []
        for parameter, values in sweeps.items():
            previous = baseline
            for value in values:
                modes = replace(self, **{parameter: value}).solve()
                power, total = measure(modes)
                points.append(
                    ConvergencePoint(
                        parameter=parameter,
                        value=value,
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
            points=tuple(points),
            power_tolerance=power_tolerance,
        )
