#!/usr/bin/env python
# -*- coding: utf-8 -*-

import logging
from dataclasses import dataclass, field
from itertools import combinations, product
from pathlib import Path
from typing import List, Optional
import numpy
from SuPyMode._numerics import interp1d
from SuPyMode._longitudinal import BundleProfile, BundleTaper
from SuPyMode.grid import Mesh
from SuPyMode.ports import Port, PortTransfer
from SuPyMode.integrators import exponential_solve, solve_ivp
from SuPyMode.model_parameters import ModelParameters
from SuPyMode.propagation import ModalTransfer, ModeChannel, Propagation
from SuPyMode.supermode import SUPERMODE
from SuPyMode.mode_plots import ModeSetPlots
from SuPyMode.taper import Taper
from SuPyMode.units import (
    Finite,
    Length,
    NoUnit,
    Positive,
    Scalar,
    Vector,
    unit_validator,
    ureg,
)
from SuPyMode.utils import parse_filename


@dataclass(frozen=True, kw_only=True)
class WeakModeMatch:
    """A low-overlap assignment between adjacent taper slices.

    Parameters
    ----------
    slice_index : int
        Zero-based index of the later slice in the match.
    inverse_taper_ratio : float
        Dimensionless inverse taper ratio at that slice.
    mode : SUPERMODE
        Returned mode associated with the assignment.
    overlap : float
        Absolute eigenvector overlap used by the solver, below 0.5.
    """

    slice_index: int
    inverse_taper_ratio: float
    mode: SUPERMODE
    overlap: float


@dataclass
class ModeSet(ModeSetPlots):
    """
    A set of supermodes calculated for a specific optical fiber configuration.

    This class manages operations on supermodes, including sorting, plotting, and calculations
    related to fiber optics simulations.

    Parameters
    ----------
    model_parameters : ModelParameters
        Parameters defining the model for simulation.

    Attributes
    ----------
    grid : Mesh
        Final transverse mesh after all requested refinement passes.
    """

    model_parameters: ModelParameters
    solve_settings: dict = field(default_factory=dict)
    grid: Mesh = field(init=False, repr=False)

    def __post_init__(self):
        self._bundle = None
        self._transmission_matrix = None
        self.supermodes = []
        self._weak_mode_matches: list[WeakModeMatch] = []
        itr_list = self.model_parameters.itr_list
        self._itr_to_slice = interp1d(
            itr_list,
            numpy.arange(itr_list.size),
        )

    def __getitem__(self, index: int) -> SUPERMODE:
        """Return the mode at an index in the current basis."""
        return self.supermodes[index]

    def __len__(self) -> int:
        """Return the number of retained modes."""
        return len(self.supermodes)

    def by_label(self, label: str) -> SUPERMODE:
        """Return the unique solved mode with the given label.

        Parameters
        ----------
        label : str
            Exact, case-sensitive label of a mode in this result.

        Returns
        -------
        SUPERMODE
            The mode object from this solve.

        Raises
        ------
        KeyError
            No mode has the given label.
        ValueError
            Several modes share the label. Select the intended mode by index.
        """
        matches = [mode for mode in self.supermodes if mode.label == label]
        if not matches:
            raise KeyError(f"No solved mode has label {label!r}.")
        if len(matches) > 1:
            raise ValueError(f"Multiple solved modes have label {label!r}. Select a mode by index.")
        return matches[0]

    @property
    def fundamental_supermodes(self) -> list[SUPERMODE]:
        """
        Returns the fundamental supermodes based on the highest beta values and minimal spatial overlap.

        Returns
        -------
        list of SUPERMODE
            A list of fundamental supermodes.
        """
        return self.get_fundamental_supermodes(tolerance=1e-2)

    @property
    def non_fundamental_supermodes(self) -> list[SUPERMODE]:
        """
        Returns the non-fundamental supermodes based on the specified spatial overlap tolerance.

        Returns
        -------
        list of SUPERMODE
            A list of non-fundamental supermodes.
        """
        return self.get_non_fundamental_supermodes(tolerance=1e-2)

    @property
    def transmission_matrix(self) -> numpy.ndarray:
        """
        Returns the supermode transmission matrix.

        Returns
        -------
        numpy.ndarray
            The transmission matrix for the supermodes.
        """
        if self._transmission_matrix is None:
            self.compute_transmission_matrix()

        return self._transmission_matrix

    def itr_to_slice(self, itr_list: list[float]) -> list[int]:
        """
        Convert ITR values to corresponding slice numbers.

        Parameters
        ----------
        itr_list : list of float
            Inverse taper ratio values.

        Returns
        -------
        list of int
            List of slice numbers corresponding to the ITR values.
        """
        itr_list = numpy.asarray(itr_list)

        return numpy.floor(self._itr_to_slice(itr_list)).astype(int)

    @property
    def weak_mode_matches(self) -> tuple[WeakModeMatch, ...]:
        """Return weak assignments from the boundary solves included in this result.

        Returns
        -------
        tuple of WeakModeMatch
            Matches with absolute overlap below 0.5, in solve and slice order.
        """
        return tuple(self._weak_mode_matches)

    def tracking_overlaps(self, *, modes: list) -> tuple[numpy.ndarray, numpy.ndarray]:
        """Measure continuity of modes from one boundary solve on the solver grid.

        Parameters
        ----------
        modes : list
            Tracked modes, including all members of the subspace of interest.

        Returns
        -------
        matched : numpy.ndarray
            Absolute normalized overlaps of shape (number of modes, number of slices).
        subspace : numpy.ndarray
            Cosine of the largest principal angle between adjacent subspaces.
            One indicates identical spans even when individual fields rotate.
            Both outputs contain NaN at the first slice, which has no predecessor.
        """
        if not modes or len({mode.solver_number for mode in modes}) != 1:
            raise ValueError("Select modes from a single boundary solve.")
        if hasattr(modes[0], "basis"):
            mass = modes[0].basis.mass
            if any(mode.basis is not modes[0].basis for mode in modes):
                raise ValueError("Tracking requires a common finite element mesh.")
            ratios = self.model_parameters.itr_list
            matched = numpy.full((len(modes), len(ratios)), numpy.nan)
            subspace = numpy.full(len(ratios), numpy.nan)
            previous = None
            for index, ratio in enumerate(ratios):
                vectors = numpy.column_stack([mode.fields[:, index] for mode in modes]) * ratio
                if previous is not None:
                    overlaps = previous.T @ (mass @ vectors)
                    matched[:, index] = numpy.abs(overlaps.diagonal())
                    subspace[index] = numpy.clip(numpy.linalg.svd(overlaps, compute_uv=False)[-1], 0, 1)
                previous = vectors
            return matched, subspace
        fields = [
            mode.field.data.reshape(len(self.model_parameters.itr_list), -1)
            for mode in modes
        ]
        matched = numpy.full(
            (len(modes), len(self.model_parameters.itr_list)), numpy.nan
        )
        subspace = numpy.full(matched.shape[1], numpy.nan)
        previous_vectors = previous_basis = None
        for index, columns in enumerate(zip(*fields)):
            vectors = numpy.column_stack(columns)
            norms = numpy.linalg.norm(vectors, axis=0)
            if numpy.any(norms == 0):
                raise ValueError("Mode tracking requires nonzero fields.")
            vectors /= norms
            basis, triangular = numpy.linalg.qr(vectors)
            if numpy.linalg.matrix_rank(triangular) < len(modes):
                raise ValueError("Selected modes must be linearly independent.")
            if previous_basis is not None:
                matched[:, index] = numpy.abs(
                    (previous_vectors.conj() * vectors).sum(axis=0)
                )
                singular = numpy.linalg.svd(
                    previous_basis.conj().T @ basis, compute_uv=False
                )
                subspace[index] = numpy.clip(singular[-1], 0, 1)
            previous_vectors, previous_basis = vectors, basis
        return matched, subspace

    def get_fundamental_supermodes(self, *, tolerance: float = 0.1) -> list[SUPERMODE]:
        """
        Returns a list of fundamental supermodes with the highest propagation constant values and minimal spatial overlap.

        Parameters
        ----------
        tolerance : float, optional
            Tolerance for spatial overlap (default is 0.1).

        Returns
        -------
        list of SUPERMODE
            List of fundamental supermodes.
        """
        candidates = sorted(self.supermodes, key=lambda mode: mode.get_betas()[-1], reverse=True)
        if not candidates:
            return []
        fundamental_supermodes = [candidates[0]]

        def absolute_overlap(mode_0: SUPERMODE, mode_1: SUPERMODE) -> float:
            if hasattr(mode_0, "basis"):
                return float(abs(mode_0.fields[:, 0]) @ (mode_0.basis.mass @ abs(mode_1.fields[:, 0]))
                             * self.model_parameters.itr_list[0]**2)
            field_0 = numpy.abs(mode_0.field.data[0])
            norm_0 = field_0.sum()
            field_0 /= numpy.sqrt(norm_0)

            field_1 = numpy.abs(mode_1.field.data[0])
            norm_1 = field_1.sum()
            field_1 /= numpy.sqrt(norm_1)

            overlap = numpy.sum(field_0 * field_1)

            return overlap

        for mode_0 in candidates[1:]:
            abs_overlap = [
                absolute_overlap(mode_0, mode_1) for mode_1 in fundamental_supermodes
            ]

            abs_overlaps = numpy.asarray(abs_overlap)

            if numpy.any(abs_overlaps > tolerance):
                continue

            fundamental_supermodes.append(mode_0)

        return fundamental_supermodes

    def get_non_fundamental_supermodes(
        self, *, tolerance: float = 0.1
    ) -> list[SUPERMODE]:
        """
        Returns a list of non-fundamental supermodes that do not overlap with the fundamental modes.

        Parameters
        ----------
        tolerance : float, optional
            Tolerance for spatial overlap (default is 0.1).

        Returns
        -------
        list of SUPERMODE
            List of non-fundamental supermodes.
        """
        fundamental = self.get_fundamental_supermodes(tolerance=tolerance)
        return [mode for mode in self.supermodes if mode not in fundamental]

    def get_mode_solver_classification(self) -> list[list[SUPERMODE]]:
        """
        Returns a list of modes classified by solver number.

        Returns
        -------
        list of list of SUPERMODE
            List of lists containing modes classified by solver number.
        """
        solver_numbers = [mode.solver_number for mode in self]

        number_of_solvers = len(set(solver_numbers))

        mode_solver_array = [[] for i in range(number_of_solvers)]

        for mode in self:
            mode_solver_array[mode.solver_number].append(mode)

        return mode_solver_array

    def label_supermodes(self, *label_list) -> None:
        """
        Assign labels to the supermodes.

        Parameters
        ----------
        label_list : tuple
            Labels to assign to the supermodes.
        """
        for n, label in enumerate(label_list):
            self[n].label = label


    def reset_labels(self) -> None:
        """
        Reset labels for all supermodes to default values.
        """
        for n, super_mode in enumerate(self.supermodes):
            super_mode.label = f"mode_{n}"

    def compute_transmission_matrix(self) -> None:
        """
        Calculate the transmission matrix including only the propagation constant.
        """
        shape = [
            len(self.supermodes),
            len(self.supermodes),
            len(self.model_parameters.itr_list),
        ]

        self._transmission_matrix = numpy.zeros(shape)

        for mode in self.supermodes:
            self._transmission_matrix[mode.mode_number, mode.mode_number, :] = (
                mode.beta.data
            )

    def add_coupling_to_t_matrix(
        self, *, t_matrix: numpy.ndarray, adiabatic_factor: numpy.ndarray, itr_list=None
    ) -> numpy.ndarray:
        """
        Add coupling coefficients to the transmission matrix.

        Parameters
        ----------
        t_matrix : numpy.ndarray
            Transmission matrix to which coupling values are added.
        adiabatic_factor : numpy.ndarray
            Longitudinal coupling factor at each requested slice.
        itr_list : array-like, optional
            Interpolate coupling to these inverse taper ratios. When omitted,
            use the first slices of the solver grid.

        Returns
        -------
        numpy.ndarray
            Updated transmission matrix with coupling values.
        """
        size = t_matrix.shape[-1]

        t_matrix = t_matrix.astype(complex)

        for mode_0, mode_1 in combinations(self.supermodes, 2):
            values = mode_0.normalized_coupling.get_values(mode_1)
            if itr_list is None:
                values = values[:size]
            else:
                values = interp1d(self.model_parameters.itr_list, values)(itr_list)
            coupling = values * adiabatic_factor

            t_matrix[mode_0.mode_number, mode_1.mode_number, :] = -coupling
            t_matrix[mode_1.mode_number, mode_0.mode_number, :] = +coupling

        if numpy.isnan(t_matrix).any():
            raise ValueError("Nan values detected in transmission matrix.")
        if numpy.isinf(t_matrix).any():
            raise ValueError(
                "Inf values detected in transmission matrix, verify that there is no hybrid mode in the computation."
            )

        return t_matrix

    @unit_validator
    def compute_coupling_factor(self, *, coupler_length: Length[Scalar, Finite, Positive]) -> numpy.ndarray:
        """
        Compute the coupling factor defined by the derivative of the inverse taper ratio.

        Parameters
        ----------
        coupler_length : Quantity
            Positive coupler length.

        Returns
        -------
        numpy.ndarray
            Coupling factor in inverse metres for an inverse taper ratio ramp linear in distance.
        """
        ratios = numpy.asarray(self.model_parameters.itr_list)
        distance = (ratios - ratios[0]) / (ratios[-1] - ratios[0]) * coupler_length.m_as("meter")
        return numpy.gradient(numpy.log(ratios), distance)

    def _resolve_profile(self, *, taper):
        """Return a sampled profile compatible with this modal basis."""
        if isinstance(taper, BundleTaper):
            if self._bundle is not None and taper.bundle != self._bundle:
                raise ValueError("Use the FiberBundle that supplied the solved cross-section.")
            return BundleProfile(taper=taper)
        if not isinstance(taper, BundleProfile):
            taper.initialize()
        return taper

    def sample_coupled_mode_operator(
        self, *, taper: Taper | BundleTaper, add_coupling: bool = True
    ) -> tuple:
        """
        Get the transmission matrix from the given taper.

        Parameters
        ----------
        taper : Taper or FiberFusing.taper.Taper
            Z-taper of the coupler.
        add_coupling : bool, optional
            Whether to add coupling to the transmission matrix (default is True).

        Returns
        -------
        tuple
            Tuple containing distance, ITR vector, and transmission matrix.
        """
        taper = self._resolve_profile(taper=taper)

        grid = numpy.asarray(self.model_parameters.itr_list)
        profile_itr = numpy.asarray(taper.itr_list)
        lower, upper = profile_itr.min(), profile_itr.max()
        tolerance = 32 * numpy.finfo(float).eps * numpy.max(numpy.abs(grid)) if isinstance(taper, BundleProfile) else 0
        if lower < grid.min() - tolerance or upper > grid.max() + tolerance:
            raise ValueError(
                "The entire taper must lie within the solved ITR range."
            )
        if isinstance(taper, BundleProfile):
            distance = taper.crossings(grid=grid)
            ratios = numpy.clip(taper.ratio(distance), grid.min(), grid.max())
            matrix = interp1d(grid, self.transmission_matrix)(ratios)
            if add_coupling:
                matrix = self.add_coupling_to_t_matrix(t_matrix=matrix, itr_list=ratios,
                                                        adiabatic_factor=-taper.gradient(distance)/ratios)
            return distance, ratios, matrix
        interior = grid[(grid > lower) & (grid < upper)]
        sub_itr_vector = numpy.unique(numpy.r_[lower, interior, upper])[::-1]
        sub_t_matrix = interp1d(grid, self.transmission_matrix)(sub_itr_vector)

        if add_coupling:
            sub_t_matrix = self.add_coupling_to_t_matrix(
                t_matrix=sub_t_matrix,
                itr_list=sub_itr_vector,
                adiabatic_factor=taper.evaluate_adiabatic_factor(itr=sub_itr_vector),
            )

        sub_distance = taper.evaluate_distance_vs_itr(sub_itr_vector)

        return sub_distance, sub_itr_vector, sub_t_matrix

    @unit_validator
    def propagate(
        self,
        *,
        taper: Taper | BundleTaper,
        initial_amplitude: NoUnit[Vector, Finite] | None = None,
        launch: SUPERMODE | Port | None = None,
        max_step: Length[Scalar, Finite, Positive] | None = None,
        first_step: Length[Scalar, Finite, Positive] | None = None,
        t_eval: Length[Vector, Finite] | None = None,
        add_coupling: bool = True,
        method: str = "RK45",
        rotating_frame: bool = True,
        **kwargs: dict,
    ) -> Propagation:
        """
        Propagate the amplitudes of the supermodes in a coupler based on the given taper.

        Parameters
        ----------
        taper : Taper or FiberFusing.taper.Taper
            The z-taper of the coupler.
        initial_amplitude : array_like of complex, optional
            One dimensionless amplitude per mode in the current mode order.
            Supply exactly one of `initial_amplitude` and `launch`.
        launch : SUPERMODE or Port, optional
            A mode from this solve to launch with unit amplitude. All other
            modes start at zero amplitude.
        max_step : Quantity, optional
            Maximum integration step as a positive length.
        first_step : Quantity, optional
            Initial integration step as a positive length.
        t_eval : Quantity, optional
            One-dimensional array of output distances as a length quantity.
        add_coupling : bool, optional
            Whether to add coupling to the transmission matrix (default is True).
        method : str, optional
            Use RK45, midpoint, magnus4 or adaptive_magnus.
        rotating_frame : bool, optional
            Remove a constant common propagation constant during integration and
            restore its phase in the output. Events and custom Jacobians use
            laboratory-frame integration so callbacks receive physical amplitudes.
        **kwargs : dict
            Relative and absolute integration tolerances (rtol, atol).

        Returns
        -------
        Propagation
            A Propagation object containing the results of the propagation.

        Raises
        ------
        ValueError
            Both launch inputs or neither input were supplied, or the launch
            mode is absent from this solved mode set.
        """
        if (initial_amplitude is None) == (launch is None):
            raise ValueError("Supply exactly one of launch and initial_amplitude.")
        if isinstance(launch, Port):
            profile = self._resolve_profile(taper=taper)
            initial_amplitude = launch.project(modes=self, ratio=profile.itr_list[0])
        elif launch is not None:
            for index, mode in enumerate(self.supermodes):
                if mode is launch:
                    initial_amplitude = numpy.zeros(len(self.supermodes), dtype=complex)
                    initial_amplitude[index] = 1.0
                    break
            else:
                raise ValueError("Select a launch mode from this solved mode set.")

        max_step_meters = max_step.m_as("meter") if max_step is not None else None
        if first_step is not None:
            kwargs["first_step"] = first_step.m_as("meter")
        if t_eval is not None:
            output_distances = t_eval.m_as("meter")
            if numpy.iscomplexobj(output_distances):
                raise ValueError("t_eval must contain real distances.")
            kwargs["t_eval"] = output_distances

        initial_amplitude = numpy.asarray(initial_amplitude, dtype=complex)
        if initial_amplitude.shape != (len(self.supermodes),):
            raise ValueError(f"Provide one initial amplitude per mode ({len(self.supermodes)} total).")
        source_taper = taper
        taper = self._resolve_profile(taper=taper)
        sub_distance, sub_itr_vector, sub_t_matrix = (
            self.sample_coupled_mode_operator(
                taper=taper, add_coupling=False
            )
        )
        if isinstance(taper, BundleProfile):
            # A single ITR can occur on the way down, along a waist and on the return.
            grid = numpy.asarray(self.model_parameters.itr_list)
            inside = grid[(grid > taper.itr_list.min()) & (grid < taper.itr_list.max())]
            sub_itr_vector = numpy.unique(numpy.clip(numpy.r_[inside, taper.itr_list], grid.min(), grid.max()))
            if sub_itr_vector.size == 1:
                sub_itr_vector = grid
            sub_t_matrix = interp1d(grid, self.transmission_matrix)(sub_itr_vector)

        distance = numpy.asarray(taper.distance)
        taper_ratio = numpy.asarray(taper.itr_list)
        reference_beta = 0.0
        if rotating_frame:
            indices = numpy.arange(len(initial_amplitude))
            beta = sub_t_matrix[indices, indices].real
            reference_beta = (beta.min() + beta.max()) / 2
            sub_t_matrix[indices, indices] -= reference_beta
            if max_step_meters is None:
                # Resolve local variation in the tabulated coupling coefficients.
                spacing = numpy.abs(numpy.diff(sub_distance))
                max_step_meters = min(spacing[spacing > 0], default=distance[-1])
        elif max_step_meters is None:
            max_step_meters = self.model_parameters.wavelength / 200

        if isinstance(taper, BundleProfile):
            # Resolve short shoulders even when no interior modal samples fall inside them.
            max_step_meters = min(max_step_meters, numpy.min(numpy.diff(taper.distance)) / 12)
        z_to_itr = taper.ratio if isinstance(taper, BundleProfile) else interp1d(distance, taper_ratio)
        itr_bounds = sub_itr_vector.min(), sub_itr_vector.max()
        itr_to_t_matrix = interp1d(sub_itr_vector, sub_t_matrix)
        if add_coupling:
            normalized = self.add_coupling_to_t_matrix(
                t_matrix=numpy.zeros_like(sub_t_matrix),
                adiabatic_factor=1.0,
                itr_list=sub_itr_vector,
            )
            itr_to_coupling = interp1d(sub_itr_vector, normalized)
            # The existing coupling convention uses positive slope on the contracting half.
            if not isinstance(taper, BundleProfile):
                slope = -numpy.diff(taper_ratio) / numpy.diff(distance)
        kwargs.setdefault("rtol", 1e-8)
        kwargs.setdefault("atol", 1e-10)

        def generator(z):
            itr = z_to_itr(z)
            if isinstance(taper, BundleProfile):
                itr = numpy.clip(itr, *itr_bounds)
            matrix = itr_to_t_matrix(itr)
            if add_coupling:
                if isinstance(taper, BundleProfile):
                    contraction = -taper.gradient(z)
                else:
                    segment = min(numpy.searchsorted(distance, z, side="right") - 1, len(slope) - 1)
                    contraction = slope[segment]
                matrix = matrix + itr_to_coupling(itr) * (contraction / itr)
            return 1j * matrix

        simultaneous = kwargs.pop("_all_launches", False)
        initial = numpy.eye(len(self), dtype=complex) if simultaneous else initial_amplitude

        def model(z, y):
            operator = generator(z)
            if simultaneous:
                return (operator @ y.reshape(len(self), len(self))).ravel()
            return operator @ y

        if method in ("midpoint", "magnus4", "adaptive_magnus"):
            if first_step is not None:
                raise ValueError("first_step applies only to RK45.")
            sol = exponential_solve(
                generator=generator, initial=initial, knots=numpy.union1d(distance, sub_distance),
                method=method, max_step=max_step_meters, **kwargs,
            )
        else:
            sol = solve_ivp(
                fun=model, y0=initial.ravel(), knots=distance if add_coupling else (), t_span=[distance[0], distance[-1]],
                method=method, vectorized=not simultaneous, max_step=max_step_meters, **kwargs,
            )

        if not sol.success:
            raise RuntimeError(f"Propagation failed: {sol.message}")

        if not len(sol.t):
            raise RuntimeError("Propagation returned no requested output distances.")
        amplitudes = sol.y * numpy.exp(1j * reference_beta * (sol.t - distance[0]))
        if simultaneous:
            return amplitudes[:, -1].reshape(len(self), len(self))
        launch_power = numpy.vdot(initial_amplitude, initial_amplitude).real
        power = numpy.sum(numpy.abs(amplitudes) ** 2, axis=0)
        if not numpy.allclose(power, launch_power, rtol=1e-5, atol=0):
            logging.warning(
                "Power drift during propagation (launch power %g).", launch_power
            )

        return Propagation(
            launch_power=float(launch_power),            mode_set=self,
            amplitudes=amplitudes,
            distance=sol.t * ureg.meter,
            taper=source_taper,
            z_to_itr=z_to_itr,
        )

    def _sort_modes(self, ordering_keys) -> List[SUPERMODE]:
        """
        Sort supermodes using specified keys provided as tuples in `ordering_keys`.

        Parameters
        ----------
        ordering_keys : tuple
            Tuple containing keys to sort by.

        Returns
        -------
        list of SUPERMODE
            Sorted list of supermodes.
        """
        order = numpy.lexsort(ordering_keys)
        sorted_supermodes = [self.supermodes[idx] for idx in order]
        for i, supermode in enumerate(sorted_supermodes):
            supermode.mode_number = i
        self._transmission_matrix = None
        return sorted_supermodes

    def sort_modes_by_beta(self) -> None:
        """
        Sort supermodes in descending order of their propagation constants (beta).
        """
        lexort_index = ([-mode.get_betas()[-1] for mode in self.supermodes],)

        self.all_supermodes = self._sort_modes(lexort_index)

    def sort_modes(
        self, sorting_method: str = "beta", keep_only: Optional[int] = None
    ) -> None:
        """
        Sort supermodes according to the specified method, optionally limiting the number of modes retained.

        Parameters
        ----------
        sorting_method : str, optional
            Sorting method to use, either "beta" or "symmetry+beta" (default is "beta").
        keep_only : int, optional
            Number of supermodes to retain after sorting (default is None).

        Raises
        ------
        ValueError
            If an unrecognized sorting method is provided.
        """
        match sorting_method.lower():
            case "beta":
                self.sort_modes_by_beta()
            case "symmetry+beta":
                self.sort_modes_by_solver_and_beta()
            case _:
                raise ValueError(
                    f"Unrecognized sorting method: {sorting_method}, accepted values are ['beta', 'symmetry+beta']"
                )

        self.supermodes = (
            self.all_supermodes[:keep_only]
            if keep_only is not None
            else self.all_supermodes
        )

    def sort_modes_by_solver_and_beta(self) -> None:
        """
        Sort supermodes primarily by solver number and secondarily by descending propagation constant (beta).
        """
        lexort_index = (
            [mode.solver_number for mode in self.supermodes],
            [-mode.beta.data[-1] for mode in self.supermodes],
        )

        self.all_supermodes = self._sort_modes(lexort_index)

    def is_compute_compatible(self, pair_of_mode: tuple) -> bool:
        """
        Determine whether the specified pair of modes is compatible for computation.

        Parameters
        ----------
        pair_of_mode : tuple
            The pair of modes to be checked.

        Returns
        -------
        bool
            True if the pair of modes is compatible for computation, False otherwise.
        """
        mode_0, mode_1 = pair_of_mode
        return mode_0.is_computation_compatible(mode_1)

    def remove_duplicate_combination(self, supermodes_list: list) -> list[SUPERMODE]:
        """
        Remove duplicate combinations from the mode combination list irrespective of the order.

        Parameters
        ----------
        supermodes_list : list of tuple
            List of mode combinations.

        Returns
        -------
        list of tuple
            Reduced list of unique supermode combinations.
        """
        output_list = []

        for mode0, mode1 in supermodes_list:
            if (mode0, mode1) not in output_list and (mode1, mode0) not in output_list:
                output_list.append((mode0, mode1))

        return output_list

    def interpret_combination(self, mode_of_interest: list, combination: str) -> set:
        """
        Interpret user input for mode selection and return the combination of modes to consider.

        Parameters
        ----------
        mode_of_interest : list
            List of modes of interest.
        combination : str
            Mode selection method ('pairs' or 'specific').

        Returns
        -------
        set of tuple
            Set of mode combinations.
        """
        self.test_valid_input(
            variable_name="combination",
            user_input=combination,
            valid_inputs=["pairs", "specific"],
        )

        match combination:
            case "pairs":
                mode_combinations = product(mode_of_interest, mode_of_interest)
            case "specific":
                mode_combinations = product(mode_of_interest, self.supermodes)

        mode_combinations = filter(self.is_compute_compatible, mode_combinations)

        mode_combinations = self.remove_duplicate_combination(mode_combinations)

        return set(mode_combinations)

    def save(self, *, filename: Path | str) -> Path:
        """Save the solved fields and settings in a versioned NumPy archive."""
        from SuPyMode._mode_archive import save_modes

        if self.solve_settings.get("storage") in ("streaming","checkpoints","observables"):
            raise ValueError("Archive export requires full fields. Use to_xarray for observables.")
        return save_modes(mode_set=self, filename=filename)

    @classmethod
    def load(cls, *, filename: Path | str) -> "ModeSet":
        """Load a versioned archive and reconstruct a propagatable mode set."""
        from SuPyMode._mode_archive import load_modes

        try:
            return load_modes(mode_set_type=cls, filename=filename)
        except (AttributeError, KeyError, TypeError, OverflowError) as error:
            raise ValueError("Malformed SuPyMode mode archive.") from error

    def to_xarray(self, *, include_fields=False):
        """Return labelled modal observables and optional Cartesian fields."""
        from SuPyMode.storage import dataset
        return dataset(modes=self, include_fields=include_fields)

    def validate(self, **options):
        """Check eigenpair residuals, orthogonality, tracking and optional propagation power."""
        from SuPyMode.validation import assess
        return assess(modes=self, **options)

    def port_transfer(self, *, taper, inputs, outputs, **options):
        """Project the modal transfer onto ordered spatial input and output ports."""
        profile = self._resolve_profile(taper=taper)
        inputs, outputs = tuple(inputs), tuple(outputs)
        launch = numpy.column_stack([port.project(modes=self, ratio=profile.itr_list[0]) for port in inputs])
        collect = numpy.column_stack([port.project(modes=self, ratio=profile.itr_list[-1]) for port in outputs])
        matrix = self.transfer_matrix(taper=profile, **options).amplitudes
        return PortTransfer(amplitudes=collect.conj().T @ matrix @ launch, inputs=inputs, outputs=outputs)

    def transfer_matrix(
        self, *, taper: Taper | BundleTaper, add_coupling: bool = True,
        max_step: Length[Scalar, Finite, Positive] | None = None,
        method: str = "RK45", rtol: float = 1e-8, atol: float = 1e-10,
    ) -> ModalTransfer:
        """Integrate all modal launches together and return the final amplitudes.

        Parameters
        ----------
        taper : Taper or FiberFusing.taper.Taper
            Longitudinal taper used for every launch.
        add_coupling : bool, optional
            Include coupling between compatible modes.
        max_step : Quantity, optional
            Maximum longitudinal integration step as a length quantity.
        method : str, optional
            Integration method.
        rtol, atol : float, optional
            Relative and absolute integration tolerances.

        Returns
        -------
        ModalTransfer
            Complex amplitudes indexed by output mode first and input mode
            second. Includes only the retained modal basis.
        """
        if not self.supermodes:
            raise ValueError("A modal transfer matrix requires at least one solved mode.")
        taper = self._resolve_profile(taper=taper)
        endpoint = ureg.Quantity([taper.distance[-1]], "meter")
        basis = tuple(
            ModeChannel(label=mode.label, mode_number=mode.mode_number, solver_number=mode.solver_number)
            for mode in self.supermodes
        )
        amplitudes = self.propagate(
            taper=taper, launch=self[0], t_eval=endpoint, _all_launches=True,
            add_coupling=add_coupling, max_step=max_step, method=method, rtol=rtol, atol=atol,
        )
        return ModalTransfer(amplitudes=amplitudes, output_modes=basis, input_modes=basis)

    @parse_filename
    def export_data(
        self,
        filename: str,
        mode_of_interest: list[SUPERMODE] | str = "all",
        combination: list | str = "pairs",
    ) -> Path:
        """
        Export the ModeSet data as CSV files, saving specific attributes of the modes or combinations of modes.

        Parameters
        ----------
        filename : str
            The directory where the files will be saved.
        mode_of_interest : list, optional
            List of modes to be exported (default is 'all').
        combination : list, optional
            List of mode combinations to be exported (default is None).

        Returns
        -------
        Path
            The path to the directory where the files were saved.
        """
        mode_of_interest = self.interpret_mode_of_interest(
            mode_set=self, mode_of_interest=mode_of_interest
        )

        combination = self.interpret_combination(
            mode_of_interest=mode_of_interest, combination=combination
        )

        # Create the directory if it doesn't exist
        output_dir = Path(filename)
        output_dir.mkdir(parents=True, exist_ok=True)

        def _export_single_data(attribute_name: str):
            """Helper function to export data for a single attribute for all modes of interest."""
            for mode in mode_of_interest:
                data = getattr(mode, attribute_name).data
                sub_filename = output_dir / f"{attribute_name}_{mode.label}".replace(
                    "}", ""
                ).replace("{", "")
                data = numpy.vstack([self.model_parameters.itr_list, data])
                numpy.savetxt(
                    fname=sub_filename.with_suffix(".csv"),
                    X=data,
                    delimiter=",",
                    header=f"ITR, {attribute_name}",
                )

        def _export_combination_data(attribute_name: str):
            """Helper function to export data for a single attribute for all combinations of modes."""
            for mode_0, mode_1 in combination:
                data = getattr(mode_0, attribute_name).get_values(
                    other_supermode=mode_1
                )
                sub_filename = (
                    output_dir
                    / f"{attribute_name}_{mode_0.label}_{mode_1.label}".replace(
                        "}", ""
                    ).replace("{", "")
                )
                data = numpy.vstack([self.model_parameters.itr_list, data])
                numpy.savetxt(
                    fname=sub_filename.with_suffix(".csv"),
                    X=data,
                    delimiter=",",
                    header=f"ITR, {attribute_name}",
                )

        # Export single-mode attributes
        _export_single_data("index")
        _export_single_data("beta")
        _export_single_data("eigenvalue")

        # Export combination-mode attributes
        _export_combination_data("adiabatic")
        _export_combination_data("beating_length")
        _export_combination_data("normalized_coupling")
