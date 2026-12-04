#!/usr/bin/env python
# -*- coding: utf-8 -*-

import logging
import pickle
from dataclasses import dataclass
from itertools import combinations, product
from pathlib import Path
from typing import List, Optional
import numpy
from scipy.integrate import solve_ivp
from scipy.interpolate import interp1d
from SuPyMode.model_parameters import ModelParameters
from SuPyMode.propagation import Propagation
from SuPyMode.supermode import SUPERMODE
from SuPyMode.superset_plots import SuperSetPlots
from SuPyMode.taper import AlphaProfile
from SuPyMode.units import (
    Finite,
    Length,
    NoUnit,
    Positive,
    Quantity,
    Scalar,
    Vector,
    unit_validator,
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
class SuperSet(SuperSetPlots):
    """
    A set of supermodes calculated for a specific optical fiber configuration.

    This class manages operations on supermodes, including sorting, plotting, and calculations
    related to fiber optics simulations.

    Parameters
    ----------
    model_parameters : ModelParameters
        Parameters defining the model for simulation.
    """

    model_parameters: ModelParameters

    def __post_init__(self):
        self._transmission_matrix = None
        self.supermodes = []
        self._weak_mode_matches: list[WeakModeMatch] = []
        itr_list = self.model_parameters.itr_list
        self._itr_to_slice = interp1d(
            itr_list,
            numpy.arange(itr_list.size),
        )

    def __setstate__(self, state):
        """Restore saved results and initialize fields absent from older supersets."""
        self.__dict__.update(state)
        self._transmission_matrix = None
        self.__dict__.setdefault("_weak_mode_matches", [])

    def __getitem__(self, idx: int) -> SUPERMODE:
        return self.supermodes[idx]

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

            setattr(self, label, self[n])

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

    def compute_coupling_factor(self, *, coupler_length: float) -> numpy.ndarray:
        """
        Compute the coupling factor defined by the derivative of the inverse taper ratio.

        Parameters
        ----------
        coupler_length : float
            Length of the coupler.

        Returns
        -------
        numpy.ndarray
            Coupling factor as a function of distance in the coupler.
        """
        dx = coupler_length / (self.model_parameters.n_slice)

        ditr = numpy.gradient(numpy.log(self.model_parameters.itr_list), axis=0)

        return ditr / dx

    def get_transmision_matrix_from_profile(
        self, *, profile: AlphaProfile, add_coupling: bool = True
    ) -> tuple:
        """
        Get the transmission matrix from the given profile.

        Parameters
        ----------
        profile : AlphaProfile
            Z-profile of the coupler.
        add_coupling : bool, optional
            Whether to add coupling to the transmission matrix (default is True).

        Returns
        -------
        tuple
            Tuple containing distance, ITR vector, and transmission matrix.
        """
        profile.initialize()

        grid = numpy.asarray(self.model_parameters.itr_list)
        profile_itr = numpy.asarray(profile.itr_list)
        lower, upper = profile_itr.min(), profile_itr.max()
        if lower < grid.min() or upper > grid.max():
            raise ValueError(
                "The entire taper profile must lie within the solved ITR range."
            )
        interior = grid[(grid > lower) & (grid < upper)]
        sub_itr_vector = numpy.unique(numpy.r_[lower, interior, upper])[::-1]
        sub_t_matrix = interp1d(grid, self.transmission_matrix)(sub_itr_vector)

        if add_coupling:
            sub_t_matrix = self.add_coupling_to_t_matrix(
                t_matrix=sub_t_matrix,
                itr_list=sub_itr_vector,
                adiabatic_factor=profile.evaluate_adiabatic_factor(itr=sub_itr_vector),
            )

        sub_distance = profile.evaluate_distance_vs_itr(sub_itr_vector)

        return sub_distance, sub_itr_vector, sub_t_matrix

    @unit_validator
    def propagate(
        self,
        *,
        profile: AlphaProfile,
        initial_amplitude: NoUnit[Vector, Finite] | None = None,
        launch: SUPERMODE | None = None,
        max_step: (
            Length[Scalar, Finite, Positive] | NoUnit[Scalar, Finite, Positive] | None
        ) = None,
        add_coupling: bool = True,
        method: str = "RK45",
        rotating_frame: bool = True,
        **kwargs: dict,
    ) -> Propagation:
        """
        Propagate the amplitudes of the supermodes in a coupler based on the given profile.

        Parameters
        ----------
        profile : AlphaProfile
            The z-profile of the coupler.
        initial_amplitude : array_like of complex, optional
            One dimensionless amplitude per mode in the current mode order.
            Supply exactly one of `initial_amplitude` and `launch`.
        launch : SUPERMODE, optional
            A mode from this solve to launch with unit amplitude. All other
            modes start at zero amplitude.
        max_step : float, optional
            The maximum step size used by the solver (default is None).
        add_coupling : bool, optional
            Whether to add coupling to the transmission matrix (default is True).
        method : str, optional
            Integration method to be used by the solver (default is 'RK45').
        rotating_frame : bool, optional
            Remove a constant common propagation constant during integration and
            restore its phase in the output. Events and custom Jacobians use
            laboratory-frame integration so callbacks receive physical amplitudes.
        **kwargs : dict
            Additional solve_ivp options. Use t_eval to select output distances in meters.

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
        if launch is not None:
            for index, mode in enumerate(self.supermodes):
                if mode is launch:
                    initial_amplitude = numpy.zeros(len(self.supermodes), dtype=complex)
                    initial_amplitude[index] = 1.0
                    break
            else:
                raise ValueError("Select a launch mode from this solved mode set.")

        if isinstance(max_step, Quantity):
            max_step = float(max_step.to("meter").magnitude)

        initial_amplitude = self.interpret_initial_input(initial_amplitude)
        sub_distance, sub_itr_vector, sub_t_matrix = (
            self.get_transmision_matrix_from_profile(
                profile=profile, add_coupling=False
            )
        )
        distance = numpy.asarray(profile.distance)
        taper_ratio = numpy.asarray(profile.itr_list)
        rotating_frame = (
            rotating_frame
            and kwargs.get("events") is None
            and kwargs.get("jac") is None
        )
        reference_beta = 0.0
        if rotating_frame:
            indices = numpy.arange(len(initial_amplitude))
            beta = sub_t_matrix[indices, indices].real
            reference_beta = (beta.min() + beta.max()) / 2
            sub_t_matrix[indices, indices] -= reference_beta
            if max_step is None:
                # Resolve local variation in the tabulated coupling coefficients.
                spacing = numpy.abs(numpy.diff(sub_distance))
                max_step = min(spacing[spacing > 0], default=distance[-1])
        elif max_step is None:
            max_step = self.model_parameters.wavelength / 200

        z_to_itr = interp1d(distance, taper_ratio)
        itr_to_t_matrix = interp1d(sub_itr_vector, sub_t_matrix)
        if add_coupling:
            normalized = self.add_coupling_to_t_matrix(
                t_matrix=numpy.zeros_like(sub_t_matrix),
                adiabatic_factor=1.0,
                itr_list=sub_itr_vector,
            )
            itr_to_coupling = interp1d(sub_itr_vector, normalized)
            # The existing coupling convention uses positive slope on the contracting half.
            slope = -numpy.diff(taper_ratio) / numpy.diff(distance)
        kwargs.setdefault("rtol", 1e-8)
        kwargs.setdefault("atol", 1e-10)

        def model(z, y):
            itr = z_to_itr(z)
            matrix = itr_to_t_matrix(itr)
            if add_coupling:
                segment = min(
                    numpy.searchsorted(distance, z, side="right") - 1, len(slope) - 1
                )
                matrix = matrix + itr_to_coupling(itr) * (slope[segment] / itr)
            return 1j * matrix @ y

        sol = solve_ivp(
            fun=model,
            y0=initial_amplitude,
            t_span=[distance[0], distance[-1]],
            method=method,
            vectorized=True,
            max_step=max_step,
            **kwargs,
        )

        if not sol.success:
            raise RuntimeError(f"Propagation failed: {sol.message}")

        if not len(sol.t):
            raise RuntimeError("Propagation returned no requested output distances.")
        amplitudes = sol.y * numpy.exp(1j * reference_beta * (sol.t - distance[0]))
        launch_power = numpy.vdot(initial_amplitude, initial_amplitude).real
        power = numpy.sum(numpy.abs(amplitudes) ** 2, axis=0)
        if not numpy.allclose(power, launch_power, rtol=1e-5, atol=0):
            logging.warning(
                "Power drift during propagation (launch power %g).", launch_power
            )

        return Propagation(
            superset=self,
            amplitudes=amplitudes,
            distance=sol.t,
            profile=profile,
            z_to_itr=z_to_itr,
        )

    def interpret_initial_input(
        self, initial_amplitude: list | SUPERMODE
    ) -> numpy.ndarray:
        """
        Interpret the initial amplitude input to ensure compatibility with the expected number of supermodes.

        Parameters
        ----------
        initial_amplitude : list or SUPERMODE
            The initial amplitude as either a list of complex numbers or a SUPERMODE object.

        Returns
        -------
        numpy.ndarray
            The initial amplitudes as a NumPy array of complex numbers.

        Raises
        ------
        ValueError
            If the length of the initial amplitude list does not match the number of supermodes.
        """
        if isinstance(initial_amplitude, SUPERMODE):
            amplitudes = initial_amplitude.amplitudes
        else:
            amplitudes = initial_amplitude

        amplitude_size = len(amplitudes)
        number_of_supermodes = len(self.supermodes)

        if amplitude_size != number_of_supermodes:
            raise ValueError(
                f"Amplitudes size: {amplitude_size} does not match with the number of supermodes: {number_of_supermodes}"
            )

        return numpy.asarray(amplitudes, dtype=complex)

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

        print(lexort_index)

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

    @parse_filename
    def save_instance(self, filename: str) -> Path:
        """
        Save the SuperSet instance as a serialized pickle file.

        Parameters
        ----------
        filename : str
            Filename for the serialized instance.

        Returns
        -------
        Path
            The path to the saved instance file.
        """
        with open(filename.with_suffix(".pickle"), "wb") as output_file:
            pickle.dump(self, output_file, pickle.HIGHEST_PROTOCOL)

        return filename

    @parse_filename
    def export_data(
        self,
        filename: str,
        mode_of_interest: list[SUPERMODE] | str = "all",
        combination: list | str = "pairs",
    ) -> Path:
        """
        Export the SuperSet data as CSV files, saving specific attributes of the modes or combinations of modes.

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
            superset=self, mode_of_interest=mode_of_interest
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
