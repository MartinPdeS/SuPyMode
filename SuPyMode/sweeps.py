"""Tracked scalar spectra, using OptiFEM for wavelength derivatives."""

from dataclasses import dataclass, replace
from functools import cached_property
import numpy as np
from SuPyMode._numerics import interp1d
from SuPyMode.eigensolver import _match_modes
from SuPyMode.units import ureg, validate_quantity
from SuPyMode.validation import reliable


@dataclass(frozen=True, kw_only=True)
class WavelengthSweep:
    """Reevaluate dispersive geometry at increasing vacuum wavelengths.

    Parameters
    ----------
    solver : ModeSolver
        Geometry and ratio range shared by all solves.
    wavelengths : Quantity
        Increasing vector of at least three positive lengths.
    minimum_overlap : float
        Reject ambiguous launch-plane assignments below this threshold.
    """

    solver: object
    wavelengths: object
    minimum_overlap: float = 0.5

    def solve(self):
        """Match neighbouring launch fields within each symmetry sector."""
        validate_quantity(self.wavelengths, name="wavelengths", unit="meter", registry=ureg)
        waves = np.asarray(self.wavelengths.m_as("meter"))
        if (
            waves.ndim != 1
            or len(waves) < 3
            or not np.isfinite(waves).all()
            or waves.min() <= 0
            or np.any(np.diff(waves) <= 0)
        ):
            raise ValueError("Supply at least three increasing positive wavelengths.")
        if not 0 <= self.minimum_overlap <= 1:
            raise ValueError("Invalid tracking threshold.")
        if any(
            getattr(self.solver.cross_section, name, 0)
            for name in ("core_position_scrambling", "index_scrambling")
        ):
            raise ValueError("A spectral sweep needs a fixed geometry.")
        results = []
        orders = []
        scores = []
        for wave in waves:
            modes = replace(self.solver, wavelength=wave * ureg.meter).solve()
            if not reliable(modes=modes):
                raise ValueError(f"Unreliable longitudinal solve at {wave:g} m.")
            if results:
                previous = results[-1]
                for axis in ("x", "y"):
                    if not np.array_equal(getattr(previous.grid, axis), getattr(modes.grid, axis)):
                        raise ValueError("Spectral matching needs common display coordinates.")
                order = np.empty(len(modes), int)
                score = np.empty(len(modes))
                for sector in {mode.solver_number for mode in modes}:
                    rows = [i for i, index in enumerate(orders[-1]) if previous[index].solver_number == sector]
                    columns = [i for i, mode in enumerate(modes) if mode.solver_number == sector]
                    left = [previous[orders[-1][i]] for i in rows]
                    right = [modes[i] for i in columns]
                    if (
                        modes.grid.cells is not None
                        and np.array_equal(modes.grid.points, previous.grid.points)
                        and np.array_equal(modes.grid.cells, previous.grid.cells)
                    ):
                        a, b = (np.column_stack([mode.fields[:, 0] for mode in group]) for group in (left, right))
                        overlap = a.T @ (right[0].basis.mass @ b) * modes.model_parameters.itr_list[0] ** 2
                    else:
                        a, b = (_samples(group) for group in (left, right))
                        overlap = a.T @ b
                    chosen = np.asarray(_match_modes(overlap), int)
                    order[rows] = np.array(columns)[chosen]
                    score[rows] = abs(overlap[np.arange(len(rows)), chosen])
                if score.min() < self.minimum_overlap:
                    raise ValueError(f"Ambiguous wavelength assignment at {wave:g} m. Decrease spacing.")
            else:
                order = np.arange(len(modes))
                score = np.ones(len(modes))
            results.append(modes)
            orders.append(order)
            scores.append(score)
        return Spectrum(
            wavelengths=waves, solutions=tuple(results), orders=np.stack(orders), overlaps=np.stack(scores)
        )


def _samples(group):
    """Use normalized Cartesian samples if adaptive meshes differ."""
    columns = np.column_stack(
        [mode.field.get_field(slice_number=0, add_symmetries=False).ravel() for mode in group]
    )
    return columns / np.linalg.norm(columns, axis=0)


@dataclass(frozen=True, kw_only=True)
class Spectrum:
    """Tracked arrays ordered by wavelength in metres, mode and common taper ratio."""

    wavelengths: np.ndarray
    solutions: tuple
    orders: np.ndarray
    overlaps: np.ndarray

    @cached_property
    def ratios(self):
        """Return the common ordered union of retained ratios."""
        values = np.unique(np.concatenate([m.model_parameters.itr_list for m in self.solutions]))
        return values[::-1] if self.solutions[0].model_parameters.itr_list[0] == values[-1] else values

    @cached_property
    def effective_index(self):
        """Return dimensionless phase indices interpolated onto common ratios."""
        return np.stack(
            [
                interp1d(m.model_parameters.itr_list, np.stack([m[i].index.data for i in order]))(self.ratios)
                for m, order in zip(self.solutions, self.orders, strict=True)
            ]
        )

    def _derivative(self, operation):
        values = self.effective_index
        return operation(wavelengths=self.wavelengths, effective_indices=values.reshape(len(values), -1)).reshape(
            values.shape
        )

    @cached_property
    def group_index(self):
        """Return dimensionless group indices."""
        from OptiFEM import group_index

        return self._derivative(group_index)

    @cached_property
    def dispersion(self):
        """Return chromatic dispersion in seconds per square metre."""
        from OptiFEM import chromatic_dispersion

        return self._derivative(chromatic_dispersion)

    def coupling_length(self, *, first=0, second=1):
        """Return half the local beat length in metres for two distinct branches.

        This equals the complete transfer length only in a phase-matched,
        symmetric two-mode coupler. An exact degeneracy returns infinity.
        """
        if first == second:
            raise ValueError("Choose distinct branches.")
        gap = abs(self.effective_index[:, first] - self.effective_index[:, second])
        return np.divide(self.wavelengths[:, None], 2 * gap, out=np.full_like(gap, np.inf), where=gap != 0)

    def differential_group_delay(self, *, first=0, second=1):
        """Return signed local delay per metre in s/m, ignoring mode conversion."""
        return (self.group_index[:, first] - self.group_index[:, second]) / 299792458.0

    def optimize_taper(
        self, *, input_port, output_ports, target_power, maximum_length, iterations=30, tolerance=1e-7, **options
    ):
        """Fit one profile to minimize mean squared port error over the sampled wavelengths.

        Parameters
        ----------
        input_port, output_ports : Port, sequence of Port
            Physical channels shared across all wavelengths.
        target_power : array_like
            Power fractions by output, optionally with a leading wavelength axis.
        maximum_length : Quantity
            Upper bound on total length.
        iterations, tolerance : int, float
            OptiFEM iteration limit and projected gradient tolerance.
        **options
            Additional TaperOptimizer parameters.

        Returns
        -------
        TaperDesign
            Verified powers by wavelength and port. The propagation member
            contains the central sampled wavelength for profile plots.
        """
        from SuPyMode.optimization import TaperOptimizer
        from SuPyMode.ports import Port

        outputs = tuple(output_ports)
        if not outputs or not all(isinstance(p, Port) for p in (input_port, *outputs)):
            raise ValueError("Specify physical input and output ports.")
        target = np.asarray(target_power)
        if target.shape == (len(outputs),):
            target = np.tile(target, (len(self.solutions), 1))
        if target.shape != (len(self.solutions), len(outputs)):
            raise ValueError("Expected output targets per wavelength or one common output vector.")
        designs = [
            TaperOptimizer(
                modes=m,
                input_port=input_port,
                output_ports=outputs,
                maximum_length=maximum_length,
                target_power=row,
                **options,
            )
            for m, row in zip(self.solutions, target, strict=True)
        ]
        return designs[len(designs) // 2]._fit(designs=designs, iterations=iterations, tolerance=tolerance)

    def transmission(self, *, taper, inputs=None, outputs=None, **options):
        """Return powers by wavelength, output and input, in tracked or physical port order."""
        if (inputs is None) != (outputs is None):
            raise ValueError("Specify both input and output ports.")
        if inputs is not None:
            return np.stack(
                [
                    m.port_transfer(taper=taper, inputs=inputs, outputs=outputs, **options).power
                    for m in self.solutions
                ]
            )
        return np.stack(
            [
                m.transfer_matrix(taper=taper, **options).power[np.ix_(order, order)]
                for m, order in zip(self.solutions, self.orders, strict=True)
            ]
        )

    def to_xarray(self):
        """Return a labelled spectral dataset for analysis or Zarr export."""
        import xarray as xr

        dims = ("wavelength", "mode", "itr")
        return xr.Dataset(
            {
                name: (dims, getattr(self, name), {"units": unit})
                for name, unit in (("effective_index", "1"), ("group_index", "1"), ("dispersion", "s/m^2"))
            },
            coords={
                "wavelength": ("wavelength", self.wavelengths, {"units": "m"}),
                "itr": self.ratios,
                "mode": np.arange(len(self.orders[0])),
                "overlap": (("wavelength", "mode"), self.overlaps),
            },
        )

    def _plot(self, values, label):
        import matplotlib.pyplot as plt

        _, ax = plt.subplots()
        ax.plot(self.wavelengths * 1e9, values)
        ax.set(xlabel="Wavelength (nm)", ylabel=label)
        return ax

    def plot_effective_index(self, *, slice_index=0):
        """Plot phase indices at one common ratio."""
        return self._plot(self.effective_index[:, :, slice_index], "Effective index")

    def plot_group_index(self, *, slice_index=0):
        """Plot group indices at one common ratio."""
        return self._plot(self.group_index[:, :, slice_index], "Group index")

    def plot_dispersion(self, *, slice_index=0):
        """Plot dispersion at one common ratio."""
        return self._plot(1e6 * self.dispersion[:, :, slice_index], "Dispersion (ps/nm/km)")

    def plot_transmission(self, *, taper, launch=0, **options):
        """Plot all output powers for one launch."""
        return self._plot(self.transmission(taper=taper, **options)[:, :, launch], "Power fraction")
