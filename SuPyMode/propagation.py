#!/usr/bin/env python
# -*- coding: utf-8 -*-

from dataclasses import dataclass
import numpy
from FiberFusing.taper import Taper as BundleTaper
import pyvista
import matplotlib.pyplot as plt
from matplotlib.axes import Axes
from SuPyMode.supermode import SUPERMODE
from SuPyMode.taper import Taper
from SuPyMode.units import Finite, Length, Vector, unit_validator, ureg


@dataclass(frozen=True, kw_only=True)
class ModeChannel:
    """Snapshot of the identity and label of a retained mode."""

    label: str
    mode_number: int
    solver_number: int


@dataclass(frozen=True, kw_only=True)
class ModalTransfer:
    """Passthrough and coupling coefficients in the retained modal basis.

    The complex amplitude matrix is indexed as [output mode, input mode].
    For an input amplitude vector in the column order, multiply the matrix
    by that vector to obtain the output amplitudes in the row order.
    """

    amplitudes: numpy.ndarray
    output_modes: tuple[ModeChannel, ...]
    input_modes: tuple[ModeChannel, ...]

    @property
    def power(self) -> numpy.ndarray:
        """Output modal power for a unit launch into each input mode."""
        return numpy.abs(self.amplitudes) ** 2


class Propagation:
    @unit_validator
    def __init__(
        self,
        mode_set: object,
        distance: Length[Vector, Finite],
        taper: Taper | BundleTaper,
        amplitudes: numpy.ndarray,
        z_to_itr: object,
    ):
        """
        Parameters
        ----------
        mode_set : ModeSet
            Solved modes used in the propagation.
        distance : Quantity
            One-dimensional array of sampled positions as a length quantity.
        taper : Taper or FiberFusing.taper.Taper
            Longitudinal taper used for the calculation.
        amplitudes : numpy.ndarray
            Complex modal amplitudes with shape (n_modes, n_distances).
        z_to_itr : callable
            Numerical interpolator operating on axial distances in metres.
        """
        self.mode_set = mode_set
        self.supermodes = list(mode_set.supermodes)
        self._z_to_itr = z_to_itr
        self.distance = distance.to("meter")
        self.taper = taper
        self.amplitudes = amplitudes

    @unit_validator
    def z_to_itr(self, distance: Length[Finite]) -> numpy.ndarray:
        """Evaluate the inverse taper ratio at axial positions.

        Parameters
        ----------
        distance : Quantity
            Scalar or array of axial positions as a length quantity.

        Returns
        -------
        numpy.ndarray
            Dimensionless inverse taper ratio with the shape of the input.
        """
        return self._z_to_itr(distance.m_as("meter"))

    @property
    def modal_power(self) -> numpy.ndarray:
        """Squared amplitude magnitudes, shape (n_modes, n_distances), in launch-power units."""
        return numpy.abs(self.amplitudes) ** 2

    @property
    def total_power(self) -> numpy.ndarray:
        """Summed modal power at each distance, shape (n_distances,), in launch-power units."""
        return self.modal_power.sum(axis=0)

    def power_for(self, mode: SUPERMODE) -> numpy.ndarray:
        """Return one mode's power at every sampled distance.

        Parameters
        ----------
        mode : SUPERMODE
            Mode object used in this propagation.

        Returns
        -------
        numpy.ndarray
            Squared amplitude magnitudes of shape (n_distances,).
        """
        for index, member in enumerate(self.supermodes):
            if member is mode:
                return numpy.abs(self.amplitudes[index]) ** 2
        raise ValueError("Select a mode from this propagation's solved mode set.")

    def plot_power(self, *, ax: Axes | None = None) -> Axes:
        """Plot modal and total power at every sampled distance in meters.

        Parameters
        ----------
        ax : matplotlib.axes.Axes, optional
            Axes to draw on. When omitted, create a figure.

        Returns
        -------
        matplotlib.axes.Axes
            Axes containing the power curves.
        """
        return self._plot(
            ax=ax, sub_sampling=1, show_energy=True, show_amplitudes=False
        )

    def plot(
        self,
        sub_sampling: int = 5,
        show_energy: bool = True,
        show_amplitudes: bool = True,
        **kwargs: dict,
    ) -> None:
        """
        Plots the propagation of amplitudes over a given taper, optionally showing energy and amplitude plots.

        Parameters
        ----------
        sub_sampling : int
            The factor for sub-sampling data for plotting. Defaults to 5.
        show_energy : bool
            Whether to plot the energy of the modes. Defaults to True.
        show_amplitudes : bool
            Whether to plot the real part of the amplitudes. Defaults to True.
        **kwargs : dict
            Additional keyword arguments for solver.

        """
        self._plot(
            ax=None,
            sub_sampling=sub_sampling,
            show_energy=show_energy,
            show_amplitudes=show_amplitudes,
        )
        plt.show()

    def _plot(
        self,
        *,
        ax: Axes | None,
        sub_sampling: int,
        show_energy: bool,
        show_amplitudes: bool,
    ) -> Axes:
        """Draw the selected quantities on a common distance axis."""
        if ax is None:
            _, ax = plt.subplots()
        ylabel = "Modal power / real amplitude" if show_amplitudes else "Power"
        ax.set(xlabel="Propagation distance (m)", ylabel=ylabel)
        powers = self.modal_power[:, ::sub_sampling] if show_energy else None

        x_values = self.distance[::sub_sampling].m_as("meter")

        for idx, mode in enumerate(self.supermodes):
            color = f"C{idx}"
            y_amplitude = self.amplitudes[idx, ::sub_sampling].real

            if show_energy:
                ax.plot(
                    x_values,
                    powers[idx],
                    label=f"{mode.stylized_label} Power",
                    linewidth=2.0,
                    linestyle="-",
                    color=color,
                )
            if show_amplitudes:
                ax.plot(
                    x_values,
                    y_amplitude,
                    label=f"{mode.stylized_label} Amplitude",
                    linewidth=2.0,
                    linestyle="--",
                    color=color,
                )

        if show_energy:
            ax.plot(
                x_values,
                powers.sum(axis=0),
                label="Total power",
                linewidth=3.0,
                linestyle="--",
                color="black",
            )

        ax.legend()
        return ax

    def get_field_combination(
        self, amplitudes: numpy.ndarray, itr: int
    ) -> numpy.ndarray:

        shape = self.mode_set.supermodes[0].field.data[0].shape
        total_field = numpy.zeros(shape).astype(complex)
        slice_number = 0

        for mode, amplitude in zip(self.mode_set.supermodes, amplitudes):
            total_field += amplitude * mode.field.data[slice_number]

        return total_field

    def generate_gif(
        self,
        *,
        sub_sampling: int = 5,
        mutliplicative_factor: float = -100,
        delta_azimuth: float = 0,
        save_directory: str = "new_figure.gif",
        colormap: str = "bwr",
        **kwargs,
    ) -> None:
        """
        Generates a gif video of the mode propagation.

        Parameters
        ----------
        sub_sampling : int
            Propagation undersampling factor for the video production.
        mutliplicative_factor : float
            Multiplicative factor for scaling.
        save_directory : str
            Directory to save the generated GIF.
        delta_azimuth : float
            Azimuthal change per frame.
        **kwargs : dict
            Additional keyword arguments for solver.

        Returns
        -------
        Tuple: Propagation distances, amplitudes, and ITR list.
        """
        sub_amplitudes = self.amplitudes[:, ::sub_sampling]
        initial_amplitudes = self.amplitudes[:, 0]

        sub_distance = self.distance[::sub_sampling].m_as("meter")
        sub_itr = self._z_to_itr(sub_distance)

        total_field = self.get_field_combination(amplitudes=initial_amplitudes, itr=1.0)

        x, y = numpy.mgrid[0 : total_field.shape[0], 0 : total_field.shape[1]]
        grid = pyvista.StructuredGrid(x, y, total_field)

        plotter = pyvista.Plotter(notebook=False, off_screen=True)
        plotter.open_gif(save_directory, fps=20)
        plotter.view_isometric()
        # plotter.set_background('black', top='white')

        plotter.add_mesh(
            grid,
            scalars=total_field,
            style="surface",
            show_edges=True,
            edge_color="k",
            colormap=colormap,
            show_scalar_bar=False,
            clim=[-100, 100],
        )

        pts = grid.points.copy()
        azimuth = 0
        for z, amplitudes, itr in zip(sub_distance, sub_amplitudes.T, sub_itr):
            print(f"itr: {itr}")
            plotter.camera.elevation = -20
            plotter.camera.azimuth = azimuth
            azimuth += delta_azimuth

            structure = self.mode_set.get_slice_structure(itr=itr, add_symmetries=True)
            total_field = (
                structure.get_field_combination(amplitudes, Linf_normalization=True)
                * mutliplicative_factor
            )

            pts[:, -1] = total_field.T.ravel()
            plotter.update_coordinates(pts, render=True)
            plotter.update_scalars(total_field.T.ravel(), render=False)
            plotter.add_title(
                f"ITR: {itr: .3f}\t  z: {z: .3e}",
                font="courier",
                color="w",
                font_size=20,
            )

            plotter.write_frame()

        plotter.close()


# -
