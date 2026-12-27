#!/usr/bin/env python
# -*- coding: utf-8 -*-

from dataclasses import dataclass
from pathlib import Path
import numpy
from SuPyMode._longitudinal import BundleTaper
import matplotlib.pyplot as plt
from matplotlib.axes import Axes
from SuPyMode.supermode import SUPERMODE
from SuPyMode.ports import Port
from SuPyMode.taper import Taper
from SuPyMode.units import Finite, Length, Vector, unit_validator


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


    @property
    def unitarity_error(self) -> float:
        """Return the spectral norm of the retained transfer's unitarity defect."""
        gram = self.amplitudes.conj().T @ self.amplitudes
        return float(numpy.linalg.norm(gram - numpy.eye(len(gram)), ord=2))


class Propagation:
    @unit_validator
    def __init__(
        self,
        mode_set: object,
        distance: Length[Vector, Finite],
        taper: Taper | BundleTaper,
        amplitudes: numpy.ndarray,
        z_to_itr: object,
        launch_power: float | None = None,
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
        self.launch_power = self.total_power[0] if launch_power is None else launch_power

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

    def power_for(self, mode: SUPERMODE | Port) -> numpy.ndarray:
        """Return one mode's power at every sampled distance.

        Parameters
        ----------
        mode : SUPERMODE or Port
            Mode or physical collection profile used in this propagation.

        Returns
        -------
        numpy.ndarray
            Squared amplitude magnitudes of shape (n_distances,).
        """
        if isinstance(mode, Port):
            ratios = self.z_to_itr(self.distance)
            return numpy.array([abs(numpy.vdot(mode.project(modes=self.mode_set, ratio=ratio), column))**2
                                for ratio, column in zip(ratios, self.amplitudes.T, strict=True)])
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

    def animate_3d(self, *, filename=None, frames=80, fps=20, show=False):
        """Animate the coherent transverse intensity along the solved taper.

        Parameters
        ----------
        filename : str or pathlib.Path, optional
            Standalone HTML, GIF or MP4 destination. Movie export requires
            the animation extra and Playwright Chromium. MP4 also needs FFmpeg.
        frames : int
            Maximum number of stored propagation samples to display. Use
            uniformly spaced t_eval positions for constant apparent speed.
        fps : int
            Playback rate in frames per second, between 1 and 60.
        show : bool
            Open the interactive viewer.

        Returns
        -------
        plotly.graph_objects.Figure
            The surface height and color show intensity relative to the
            maximum over displayed frames. Coordinates cover the solved
            transverse domain. The lower strip shows the taper scale.
        """
        import plotly.graph_objects as go
        from SuPyMode._numerics import interp1d
        from SuPyMode._movie import write_movie

        if type(frames) is not int or frames < 2:
            raise ValueError("frames must be an integer of at least two.")
        if type(fps) is not int or not 1 <= fps <= 60:
            raise ValueError("fps must be an integer between 1 and 60.")
        path = Path(filename) if filename is not None else None
        if path and path.suffix.lower() not in (".html", ".gif", ".mp4"):
            raise ValueError("Choose an .html, .gif or .mp4 filename.")
        distance = self.distance.m_as("meter")
        if len(distance) < 2:
            raise ValueError("Propagation animation requires at least two sampled distances.")
        selected = numpy.linspace(0, len(distance) - 1, min(frames, len(distance))).round().astype(int)
        ratios = numpy.asarray(self.z_to_itr(self.distance))
        samples = self.mode_set.model_parameters.itr_list
        if ratios.min() < samples.min() - 1e-10 or ratios.max() > samples.max() + 1e-10:
            raise ValueError("Propagation extends beyond the solved taper ratios.")
        scale = numpy.clip(ratios[selected], samples.min(), samples.max())
        grid = self.mode_set.grid
        field = numpy.zeros((len(selected), len(grid.y), len(grid.x)), dtype=complex)
        for mode, amplitudes in zip(self.supermodes, self.amplitudes, strict=True):
            # Interpolate mode shapes only. Interpolating optical phases
            # between propagation samples would introduce artificial fading.
            local = interp1d(samples, mode.field.data, axis=0)(scale)
            field += amplitudes[selected, None, None] * local
        intensity = numpy.abs(field) ** 2
        peak = intensity.max()
        if not numpy.isfinite(peak) or peak <= 0:
            raise ValueError("Animation requires finite, nonzero field intensity.")
        intensity /= peak

        background, ink, accent = "#091527", "#e7f1ff", "#61e1dc"
        colors = [[0, "#102642"], [0.08, "#254e88"], [0.28, "#326dd1"], [0.55, "#25c6c2"],
                  [0.8, "#f9c45d"], [1, "#fff3c2"]]
        positions = distance * 1e3
        axis = dict(showbackground=False, gridcolor="#29445e", zeroline=False, nticks=5)
        x, y = grid.x * 1e6, grid.y * 1e6
        span = max(numpy.ptp(x), numpy.ptp(y))
        animation = []
        for number, (index, ratio) in enumerate(zip(selected, scale, strict=True)):
            position = positions[index]
            surface = go.Surface(x=x * ratio, y=y * ratio, z=intensity[number], cmin=0, cmax=1,
                                 colorscale=colors, showscale=False, lighting=dict(ambient=0.85, specular=0.12),
                                 hovertemplate="x %{x:.2f} µm<br>y %{y:.2f} µm<br>Intensity %{z:.1%}<extra></extra>")
            cursor = go.Scatter(x=[position, position], y=[-ratio, ratio], mode="lines+markers",
                                line=dict(color="#ffd475", width=3), marker_size=6, hoverinfo="skip")
            title = dict(text=f"<b>Mode propagation</b>     ·     z = {position:.4f} mm     ·     ITR = {ratio:.3f}",
                         x=0.5, xanchor="center", font_size=20)
            animation.append(go.Frame(name=str(number), data=[surface, cursor], traces=[0, 1],
                                      layout=go.Layout(title=title)))
        profile = go.Scatter(x=numpy.r_[positions, positions[::-1]], y=numpy.r_[ratios, -ratios[::-1]],
                             mode="lines", fill="toself", fillcolor="rgba(97,225,220,0.2)",
                             line=dict(color=accent, width=1.5), hoverinfo="skip")
        figure = go.Figure(data=[*animation[0].data, profile], frames=animation)
        timing = dict(frame=dict(duration=round(1000 / fps), redraw=True), transition=dict(duration=0),
                      mode="immediate", fromcurrent=True)
        figure.update_layout(
            template="none", paper_bgcolor=background, plot_bgcolor=background, showlegend=False,
            title=animation[0].layout.title, height=750, margin=dict(t=75, b=125, l=52, r=52),
            annotations=[dict(text="Relative intensity  ·  height and color share one peak across all frames",
                              x=0.5, y=1.02, xref="paper", yref="paper", showarrow=False,
                              font=dict(size=14, color=accent))],
            font=dict(family="Arial, sans-serif", color=ink, size=13),
            scene=dict(domain=dict(y=[0.16, 1]), uirevision="camera",
                       camera=dict(eye=dict(x=1.05, y=-1.65, z=0.92), projection_type="orthographic"),
                       aspectmode="manual", aspectratio=dict(x=1.35*numpy.ptp(x)/span, y=1.35*numpy.ptp(y)/span, z=0.72),
                       xaxis=dict(axis, title="x (µm)", tickmode="array",
                                  tickvals=numpy.linspace(x.min(), x.max(), 5)[1:-1]*scale.max(), tickformat=".3~g",
                                  range=[x.min()*scale.max(), x.max()*scale.max()]),
                       yaxis=dict(axis, title="y (µm)", tickmode="array",
                                  tickvals=numpy.linspace(y.min(), y.max(), 5)[1:-1]*scale.max(), tickformat=".3~g",
                                  range=[y.min()*scale.max(), y.max()*scale.max()]),
                       zaxis=dict(axis, title="", range=[0, 1.02], tickformat=".0%")),
            xaxis=dict(title="Propagation distance (mm)", range=[positions[0], positions[-1]], showgrid=False),
            yaxis=dict(domain=[0, 0.1], visible=False, range=[-1.25*ratios.max(), 1.25*ratios.max()]),
            updatemenus=[dict(type="buttons", direction="right", x=0, xanchor="left", y=-0.15,
                              bgcolor="#183659", showactive=False, buttons=[
                                  dict(label="Play", method="animate", args=[None, timing]),
                                  dict(label="Pause", method="animate", args=[[None], dict(mode="immediate",
                                       frame=dict(duration=0), transition=dict(duration=0))])])],
        )
        if path:
            if path.suffix.lower() == ".html":
                figure.write_html(path, auto_play=False)
            else:
                write_movie(figure=figure, path=path, fps=fps)
        if show:
            figure.show()
        return figure
