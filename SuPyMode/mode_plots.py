#!/usr/bin/env python
# -*- coding: utf-8 -*-
from typing import TYPE_CHECKING
import matplotlib.pyplot as plt
import numpy
from matplotlib.backends.backend_pdf import PdfPages
from SuPyMode.plotting import matplotlib_plot
from SuPyMode.taper import Taper
from SuPyMode.supermode import SUPERMODE
from SuPyMode.utils import (
    parse_filename,
    interpret_slice_number_and_itr,
)

if TYPE_CHECKING:
    from SuPyMode.modes import ModeSet


class ModeSetPlots(object):

    def plot_field_interactive(self, *, mode=0, show=True):
        """Return a Plotly intensity map with a taper slider.

        Parameters
        ----------
        mode : int
            Zero-based mode position. The color scale spans all slices.
        show : bool
            Open the Plotly viewer. Coordinates are in µm.
        """
        import plotly.graph_objects as go

        selected = self[mode]
        intensity = numpy.abs(selected.field.data) ** 2
        ratios = self.model_parameters.itr_list
        peak = intensity.max()
        frames = []
        steps = []
        for position, ratio in enumerate(ratios):
            trace = go.Heatmap(x=self.grid.x * ratio * 1e6, y=self.grid.y * ratio * 1e6,
                               z=intensity[position], zmin=0, zmax=peak,
                               colorscale="Magma", colorbar_title="|ψ|² (m⁻²)")
            frames.append(go.Frame(name=str(position), data=[trace]))
            steps.append(dict(method="animate", label=f"{ratio:.6g}",
                              args=[[str(position)], dict(mode="immediate", frame=dict(duration=0, redraw=True),
                                                          transition=dict(duration=0))]))
        figure = go.Figure(data=frames[0].data, frames=frames)
        figure.update_layout(template="plotly_white", title=selected.label, xaxis_title="x (µm)",
                             yaxis_title="y (µm)", yaxis_scaleanchor="x",
                             sliders=[dict(currentvalue=dict(prefix="Inverse taper ratio "), steps=steps)])
        if show:
            figure.show()
        return figure

    def plot_tracking_interactive(self, *, solver_number=0, show=True):
        """Return a Plotly comparison of individual and subspace overlaps.

        Parameters
        ----------
        solver_number : int
            Boundary sector to inspect.
        show : bool
            Open the Plotly viewer.
        """
        import plotly.graph_objects as go

        modes = [mode for mode in self if mode.solver_number == solver_number]
        matched, subspace = self.tracking_overlaps(modes=modes)
        ratios = self.model_parameters.itr_list[1:]
        figure = go.Figure()
        for mode, values in zip(modes, matched, strict=True):
            figure.add_scatter(x=ratios, y=values[1:], name=mode.label, mode="lines+markers")
        figure.add_scatter(x=ratios, y=subspace[1:], name="Subspace", line_dash="dash", mode="lines+markers")
        figure.update_layout(template="plotly_white", title="Mode continuity", hovermode="x unified",
                             xaxis_title="Inverse taper ratio", yaxis_title="Adjacent overlap")
        if show:
            figure.show()
        return figure

    @staticmethod
    def test_valid_input(
        user_input, valid_inputs: list, variable_name: str = ""
    ) -> None:
        if user_input not in valid_inputs:
            raise ValueError(
                f"[{variable_name}] user_input: {user_input} argument not valid. Valid choices are: {valid_inputs}"
            )

    @staticmethod
    def interpret_mode_of_interest(
        mode_set: "ModeSet", mode_of_interest: str | SUPERMODE | list[SUPERMODE]
    ) -> list[SUPERMODE]:
        """
        Resolves the mode of interest from user input to the appropriate list of SUPERMODE instances
        based on the specified criteria or direct references.

        Parameters
        ----------
        mode_set : ModeSet
            Superset containing the available modes.
        mode_of_interest : str or SUPERMODE or list of SUPERMODE
            A category ("fundamental", "non-fundamental", or "all"), one mode,
            or an explicit list of modes.

        Returns
        -------
        list of SUPERMODE
            Modes selected by the request.

        Raises
        ------
        ValueError
            If the category or input type is unsupported.
        """
        from SuPyMode._fem_mode import ElementMode

        if isinstance(mode_of_interest, str):
            match mode_of_interest:
                case "fundamental":
                    return mode_set.fundamental_supermodes
                case "non-fundamental":
                    return mode_set.non_fundamental_supermodes
                case "all":
                    return mode_set.supermodes
                case _:
                    raise ValueError(
                        f"Unrecognized mode category '{mode_of_interest}'. Expected 'fundamental', 'non-fundamental', or 'all'."
                    )

        if isinstance(mode_of_interest, (SUPERMODE, ElementMode)):
            return [mode_of_interest]

        if isinstance(mode_of_interest, list) and all(
            isinstance(item, (SUPERMODE, ElementMode)) for item in mode_of_interest
        ):
            return mode_of_interest

        raise ValueError(
            "mode_of_interest must be either 'fundamental', 'non-fundamental', 'all', a SUPERMODE instance, or a list of SUPERMODE instances."
        )

    @matplotlib_plot(create_axes=True)
    def plot_index(
        self,
        axes: plt.Axes,
        mode_of_interest: list[SUPERMODE] = "all",
    ) -> plt.Figure:
        """
        Plot the effective index for each mode as a function of inverse taper ratio (ITR).

        Parameters
        ----------
        axes : matplotlib.axes.Axes
            The axes object on which to plot.
        mode_of_interest : list of SUPERMODE
            List of modes to be plotted.

        Returns
        -------
        plt.Figure
            The figure object containing the generated plots. This can be customized further or saved to a file.
        """
        mode_of_interest = self.interpret_mode_of_interest(
            mode_set=self, mode_of_interest=mode_of_interest
        )

        for mode in mode_of_interest:
            mode.index.plot(ax=axes, show=False)

        axes.legend()

    @matplotlib_plot(create_axes=True)
    def plot_beta(
        self, axes: plt.Axes, mode_of_interest: list[SUPERMODE] | str = "all"
    ) -> plt.Figure:
        """
        Plot the effective propagation constant for each mode as a function of inverse taper ratio (ITR).

        Parameters
        ----------
        axes : matplotlib.axes.Axes
            The axes object on which to plot.
        mode_of_interest : list of SUPERMODE
            List of modes to be plotted.

        Examples
        --------
        >>> fig, ax = plt.subplots()
        >>> mode_set.plot_index(axes=ax, mode_of_interest=[mode1, mode2])
        >>> plt.show()

        Returns
        -------
        plt.Figure
            The figure object containing the generated plots. This can be customized further or saved to a file.
        """
        mode_of_interest = self.interpret_mode_of_interest(
            mode_set=self, mode_of_interest=mode_of_interest
        )

        for mode in mode_of_interest:
            mode.beta.plot(ax=axes, show=False)

        axes.legend()

    @matplotlib_plot(create_axes=True)
    def plot_eigen_value(
        self, axes: plt.Axes, mode_of_interest: list[SUPERMODE] | str = "all"
    ) -> plt.Figure:
        """
        Plot the computed eigen-values for each mode as a function of inverse taper ratio (ITR).

        Parameters
        ----------
        axes : matplotlib.axes.Axes
            The axes object on which to plot.
        mode_of_interest : list of SUPERMODE
            List of modes to be plotted.

        Examples
        --------
        >>> fig, ax = plt.subplots()
        >>> mode_set.plot_index(axes=ax, mode_of_interest=[mode1, mode2])
        >>> plt.show()

        Returns
        -------
        plt.Figure
            The figure object containing the generated plots. This can be customized further or saved to a file.
        """
        mode_of_interest = self.interpret_mode_of_interest(
            mode_set=self, mode_of_interest=mode_of_interest
        )

        for mode in mode_of_interest:
            mode.eigenvalue.plot(ax=axes, show=False)

        axes.legend()

    @matplotlib_plot(create_axes=True)
    def plot_beating_length(
        self,
        axes: plt.Axes,
        mode_of_interest: list[SUPERMODE] = "all",
        combination: list = "pairs",
    ) -> plt.Figure:
        """
        Render a figure representing the beating length for each mode combination as a function of inverse taper ratio (ITR).

        Parameters
        ----------
        axes : matplotlib.axes.Axes
            The axes object on which to plot.
        mode_of_interest : list of SUPERMODE
            List of modes to be plotted.
        combination : list
            List of mode combinations.

        Returns
        -------
        plt.Figure
            The figure object containing the generated plots. This can be customized further or saved to a file.
        """
        mode_of_interest = self.interpret_mode_of_interest(
            mode_set=self, mode_of_interest=mode_of_interest
        )

        combination = self.interpret_combination(
            mode_of_interest=mode_of_interest, combination=combination
        )

        for mode_0, mode_1 in combination:
            mode_0.beating_length.plot(ax=axes, other_supermode=mode_1, show=False)

        axes.legend()

    @matplotlib_plot(create_axes=True)
    def plot_normalized_coupling(
        self,
        axes: plt.Axes,
        mode_of_interest: list[SUPERMODE] | str = "all",
        combination: list | str = "pairs",
    ) -> plt.Figure:
        """
        Render a figure representing the normalized coupling for each mode combination as a function of inverse taper ratio (ITR).

        Parameters
        ----------
        ax : matplotlib.axes.Axes
            The axes object on which to plot.
        mode_of_interest : list of SUPERMODE
            List of modes to be plotted.
        combination : list
            List of mode combinations.

        Returns
        -------
        plt.Figure
            The figure object containing the generated plots. This can be customized further or saved to a file.
        """
        mode_of_interest = self.interpret_mode_of_interest(
            mode_set=self, mode_of_interest=mode_of_interest
        )

        combination = self.interpret_combination(
            mode_of_interest=mode_of_interest, combination=combination
        )

        for mode_0, mode_1 in combination:
            mode_0.normalized_coupling.plot(ax=axes, other_supermode=mode_1, show=False)

    @matplotlib_plot(create_axes=True)
    def plot_adiabatic(
        self,
        axes: plt.Axes,
        mode_of_interest: list[SUPERMODE] | str = "all",
        combination: list | str = "pairs",
        add_profile: list[Taper] = None,
    ) -> plt.Figure:
        """
        Render a figure representing the adiabatic criterion for each mode combination as a function of inverse taper ratio (ITR).

        Parameters
        ----------
        ax : matplotlib.axes.Axes
            The axes object on which to plot.
        mode_of_interest : list of SUPERMODE
            List of modes to be plotted.
        combination : list
            List of mode combinations.
        add_profile : list of Taper, optional
            List of profiles to add to the plot (default is an empty list).

        Returns
        -------
        plt.Figure
            The figure object containing the generated plots. This can be customized further or saved to a file.
        """
        mode_of_interest = self.interpret_mode_of_interest(
            mode_set=self, mode_of_interest=mode_of_interest
        )

        combination = self.interpret_combination(
            mode_of_interest=mode_of_interest, combination=combination
        )

        for mode_0, mode_1 in combination:
            mode_0.adiabatic.plot(ax=axes, other_supermode=mode_1, show=False)

        if add_profile is not None:
            for profile in numpy.atleast_1d(add_profile):
                profile.render_adiabatic_factor_vs_itr_on_ax(ax=axes, line_style="--")

    @matplotlib_plot()
    def plot_field(
        self,
        mode_of_interest: list = "all",
        itr_list: list[float] = None,
        slice_list: list[int] = None,
        show_mode_label: bool = True,
        show_itr: bool = True,
        show_slice: bool = True,
    ) -> plt.Figure:
        """
        Render the mode field for different ITR values or slice numbers.

        Parameters
        ----------
        mode_of_interest : list, optional
            List of modes to be plotted (default is 'all').
        itr_list : list of float, optional
            List of ITR values for plotting (default is None).
        slice_list : list of int, optional
            List of slice numbers for plotting (default is None).
        show_mode_label : bool, optional
            Flag to display mode labels (default is True).
        show_itr : bool, optional
            Flag to display ITR values (default is True).
        show_slice : bool, optional
            Flag to display slice numbers (default is True).

        Returns
        -------
        plt.Figure
            The figure object containing the generated plots. This can be customized further or saved to a file.
        """
        mode_of_interest = self.interpret_mode_of_interest(
            mode_set=self, mode_of_interest=mode_of_interest
        )

        # Interpret input lists
        slice_list, itr_list = interpret_slice_number_and_itr(
            itr_baseline=self.model_parameters.itr_list,
            itr_list=itr_list,
            slice_list=slice_list,
        )

        mode_of_interest = self.interpret_mode_of_interest(
            mode_set=self, mode_of_interest=mode_of_interest
        )

        n_mode = len(mode_of_interest)
        n_slice = len(slice_list)
        grid_size = numpy.array([n_slice, n_mode])

        figure, axes = plt.subplots(
            *grid_size,
            figsize=3 * numpy.flip(grid_size),
            squeeze=False,
            sharex=False,
            sharey=False,
        )

        # Plot each mode field on the grid
        for m, mode in enumerate(mode_of_interest):
            for n, slice_number in enumerate(slice_list):
                mode.field.render_on_ax(
                    ax=axes[n, m],
                    slice_number=slice_number,
                    show_mode_label=show_mode_label,
                    show_itr=show_itr,
                    show_slice=show_slice,
                )

        return figure

    def plot_geometry(self, *, show_grid: bool = False, slice_number: int | None = None, **kwargs) -> plt.Figure:
        """Plot the refractive index and optional simulation grid.

        Parameters
        ----------
        show_grid : bool, optional
            Draw rectangular finite-difference lines or triangular FEM edges.
        slice_number : int, optional
            Taper slice index. Omit for the original unscaled geometry.

        Returns
        -------
        matplotlib.figure.Figure
            Sampled index map on the solved domain with coordinates in metres.
        """
        scale = 1.0 if slice_number is None else self.model_parameters.itr_list[slice_number]
        return self.grid.plot(show_grid=show_grid, scale=scale, **kwargs)

    def plot(self, plot_type: str, **kwargs) -> None:
        """
        General plotting function to handle different types of supermode plots.

        Parameters
        ----------
        plot_type : str
            The type of plot to generate. Options include 'index', 'beta', 'eigen-value', etc.
        **kwargs : dict
            Additional keyword arguments for specific plot configurations.

        Raises
        ------
        ValueError
            If an unrecognized plot type is specified.
        """
        match plot_type.lower().replace("_", "-"):
            case "geometry":
                return self.plot_geometry(**kwargs)
            case "index":
                return self.plot_index(**kwargs)
            case "beta":
                return self.plot_beta(**kwargs)
            case "eigen-value":
                return self.plot_eigen_value(**kwargs)
            case "normalized-coupling":
                return self.plot_normalized_coupling(**kwargs)
            case "overlap":
                return self.plot_overlap(**kwargs)
            case "adiabatic":
                return self.plot_adiabatic(**kwargs)
            case "field":
                return self.plot_field(**kwargs)
            case "beating-length":
                return self.plot_beating_length(**kwargs)
            case "normalized-adiabatic":
                return self.plot_normalized_adiabatic(**kwargs)
            case _:
                raise ValueError(
                    f"Invalid plot type: {plot_type}. Options are: geometry, index, beta, eigen-value, adiabatic, normalized-adiabatic, normalized-coupling, field, beating-length"
                )

    @parse_filename
    def generate_pdf_report(
        self,
        filename: str = "auto",
        itr_list: list[float] | None = None,
        slice_list: list[int] | None = None,
        mode_of_interest: list[SUPERMODE] | str = "all",
        combination: str = "pairs",
    ) -> None:
        """
        Generate a full report of the coupler properties as a PDF file.

        Parameters
        ----------
        filename : str, optional, default="auto"
            Name of the report file to be output. If "auto", a default name will be generated based on the current timestamp.
        directory : str, optional, default='.'
            Directory to save the report.
        itr_list : list of float, optional, default=None
            List of ITR values to evaluate the mode field. If None, all available ITR values will be used.
        slice_list : list of int, optional, default=None
            List of slice values to evaluate the mode field. If None, all available slices will be used.
        mode_of_interest : list, optional, default='all'
            List of modes to consider in the report. If 'all', all available modes will be included.
        combination : str, optional, default='specific'
            Method for selecting mode combinations ('specific' or 'pairs').

        Examples
        --------
        >>> mode_set.generate_pdf_report(filename="coupler_report", itr_list=[0.1, 0.2, 0.5], mode_of_interest=['LP01', 'LP11'])
        This will generate a PDF report named 'coupler_report.pdf' containing plots for the specified modes at given ITR values.
        """
        kwargs = dict(show=False, mode_of_interest=mode_of_interest)

        figure_list = [
            self.plot_geometry(show=False),
            self.plot_field(itr_list=itr_list, slice_list=slice_list, **kwargs),
            self.plot_index(**kwargs),
            self.plot_beta(**kwargs),
            self.plot_normalized_coupling(**kwargs, combination=combination),
            self.plot_adiabatic(show=False, combination=combination),
        ]

        pp = PdfPages(filename.with_suffix(".pdf"))

        for fig in figure_list:
            fig.savefig(pp, format="pdf")

        pp.close()

        plt.close()
