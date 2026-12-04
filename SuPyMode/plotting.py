"""Shared Matplotlib options for SuPyMode plots."""

from functools import wraps
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

mode_field_colormap = LinearSegmentedColormap.from_list(
    "blue_black_red",
    [
        (0.000, (0.478, 0.565, 1.000)),
        (0.339, (0.000, 0.145, 0.702)),
        (0.500, (0.000, 0.000, 0.000)),
        (0.758, (0.780, 0.012, 0.051)),
        (1.000, (1.000, 0.431, 0.459)),
    ],
)

_PLOT_OPTIONS = """
Extra Parameters
----------------
show : bool, optional
    Display the figure after drawing it.
save_as : path-like, optional
    Save the figure at 300 dpi.
figure_size : tuple of float, optional
    Width and height in inches.
tight_layout : bool, optional
    Adjust the layout before saving or displaying the figure.
xscale, yscale : str, optional
    Matplotlib axis scales.
xlim, ylim : tuple of float, optional
    Matplotlib axis limits.
style : str, dict, or list, optional
    Matplotlib style to apply while drawing. The active style is used by default.
"""


def matplotlib_plot(*, create_axes: bool = False):
    """Add common Matplotlib options to a plot.

    Parameters
    ----------
    create_axes : bool, optional
        Draw on the supplied axes or create one for the wrapped plot.
        Otherwise, the wrapped plot creates or obtains its own figure.

    Returns
    -------
    callable
        Decorator for a Matplotlib plotting method.
    """

    def decorate(plot):
        """Wrap the drawing method with figure display and export options."""

        @wraps(plot)
        def draw(
            *args,
            show=True,
            save_as=None,
            figure_size=None,
            tight_layout=True,
            xscale=None,
            yscale=None,
            xlim=None,
            ylim=None,
            style=None,
            **kwargs,
        ):
            """Draw a figure, apply options, and return it."""
            with plt.style.context({} if style is None else style):
                if create_axes:
                    axes = kwargs.pop("axes", None)
                    if axes is None:
                        _, axes = plt.subplots(figsize=figure_size)
                    plot(*args, axes=axes, **kwargs)
                    figure = axes.figure
                else:
                    figure = plot(*args, **kwargs)

                settings = {name: value for name, value in (("xscale", xscale), ("yscale", yscale), ("xlim", xlim), ("ylim", ylim)) if value is not None}
                for axes in figure.axes:
                    axes.set(**settings)
                if figure_size is not None:
                    figure.set_size_inches(figure_size)
                if tight_layout:
                    figure.tight_layout()
                if save_as is not None:
                    figure.savefig(save_as, dpi=300)
                if show:
                    plt.show()
            return figure

        draw.__doc__ = (plot.__doc__ or "") + _PLOT_OPTIONS
        return draw

    return decorate
