"""Transverse discretization and mesh data in SI units."""

from dataclasses import dataclass, field
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from mpl_toolkits.axes_grid1 import make_axes_locatable
import numpy
from SuPyMode.plotting import matplotlib_plot
from SuPyMode.units import Quantity, ureg, validate_quantity


@dataclass(frozen=True, kw_only=True)
class Grid:
    """Configure transverse sampling with at least two samples per axis."""

    resolution: int
    padding: Quantity = field(default_factory=lambda: 0 * ureg.meter)

    def __post_init__(self):
        """Check the requested sampling resolution."""
        validate_quantity(self.padding, unit="meter", name="padding", registry=ureg, shape=())
        if self.padding.m_as("meter") < 0:
            raise ValueError("padding must be nonnegative.")
        if type(self.resolution) is not int or self.resolution < 2:
            raise ValueError("resolution must be an integer of at least 2.")


@dataclass(frozen=True, kw_only=True, eq=False)
class Mesh:
    """Sampled refractive index and optional triangular connectivity.

    Parameters
    ----------
    x, y : numpy.ndarray
        Cartesian sample coordinates in metres, of lengths nx and ny.
    refractive_index : numpy.ndarray
        Dimensionless index map of shape (ny, nx).
    points : numpy.ndarray, optional
        FEM nodes in metres, shape (n_nodes, 2), including boundary nodes.
    cells : numpy.ndarray, optional
        Triangle node indices, shape (n_elements, 3 or 6). Quadratic
        triangles store the three corners before their edge midpoints.
    element_index : numpy.ndarray, optional
        Dimensionless index for each fitted triangle, shape (n_elements,).
    """

    x: numpy.ndarray = field(repr=False)
    y: numpy.ndarray = field(repr=False)
    refractive_index: numpy.ndarray = field(repr=False)
    points: numpy.ndarray | None = field(default=None, repr=False)
    cells: numpy.ndarray | None = field(default=None, repr=False)
    element_index: numpy.ndarray | None = field(default=None, repr=False)

    def __post_init__(self):
        """Validate Cartesian sampling and triangle connectivity."""
        if self.x.ndim != 1 or self.y.ndim != 1 or min(len(self.x), len(self.y)) < 2:
            raise ValueError("Mesh axes must be vectors with at least two coordinates.")
        if not numpy.isfinite(self.x).all() or not numpy.isfinite(self.y).all():
            raise ValueError("Mesh coordinates must be finite.")
        if not numpy.isfinite(self.refractive_index).all() or numpy.any(self.refractive_index <= 0):
            raise ValueError("Refractive indices must be positive and finite.")
        if self.refractive_index.shape != (len(self.y), len(self.x)):
            raise ValueError("Index shape must match the y and x axes.")
        if (self.points is None) != (self.cells is None):
            raise ValueError("FEM nodes and cells must be supplied together.")
        if self.element_index is not None:
            if self.cells is None or self.element_index.shape != (len(self.cells),):
                raise ValueError("Expected one index per triangle.")
            if not numpy.isfinite(self.element_index).all() or numpy.any(self.element_index <= 0):
                raise ValueError("Element indices must be positive and finite.")
        if self.points is not None:
            if self.points.ndim != 2 or self.points.shape[1] != 2 or not numpy.isfinite(self.points).all():
                raise ValueError("Invalid FEM node coordinates.")
            if (self.cells.ndim != 2 or self.cells.shape[1] not in (3, 6) or not len(self.cells)
                    or self.cells.dtype.kind not in "iu" or self.cells.min() < 0 or self.cells.max() >= len(self.points)):
                raise ValueError("Invalid triangle connectivity.")

    @classmethod
    def from_geometry(cls, *, geometry, space=None, element_index=None):
        """Combine sampled geometry with an optional origin-relative OptiFEM space."""
        x = geometry.coordinate_system.x_vector
        y = geometry.coordinate_system.y_vector
        return cls(
            x=x, y=y, refractive_index=geometry.mesh,
            points=None if space is None else space.points + [x[0], y[0]],
            element_index=element_index,
            cells=None if space is None else space.cells.copy(),
        )

    @property
    def n_nodes(self) -> int:
        """Number of nodes, including the boundary."""
        return self.refractive_index.size if self.points is None else len(self.points)

    @property
    def n_elements(self) -> int:
        """Number of rectangular intervals or triangles."""
        return (len(self.x) - 1) * (len(self.y) - 1) if self.cells is None else len(self.cells)

    def __repr__(self):
        """Summarize the topology without printing arrays."""
        return f"Mesh(n_nodes={self.n_nodes}, n_elements={self.n_elements})"

    def segments(self, *, scale: float = 1.0) -> numpy.ndarray:
        """Return the simulation grid as line segments.

        Parameters
        ----------
        scale : float, optional
            Positive inverse taper ratio, defaulting to the original dimensions.

        Returns
        -------
        numpy.ndarray
            Segment endpoints in metres with shape (n_lines, 2, 2).
        """
        if not numpy.isfinite(scale) or scale <= 0:
            raise ValueError("scale must be positive and finite.")
        if self.cells is not None:
            corners = self.cells[:, :3]
            pairs = numpy.stack((corners, numpy.roll(corners, -1, axis=1)), axis=-1).reshape(-1, 2)
            edges = numpy.unique(numpy.sort(pairs, axis=1), axis=0)
            return self.points[edges] * scale
        lines = [((value, self.y[0]), (value, self.y[-1])) for value in self.x]
        lines.extend(((self.x[0], value), (self.x[-1], value)) for value in self.y)
        return numpy.asarray(lines) * scale

    def plot_interactive(self, *, show_grid=True, scale=1.0, show=True):
        """Return a Plotly index map with optional simulation edges.

        Parameters
        ----------
        show_grid, show : bool
            Include grid lines and open the Plotly viewer, respectively.
        scale : float
            Positive inverse taper ratio. Display coordinates are in µm.
        """
        import plotly.graph_objects as go
        from plotly.colors import sample_colorscale

        if not numpy.isfinite(scale) or scale <= 0:
            raise ValueError("scale must be positive and finite.")
        figure = go.Figure()
        factor = 1e6 * scale
        if self.element_index is None:
            figure.add_heatmap(x=self.x * factor, y=self.y * factor, z=self.refractive_index,
                               colorscale="Viridis", colorbar_title="Index", zsmooth=False)
        else:
            materials = numpy.unique(self.element_index)
            span = numpy.ptp(materials) or 1.0
            for index in materials:
                triangles = self.points[self.cells[self.element_index == index, :3]] * factor
                paths = numpy.pad(triangles, ((0, 0), (0, 1), (0, 0)), constant_values=numpy.nan).reshape(-1, 2)
                color = sample_colorscale("Viridis", [(index - materials[0]) / span])[0]
                figure.add_scatter(x=paths[:, 0], y=paths[:, 1], mode="lines", fill="toself",
                                   fillcolor=color, line=dict(width=0, color=color), name=f"n = {index:.7g}",
                                   hoveron="fills", hoverinfo="name")
        if show_grid:
            edges = self.segments(scale=scale) * 1e6
            paths = numpy.pad(edges, ((0, 0), (0, 1), (0, 0)), constant_values=numpy.nan).reshape(-1, 2)
            figure.add_scattergl(x=paths[:, 0], y=paths[:, 1], mode="lines", name="Grid",
                                 hoverinfo="skip", line=dict(width=0.7, color="rgba(25,30,45,0.55)"))
        figure.update_layout(template="plotly_white", xaxis_title="x (µm)", yaxis_title="y (µm)",
                             yaxis_scaleanchor="x", title="Refractive index")
        if show:
            figure.show()
        return figure

    @matplotlib_plot()
    def plot(self, *, show_grid: bool = True, scale: float = 1.0) -> plt.Figure:
        """Plot the sampled index and simulation grid.

        Parameters
        ----------
        show_grid : bool, optional
            Draw rectangular lines or triangle edges.
        scale : float, optional
            Positive inverse taper ratio applied to both axes.

        Returns
        -------
        matplotlib.figure.Figure
            Index map on the solved domain, with coordinates in metres.
        """
        if not numpy.isfinite(scale) or scale <= 0:
            raise ValueError("scale must be positive and finite.")
        figure, ax = plt.subplots(figsize=(5, 5))
        if self.element_index is not None:
            image = ax.tripcolor(*(self.points * scale).T, self.cells[:, :3], facecolors=self.element_index, cmap="Blues")
        else:
            image = ax.pcolormesh(self.x * scale, self.y * scale, self.refractive_index, shading="auto", cmap="Blues")
        if show_grid:
            lines = LineCollection(self.segments(scale=scale), colors="#d56422", linewidths=0.5, alpha=0.65, zorder=2)
            ax.add_collection(lines, autolim=False)
        ax.set(aspect="equal", xlabel="x (m)", ylabel="y (m)")
        divider = make_axes_locatable(ax)
        figure.colorbar(image, cax=divider.append_axes("right", size="5%", pad=0.05), label="Refractive index")
        return figure
