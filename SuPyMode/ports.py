"""Coherent scalar launch and collection profiles on the physical cross-section."""

from dataclasses import dataclass
import numpy as np
from SuPyMode._numerics import bilinear, interp1d
from SuPyMode.units import ureg, validate_quantity


def _length(value):
    """Return a positive scalar length in metres."""
    validate_quantity(value, name="waist", unit="meter", positive=True, shape=(), registry=ureg)
    return value.m_as("meter")


@dataclass(frozen=True, kw_only=True)
class Port:
    """A normalized spatial channel, with coordinates evaluated in metres.

    The profile callable receives the ModeSet, taper ratio and physical x and y.
    Fiber templates approximate LP01 and x-oriented LP11 by Gaussian profiles.
    Use from_field for a measured or independently solved isolated-fiber mode.
    """

    profile: object
    label: str = "port"

    @classmethod
    def gaussian(cls, *, waist, center=None, label="Gaussian"):
        """Create a Gaussian with a length-valued 1/e amplitude radius and optional centre pair."""
        width = _length(waist)
        x0, y0 = (0.0, 0.0) if center is None else center.m_as("meter")
        return cls(
            label=label, profile=lambda modes, ratio, x, y: np.exp(-((x - x0) ** 2 + (y - y0) ** 2) / width**2)
        )

    @classmethod
    def from_field(cls, *, field, grid, label="field"):
        """Sample a complex (y, x) field on a physical Mesh, zero outside its axes."""
        values = np.asarray(field, dtype=complex).copy()
        if values.shape != (len(grid.y), len(grid.x)) or not np.isfinite(values).all():
            raise ValueError("Expected finite field on the supplied mesh.")

        def profile(modes, ratio, x, y):
            locations = []
            for axis, points in ((grid.x, x), (grid.y, y)):
                if np.any(np.diff(axis) <= 0):
                    raise ValueError("Field axes must increase.")
                locations.append(np.interp(points, axis, np.arange(len(axis)), left=-1, right=-1))
            coordinates = np.column_stack(locations)
            return np.where((coordinates >= 0).all(axis=1), bilinear(data=values, coordinates=coordinates), 0)

        return cls(label=label, profile=profile)

    @classmethod
    def from_fiber(cls, *, fiber, mode="LP01", waist=None):
        """Use a centered Gaussian template with the fiber core radius or a supplied waist."""
        return cls._template(fiber=fiber, core=None, mode=mode, waist=waist)

    @classmethod
    def from_core(cls, *, core, mode="LP01", waist=None):
        """Follow one FiberBundle core with a Gaussian template at each taper ratio."""
        if type(core) is not int or core < 0:
            raise ValueError("Expected a nonnegative core number.")
        return cls._template(core=core, fiber=None, mode=mode, waist=waist)

    @classmethod
    def _template(cls, *, core, fiber, mode, waist):
        if mode not in ("LP01", "LP11"):
            raise ValueError("Use LP01 or LP11, or supply an explicit field.")
        width = None if waist is None else _length(waist)

        def profile(modes, ratio, x, y):
            if core is not None:
                bundle = modes._bundle
                if bundle is None or core >= len(bundle.fibers):
                    raise ValueError("Select an existing core from a live FiberBundle solve.")
                cx, cy = bundle.geometry[1][core] * ratio
                radius = bundle.fibers[core].layers[-1][1] * bundle.core_scale * ratio
            else:
                cx, cy = 0.0, 0.0
                radius = fiber.layers[-1][1]
            local = width or radius
            field = np.exp(-((x - cx) ** 2 + (y - cy) ** 2) / local**2)
            return field if mode == "LP01" else field * (x - cx) / local

        return cls(label=f"{mode} core {core}" if core is not None else mode, profile=profile)

    def project(self, *, modes, ratio):
        """Return complex coefficients ordered by mode, preserving unrepresented power.

        Integrate on native FEM nodes or a uniform Cartesian grid. Full-domain
        fields are required. No normalization is applied after projection.
        """
        if any(mode.fields is None for mode in modes):
            raise ValueError("Spatial ports require full or disk-backed fields.")
        if any(
            getattr(mode.boundaries, side).name != "Zero"
            for mode in modes
            for side in ("left", "right", "top", "bottom")
        ):
            raise ValueError("Spatial ports require a full-domain solve.")
        grid = modes.grid
        if grid.cells is None:
            x, y = np.meshgrid(grid.x, grid.y)
            x, y = x.ravel(), y.ravel()
            mass = None
        else:
            x, y = grid.points.T
            mass = modes[0].basis.mass
        field = np.asarray(self.profile(modes, ratio, x * ratio, y * ratio), dtype=complex)
        if field.shape != x.shape or not np.isfinite(field).all():
            raise ValueError("Expected a finite field at each node.")
        basis = np.column_stack([interp1d(modes.model_parameters.itr_list, mode.fields)(ratio) for mode in modes])
        weighted = basis if mass is None else mass @ basis
        norm = np.linalg.norm(field) if mass is None else np.sqrt(np.vdot(field, mass @ field).real)
        if not np.isfinite(norm) or norm <= 0:
            raise ValueError("The sampled port has zero or invalid norm.")
        return (weighted.conj().T @ field) / (norm * np.sqrt(np.sum(weighted * basis, axis=0)))

    def efficiency(self, *, modes, ratio):
        """Return the unit launch power represented by the retained modes."""
        return float(np.sum(abs(self.project(modes=modes, ratio=ratio)) ** 2))


@dataclass(frozen=True, kw_only=True)
class PortTransfer:
    """Complex output-by-input amplitudes in the specified spatial channels."""

    amplitudes: np.ndarray
    inputs: tuple
    outputs: tuple

    @property
    def power(self):
        """Return independent collection powers. Overlapping ports need not sum to unity."""
        return abs(self.amplitudes) ** 2

    def crosstalk_db(self, *, desired_outputs):
        """Return output powers in dB relative to each input's desired channel."""
        indices = np.asarray(desired_outputs)
        if (
            indices.shape != (len(self.inputs),)
            or indices.dtype.kind not in "iu"
            or np.any(indices < 0)
            or np.any(indices >= len(self.outputs))
        ):
            raise ValueError("Select one valid output index per launch.")
        desired = self.power[indices, np.arange(len(self.inputs))]
        if np.any(desired == 0):
            raise ValueError("Cannot reference a dark output.")
        with np.errstate(divide="ignore"):
            return 10 * np.log10(self.power / desired)

    def plot(self):
        """Return an interactive power heat map."""
        import plotly.graph_objects as go

        return go.Figure(
            go.Heatmap(
                z=self.power,
                x=[p.label for p in self.inputs],
                y=[p.label for p in self.outputs],
                colorscale="Viridis",
            )
        )
