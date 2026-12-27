"""Scalar Lagrange fields and interface integrals in reference coordinates."""
from dataclasses import dataclass
from functools import cached_property
import numpy as np
from SuPyMode._numerics import interp1d
from SuPyMode import representation


@dataclass(eq=False, kw_only=True)
class ElementBasis:
    """Shared mesh in metres and piecewise constant relative permittivity."""

    space: object
    origin: np.ndarray
    permittivity: np.ndarray

    def __post_init__(self):
        if self.permittivity.shape != (len(self.space.cells),) or not np.isfinite(self.permittivity).all() or np.any(self.permittivity <= 0):
            raise ValueError("Expected positive finite permittivity per triangle.")

    @cached_property
    def mass(self):
        """Return the consistent nodal mass matrix in square metres."""
        return self.space.mass()

    @cached_property
    def dilation(self):
        """Integrate r dot grad(n²) exactly for straight P1 or P2 element edges.

        For each internal edge, multiply the jump from the first cell to
        the second by the outward normal dotted with position and edge
        length. The outer Dirichlet trace vanishes.
        """
        from OptiFEM import SparseMatrix
        cells = self.space.cells
        vertices = cells[:, :3]
        endpoints = np.stack((vertices, np.roll(vertices, -1, axis=1)), axis=2).reshape(-1, 2)
        keys = np.sort(endpoints, axis=1)
        order = np.lexsort(keys.T)
        pairs = np.flatnonzero(np.all(np.diff(keys[order], axis=0) == 0, axis=1))
        first, second = order[pairs], order[pairs + 1]
        jump = self.permittivity[second // 3] - self.permittivity[first // 3]
        active = jump != 0
        first = first[active]
        nodes = endpoints[first]
        points = self.space.points + self.origin
        a, b = points[nodes].transpose(1, 0, 2)
        normal = (b - a)[:, ::-1] * [1, -1]
        opposite = points[cells[first // 3, (first + 2) % 3]]
        side = -np.sign(np.sum(normal * (opposite - a), axis=1))
        weights = jump[active] * side * np.sum(a * normal, axis=1)
        if cells.shape[1] == 6:
            nodes = np.column_stack((nodes, cells[first // 3, 3 + first % 3]))
            local = np.array([[4, -1, 2], [-1, 4, 2], [2, 2, 16]]) / 30
        else:
            local = np.array([[2, 1], [1, 2]]) / 6
        rows, columns = np.broadcast_arrays(nodes[:, :, None], nodes[:, None, :])
        data = weights[:, None, None] * local
        return SparseMatrix.from_coo(size=len(points), rows=rows.ravel(), columns=columns.ravel(), values=data.ravel())


@dataclass(eq=False, kw_only=True)
class ElementMode:
    """Mass-normalized scalar mode with fields of shape (nodes, slices) in 1/m."""

    basis: ElementBasis
    fields: np.ndarray
    model_parameters: object
    boundaries: object
    mode_number: int
    solver_number: int
    eigenvalues: np.ndarray
    label: str
    store: object = None
    tracked_index: int = 0

    def __post_init__(self):
        if self.store is None and (self.fields.shape != (len(self.basis.space.points), len(self.itr_list)) or not np.isfinite(self.fields).all()):
            raise ValueError("Invalid nodal fields.")
        if self.eigenvalues.shape != self.itr_list.shape or not np.all(np.isfinite(self.eigenvalues) & (self.eigenvalues < 0)):
            raise ValueError("Expected one negative eigenvalue per slice.")

    @property
    def itr_list(self):
        """Dimensionless scale factors in solve order."""
        return self.model_parameters.itr_list

    @property
    def ID(self):
        """Return mode and boundary sector numbers."""
        return self.mode_number, self.solver_number

    @property
    def stylized_label(self):
        """Return the plot label."""
        return f"${self.label}$"

    def get_betas(self):
        """Return propagation constants in radians per metre."""
        return np.sqrt(-self.eigenvalues) / self.itr_list

    def get_index(self):
        """Return effective indices."""
        return self.get_betas() / self.model_parameters.wavenumber

    def get_eigen_value(self):
        """Return negative squared reference propagation constants."""
        return self.eigenvalues

    def get_norm(self, slice_number, normalization_type="l2"):
        """Return the physical L2 norm, peak amplitude or half integrated power."""
        column = self.fields[:, slice_number]
        if normalization_type == "max":
            return np.abs(column).max()
        power = column @ (self.basis.mass @ column) * self.itr_list[slice_number] ** 2
        if normalization_type == "cmt":
            return power / 2
        if normalization_type != "l2":
            raise ValueError("Unknown field normalization.")
        return np.sqrt(power)

    def get_overlap_integrals_with_mode(self, other):
        """Return absolute physical overlaps for corresponding slices."""
        if self.basis is not other.basis:
            raise ValueError("Modes must share a finite element basis.")
        return np.abs(np.sum(self.fields * (self.basis.mass @ other.fields), axis=0)) * self.itr_list**2

    def is_computation_compatible(self, other):
        """Return whether intermodal coupling is defined on a shared mesh."""
        return self is not other and self.basis is other.basis

    def get_normalized_coupling_with_mode(self, other):
        """Return dimensionless scalar coupling using the permittivity jumps."""
        if not self.is_computation_compatible(other):
            return np.zeros_like(self.itr_list, dtype=complex)
        left, right = self.get_betas(), other.get_betas()
        gap = left - right
        if np.any(np.abs(gap) <= 64 * np.finfo(float).eps * np.maximum(left, right)):
            raise ValueError("Individual coupling is undefined within a degenerate eigenspace.")
        if self.store is None:
            overlap = np.sum(self.fields * (self.basis.dilation @ other.fields), axis=0) * self.itr_list**2
        else:
            overlap = self.store.overlaps[self.solver_number][:, self.tracked_index, other.tracked_index]
        return -0.5j * self.model_parameters.wavenumber**2 * overlap / (gap * np.sqrt(left * right))

    def get_beating_length_with_mode(self, other):
        """Return beat lengths in metres."""
        return 2 * np.pi / np.abs(self.get_betas() - other.get_betas())

    def get_adiabatic_with_mode(self, other):
        """Return adiabatic criteria in inverse metres."""
        return np.abs((self.get_betas() - other.get_betas()) / self.get_normalized_coupling_with_mode(other))

    def sample(self, *, values):
        """Evaluate nodal amplitudes on the Cartesian display grid."""
        width, height = self.basis.space.points.max(axis=0)
        data = self.basis.space.sample_grid(values=values, x=np.linspace(0, width, len(self.model_parameters.x_vector)),
                                            y=np.linspace(0, height, len(self.model_parameters.y_vector)))
        if not np.isfinite(data).all():
            raise RuntimeError("Field interpolation failed on the output grid.")
        return data

    def nodal_field(self, *, step):
        """Read a retained native field, including a sparse checkpoint if available."""
        if self.fields is not None:
            return self.fields[:,step]
        if not -len(self.itr_list) <= step < len(self.itr_list):
            raise IndexError(step)
        key = (self.solver_number, step % len(self.itr_list))
        if key not in self.store.checkpoints:
            raise ValueError("No field was retained at this step.")
        return self.store.checkpoints[key][:,self.tracked_index]

    def get_fields(self):
        """Sample on demand, returning (slices, y, x) in inverse metres."""
        if self.fields is None:
            raise ValueError("Full fields were not retained.")
        return np.stack([self.sample(values=column) for column in self.fields.T])

    def get_field_interpolation(self, itr):
        """Interpolate the nodal field at a taper ratio before sampling."""
        return self.sample(values=interp1d(self.itr_list, self.fields)(itr))

    beta = property(representation.Beta)
    field = property(representation.Field)
    index = property(representation.Index)
    eigenvalue = property(representation.EigenValue)
    normalized_coupling = property(representation.NormalizedCoupling)
    adiabatic = property(representation.Adiabatic)
    beating_length = property(representation.BeatingLength)
