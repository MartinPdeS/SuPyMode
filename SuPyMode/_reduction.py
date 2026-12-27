"""Residual-checked Rayleigh–Ritz projection for the scalar taper."""
from dataclasses import dataclass
import numpy as np



@dataclass(frozen=True, kw_only=True)
class ReducedBasis:
    """Control snapshot reuse across taper slices.

    Parameters
    ----------
    tolerance : float
        Upper bound on the relative algebraic residual of each candidate.
    maximum_basis_size : int
        Maximum number of mass-orthogonal snapshot vectors.
    check_interval : int
        Force a full solve at least this often to refresh the candidate set.
        A small residual alone cannot detect an omitted eigenbranch.
    """

    tolerance: float = 1e-8
    maximum_basis_size: int = 64
    check_interval: int = 16

    def __post_init__(self):
        if not isinstance(self.tolerance, (float, int)) or not 0 < self.tolerance < 1:
            raise ValueError("tolerance must be in (0, 1).")
        for value in (self.maximum_basis_size, self.check_interval):
            if type(value) is not int or value < 2:
                raise ValueError("Basis size and check interval must be integers of at least two.")


class Projection:
    """Maintain a bounded basis for one fixed transverse discretization."""

    def __init__(self, *, solver, settings):
        self.settings = settings
        self.mass, self.stiffness, self.weighted = solver.mass, solver.stiffness, solver.weighted
        self.count = solver.count
        self.vectors = np.empty((self.mass.shape[0], 0))
        self.steps = 0
        self.accepted = 0
        self.rejected = 0
        self.worst = 0.0

    def enrich(self, *, fields):
        """Add full-order eigenvectors with two mass orthogonalization passes."""
        if self.vectors.shape[1] + self.count > self.settings.maximum_basis_size:
            self.vectors = self.vectors[:, :0]
        previous_size = self.vectors.shape[1]
        for column in fields.T:
            vector = column.copy()
            for _ in range(2):
                vector -= self.vectors @ (self.vectors.T @ (self.mass @ vector))
            norm = np.sqrt(vector @ (self.mass @ vector))
            if norm > 1e-10:
                self.vectors = np.column_stack((self.vectors, vector / norm))
        # Only apply full sparse operators to newly accepted directions.
        for name in ("stiffness", "weighted", "mass"):
            images = getattr(self, name) @ self.vectors[:, previous_size:]
            if previous_size:
                images = np.column_stack((getattr(self, name + "_images"), images))
            setattr(self, name + "_images", images)
        self.k = self.vectors.T @ self.stiffness_images
        self.w = self.vectors.T @ self.weighted_images
        self.steps = 0

    def solve(self, *, squared):
        """Return Ritz pairs only if all full-space residuals pass."""
        self.steps += 1
        if self.vectors.shape[1] < self.count or self.steps >= self.settings.check_interval:
            return None
        values, coefficients = np.linalg.eigh(self.k - squared * self.w)
        values, coefficients = values[:self.count], coefficients[:, :self.count]
        left = self.stiffness_images @ coefficients - squared * (self.weighted_images @ coefficients)
        right = (self.mass_images @ coefficients) * values
        residual = np.max(np.linalg.norm(left - right, axis=0) /
                          (np.linalg.norm(left, axis=0) + np.linalg.norm(right, axis=0)))
        if residual <= self.settings.tolerance and np.all(values < 0):
            self.accepted += 1
            self.worst = max(self.worst, float(residual))
            return self.vectors @ coefficients, values
        self.rejected += 1
        return None
