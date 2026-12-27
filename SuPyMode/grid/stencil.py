"""Centered Cartesian Laplacian with zero exterior or parity continuation."""

from dataclasses import dataclass
from enum import Enum
from functools import lru_cache
import numpy as np


class BoundaryValue(Enum):
    """Continuation of the field outside a transverse edge."""

    ZERO = "zero"
    SYMMETRIC = "symmetric"
    ANTI_SYMMETRIC = "anti-symmetric"


@dataclass(frozen=True, kw_only=True)
class Boundaries:
    """Set each face to a BoundaryValue. The longitudinal faces must remain zero."""

    left: BoundaryValue = BoundaryValue.ZERO
    right: BoundaryValue = BoundaryValue.ZERO
    bottom: BoundaryValue = BoundaryValue.ZERO
    top: BoundaryValue = BoundaryValue.ZERO
    front: BoundaryValue = BoundaryValue.ZERO
    back: BoundaryValue = BoundaryValue.ZERO

    @property
    def pairs(self):
        """Return ordered low and high faces for x, y and z."""
        return ((self.left, self.right), (self.bottom, self.top), (self.front, self.back))


@lru_cache(maxsize=32)
def _axis(*, size, spacing, accuracy, faces):
    """Return a sparse second derivative in inverse square metres."""
    radius = accuracy // 2
    if radius >= size:
        raise ValueError("Stencil radius must be smaller than the grid axis.")
    # Centered 2r-order second derivative, using ratios of binomial coefficients.
    weights = []
    ratio = 2.0
    for offset in range(1, radius + 1):
        ratio *= -(radius + 1 - offset) / (radius + offset)
        weights.append(-ratio / offset**2)
    coefficients = np.array([*weights[::-1], -2 * sum(weights), *weights]) / spacing**2
    rows = np.arange(size).repeat(2 * radius + 1)
    columns = rows + np.tile(np.arange(-radius, radius + 1), size)
    values = np.tile(coefficients, size)
    for edge, outside, face in ((0, columns < 0, faces[0]), (size - 1, columns >= size, faces[1])):
        columns[outside] = 2 * edge - columns[outside]
        if face == BoundaryValue.ZERO:
            values[outside] = 0
        elif face == BoundaryValue.ANTI_SYMMETRIC:
            values[outside] *= -1
    keys, inverse = np.unique(rows * size + columns, return_inverse=True)
    return keys // size, keys % size, np.bincount(inverse, weights=values)


def laplacian(*, shape, spacing, accuracy, boundaries):
    """Assemble a sparse Laplacian for (nx, ny) counts and (dx, dy) metre steps, x fastest."""
    horizontal, vertical = (
        _axis(size=count, spacing=step, accuracy=accuracy, faces=faces)
        for count, step, faces in zip(shape, spacing, boundaries.pairs[:2], strict=True)
    )
    nx, ny = shape
    x, y = np.arange(nx), np.arange(ny) * nx
    rows, columns = [
        np.concatenate(((horizontal[index][:, None] + y).ravel(), (vertical[index][:, None] * nx + x).ravel()))
        for index in (0, 1)
    ]
    values = np.r_[np.repeat(horizontal[2], ny), np.repeat(vertical[2], nx)]
    keys, inverse = np.unique(rows * (nx * ny) + columns, return_inverse=True)
    values = np.bincount(inverse, weights=values)
    active = values != 0
    return np.column_stack((keys[active] % (nx * ny), keys[active] // (nx * ny), values[active]))
