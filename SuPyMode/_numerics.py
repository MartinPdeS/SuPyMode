"""Small interpolation and sampling routines used by the scalar solver."""

import numpy as np


def interp1d(x, y, *, axis=-1):
    """Interpolate along a monotone coordinate without extrapolation."""
    x = np.asarray(x)
    y = np.moveaxis(y, axis, -1)
    if x[-1] < x[0]:
        x, y = x[::-1], y[..., ::-1]
    if x.size < 2 or np.any(np.diff(x) <= 0):
        raise ValueError("Interpolation requires distinct monotone samples.")

    def evaluate(points):
        points = np.asarray(points)
        if np.any((points < x[0]) | (points > x[-1])):
            raise ValueError("Outside interpolation range.")
        upper = np.searchsorted(x, points).clip(1, x.size - 1)
        lower = upper - 1
        fraction = (points - x[lower]) / (x[upper] - x[lower])
        result = (1 - fraction) * y[..., lower] + fraction * y[..., upper]
        return np.moveaxis(result, -1, axis) if points.ndim == 1 else result

    return evaluate


def bilinear(*, data, coordinates):
    """Sample an image at fractional (x, y) columns and rows, clamping edges."""
    x, y = np.clip(coordinates, 0, np.array(data.shape[::-1]) - 1).T
    i, j = x.astype(int), y.astype(int)
    k, l = np.minimum(i + 1, data.shape[1] - 1), np.minimum(j + 1, data.shape[0] - 1)
    a, b = x - i, y - j
    return (1 - b) * ((1 - a) * data[j, i] + a * data[j, k]) + b * ((1 - a) * data[l, i] + a * data[l, k])


def interface_distance(*, interface, spacing):
    """Compute Euclidean distance to the nearest marked pixel by separable minimization."""
    distance = np.where(interface, 0.0, np.inf)
    for step in spacing:
        axis = np.arange(distance.shape[1]) * step
        cost = (axis[:, None] - axis) ** 2
        distance = np.stack([np.min(cost + row, axis=1) for row in distance]).T
    return np.sqrt(distance)
