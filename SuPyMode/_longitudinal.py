"""Translate FiberFusing sections into the scalar coordinates used by SuPyMode."""

import numpy
from FiberFusing import taper as longitudinal



BundleTaper = longitudinal.Taper | longitudinal.TaperSequence


class BundleProfile:
    """Sample a self-similar FiberFusing transition for coupled-mode propagation.

    Parameters
    ----------
    taper : BundleTaper
        One or more transitions with a common scale for all transverse dimensions.
    """

    def __init__(self, *, taper: BundleTaper):
        """Tabulate the relative scale at axial positions in metres."""
        self.source = taper
        if not taper.self_similar:
            raise ValueError("SuPyMode requires uniform transverse scaling with fixed shape and no diffusion.")
        self.distance = taper.breaks
        self.itr_list = taper.ratio(z=self.distance)

    def ratio(self, distance):
        """Evaluate dimensionless radius ratio at positions in metres."""
        return self.source.ratio(z=distance)

    def gradient(self, distance):
        """Evaluate the ratio derivative in inverse metres."""
        return self.source.gradient(z=distance)

    def crossings(self, *, grid):
        """Return all axial grid crossings and segment boundaries in metres."""
        positions = list(self.distance)
        for start, end, left, right in zip(self.distance, self.distance[1:], self.itr_list, self.itr_list[1:]):
            # A join rounded one ulp past a modal node must not impose a near-zero integration step.
            tolerance = 32 * numpy.finfo(float).eps * max(abs(left), abs(right))
            for value in grid[(grid > min(left, right) + tolerance) & (grid < max(left, right) - tolerance)]:
                low, high = start, end
                for _ in range(52):
                    middle = (low + high) / 2
                    if (self.ratio(middle) < value) == (left < right):
                        low = middle
                    else:
                        high = middle
                positions.append((low + high) / 2)
        return numpy.unique(positions)
