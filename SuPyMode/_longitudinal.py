"""Translate FiberFusing sections into the scalar coordinates used by SuPyMode."""

import numpy
from FiberFusing.taper import Taper as BundleTaper
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq


class BundleProfile:
    """Sample a self-similar FiberFusing transition for coupled-mode propagation.

    Parameters
    ----------
    taper : BundleTaper
        A single transition with a common scale for all transverse dimensions.
    """

    def __init__(self, *, taper: BundleTaper):
        """Tabulate the relative scale at axial positions in metres."""
        bundle = taper.bundle
        if not numpy.isfinite(taper.length) or taper.waist_ratio == 1:
            raise ValueError("A finite transition with a changing waist ratio is required.")
        if (
            taper.twist or bundle.diffusion or taper.diffusion
            or taper.core_ratio not in (None, taper.waist_ratio)
            or taper.pitch_ratio not in (None, taper.waist_ratio)
            or taper.ellipticity not in (None, bundle.ellipticity)
            or taper.collapse not in (None, bundle.collapse)
            or (taper.fusion_degree is not None and any(value != bundle.fusion_degree for value in taper.fusion_degree))
        ):
            raise ValueError("SuPyMode requires uniform transverse scaling with fixed shape and no diffusion.")
        self.distance = numpy.linspace(0, taper.length, 513)
        self.itr_list = numpy.array([taper.at(z=z).scale / bundle.scale for z in self.distance])
        self.itr_list[[0, -1]] = 1.0, taper.waist_ratio
        # Differentiate the same interpolant used to evaluate the local modal basis.
        self.ratio = CubicSpline(self.distance, self.itr_list, extrapolate=False)
        self.gradient = self.ratio.derivative()

    def evaluate_distance_vs_itr(self, itr):
        """Return axial positions in metres for a vector of dimensionless ratios."""
        return numpy.array([
            brentq(lambda z: self.ratio(z) - value, 0, self.distance[-1])
            if value != self.itr_list[-1] else self.distance[-1]
            for value in itr
        ])

    def evaluate_adiabatic_factor(self, *, itr):
        """Return signed coupling factors in inverse metres for the requested ratios."""
        return -self.gradient(self.evaluate_distance_vs_itr(itr)) / itr
