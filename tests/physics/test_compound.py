"""Analytical propagation through a sequence of FiberFusing transitions."""

import numpy as np
import pytest
import FiberFusing
from SuPyMode import ureg
from .test_propagation import modes


@pytest.mark.parametrize("alpha", [0., 0.2, -0.1])
def test_draw_return(alpha):
    """The reciprocal shoulder cancels transfer and the straight waist preserves modal power."""
    bundle = FiberFusing.FiberBundle.circular(fiber=FiberFusing.Fiber.from_catalog(name="SMF28"), count=1)
    device = bundle.pull(heating_length=50e-6, stretching_length=40e-6, alpha=alpha)
    basis = modes(grid=np.linspace(1, 0.5, 9), betas=[5e6]*2, coupling=1j)
    z = np.unique(np.r_[device.breaks, np.linspace(0, device.length, 37)])
    result = basis.propagate(taper=device, initial_amplitude=[1, 0], t_eval=z*ureg.meter, rtol=1e-10, atol=1e-12)
    np.testing.assert_allclose(result.modal_power[1], np.sin(np.log(device.ratio(z=z)))**2, atol=2e-7)
    np.testing.assert_allclose(result.total_power, 1, atol=1e-8)
    np.testing.assert_allclose(abs(basis.transfer_matrix(taper=device).amplitudes), np.eye(2), atol=2e-6)


def test_join_rounding():
    """A floating-point neighbor of the final solved ratio stays in range."""
    bundle = FiberFusing.FiberBundle.circular(fiber=FiberFusing.Fiber.from_catalog(name="SMF28"), count=1)
    device = bundle.taper(length=50e-6, waist_ratio=np.nextafter(.5, 0.))
    basis = modes(grid=np.linspace(1, .5, 9), betas=[5e6]*2, coupling=1j)
    z, ratios, _ = basis.sample_coupled_mode_operator(taper=device)
    assert len(z) == 9
    assert ratios[-1] == .5
