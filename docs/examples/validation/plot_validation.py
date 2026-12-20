"""
Multimode effective-index comparison
====================================

Compare matched mode labels at 1550 nm with the PyFiberModes 1.2 reference.
Check grid and boundary sensitivity before interpreting a discrepancy.
"""

# %%
import matplotlib.pyplot as plt
import numpy as np
import PyFiberModes
from PyFiberModes.fiber import load_fiber
from PyOptik import material
from SuPyMode import Boundaries, BoundaryValue, CrossSection, DomainAlignment, ModeSolver, ureg
from SuPyMode.grid import FiniteDifference

wavelength = 1550 * ureg.nanometer
fiber_name = "test_multimode_fiber"
section = CrossSection(x_bounds=DomainAlignment.LEFT, y_bounds=DomainAlignment.TOP, air_padding_factor=2.0)
section.add_fiber(name=fiber_name, clad_refractive_index=material("SiO2").compute_refractive_index(wavelength.m_as("meter")))
boundaries = [
    Boundaries(right=BoundaryValue.SYMMETRIC, bottom=BoundaryValue.SYMMETRIC),
]
solver = ModeSolver(
    cross_section=section, wavelength=wavelength, boundaries=boundaries,
    grid=FiniteDifference(resolution=101), n_modes=7, auto_label=False, n_extra_candidates=6,
    inverse_taper_ratio_end=0.85, n_slices=9, adaptive_max_slices=49,
)

# %%
# Check the sampled quadrant before reconstructing the full fields.
solver.build_grid().plot(show_grid=True)

# %%
modes = solver.solve()
# For this grid, the radial modes have zero, one and two circular nodes.
radial = [modes[0], modes[2], modes[5]]
modes.plot_field(mode_of_interest=radial, slice_list=[0, -1])

# %%
# Compare the signed error at the same taper ratios for each solver.
reference = load_fiber(fiber_name=fiber_name, wavelength=wavelength, add_air_layer=False)
ratios = modes.model_parameters.itr_list
for mode, label in zip(radial, ("LP01", "LP02", "LP03"), strict=True):
    expected = [
        reference.scale(factor=ratio).get_effective_index(mode=getattr(PyFiberModes, label)).m_as("dimensionless")
        for ratio in ratios
    ]
    plt.plot(ratios, mode.index.data - np.array(expected), "o-", label=label)
plt.axhline(0, color="0.5", ls="--")
plt.xlabel("Inverse taper ratio")
plt.ylabel("Effective index difference (SuPyMode − PyFiberModes)")
plt.legend()
plt.show()
