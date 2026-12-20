"""
Effective index: DCF1300S
=========================

Compare matched mode labels at 1550 nm with the PyFiberModes 1.2 reference.
Check grid and boundary sensitivity before interpreting a discrepancy.
"""

# %%
import matplotlib.pyplot as plt
from PyFiberModes import LP01
from PyFiberModes.fiber import load_fiber
from PyOptik import material
from SuPyMode import Boundaries, BoundaryValue, CrossSection, DomainAlignment, ModeSolver, ureg
from SuPyMode.grid import FiniteDifference

wavelength = 1550 * ureg.nanometer
fiber_name = "DCF1300S_33"
section = CrossSection(x_bounds=DomainAlignment.LEFT, y_bounds=DomainAlignment.TOP, air_padding_factor=1.3)
section.add_fiber(name=fiber_name, clad_refractive_index=material("SiO2").compute_refractive_index(wavelength.m_as("meter")))
boundaries = [
    Boundaries(right=BoundaryValue.SYMMETRIC, bottom=BoundaryValue.SYMMETRIC),
    Boundaries(right=BoundaryValue.SYMMETRIC, bottom=BoundaryValue.ANTI_SYMMETRIC),
]
solver = ModeSolver(
    cross_section=section, wavelength=wavelength, boundaries=boundaries,
    grid=FiniteDifference(resolution=80), n_modes=3, n_extra_candidates=4,
    inverse_taper_ratio_end=0.85, n_slices=9, adaptive_max_slices=49,
)

# %%
# Check the sampled quadrant before reconstructing the full fields.
solver.build_grid().plot(show_grid=True)

# %%
modes = solver.solve()
reference = load_fiber(fiber_name=fiber_name, wavelength=wavelength, add_air_layer=True)
ratios = modes.model_parameters.itr_list
expected = [reference.scale(factor=ratio).get_effective_index(mode=LP01).m_as("dimensionless") for ratio in ratios]

# %%
# Overlay the reference on the built-in effective-index plot.
figure = modes.plot_index(mode_of_interest=[modes.by_label("LP01")], show=False)
axis = figure.axes[0]
axis.plot(ratios, expected, "--", label="PyFiberModes")
axis.legend()
plt.show()
