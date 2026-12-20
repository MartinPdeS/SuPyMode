"""
Step-index modes of SMF28
=========================

Use the lower-left quadrant to compare even and odd reflection conditions at the horizontal axis.
"""

# %%
from PyOptik import material
from SuPyMode import Boundaries, BoundaryValue, CrossSection, DomainAlignment, ModeSolver, ureg
from SuPyMode.grid import FiniteDifference

wavelength = 1550 * ureg.nanometer
fiber_name = "SMF28"
section = CrossSection(x_bounds=DomainAlignment.LEFT, y_bounds=DomainAlignment.BOTTOM)
section.add_fiber(name=fiber_name, clad_refractive_index=material("SiO2").compute_refractive_index(wavelength.m_as("meter")))
boundaries = [
    Boundaries(right=BoundaryValue.SYMMETRIC, top=BoundaryValue.SYMMETRIC),
    Boundaries(right=BoundaryValue.SYMMETRIC, top=BoundaryValue.ANTI_SYMMETRIC),
]
solver = ModeSolver(
    cross_section=section, wavelength=wavelength, boundaries=boundaries,
    grid=FiniteDifference(resolution=61), n_modes=4, n_extra_candidates=2,
    inverse_taper_ratio_end=0.97, n_slices=5, adaptive_max_slices=25,
)

# %%
# Check the sampled quadrant before reconstructing the full fields.
solver.build_grid().plot(show_grid=True)

# %%
modes = solver.solve()
modes.plot_field(slice_list=[0, -1])
