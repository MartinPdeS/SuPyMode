"""
1x1 Coupler
===========
"""

# %%
# Importing the script dependencies
from SuPyMode.grid import FiniteDifference
from SuPyMode import ureg
from SuPyMode import ModeSolver, Boundaries, BoundaryValue, DomainAlignment, CrossSection
from FiberFusing.fiber import FiberLoader

from PyOptik import material

fiber_loader = FiberLoader()
wavelength = 1550 * ureg.nanometer


# %%
# Generating the fiber structure
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Here we define the cladding and fiber structure to model the problem

clad_refractive_index = material("SiO2").compute_refractive_index(
    wavelength.m_as("meter")
)  # Refractive index of silica at the specified wavelength

fiber = fiber_loader.load_fiber(
    "SMF28", clad_refractive_index=clad_refractive_index, remove_cladding=False
)

# %%
# Defining the boundaries of the system
boundaries = [
    Boundaries(right=BoundaryValue.SYMMETRIC, top=BoundaryValue.SYMMETRIC),
    Boundaries(right=BoundaryValue.SYMMETRIC, top=BoundaryValue.ANTI_SYMMETRIC),
]

# %%
# Generating the computing workflow
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Configure the transverse mode solve.
workflow = ModeSolver(
    cross_section=CrossSection(
        fibers=[fiber],
        x_bounds=DomainAlignment.LEFT,
        y_bounds=DomainAlignment.BOTTOM,
        cladding_rotation=0 * ureg.degree,
    ),
    wavelength=wavelength,
    grid=FiniteDifference(resolution=30),
    boundaries=boundaries,
    n_modes=4,
    n_extra_candidates=2,
    debug_mode=0,
    auto_label=True,
    inverse_taper_ratio_end=0.05,
)


modes = workflow.solve()

_ = modes.plot(plot_type="geometry")

# %%
# Field computation: :math:`E_{i,j}`
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
_ = modes.plot(plot_type="field", itr_list=[1.0, 0.1])

# %%
# Effective index: :math:`n^{eff}_{i,j}`
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
_ = modes.plot(plot_type="index")

# %%
# Modal normalized coupling: :math:`C_{i,j}`
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
_ = modes.plot(plot_type="normalized-coupling")

# %%
# Adiabatic criterion: :math:`\tilde{C}_{i,j}`
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
_ = modes.plot(plot_type="adiabatic")

# -
