"""
1x1 Coupler
===========
"""

# %%
# Importing the script dependencies
import numpy
from SuPyMode.grid import FiniteDifference
from SuPyMode import ureg
from SuPyMode import ModeSolver, Boundaries, BoundaryValue, CrossSection
from SuPyMode.cross_section import GenericFiber, GradedIndex
from PyOptik import material

wavelength = 1550 * ureg.nanometer


# %%
# Generating the fiber structure
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Here we define the cladding and fiber structure to model the problem

clad_refractive_index = material("SiO2").compute_refractive_index(
    wavelength.m_as("meter")
)  # Refractive index of silica at the specified wavelength

fiber = GenericFiber()

fiber.create_and_add_new_structure(
    name="cladding", refractive_index=1.4450, radius=(62.5 * ureg.micrometer).m_as("meter")
)

graded_index = GradedIndex(inside=1.4480, outside=1.4450)

fiber.create_and_add_new_structure(
    name="core", refractive_index=graded_index, radius=(8 * ureg.micrometer).m_as("meter")
)


# %%
# Defining the boundaries of the system
boundaries = [
    Boundaries(right=BoundaryValue.SYMMETRIC, top=BoundaryValue.SYMMETRIC),
]

# %%
# Generating the computing workflow
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Configure the transverse mode solve.
workflow = ModeSolver(
    cross_section=CrossSection(
        fibers=[fiber],
        x_bounds=numpy.array([-70, 0]) * ureg.micrometer,
        y_bounds=numpy.array([-70, 0]) * ureg.micrometer,
    ),
    wavelength=wavelength,
    grid=FiniteDifference(resolution=120),
    boundaries=boundaries,
    n_modes=4,
    n_extra_candidates=2,
    debug_mode=1,
    auto_label=True,
    inverse_taper_ratio_end=0.05,
)


modes = workflow.solve()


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
