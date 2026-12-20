"""
3x3 Coupler
===========
"""

# %%
# Importing the script dependencies
from SuPyMode.grid import FiniteDifference
from SuPyMode import ureg
from SuPyMode import ModeSolver, Boundaries, DomainAlignment, TransverseStructure, StructureType, CrossSection
from SuPyMode.cross_section import GenericFiber
from FiberFusing.fiber import FiberLoader


from PyOptik import material

# %%
# Creating the fiber list for mesh
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# In this example we want to simulate a single fiber at wavelength 1550 nm.
fiber_loader = FiberLoader()
wavelength = 1550 * ureg.nanometer

# %%
# Generating the fiber structure
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Here we define the cladding and fiber structure to model the problem
clad_refractive_index = material("SiO2").compute_refractive_index(
    wavelength.m_as("meter")
)  # Refractive index of silica at the specified wavelength

clad_structure = TransverseStructure()

clad_structure.add_structure(
    structure_type=StructureType.CIRCULAR,
    number_of_fibers=3,
    fusion_degree=0.3,
    fiber_radius=(62.5 * ureg.micrometer).m_as("meter"),
)

clad_structure.refractive_index = clad_refractive_index

custom_fiber = GenericFiber(position=clad_structure.cores[0])
custom_fiber.create_and_add_new_structure(
    radius=(62.5 * ureg.micrometer).m_as("meter"), refractive_index=clad_refractive_index, name="outer-clad"
)

custom_fiber.create_and_add_new_structure(radius=(20 * ureg.micrometer).m_as("meter"), NA=0.13, name="inner-clad")
custom_fiber.create_and_add_new_structure(radius=(4.6 * ureg.micrometer).m_as("meter"), NA=0.13, name="core")

fiber_list = [
    fiber_loader.load_fiber(
        "DCF1300S_42",
        clad_refractive_index=clad_refractive_index,
        position=clad_structure.cores[1],
    ),
    fiber_loader.load_fiber(
        "DCF1300S_33",
        clad_refractive_index=clad_refractive_index,
        position=clad_structure.cores[2],
    ),
    custom_fiber,
]

# %%
# Defining the boundaries of the system
boundaries = [
    Boundaries(),
]

# %%
# Generating the computing workflow
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Configure the transverse mode solve.
workflow = ModeSolver(
    cross_section=CrossSection(
        fibers=fiber_list,
        cladding=clad_structure,
        x_bounds=DomainAlignment.CENTERING,
        y_bounds=DomainAlignment.CENTERING,
    ),
    wavelength=wavelength,
    grid=FiniteDifference(resolution=40),
    boundaries=boundaries,
    n_modes=2,
    n_extra_candidates=5,
    debug_mode=3,
    auto_label=True,
    inverse_taper_ratio_end=0.05,
)


modes = workflow.solve()

# %%
# Field computation: :math:`E_{i,j}`
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
_ = modes.plot(plot_type="field", slice_list=[], itr_list=[1.0, 0.3, 0.1])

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
