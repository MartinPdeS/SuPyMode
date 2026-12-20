"""
5x5 Coupler
===========
"""

# %%
# Importing the script dependencies
from SuPyMode.grid import FiniteDifference
from SuPyMode import ureg
from SuPyMode import ModeSolver, Boundaries, DomainAlignment, TransverseStructure, StructureType, BoundaryValue, CrossSection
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
    number_of_fibers=7,
    fusion_degree=0.3,
    fiber_radius=(62.5 * ureg.micrometer).m_as("meter"),
)

clad_structure.refractive_index = clad_refractive_index

fiber_list = [
    fiber_loader.load_fiber(
        "DCF1300S_33",
        clad_refractive_index=clad_refractive_index,
        position=clad_structure.cores[0],
    ),
    fiber_loader.load_fiber(
        "SMF28",
        clad_refractive_index=clad_refractive_index,
        position=clad_structure.cores[1],
    ),
    fiber_loader.load_fiber(
        "DCF1300S_33",
        clad_refractive_index=clad_refractive_index,
        position=clad_structure.cores[2],
    ),
    fiber_loader.load_fiber(
        "SMF28",
        clad_refractive_index=clad_refractive_index,
        position=clad_structure.cores[3],
    ),
    fiber_loader.load_fiber(
        "DCF1300S_33",
        clad_refractive_index=clad_refractive_index,
        position=clad_structure.cores[4],
    ),
    fiber_loader.load_fiber(
        "DCF1300S_33",
        clad_refractive_index=clad_refractive_index,
        position=clad_structure.cores[5],
    ),
    fiber_loader.load_fiber(
        "SMF28",
        clad_refractive_index=clad_refractive_index,
        position=clad_structure.cores[6],
    ),
]


# %%
# Defining the boundaries of the system
boundaries = [Boundaries(right=BoundaryValue.SYMMETRIC)]

# %%
# Generating the computing workflow
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Configure the transverse mode solve.
workflow = ModeSolver(
    cross_section=CrossSection(
        fibers=fiber_list,
        cladding=clad_structure,
        x_bounds=DomainAlignment.LEFT,
        y_bounds=DomainAlignment.CENTERING,
    ),
    wavelength=wavelength,
    grid=FiniteDifference(resolution=80),
    boundaries=boundaries,
    n_modes=4,
    n_extra_candidates=3,
    debug_mode=0,
    inverse_taper_ratio_end=0.1,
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
