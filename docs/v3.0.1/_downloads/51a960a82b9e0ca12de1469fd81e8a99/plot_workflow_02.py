"""
2x2 Coupler
===========
"""

# %%
# Importing the script dependencies
from SuPyMode.grid import FiniteDifference
from SuPyMode import ureg
from SuPyMode import ModeSolver, Boundaries, BoundaryValue, DomainAlignment, TransverseStructure, StructureType, CrossSection
from FiberFusing.fiber import FiberLoader


from PyOptik import material

fiber_loader = FiberLoader()
wavelength = 1550 * ureg.nanometer

# %%
# Generating the fiber structure
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Here we define the cladding and fiber structure to model the problem
clad_structure = TransverseStructure()

clad_structure.add_structure(
    structure_type=StructureType.CIRCULAR,
    number_of_fibers=4,
    fusion_degree=0.5,
    fiber_radius=(62.5 * ureg.micrometer).m_as("meter"),
)

clad_structure.refractive_index = material("SiO2").compute_refractive_index(
    wavelength.m_as("meter")
)  # Refractive index of silica at the specified wavelength


fiber_list = [
    fiber_loader.load_fiber(
        "DCF1300S_33",
        clad_refractive_index=clad_structure.refractive_index,
        position=clad_structure.cores[0],
    ),
    fiber_loader.load_fiber(
        "DCF1300S_26",
        clad_refractive_index=clad_structure.refractive_index,
        position=clad_structure.cores[1],
    ),
    fiber_loader.load_fiber(
        "DCF1300S_42",
        clad_refractive_index=clad_structure.refractive_index,
        position=clad_structure.cores[2],
    ),
    fiber_loader.load_fiber(
        "DCF1300S_33",
        clad_refractive_index=clad_structure.refractive_index,
        position=clad_structure.cores[3],
    ),
]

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
        fibers=fiber_list,
        cladding=clad_structure,
        x_bounds=DomainAlignment.LEFT,
        y_bounds=DomainAlignment.BOTTOM,
    ),
    wavelength=wavelength,
    grid=FiniteDifference(resolution=60),
    boundaries=boundaries,
    n_modes=2,
    n_extra_candidates=2,
    debug_mode=0,
    auto_label=True,
    inverse_taper_ratio_end=0.1,
)


modes = workflow.solve()

modes.plot_geometry()

# %%
# Field computation: :math:`E_{i,j}`
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
_ = modes.plot(plot_type="field", itr_list=[1.0, 0.1])

# %%
# Effective index: :math:`n^{eff}_{i,j}`
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
_ = modes.plot(plot_type="beta")

# %%
# Modal normalized coupling: :math:`C_{i,j}`
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
_ = modes.plot(plot_type="normalized-coupling")

# %%
# Adiabatic criterion: :math:`\tilde{C}_{i,j}`
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
_ = modes.plot(plot_type="adiabatic", save_as="test.png")


# -
