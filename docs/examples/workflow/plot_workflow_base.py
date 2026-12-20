"""
1x1 Coupler -- Base Workflow
============================
"""

# %%
# Importing the script dependencies
from SuPyMode.grid import FiniteDifference
from SuPyMode import CrossSection, ModeSolver, ureg
from SuPyMode import TransverseStructure, Boundaries, BoundaryValue, DomainAlignment, StructureType
from SuPyMode.cross_section import GenericFiber

wavelength = 1550 * ureg.nanometer

clad_structure = TransverseStructure()

clad_structure.add_structure(
    structure_type=StructureType.CIRCULAR,
    number_of_fibers=2,
    fusion_degree=0.9,
    fiber_radius=(62.5 * ureg.micrometer).m_as("meter"),
)

clad_structure.refractive_index = 1.4444

fiber_0 = GenericFiber(position=clad_structure.cores[0])

fiber_0.create_and_add_new_structure(
    name="core", refractive_index=1.4480, radius=(4.2 * ureg.micrometer).m_as("meter")
)

fiber_1 = GenericFiber(position=clad_structure.cores[1])

fiber_1.create_and_add_new_structure(
    name="core", refractive_index=1.4460, radius=(6.2 * ureg.micrometer).m_as("meter")
)

cross_section = CrossSection(
    fibers=[fiber_0, fiber_1], cladding=clad_structure,
    x_bounds=DomainAlignment.LEFT, y_bounds=DomainAlignment.CENTERING,
)
solver = ModeSolver(
    cross_section=cross_section, wavelength=wavelength, grid=FiniteDifference(resolution=80),
    boundaries=[
        Boundaries(right=BoundaryValue.SYMMETRIC),
        Boundaries(right=BoundaryValue.ANTI_SYMMETRIC),
    ],
    n_modes=2, n_extra_candidates=3,
)
modes = solver.solve()
modes.plot_geometry()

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
