"""
4x4 Coupler [linear]
====================
"""

# %%
# Importing the script dependencies
from SuPyMode.grid import FiniteDifference
from SuPyMode import ureg
from SuPyMode import Taper, ModeSolver, Boundaries, DomainAlignment, TransverseStructure, StructureType, CrossSection
from FiberFusing.fiber import FiberLoader


fiber_loader = FiberLoader()
wavelength = 1550 * ureg.nanometer

clad_refractive_index = 1.4444


# %%
# Generating the fiber structure
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Here we define the cladding and fiber structure to model the problem
clad_structure = TransverseStructure()

clad_structure.add_structure(
    structure_type=StructureType.CIRCULAR,
    number_of_fibers=3,
    fusion_degree=0.3,
    fiber_radius=(62.5 * ureg.micrometer).m_as("meter"),
)

clad_structure.refractive_index = clad_refractive_index


fiber_list = [
    fiber_loader.load_fiber(
        "DCF1300S_20",
        clad_refractive_index=clad_refractive_index,
        position=clad_structure.cores[0],
    ),
    fiber_loader.load_fiber(
        "DCF1300S_26",
        clad_refractive_index=clad_refractive_index,
        position=clad_structure.cores[1],
    ),
    fiber_loader.load_fiber(
        "DCF1300S_33",
        clad_refractive_index=clad_refractive_index,
        position=clad_structure.cores[2],
    ),
]

capillary_tube = TransverseStructure()

capillary_tube.add_center_fiber(
    fiber_radius=(150 * ureg.micrometer).m_as("meter"),
)

capillary_tube.refractive_index = clad_structure.refractive_index - 15e-3

# %%
# Generating the computing workflow
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Configure the transverse mode solve.
workflow = ModeSolver(
    cross_section=CrossSection(
        fibers=fiber_list,
        cladding=clad_structure,
        capillary=capillary_tube,
        x_bounds=DomainAlignment.CENTERING,
        y_bounds=DomainAlignment.CENTERING,
    ),
    wavelength=wavelength,
    grid=FiniteDifference(resolution=30),
    boundaries=[
        Boundaries()
    ],
    n_modes=3,
    n_extra_candidates=6,
    debug_mode=0,
    auto_label=False,
    inverse_taper_ratio_end=0.1,
)


modes = workflow.solve()

profile = Taper(initial_radius=62.5 * ureg.micrometer, symmetric=False, add_end_of_taper_section=False)

# %%
# Adding a first taper segment with large initial heating length (i.e. slow reduction)
profile.add_taper_segment(
    alpha=0, initial_heating_length=0.1 * ureg.millimeter, stretching_length=0.1 * ureg.millimeter
)

profile.initialize()

propagation = modes.propagate(
    add_coupling=True, taper=profile, initial_amplitude=[1, 0, 0]
)

propagation.plot()
# -
