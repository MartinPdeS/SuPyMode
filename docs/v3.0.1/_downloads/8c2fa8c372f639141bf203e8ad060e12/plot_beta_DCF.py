"""
Effective index: DCF1300S
=========================
"""

# %%
# Imports
# ~~~~~~~
import numpy
from SuPyMode.grid import FiniteDifference
from SuPyMode import ureg
from SuPyMode import ModeSolver, Boundaries, BoundaryValue, DomainAlignment, CrossSection
from FiberFusing.fiber import FiberLoader

from PyOptik import material

from PyFiberModes import LP01
from PyFiberModes.fiber import load_fiber
import matplotlib.pyplot as plt

fiber_loader = FiberLoader()
wavelength = 1550 * ureg.nanometer
fiber_name = "DCF1300S_33"


# %%
# Generating the fiber structure
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Here we define the cladding and fiber structure to model the problem
fiber_list = [
    fiber_loader.load_fiber(
        fiber_name,
        clad_refractive_index=material("SiO2").compute_refractive_index(wavelength.m_as("meter")),
    )  # Refractive index of silica at the specified wavelength
]


# %%
# Defining the boundaries of the system
boundaries = [
    Boundaries(right=BoundaryValue.SYMMETRIC, bottom=BoundaryValue.SYMMETRIC),
    Boundaries(right=BoundaryValue.SYMMETRIC, bottom=BoundaryValue.ANTI_SYMMETRIC),
]

# %%
# Generating the computing workflow
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Configure the transverse mode solve.
workflow = ModeSolver(
    cross_section=CrossSection(
        fibers=fiber_list,
        x_bounds=DomainAlignment.LEFT,
        y_bounds=DomainAlignment.TOP,
        air_padding_factor=1.3,
    ),
    wavelength=wavelength,
    grid=FiniteDifference(resolution=80),
    boundaries=boundaries,
    n_modes=3,
    n_extra_candidates=4,
    debug_mode=0,
    auto_label=True,
    inverse_taper_ratio_end=0.2,
    n_slices=70,
)


modes = workflow.solve()

# %%
# Plotting the geometry
modes.plot_geometry()

# %%
# Plotting the field distribution
modes.plot("field")

itr_list = modes.model_parameters.itr_list

# %%
# Computing the analytical values using FiberModes solver.
dcf_fiber = load_fiber(fiber_name=fiber_name, wavelength=wavelength, add_air_layer=True)

# %%
# Preparing the figure
figure, ax = plt.subplots(1, 1)
ax.set(
    xlabel="Inverse taper ratio",
    ylabel="Effective index",
)

pyfibermodes_mode = LP01
supymode_mode = modes.by_label("LP01")

analytical = numpy.empty(itr_list.shape)
for idx, itr in enumerate(itr_list):
    _fiber = dcf_fiber.scale(factor=itr)
    analytical[idx] = _fiber.get_effective_index(mode=pyfibermodes_mode).m_as("dimensionless")

ax.plot(
    itr_list,
    analytical,
    label=str(pyfibermodes_mode) + ": PyFiberModes",
    linestyle="-",
    linewidth=2,
    color="red",
)

ax.scatter(
    itr_list,
    supymode_mode.index.data,
    label=str(supymode_mode) + ": SuPyMode",
    color="black",
    s=80,
    linestyle="-",
)

ax.legend()

plt.show()


# -
