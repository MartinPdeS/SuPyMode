"""
Multimode effective-index comparison
====================================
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

import PyFiberModes
from PyFiberModes.fiber import load_fiber
import matplotlib.pyplot as plt

fiber_loader = FiberLoader()
wavelength = 1550 * ureg.nanometer
fiber_name = "test_multimode_fiber"
scale_factor = 4

clad_refractive_index = material("SiO2").compute_refractive_index(
    wavelength.m_as("meter")
)  # Refractive index of silica at the specified wavelength


# %%
# Generating the fiber structure
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Here we define the cladding and fiber structure to model the problem
fiber = fiber_loader.load_fiber(
    fiber_name, clad_refractive_index=clad_refractive_index, remove_cladding=False
)
fiber_list = [fiber]


# %%
# Defining the boundaries of the system
boundaries = [
    Boundaries(right=BoundaryValue.SYMMETRIC, bottom=BoundaryValue.SYMMETRIC),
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
        air_padding_factor=2.0,
    ),
    wavelength=wavelength,
    grid=FiniteDifference(resolution=180),
    boundaries=boundaries,
    n_modes=7,
    n_extra_candidates=6,
    debug_mode=1,
    auto_label=True,
    inverse_taper_ratio_end=0.4,
    n_slices=100,
)



modes = workflow.solve()

# %%
# Plotting the geometry
modes.plot_geometry()


modes.label_supermodes("LP01", "LP21", "LP02", "LP03", "LP22", "LP41")


# %%
# Plotting the field distribution
modes.plot(plot_type="field")

itr_list = modes.model_parameters.itr_list


# %%
# Computing the analytical values using FiberModes solver.
initial_fiber = load_fiber(
    fiber_name=fiber_name, wavelength=wavelength, add_air_layer=False
)


# %%
# Preparing the figure
figure, ax = plt.subplots(1, 1, figsize=(12, 6))

ax.set(xlabel="Inverse taper ratio", ylabel="Effective index")


def get_index_pyfibermodes(mode, itr_list, fiber):
    analytical = numpy.empty(itr_list.shape)

    for idx, itr in enumerate(itr_list):
        tapered_fiber = fiber.scale(factor=itr)
        analytical[idx] = tapered_fiber.get_effective_index(mode=mode).m_as("dimensionless")

    return analytical


for idx, mode in enumerate(["LP01", "LP02", "LP03"]):
    color = f"C{idx}"

    supymode_mode = modes.by_label(mode)
    ax.scatter(
        itr_list,
        supymode_mode.index.data,
        label=str(supymode_mode) + " (SupyMode)",
        color=color,
        s=80,
        linestyle="-",
    )

    analytical = get_index_pyfibermodes(
        mode=getattr(PyFiberModes, mode), itr_list=itr_list, fiber=initial_fiber
    )

    ax.plot(
        itr_list,
        analytical,
        label=str(mode) + " (Analytical)",
        linestyle="-",
        linewidth=2,
        color=color,
    )

plt.legend()
plt.grid()
plt.show()
