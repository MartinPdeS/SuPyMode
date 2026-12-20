"""
Propagation constant: DCFC
==========================
"""

# %%
# Imports
# ~~~~~~~
import numpy
from SuPyMode.grid import FiniteDifference
from SuPyMode import Boundaries, BoundaryValue, CrossSection, DomainAlignment, ModeSolver
from FiberFusing.fiber import FiberLoader

from PyFiberModes.fiber import load_fiber
from tests.reference.test_validation_normalized_coupling import radial_normalized_coupling
import matplotlib.pyplot as plt
from SuPyMode import ureg
import PyFiberModes

wavelength = 1550 * ureg.nanometer
fiber_name = "SMF28"
scale_factor = 8


# %%
# Generating the fiber structure
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Here we define the cladding and fiber structure to model the problem
fiber = FiberLoader().load_fiber(fiber_name, clad_refractive_index=1.4444, remove_cladding=False)
fiber.structure_list[-1].scale(scale_factor)
fiber_list = [fiber]


# %%
# Defining the boundaries of the system
boundaries = [
    Boundaries(left=BoundaryValue.SYMMETRIC, top=BoundaryValue.SYMMETRIC),
]


# %%
# Generating the computing workflow
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Workflow class to define all the computation parameters before initializing the solver
solver = ModeSolver(
    cross_section=CrossSection(
        fibers=fiber_list, x_bounds=DomainAlignment.RIGHT, y_bounds=DomainAlignment.BOTTOM,
    ),
    wavelength=wavelength, boundaries=boundaries, grid=FiniteDifference(resolution=150),
    n_modes=6, n_extra_candidates=10, slice_algorithm="linear", n_slices=400,
    inverse_taper_ratio_end=0.3,
)
modes = solver.solve()
# modes.label_supermodes('LP01', 'LP02', 'LP22', 'LP04')
modes.label_supermodes("LP01", "LP21", "LP02", "LP41", "LP03", "LP22")

modes.plot(plot_type="field").show()

itr_list = modes.model_parameters.itr_list[::8]

# %%
# Computing the analytical values using FiberModes solver.
pyfibermodes_fiber = load_fiber(
    fiber_name=fiber_name, wavelength=wavelength.m_as("meter"), add_air_layer=False
)

pyfibermodes_fiber = pyfibermodes_fiber.scale(scale_factor)

analytical = numpy.empty(itr_list.shape)
for idx, itr in enumerate(itr_list):
    print(idx, itr)
    _fiber = pyfibermodes_fiber.scale(factor=itr)
    analytical[idx] = radial_normalized_coupling(
        fiber=_fiber, modes=(PyFiberModes.LP01, PyFiberModes.LP03)
    )


# %%
# Preparing the figure
figure, ax = plt.subplots(figsize=(12, 4))
ax.set(xlabel="Inverse taper ratio", ylabel="Normalized coupling")
ax.plot(itr_list, abs(analytical), label="Analytical", color="red", linewidth=2)
simulation = modes.by_label("LP01").normalized_coupling.get_values(modes.by_label("LP03")).imag
ax.scatter(modes.model_parameters.itr_list, abs(simulation), label="SuPyMode", color="black", edgecolor="blue", s=80)
ax.legend()
plt.show()
