"""
Does the mode splitting converge?
=================================

Two effective indices can move together while their small difference
changes appreciably. Test both observables over a short taper.
"""

# sphinx_gallery_thumbnail_number = 3

# %%
# Use the full domain to retain both even and odd supermodes.
import matplotlib.pyplot as plt
import numpy as np
from SuPyMode import Boundaries, Convergence, CrossSection, ModeSolver, ureg
from SuPyMode.cross_section import GenericFiber
from SuPyMode.grid import FiniteDifference

fibers = []
for center in (-7, 7):
    fiber = GenericFiber(position=np.array([center, 0]) * ureg.micrometer)
    fiber.create_and_add_new_structure(name="core", radius=4.5 * ureg.micrometer, refractive_index=1.453)
    fibers.append(fiber)
bounds = np.array([-24, 24]) * ureg.micrometer
targets = Convergence(effective_index=1e-4, mode_splitting=1e-5, max_refinements=2, consecutive=2)
solver = ModeSolver(
    cross_section=CrossSection(fibers=fibers, background_index=1.444, x_bounds=bounds, y_bounds=bounds),
    wavelength=1550 * ureg.nanometer, grid=FiniteDifference(resolution=25), boundaries=[Boundaries()],
    n_modes=2, n_extra_candidates=2, auto_label=False, auto_convergence=targets,
    slice_algorithm="linear", n_slices=5, inverse_taper_ratio_end=0.9,
)

# %%
# Look for coarse steps at each core edge in the starting grid.
solver.build_grid().plot(show_grid=True)

# %%
# Each refinement doubles the interval count. Inspect the final grid
# and the stopping flag even when the solver returns a result.
modes = solver.solve()
history = modes.solve_settings["convergence_history"]
print("Targets met on two successive refinements", modes.solve_settings["converged"])
modes.grid.plot(show_grid=False)

# %%
# Each point gives the largest absolute change over the five taper
# samples divided by its target. The first mesh has no predecessor.
figure, axis = plt.subplots(figsize=(6, 3.5), layout="constrained")
resolutions = [step["resolution"] for step in history[1:]]
for name, tolerance in targets.targets.items():
    changes = [step["changes"][name] / tolerance for step in history[1:]]
    axis.semilogy(resolutions, changes, "o-", label=name.replace("_", " ").capitalize())
axis.axhline(1, ls="--", color="0.35", label="Target")
axis.set(xticks=resolutions, xlabel="Samples per axis", ylabel="Largest change / tolerance")
axis.legend()
plt.show()

# %%
# A point above one misses the target. In this example the effective
# index passes on the first refinement and misses on the second. Moving
# the samples changes which ones fall inside the circular cores. Increase
# the refinement budget and check padding independently before using the
# splitting in a propagation calculation.
