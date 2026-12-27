"""
Animate transfer between two cores
==================================

Launch equal amplitudes in the even and odd supermodes. Their relative
phase changes with distance, moving intensity between the cores.
"""

# sphinx_gallery_thumbnail_number = 2

# %%
# Sample two 4.5 µm cores in a uniform cladding at 1550 nm.
from html import escape
import numpy as np
from IPython.display import HTML
from SuPyMode.grid import FiniteDifference
from SuPyMode import Boundaries, CrossSection, ModeSolver, Taper, ureg
from SuPyMode.cross_section import GenericFiber

fibers = []
for center in (-7, 7):
    fiber = GenericFiber(position=np.array([center, 0]) * ureg.micrometer)
    fiber.create_and_add_new_structure(name="core", radius=4.5 * ureg.micrometer, refractive_index=1.453)
    fibers.append(fiber)

bounds = np.array([-20, 20]) * ureg.micrometer
solver = ModeSolver(
    cross_section=CrossSection(fibers=fibers, background_index=1.444, x_bounds=bounds, y_bounds=bounds),
    wavelength=1550 * ureg.nanometer, boundaries=[Boundaries()], grid=FiniteDifference(resolution=81),
    n_modes=2, auto_label=False, slice_algorithm="linear", n_slices=17, inverse_taper_ratio_end=0.65,
)

# %%
# Check that the input raster resolves both cores.
solver.build_grid().plot(show_grid=True)

# %%
# Use uniform distances so the animation advances at a steady speed.
modes = solver.solve()
taper = Taper(initial_radius=20 * ureg.micrometer, symmetric=False, add_end_of_taper_section=False)
taper.add_taper_segment(alpha=0.1, initial_heating_length=32 * ureg.millimeter, stretching_length=24 * ureg.millimeter)
taper.initialize()

distance = np.linspace(0, taper.distance[-1], 72) * ureg.meter
result = modes.propagate(taper=taper, initial_amplitude=np.array([1.0, 1.0]) / np.sqrt(2), t_eval=distance)

# %%
# Inspect the two input fields before combining them.
modes.plot_field(slice_list=[0])

# %%
# Press Play to follow the coherent intensity along the taper.
animation = result.animate_3d(frames=72, fps=18)
document = animation.to_html(include_plotlyjs=True, auto_play=False)
HTML(f'<iframe title="Mode propagation" width="100%" height="780" srcdoc="{escape(document)}"></iframe>')

# %%
# To export a movie, use
# ``result.animate_3d(filename="transfer.mp4", frames=72, fps=18)``.
# See :doc:`/guide` for the optional movie dependencies.
