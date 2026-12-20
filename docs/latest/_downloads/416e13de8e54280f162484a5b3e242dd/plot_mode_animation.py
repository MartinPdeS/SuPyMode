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
import matplotlib.pyplot as plt
import numpy as np
from IPython.display import HTML
from SuPyMode.grid import FiniteDifference
from SuPyMode import Boundaries, CrossSection, ModeSolver, Taper, ureg
from SuPyMode.cross_section import GenericFiber

cladding_index = 1.444
core_radius = 4.5 * ureg.micrometer
core_centers_um = (-7, 7)
fibers = []
for center_um in core_centers_um:
    fiber = GenericFiber(position=(center_um * 1e-6, 0.0))
    fiber.create_and_add_new_structure(
        name="core", radius=core_radius.m_as("meter"), refractive_index=1.453
    )
    fibers.append(fiber)

bounds = ureg.Quantity([-20, 20], "micrometer")
solver = ModeSolver(
    cross_section=CrossSection(
        fibers=fibers, background_index=cladding_index, x_bounds=bounds, y_bounds=bounds
    ),
    wavelength=1550 * ureg.nanometer,
    boundaries=[Boundaries()],
    grid=FiniteDifference(resolution=81),
    n_modes=2,
    auto_label=False,
    slice_algorithm="linear",
    n_slices=17,
    inverse_taper_ratio_end=0.65,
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
# These three snapshots use the exact same intensity scale as the
# animation. Height in the interactive view also represents intensity.
animation = result.animate_3d(frames=72, fps=18)
figure, axes = plt.subplots(1, 3, figsize=(10, 3.5), layout="constrained", sharey=True)
for axis, index in zip(axes, (0, 26, 44), strict=True):
    surface = animation.frames[index].data[0]
    image = axis.pcolormesh(surface.x, surface.y, surface.z, shading="nearest", cmap="magma", vmin=0, vmax=1)
    axis.set(aspect="equal", xlim=(-12, 12), ylim=(-12, 12), xlabel="x (µm)",
             title=f"z = {distance.m_as('millimeter')[index]:.2f} mm")
axes[0].set_ylabel("y (µm)")
figure.colorbar(image, ax=axes, label="Relative intensity", shrink=0.8)
plt.show()

# %%
# Play the propagation
# --------------------
# Drag to rotate the surface, then press Play. The vertical dimension
# shows relative intensity. The marker below tracks the distance in mm.
# Both modes contribute to the field before the intensity is computed.
# Isolate Plotly controls from the page theme and keep the view offline.
document = animation.to_html(include_plotlyjs=True, auto_play=False)
HTML(f'<iframe title="Mode propagation" width="100%" height="780" srcdoc="{escape(document)}"></iframe>')

# %%
# Run the following in a script to share a rotatable standalone view.
# The additional GIF and MP4 options are described in :doc:`/guide`.
#
# .. code-block:: python
#
#    animation.write_html("transfer.html", auto_play=False)
#    result.animate_3d(filename="transfer.mp4", frames=72, fps=18)
