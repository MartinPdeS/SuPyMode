"""
Local modes and power transfer in a taper
=========================================

Stretch two tapers by different lengths while keeping the final radius
fixed. Both devices can reuse the same four local modes.
"""

# sphinx_gallery_thumbnail_number = 2

# %%
import matplotlib.pyplot as plt
from SuPyMode import Boundaries, BoundaryValue, CrossSection, DomainAlignment, ModeSolver, Taper, ureg
from SuPyMode.grid import FiniteDifference

section = CrossSection(background_index=1.4444, x_bounds=DomainAlignment.LEFT, y_bounds=DomainAlignment.BOTTOM)
section.add_fiber(name="test_multimode_fiber", clad_refractive_index=1.4444)
tapers = []
for scale in (1, 8):
    taper = Taper(initial_radius=62.5 * ureg.micrometer, symmetric=False, add_end_of_taper_section=False)
    taper.add_taper_segment(
        alpha=0.1, initial_heating_length=100 * scale * ureg.micrometer,
        stretching_length=180 * scale * ureg.micrometer,
    )
    taper.initialize()
    tapers.append(taper)

modes = ModeSolver(
    cross_section=section, wavelength=1550 * ureg.nanometer, grid=FiniteDifference(resolution=55),
    boundaries=[Boundaries(right=BoundaryValue.SYMMETRIC, top=BoundaryValue.SYMMETRIC)],
    n_modes=4, adaptive_max_slices=65, inverse_taper_ratio_end=float(min(tapers[0].itr_list)),
).solve()

# %%
# The solver uses one quadrant and reconstructs the full fields.
modes.plot_geometry(show_grid=True)

# %%
pair = [modes.by_label("LP01"), modes.by_label("LP02")]
modes.plot_field(mode_of_interest=pair, slice_list=[0, -1])

# %%
modes.plot_normalized_coupling(mode_of_interest=pair)

# %%
# Launch LP01. Compare the output power in LP02 for the two lengths.
for taper in tapers:
    result = modes.propagate(taper=taper, launch=pair[0])
    print(f"{taper.distance[-1] * 1e6:.0f} µm taper, LP02 output {result.power_for(pair[1])[-1]:.3%}")
    result.plot_power()
    plt.show()
