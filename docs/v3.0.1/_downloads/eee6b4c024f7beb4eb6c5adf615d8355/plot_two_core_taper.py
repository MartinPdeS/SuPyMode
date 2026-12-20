"""
Supermodes of a two-core fiber taper
====================================

Solve at 1550 nm as two identical silica-embedded cores shrink and move
closer together. The inverse taper ratio is the transverse scale relative
to the untapered fiber. Each slice gives the local modes of that cross-section.
"""

# %%
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from SuPyMode.grid import FiniteDifference
from SuPyMode import Boundaries, CrossSection, ModeSolver, ureg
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

bounds = ureg.Quantity([-32, 32], "micrometer")
modes = ModeSolver(
    cross_section=CrossSection(
        fibers=fibers, background_index=cladding_index, x_bounds=bounds, y_bounds=bounds
    ),
    wavelength=1550 * ureg.nanometer,
    boundaries=[Boundaries()],
    grid=FiniteDifference(resolution=111),
    n_modes=2,
    auto_label=False,
    slice_algorithm="linear",
    n_slices=32,
    inverse_taper_ratio_end=0.55,
).solve()

# %%
# Compare the even-mode intensity at both ends on the same transverse scale.
inverse_taper_ratio = modes.model_parameters.itr_list
even_mode, odd_mode = modes
figure, (entrance_axis, waist_axis, index_axis) = plt.subplots(
    1, 3, figsize=(11, 3.8), width_ratios=(1, 1, 1.35), layout="constrained"
)
for axis, slice_number, title in (
    (entrance_axis, 0, "Untapered"),
    (waist_axis, len(inverse_taper_ratio) - 1, "Waist"),
):
    scale = inverse_taper_ratio[slice_number]
    field = even_mode.field.get_field(slice_number=slice_number)
    x, y = even_mode.field.get_axis(supermode=even_mode, slice_number=slice_number)
    intensity = abs(field) ** 2
    image = axis.pcolormesh(
        x * 1e6, y * 1e6, intensity / intensity.max(),
        cmap="magma", vmin=0, vmax=1, shading="auto", rasterized=True,
    )
    for center_um in core_centers_um:
        axis.add_patch(Circle(
            (center_um * scale, 0), core_radius.m_as("micrometer") * scale,
            fill=False, edgecolor="white", linewidth=1, linestyle="--", alpha=0.8,
        ))
    axis.set(
        title=f"{title}  ·  scale {scale:.2f}", xlabel="x (µm)",
        xlim=(-17, 17), ylim=(-17, 17), aspect="equal",
    )
entrance_axis.set_ylabel("y (µm)")
waist_axis.tick_params(labelleft=False)
figure.colorbar(
    image, ax=[entrance_axis, waist_axis], location="bottom", shrink=0.82,
    aspect=35, ticks=(0, 0.5, 1), label="Even-mode intensity / peak",
)

for mode, label, color, linestyle in (
    (even_mode, "Even", "#087f8c", "-"),
    (odd_mode, "Odd", "#7645a4", "--"),
):
    index_axis.plot(
        inverse_taper_ratio, mode.index.data, label=label,
        color=color, linestyle=linestyle, linewidth=2.2,
    )
index_axis.set(
    title="Supermode effective indices", xlabel="Inverse taper ratio",
    ylabel="Effective index", xlim=(1.0, inverse_taper_ratio[-1]),
    xticks=(1.0, 0.85, 0.70, 0.55),
)
index_axis.ticklabel_format(axis="y", style="plain", useOffset=False)
index_axis.grid(alpha=0.22)
index_axis.legend(frameon=False)
figure.suptitle("Light in a two-core fiber taper", fontsize=17, fontweight="semibold")
plt.show()
