"""
Local modes and power transfer in a taper
=========================================

Follow a four-mode calculation at 1550 nm from transverse fields to
propagated power. Two tapers reach the same final radius over different
lengths, so both can reuse one transverse mode solve.
"""

# sphinx_gallery_thumbnail_number = 2

# %%
# Solve the local modes
# ---------------------
# The symmetric boundaries select modes even in both transverse directions.
# SuPyMode solves them on a quadrant, and the field plots reconstruct the
# full cross-section. The background matches the cladding index in this
# example. The fiber catalog entry is a model of a multimode fiber.
import matplotlib.pyplot as plt
import numpy
from SuPyMode.grid import FiniteDifference
from SuPyMode import (
    Boundaries,
    BoundaryValue,
    CrossSection,
    DomainAlignment,
    ModeSolver,
    Taper,
    ureg,
)

def make_taper(*, length_scale: int) -> Taper:
    """Scale both draw lengths to preserve the shape as a function of z/L."""
    taper = Taper(
        initial_radius=62.5 * ureg.micrometer,
        symmetric=False,
        add_end_of_taper_section=False,
    )
    taper.add_taper_segment(
        alpha=0.1,
        initial_heating_length=100 * length_scale * ureg.micrometer,
        stretching_length=180 * length_scale * ureg.micrometer,
    )
    taper.initialize()
    return taper

short_taper = make_taper(length_scale=1)
long_taper = make_taper(length_scale=8)
section = CrossSection(
    background_index=1.4444,
    x_bounds=DomainAlignment.LEFT,
    y_bounds=DomainAlignment.BOTTOM,
)
section.add_fiber(name="test_multimode_fiber", clad_refractive_index=1.4444)
solver = ModeSolver(
    cross_section=section,
    wavelength=1550 * ureg.nanometer,
    grid=FiniteDifference(resolution=55),
    boundaries=[Boundaries(right=BoundaryValue.SYMMETRIC, top=BoundaryValue.SYMMETRIC)],
    n_modes=4,
    adaptive_max_slices=65,
    n_extra_candidates=4,
    inverse_taper_ratio_end=float(
        min(min(short_taper.itr_list), min(long_taper.itr_list))
    ),
)

# %%
# Inspect the rasterized index
# ----------------------------
# The raster covers the symmetry domain. Reflected fields can extend beyond it.
# The array uses (y, x) order. Grid lines pass through sample coordinates.
mesh = solver.build_grid()
mesh.plot(show_grid=True)

# %%
# Solve the local modes
modes = solver.solve()
ratios = modes.model_parameters.itr_list
fundamental = modes.by_label("LP01")
radial_mode = modes.by_label("LP02")

# %%
# Compare the input and final fields
# ----------------------------------
# Each panel shows the squared magnitude of the scalar field normalized to its
# own peak. All panels use the same physical extent. The ring in LP02 is
# separated from its central lobe by a radial node.
field_figure, field_axes = plt.subplots(
    2,
    2,
    figsize=(7.1, 6),
    sharex=True,
    sharey=True,
    layout="constrained",
)
for row, mode in zip(field_axes, (fundamental, radial_mode), strict=True):
    for axis, slice_number in zip(row, (0, len(ratios) - 1), strict=True):
        field = mode.field.get_field(slice_number=slice_number)
        x, y = mode.field.get_axis(
            supermode=mode,
            slice_number=slice_number,
            add_symmetries=False,
        )
        # Reflect the solved quadrant across x=0 and y=0, keeping each axis once.
        x = numpy.r_[x, -x[-2::-1]]
        y = numpy.r_[y, -y[-2::-1]]
        intensity = numpy.abs(field) ** 2
        image = axis.pcolormesh(
            x * 1e6,
            y * 1e6,
            intensity / intensity.max(),
            cmap="magma",
            vmin=0,
            vmax=1,
            shading="auto",
        )
        axis.set(
            title=f"{mode.label}  |  ITR {ratios[slice_number]:.3f}",
            xlim=(-27, 27),
            ylim=(-27, 27),
            aspect="equal",
        )
field_figure.supxlabel("Transverse x (µm)")
field_figure.supylabel("Transverse y (µm)")
_ = field_figure.colorbar(image, ax=field_axes, label="Field intensity / panel peak")
plt.show()

# %%
# Read the gap and coupling on the slice grid
# -------------------------------------------
# The upper panel shows the propagation-constant gap between LP01 and LP02.
# The lower panel shows their dimensionless normalized coupling. Each marker
# denotes a retained adaptive slice. Lines connect the computed samples.
spectral_figure, spectral_axes = plt.subplots(
    2, 1, figsize=(7.2, 5), sharex=True, layout="constrained"
)
beta_gap = numpy.abs(fundamental.beta.data - radial_mode.beta.data)
normalized_coupling = numpy.abs(fundamental.normalized_coupling.get_values(radial_mode))
spectral_axes[0].plot(ratios, beta_gap, "o-", color="C0", markersize=3)
spectral_axes[0].set_ylabel(r"$|\beta_{01}-\beta_{02}|$ (m$^{-1}$)")
spectral_axes[1].plot(ratios, normalized_coupling, "o-", color="C1", markersize=3)
spectral_axes[1].set(
    xlabel="Inverse taper ratio", ylabel=r"$|\widehat{C}_{01,02}|$ (dimensionless)"
)
spectral_axes[1].invert_xaxis()
for axis in spectral_axes:
    axis.grid(alpha=0.2)
plt.show()

# %%
# Propagate through a short and a long taper
# ------------------------------------------
# The two tapers follow the same inverse taper ratio as a function of
# fractional distance. Stretching the profile reduces the local taper rate
# and changes the relative phase accumulated by the modes. The propagation
# includes all four retained modes. The plot follows the two labeled modes.
power_figure, power_axes = plt.subplots(
    2,
    1,
    figsize=(7.2, 5.2),
    sharex=True,
    layout="constrained",
)
distance = numpy.asarray(short_taper.distance)
power_axes[0].plot(distance / distance[-1], short_taper.itr_list, color="0.2")
power_axes[0].set_ylabel("Inverse taper ratio")
for taper, line_style in ((short_taper, "-"), (long_taper, "--")):
    distance = numpy.asarray(taper.distance)
    length = distance[-1] * ureg.meter
    result = modes.propagate(
        taper=taper,
        launch=fundamental,
        t_eval=numpy.linspace(0, 1, 301) * length,
    )
    fractional_distance = result.distance.m_as("meter") / distance[-1]
    for mode, color in ((fundamental, "C0"), (radial_mode, "C1")):
        power_axes[1].plot(
            fractional_distance,
            result.power_for(mode),
            linestyle=line_style,
            color=color,
            label=f"{mode.label}, {length.m_as('micrometer'):.0f} µm taper",
        )
    print(
        f"{length.m_as('micrometer'):.0f} µm taper: "
        f"output LP02 power {result.power_for(radial_mode)[-1]:.3%}"
    )
power_axes[1].set(
    xlabel=r"Fractional propagation distance $z/L$", ylabel="Fraction of launch power"
)
power_axes[1].legend(ncols=2, fontsize="small")
for axis in power_axes:
    axis.grid(alpha=0.2)
plt.show()
