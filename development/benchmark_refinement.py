"""Time complete two-core ModeSolver solves after one warm-up per setting."""

from dataclasses import replace
from time import perf_counter
import platform
import numpy
import scipy
import OptiFEM
from SuPyMode.grid import FiniteElement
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
configuration = ModeSolver(
    cross_section=CrossSection(
        fibers=fibers, background_index=cladding_index, x_bounds=bounds, y_bounds=bounds
    ),
    wavelength=1550 * ureg.nanometer,
    boundaries=[Boundaries()],
    grid=FiniteElement(resolution=161),
    n_modes=2,
    auto_label=False,
    slice_algorithm="linear",
    n_slices=32,
    inverse_taper_ratio_end=0.55,
)

print(platform.platform(), platform.python_version(), numpy.__version__, scipy.__version__, OptiFEM.__version__)
baseline = configuration.solve()
assert not baseline.weak_mode_matches
reference = numpy.array([mode.index.data for mode in baseline])
reference_gap = reference[0] - reference[1]
print("Uniform FEM 161 reference splitting", reference_gap)
settings = {
    "uniform 41": replace(configuration, grid=FiniteElement(resolution=41)),
    "uniform 81": replace(configuration, grid=FiniteElement(resolution=81)),
    "local 81": replace(configuration, grid=FiniteElement(resolution=81, refinement_levels=2)),
    "field 81": replace(configuration, grid=FiniteElement(resolution=81, refinement_levels=2, field_refinement_steps=2)),
    "local 161": replace(configuration, grid=FiniteElement(resolution=161, refinement_levels=2)),
    "field 161": replace(configuration, grid=FiniteElement(resolution=161, refinement_levels=2, field_refinement_steps=2)),
}
times = {key: [] for key in settings}
for trial in range(6):
    for name in (settings if trial % 2 == 0 else reversed(settings)):
        start = perf_counter()
        modes = settings[name].solve()
        duration = perf_counter() - start
        assert not modes.weak_mode_matches
        indices = numpy.array([mode.index.data for mode in modes])
        assert indices.shape == (2, 32) and numpy.isfinite(indices).all()
        gap = indices[0] - indices[1]
        if trial == 0:
            print(name, modes.solve_settings["triangle_count"], "triangles", modes.solve_settings["interior_nodes"], "unknowns",
                  "max index and splitting differences", abs(reference - indices).max(), abs(gap - reference_gap).max(),
                  "max relative splitting difference", abs(gap / reference_gap - 1).max())
        else:
            times[name].append(duration)
        del modes
for name, durations in times.items():
    print(name, "seconds min/median/max", numpy.quantile(durations, [0,0.5,1]))
