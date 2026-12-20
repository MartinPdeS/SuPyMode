"""Time complete two-core ModeSolver solves after one warm-up per setting."""

from dataclasses import replace
from time import perf_counter
import platform
import numpy
import scipy
import OptiFEM
from SuPyMode.grid import FiniteDifference, FiniteElement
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
    grid=FiniteDifference(resolution=201),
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
reference_gap = numpy.abs(reference[0] - reference[1])
print("FD 201 reference gap", reference_gap)
for resolution in (41, 81, 121):
    settings = {
        "FD": replace(configuration, grid=FiniteDifference(resolution=resolution)),
        "FEM1": replace(configuration, grid=FiniteElement(resolution=resolution, element_order=1)),
        "FEM2": replace(configuration, grid=FiniteElement(resolution=resolution, element_order=2)),
    }
    durations = {name: [] for name in settings}
    indices = {}
    for trial in range(6):
        for name in (settings if trial % 2 == 0 else reversed(settings)):
            start = perf_counter()
            result = settings[name].solve()
            elapsed = perf_counter() - start
            assert result.solve_settings["eigensolver_calls"] == 32
            assert not result.weak_mode_matches
            values = numpy.array([mode.index.data for mode in result])
            assert values.shape == reference.shape and numpy.isfinite(values).all()
            if trial:
                durations[name].append(elapsed)
            indices[name] = values
            del result
    for name, times in durations.items():
        values = indices[name]
        gap = numpy.abs(values[0] - values[1])
        print(resolution, name, "seconds min/median/max", numpy.quantile(times, [0, 0.5, 1]),
              "max index and gap differences from FD 201", numpy.max(abs(values - reference)),
              numpy.max(abs(gap - reference_gap)), "waist gap", gap[-1])
