"""Measure simultaneous transfer against independent launches on one scalar basis."""

from statistics import median
from time import perf_counter
import numpy as np
from FiberFusing import Fiber, FiberBundle
from SuPyMode import Boundaries, ModeSolver, ureg
from SuPyMode.grid import FiniteElement


def benchmark(*, count=6, repeats=5, method="magnus4"):
    """Return median wall times in seconds and enforce agreement of the complex fields."""
    bundle = FiberBundle.linear(
        fiber=Fiber.from_catalog(name="SMF28"),
        count=2,
        fusion_degree=0.4,
        scale=0.15,
        pitch_scale=0.15,
        core_scale=0.15,
    )
    solver = ModeSolver(
        cross_section=bundle,
        wavelength=1550 * ureg.nm,
        boundaries=[Boundaries()],
        grid=FiniteElement(resolution=41),
        n_modes=count,
        n_slices=17,
        inverse_taper_ratio_end=0.97,
        slice_algorithm="linear",
        auto_label=False,
    )
    modes = solver.solve()
    if modes.weak_mode_matches:
        raise RuntimeError("Weak tracking in benchmark.")
    taper = bundle.taper(length=1e-3, waist_ratio=0.97)
    endpoint = ureg.Quantity([taper.length], "meter")

    def separate():
        return np.column_stack(
            [
                modes.propagate(taper=taper, launch=mode, method=method, t_eval=endpoint).amplitudes[:, -1]
                for mode in modes
            ]
        )

    def joint():
        return modes.transfer_matrix(taper=taper, method=method).amplitudes

    np.testing.assert_allclose(separate(), joint(), atol=1e-7)
    timings = {joint: [], separate: []}
    for iteration in range(repeats):
        for run in (joint, separate) if iteration % 2 else (separate, joint):
            start = perf_counter()
            run()
            timings[run].append(perf_counter() - start)
    return {key.__name__: median(values) for key, values in timings.items()}


if __name__ == "__main__":
    print(benchmark())
