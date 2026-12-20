"""Compare complete FEM sweeps on one mesh, rotating order after warm-up."""
from dataclasses import replace
from statistics import median
from time import perf_counter
import numpy as np
from FiberFusing import Fiber, FiberBundle
from SuPyMode import Boundaries, ModeSolver, ReducedBasis, ureg
from SuPyMode.grid import FiniteElement

bundle = FiberBundle.linear(fiber=Fiber.from_catalog(name="SMF28"), count=2, fusion_degree=0.4,
                            scale=0.15, pitch_scale=0.15, core_scale=0.15)
solver = ModeSolver(cross_section=bundle, wavelength=1550 * ureg.nanometer,
                    grid=FiniteElement(resolution=81, refinement_levels=1),
                    boundaries=[Boundaries()], n_modes=2, n_extra_candidates=2, n_slices=21,
                    slice_algorithm="linear", inverse_taper_ratio_end=0.97, auto_label=False)
variants = {"baseline": replace(solver, accelerated=False), "accelerated": solver,
            "reduced": replace(solver, reduction=ReducedBasis())}
timings = {name: [] for name in variants}
names = list(variants)
for iteration in range(6):
    for name in names:
        start = perf_counter()
        modes = variants[name].solve()
        elapsed = (perf_counter() - start) * 1000
        if iteration:
            timings[name].append(elapsed)
        indices = np.stack([mode.index.data for mode in modes])
        if not iteration and name == "baseline":
            reference = indices
            print("Mesh nodes", modes.grid.n_nodes)
        if iteration == 5:
            samples = timings[name]
            print(name, "ms median/min/max", *(round(value, 2) for value in (median(samples), min(samples), max(samples))),
                  "full/reduced", modes.solve_settings["full_solves"], modes.solve_settings.get("reduced_solves", 0),
                  "max index and splitting differences", np.max(abs(indices - reference)),
                  np.max(abs(np.diff(indices - reference, axis=0))))
    names = names[1:] + names[:1]
