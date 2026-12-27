"""
Check a reduced FEM sweep
=========================

Compare the same 21 taper positions with and without snapshot reuse.
This example requires the FEM extra and FiberFusing with material regions.
"""

# %%
from dataclasses import replace
from importlib.util import find_spec
import matplotlib.pyplot as plt
import numpy as np
from FiberFusing import Fiber, FiberBundle
from SuPyMode import Boundaries, ModeSolver, ReducedBasis, ureg
from SuPyMode.grid import FiniteElement

bundle = FiberBundle.linear(fiber=Fiber.from_catalog(name="SMF28"), count=2, fusion_degree=0.4,
                            scale=0.15, pitch_scale=0.15, core_scale=0.15)
solver = ModeSolver(
    cross_section=bundle, wavelength=1550 * ureg.nanometer, boundaries=[Boundaries()],
    grid=FiniteElement(resolution=81, refinement_levels=1), n_modes=2, n_extra_candidates=2,
    slice_algorithm="linear", n_slices=21, inverse_taper_ratio_end=0.97, auto_label=False,
)

# %%
# Both sweeps use the fitted triangles shown here. The field display
# resolution can differ from the number of FEM nodes.
available = find_spec("OptiFEM") is not None and hasattr(bundle, "material_regions")
if available:
    solver.build_grid().plot(show_grid=True)
else:
    print("Install SuPyMode[fem] and FiberFusing with material_regions to run the comparison.")

# %%
# Rejected projections trigger full solves. A small residual alone can
# miss a new mode near a crossing, so check the retained indices as well.
if available:
    full = solver.solve()
    reduced = replace(solver, reduction=ReducedBasis(tolerance=1e-8)).solve()
    settings = reduced.solve_settings
    print("Full solves", settings["full_solves"], "Reduced solves", settings["reduced_solves"])
    print("Largest accepted residual", settings["maximum_residual"])
    figure, axis = plt.subplots(figsize=(6.2, 3.5), layout="constrained")
    for reference, mode in zip(full, reduced, strict=True):
        difference = np.abs(mode.index.data - reference.index.data)
        axis.plot(full.model_parameters.itr_list, difference, "o-", label=mode.label)
    axis.set(xlabel="Inverse taper ratio", ylabel="Absolute effective-index difference", ylim=(0, None))
    axis.legend()
    plt.show()
