"""Follow light through a fused two-core taper at 1550 nm."""

import numpy as np
from FiberFusing import Fiber, FiberBundle
from SuPyMode import Boundaries, ModeSolver, Port, ureg
from SuPyMode.grid import FiniteElement

bundle = FiberBundle.linear(
    fiber=Fiber.from_catalog(name="SMF28"), count=2, fusion_degree=0.4,
    scale=0.15, pitch_scale=0.15, core_scale=0.15,
)
solver = ModeSolver(
    cross_section=bundle, wavelength=1550 * ureg.nm,
    grid=FiniteElement(resolution=61), boundaries=[Boundaries()],
    n_modes=2, inverse_taper_ratio_end=0.97, auto_label=False,
)
modes = solver.solve()
taper = bundle.taper(length=4e-3, waist_ratio=0.97)
ports = [Port.from_core(core=i, waist=4 * ureg.um) for i in range(2)]
result = modes.propagate(
    taper=taper, launch=ports[0], method="magnus4",
    t_eval=np.linspace(0, 4, 201) * ureg.mm,
)
print([round(float(result.power_for(port)[-1]), 3) for port in ports])
