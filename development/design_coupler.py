"""Design a two-core taper and measure transmission using spatial projections."""

import numpy as np
from FiberFusing import Fiber, FiberBundle
from SuPyMode import Boundaries, ModeSolver, Port, TaperOptimizer, WavelengthSweep, ureg
from SuPyMode.grid import FiniteElement


def main():
    """Run a compact design example on Python 3.12 or later."""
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
        n_modes=2,
        n_extra_candidates=2,
        n_slices=9,
        slice_algorithm="linear",
        inverse_taper_ratio_end=0.97,
        auto_label=False,
    )
    modes = solver.solve()
    ports = [Port.from_core(core=i, waist=4 * ureg.um) for i in range(2)]
    print("Retained launch fraction", ports[0].efficiency(modes=modes, ratio=1.0))
    optimizer = TaperOptimizer(
        modes=modes,
        input_port=ports[0],
        output_ports=ports,
        target_power=[0.3, 0.2],
        maximum_length=4 * ureg.mm,
        segments=3,
        subdivisions=16,
    )
    design = optimizer.optimize(iterations=12)
    print("Termination", design.status)
    print("Initial and final design objective", design.history[[0, -1]])
    print("Axial knots (mm)", design.taper.distance * 1e3)
    print("Verified output fractions", design.power)
    print(modes.validate(propagation=design.propagation))
    waves = np.linspace(1540, 1560, 5) * ureg.nm
    spectrum = WavelengthSweep(solver=solver, wavelengths=waves).solve()
    powers = spectrum.transmission(taper=design.taper, inputs=[ports[0]], outputs=ports, method="adaptive_magnus")
    print("Wavelength (nm), first and second port fractions")
    print(np.column_stack((waves.m_as("nm"), powers[:, :, 0])))


if __name__ == "__main__":
    main()
