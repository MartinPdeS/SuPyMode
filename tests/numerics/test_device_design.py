"""Analytic and end-to-end references for scalar device design."""

from dataclasses import replace
import numpy as np
import pytest
from FiberFusing import Fiber, FiberBundle
from SuPyMode import (
    Boundaries,
    BoundaryValue,
    CrossSection,
    ModeSolver,
    Port,
    TaperOptimizer,
    WavelengthSweep,
    ureg,
)
from SuPyMode.cross_section import GenericFiber
from SuPyMode.grid import FiniteElement
from SuPyMode.grid.stencil import laplacian
from SuPyMode.solver import ConvergencePoint, ConvergenceReport


@pytest.fixture(scope="module")
def solver():
    """Short fitted two-core reference."""
    pytest.importorskip("OptiFEM")
    section = FiberBundle.linear(
        fiber=Fiber.from_catalog(name="SMF28"),
        count=2,
        fusion_degree=0.4,
        scale=0.15,
        pitch_scale=0.15,
        core_scale=0.15,
    )
    return ModeSolver(
        cross_section=section,
        wavelength=1550 * ureg.nm,
        grid=FiniteElement(resolution=25),
        boundaries=[Boundaries()],
        n_modes=2,
        n_extra_candidates=2,
        inverse_taper_ratio_end=0.97,
        n_slices=5,
        slice_algorithm="linear",
        auto_label=False,
    )


@pytest.fixture(scope="module")
def modes(solver):
    return solver.solve()


def test_stencil():
    """Fourth order stencil differentiates a quartic on a rectangular grid."""
    x, y = np.meshgrid(np.arange(9) * 0.3, np.arange(7) * 0.4)
    col, row, data = laplacian(shape=(9, 7), spacing=(0.3, 0.4), accuracy=4, boundaries=Boundaries()).T
    values = np.bincount(row.astype(int), weights=data * (x**4 + y**2).ravel()[col.astype(int)])
    np.testing.assert_allclose(values.reshape(x.shape)[2:-2, 2:-2], (12 * x**2 + 2)[2:-2, 2:-2])


def test_mirrors(solver):
    """Match even and odd half-box solutions to a full Dirichlet box."""
    fiber = GenericFiber(position=(0.0, 0.0))
    fiber.create_and_add_new_structure(name="core", radius=2.0e-6, refractive_index=1.45)
    section = CrossSection(
        fibers=[fiber],
        background_index=1.45,
        x_bounds=ureg.Quantity([-10, 0], "micrometer"),
        y_bounds=ureg.Quantity([-7, 7], "micrometer"),
    )
    half = replace(
        solver,
        cross_section=section,
        boundaries=[Boundaries(right=BoundaryValue.SYMMETRIC), Boundaries(right=BoundaryValue.ANTI_SYMMETRIC)],
        n_modes=1,
        n_slices=3,
    ).solve()
    full = replace(
        solver, cross_section=replace(section, x_bounds=ureg.Quantity([-10, 10], "micrometer")), n_slices=3
    ).solve()
    for i, mode in enumerate(half):
        np.testing.assert_allclose(mode.index.data, full[i].index.data, atol=2e-6, rtol=0)
        squared = (2 * np.pi * 1.45 / 1.55e-6) ** 2 - ((i + 1) * np.pi / 20e-6) ** 2 - (np.pi / 14e-6) ** 2
        assert mode.beta.data[0] == pytest.approx(np.sqrt(squared), rel=2e-6)
    assert half.validate().passed


@pytest.mark.parametrize("method", ["RK45", "midpoint", "magnus4", "adaptive_magnus"])
def test_transfer(solver, modes, method):
    """Check all columns, spatial projection, retained power and unitarity."""
    taper = solver.cross_section.taper(length=1e-4, waist_ratio=0.98)
    port = Port.from_core(core=0, waist=4 * ureg.um)
    projection = port.project(modes=modes, ratio=1.0)
    assert 0 < port.efficiency(modes=modes, ratio=1.0) < 1.0
    transfer = modes.transfer_matrix(taper=taper, method=method)
    np.testing.assert_allclose(transfer.amplitudes.conj().T @ transfer.amplitudes, np.eye(2), atol=2e-7)
    result = modes.propagate(taper=taper, launch=port, method=method)
    np.testing.assert_allclose(result.amplitudes[:, -1], transfer.amplitudes @ projection, atol=2e-7)
    collected = modes.port_transfer(taper=taper, inputs=[port], outputs=[port], method=method)
    assert result.power_for(port)[-1] == pytest.approx(collected.power[0, 0], abs=2e-7)
    assert modes.validate(propagation=result).passed


@pytest.mark.parametrize("storage", ["observables", "streaming", "checkpoints", "disk"])
def test_storage(solver, modes, storage, tmp_path):
    """Incremental outputs preserve normalized coupling and the tracking order."""
    seen = []
    compact = solver.solve(
        storage=storage, storage_path=tmp_path / "fields", on_slice=lambda **kw: seen.append(kw["step"])
    )
    np.testing.assert_allclose(
        compact[0].normalized_coupling.get_values(compact[1]),
        modes[0].normalized_coupling.get_values(modes[1]),
        atol=1e-10,
    )
    if storage == "streaming":
        assert seen == list(range(5))
    if storage in ("disk", "checkpoints"):
        np.testing.assert_allclose(compact[0].nodal_field(step=-1), modes[0].fields[:, -1])
    if storage != "disk":
        assert compact[0].fields is None
        with pytest.raises(ValueError, match="retained"):
            compact[0].nodal_field(step=1)


def test_optimizer(solver, modes):
    """Compare the discrete adjoint with central finite differences."""
    ports = [Port.from_core(core=i, waist=4 * ureg.um) for i in range(2)]
    optimizer = TaperOptimizer(
        modes=modes,
        input_port=ports[0],
        output_ports=ports,
        target_power=[0.3, 0.2],
        maximum_length=4 * ureg.mm,
        segments=3,
    )
    parameters = np.array([0.1, 0.2, -0.1])
    _, gradient = optimizer._evaluate(parameters)
    numeric = [
        (optimizer._evaluate(parameters + d)[0] - optimizer._evaluate(parameters - d)[0]) / 2e-5
        for d in np.eye(3) * 1e-5
    ]
    np.testing.assert_allclose(gradient, numeric, rtol=1e-5, atol=1e-8)
    design = optimizer.optimize(iterations=8)
    assert design.history[-1] < design.history[0]
    assert 0 < design.taper.distance[-1] <= 0.004
    np.testing.assert_allclose(((design.power - optimizer.target) ** 2).sum(), design.history[-1], atol=1e-5)


def test_sweep(solver):
    """Compare common-grid optical derivatives to a coarse local difference."""
    waves = ureg.Quantity([1545, 1550, 1555], "nm")
    spectrum = WavelengthSweep(solver=solver, wavelengths=waves).solve()
    assert spectrum.effective_index.shape == (3, 2, 5)
    assert np.min(spectrum.overlaps) > 0.99
    a, b, c = spectrum.effective_index
    np.testing.assert_allclose(spectrum.group_index[1], b - 1550 * (c - a) / 10, atol=1e-5)
    assert np.isfinite(spectrum.dispersion).all()


def test_xarray(modes, tmp_path):
    """Check labelled arrays and a Zarr round trip."""
    xr = pytest.importorskip("xarray")
    pytest.importorskip("zarr")
    data = modes.to_xarray(include_fields=True)
    path = tmp_path / "modes.zarr"
    data.to_zarr(path, consolidated=False)
    with xr.open_zarr(path, consolidated=False) as loaded:
        xr.testing.assert_allclose(data, loaded)


def test_unreliable_power():
    """A stable power cannot compensate for a weak mode assignment."""
    point = ConvergencePoint(
        parameter="n_modes", value=3, output_power=1, total_power=1, change=0, weakest_match=0.1
    )
    report = ConvergenceReport(
        launch_label="a", output_label="a", baseline_power=1, points=(point,), power_tolerance=0.001
    )
    assert not report.within_tolerance


def test_adaptive_observables(solver):
    """Streaming must retain the same accepted ratios and observables as adaptive FEM."""
    adaptive = replace(solver, slice_algorithm="adaptive", n_slices=3)
    reference = adaptive.solve()
    compact = adaptive.solve(storage="observables")
    np.testing.assert_array_equal(reference.model_parameters.itr_list, compact.model_parameters.itr_list)
    taper = solver.cross_section.taper(length=1e-4, waist_ratio=0.98)
    np.testing.assert_allclose(
        reference.transfer_matrix(taper=taper, method="magnus4").amplitudes,
        compact.transfer_matrix(taper=taper, method="magnus4").amplitudes,
        atol=1e-9,
    )


def test_transfer_shares_operator_evaluations(solver, modes, monkeypatch):
    """More launch columns must not trigger additional integrations."""
    import SuPyMode.modes as module

    calls = []
    original = module.exponential_solve

    def count(**options):
        calls.append(options["initial"].shape)
        return original(**options)

    monkeypatch.setattr(module, "exponential_solve", count)
    taper = solver.cross_section.taper(length=1e-4, waist_ratio=0.98)
    modes.transfer_matrix(taper=taper, method="magnus4")
    assert calls == [(len(modes), len(modes))]


def test_margin_sweep(solver):
    """Measure power after moving the outer boundary."""
    taper = solver.cross_section.taper(length=1e-4, waist_ratio=0.98)
    study = solver.convergence(launch_label="mode_0", output_label="mode_1", taper=taper, paddings=[1 * ureg.um])
    assert study.points[0].value == pytest.approx(1e-6)
    assert study.points[0].total_power == pytest.approx(1)


def test_shared_profile(solver):
    """Independently verify one physical design at all wavelengths."""
    waves = ureg.Quantity([1545, 1550, 1555], "nm")
    spectrum = WavelengthSweep(solver=solver, wavelengths=waves).solve()
    ports = [Port.from_core(core=i, waist=4 * ureg.um) for i in range(2)]
    result = spectrum.optimize_taper(
        input_port=ports[0],
        output_ports=ports,
        target_power=[0.3, 0.2],
        maximum_length=4 * ureg.mm,
        segments=2,
        iterations=4,
    )
    check = spectrum.transmission(taper=result.taper, inputs=[ports[0]], outputs=ports, method="adaptive_magnus")
    np.testing.assert_allclose(result.power, check[:, :, 0], atol=1e-7)
    assert np.all(spectrum.coupling_length() > 0)
    assert np.isfinite(spectrum.differential_group_delay()).all()
    modes = spectrum.solutions[0]
    assert modes.transfer_matrix(taper=result.taper, method="magnus4").unitarity_error < 1e-10
    transfer = modes.port_transfer(taper=result.taper, inputs=ports, outputs=ports, method="magnus4")
    np.testing.assert_allclose(transfer.crosstalk_db(desired_outputs=[0, 1]).diagonal(), 0)
