"""Analytic phase, coupling, and mode-continuity references."""

from types import SimpleNamespace
import numpy as np
import pytest
from FiberFusing import Fiber, FiberBundle
from scipy.optimize import linear_sum_assignment
from SuPyMode import ureg
from SuPyMode.eigensolver import _match_modes
from SuPyMode.modes import ModeSet
from SuPyMode.taper import Taper


def taper(*, symmetric=False):
    """Build a taper whose waist lies between modal slices."""
    profile = Taper(initial_radius=62.5 * ureg.micrometer, symmetric=symmetric, add_end_of_taper_section=False)
    profile.add_taper_segment(
        alpha=0.1, initial_heating_length=200 * ureg.micrometer, stretching_length=100 * ureg.micrometer
    )
    profile.initialize()
    return profile


def modes(*, grid, betas, coupling=0j):
    """Construct a modal basis with known propagation and coupling coefficients."""
    group = ModeSet(
        model_parameters=SimpleNamespace(itr_list=grid, wavelength=(1550 * ureg.nanometer).m_as("meter"))
    )
    for index, beta in enumerate(betas):
        group.supermodes.append(
            SimpleNamespace(
                mode_number=index,
                solver_number=0,
                beta=SimpleNamespace(data=np.broadcast_to(beta, grid.shape)),
                normalized_coupling=SimpleNamespace(
                    get_values=lambda other: np.broadcast_to(coupling, grid.shape)
                ),
                stylized_label=str(index),
                label=f"mode_{index}",
            )
        )
    return group


@pytest.mark.parametrize(
    "rotating_frame", [False, True], ids=["laboratory-frame", "rotating-frame"]
)
def test_relative_phase(rotating_frame):
    """Resolve absolute phase and two-mode beating at several distances."""
    profile = taper()
    grid = np.linspace(1, 0.6, 8)
    beta = np.array([5.8e6, 5.85e6])
    group = modes(grid=grid, betas=beta)
    distance = np.linspace(0, profile.distance[-1], 9)
    launch = np.array([1.0, -0.5])
    result = group.propagate(
        taper=profile,
        initial_amplitude=launch,
        add_coupling=False,
        rotating_frame=rotating_frame,
        t_eval=distance * ureg.meter,
    )
    expected = launch[:, None] * np.exp(1j * beta[:, None] * distance)
    np.testing.assert_allclose(
        result.amplitudes,
        expected,
        atol=1e-7,
        err_msg="Complex mode amplitudes must reproduce the analytic propagation phase.",
    )
    np.testing.assert_allclose(
        result.amplitudes[1] / result.amplitudes[0],
        expected[1] / expected[0],
        atol=1e-7,
    )


@pytest.mark.parametrize(
    "symmetric", [False, True], ids=["contracting-taper", "symmetric-return"]
)
def test_power_transfer(symmetric, caplog, monkeypatch):
    """Track a nonunit launch through complete transfer at the waist and reciprocal return."""
    import matplotlib.pyplot as plt

    profile = taper(symmetric=symmetric)
    grid = np.linspace(1, 0.5, 6)
    waist = min(profile.itr_list)
    coupling = np.pi / (2 * np.log(1 / waist))
    group = modes(grid=grid, betas=[5.8e6] * 2, coupling=1j * coupling)
    _, ratios, matrix = group.sample_coupled_mode_operator(taper=profile)
    assert ratios[-1] == waist
    assert np.isfinite(matrix).all()
    result = group.propagate(
        taper=profile,
        initial_amplitude=[2.0, 0.0],
        t_eval=profile.distance * ureg.meter,
        rtol=1e-10,
    )
    angle = coupling * np.log(1 / np.asarray(profile.itr_list))
    np.testing.assert_allclose(
        abs(result.amplitudes[1]) ** 2, 4 * np.sin(angle) ** 2, atol=4e-5
    )
    assert result.distance[-1].m_as("meter") == profile.distance[-1]
    _, axes = plt.subplots()
    assert result.plot_power(ax=axes) is axes
    for line, power in zip(
        axes.lines, [*result.modal_power, result.total_power], strict=True
    ):
        np.testing.assert_array_equal(line.get_xdata(), result.distance.m_as("meter"))
        np.testing.assert_array_equal(line.get_ydata(), power)
    plt.close(axes.figure)
    assert "Power drift" not in caplog.text
    monkeypatch.setattr(plt, "show", lambda: None)
    result.plot()
    np.testing.assert_allclose(plt.gca().lines[-1].get_ydata(), 4, atol=1e-6)
    plt.close()


def test_failed_integration(monkeypatch):
    """A failed integrator cannot return a plausible partial propagation."""
    monkeypatch.setattr(
        "SuPyMode.modes.solve_ivp",
        lambda **kwargs: SimpleNamespace(success=False, message="failed step"),
    )
    group = modes(grid=np.array([1, 0.6]), betas=[2.0])
    with pytest.raises(RuntimeError, match="failed step"):
        group.propagate(taper=taper(), initial_amplitude=[1.0])


def test_global_assignment():
    """Compare native rectangular matching to an independent optimum, including ambiguous pairs."""
    rng = np.random.default_rng(42)
    for overlap in [
        np.array([[0.70, 0.69, 0.1], [0.68, 0.01, 0.1]]),
        rng.normal(size=(8, 13)),
        np.zeros((3, 5)),
    ]:
        rows, expected = linear_sum_assignment(abs(overlap), maximize=True)
        for candidates in (overlap, overlap[:, ::-1]):
            selection = _match_modes(candidates)
            assert len(set(selection)) == len(rows)
            np.testing.assert_allclose(
                abs(candidates[rows, selection]).sum(),
                abs(overlap[rows, expected]).sum(),
            )


def test_constant_coupling_length():
    """A linear taper with coupling proportional to ITR has constant spatial coupling."""
    length = 50e-6
    waist = 0.8
    distance = np.linspace(0, length, 11)
    profile = SimpleNamespace(
        initialize=lambda: None,
        distance=distance,
        itr_list=np.linspace(1, waist, 11),
        evaluate_distance_vs_itr=lambda ratio: length * (1 - ratio) / (1 - waist),
    )
    grid = np.linspace(1, waist, 7)
    spatial_coupling = np.pi / (2 * length)
    group = modes(
        grid=grid,
        betas=[5e6] * 2,
        coupling=1j * spatial_coupling * grid * length / (1 - waist),
    )
    result = group.propagate(
        taper=profile, initial_amplitude=[1.0, 0.0], t_eval=distance * ureg.meter
    )
    expected = np.array(
        [np.cos(spatial_coupling * distance), -np.sin(spatial_coupling * distance)]
    )
    np.testing.assert_allclose(
        result.amplitudes, expected * np.exp(1j * 5e6 * distance), atol=1e-8
    )


def test_tracking_across_crossing():
    """Refine a rotating two-mode subspace and reverse the candidate order across a crossing."""
    profile = taper()
    powers = []
    for count in (9, 17, 33):
        grid = np.linspace(1, min(profile.itr_list), count)
        angle = -2 * np.log(grid)
        splitting = 5e4 * (grid - np.mean(grid))
        beta = np.array([5e6 + splitting, 5e6 - splitting])
        group = modes(grid=grid, betas=beta, coupling=2j)
        basis = np.eye(2)
        fields = []
        values = []
        for index, theta in enumerate(angle):
            rotated = np.array(
                [[np.cos(theta), -np.sin(theta)], [np.sin(theta), np.cos(theta)]]
            )
            order = np.argsort(beta[:, index])
            if index % 2:
                order = order[::-1]
            candidates = rotated[:, order]
            selected = _match_modes(basis.T @ candidates)
            basis = candidates[:, selected]
            fields.append(basis)
            values.append(beta[order[selected], index])
        for number, mode in enumerate(group.supermodes):
            mode.field = SimpleNamespace(data=np.array(fields)[:, :, number])
            mode.beta.data = np.array(values)[:, number]
        matched, subspace = group.tracking_overlaps(modes=group.supermodes)
        np.testing.assert_allclose(
            matched[:, 1:], np.tile(np.cos(np.diff(angle)), (2, 1))
        )
        np.testing.assert_allclose(subspace[1:], 1, atol=1e-14)
        result = group.propagate(
            taper=profile, initial_amplitude=[1.0, 0.0], rtol=1e-10
        )
        powers.append(abs(result.amplitudes[1, -1]) ** 2)
    assert 0.1 < powers[-1] < 0.9
    np.testing.assert_allclose(powers, powers[-1], atol=2e-5)


def test_modal_transfer_matches_analytic_two_mode_rotation():
    """Compare both launch columns, including phase, to an analytical coupler."""
    profile = taper()
    waist = min(profile.itr_list)
    beta = 5.8e6
    coupling = np.pi / (2 * np.log(1 / waist))
    group = modes(grid=np.linspace(1, 0.5, 6), betas=[beta, beta], coupling=1j * coupling)
    transfer = group.transfer_matrix(taper=profile, rtol=1e-10, atol=1e-12)
    reference = np.exp(1j * beta * profile.distance[-1]) * np.array([[0, 1], [-1, 0]])
    np.testing.assert_allclose(transfer.amplitudes, reference, atol=2e-6)
    np.testing.assert_allclose(transfer.power, [[0, 1], [1, 0]], atol=2e-6)
    assert [mode.label for mode in transfer.input_modes] == ["mode_0", "mode_1"]
    assert transfer.input_modes == transfer.output_modes
    launch = np.array([0.6j, 0.8])
    result = group.propagate(taper=profile, initial_amplitude=launch, rtol=1e-10, atol=1e-12)
    np.testing.assert_allclose(transfer.amplitudes @ launch, result.amplitudes[:, -1], atol=2e-7)



@pytest.mark.parametrize("profile", ["linear", "exponential"])
def test_fiberfusing_longitudinal_coupling(profile):
    """Check the axial scale, inverse mapping and analytic two-mode power."""
    bundle = FiberBundle.circular(fiber=Fiber.from_catalog(name="SMF28"), count=1)
    taper = bundle.taper(length=50 * ureg.micrometer, waist_ratio=0.5, profile=profile)
    coupling = np.pi / (2 * np.log(2))
    basis = modes(grid=np.linspace(1, 0.5, 9), betas=[5e6] * 2, coupling=1j * coupling)
    distance = np.linspace(0, taper.length, 20)
    expected = np.array([taper.at(z=z).scale for z in distance])
    result = basis.propagate(taper=taper, initial_amplitude=[1, 0], t_eval=distance * ureg.meter)
    np.testing.assert_allclose(result.z_to_itr(result.distance), expected, atol=1e-11)
    np.testing.assert_allclose(result.modal_power[1], np.sin(coupling * np.log(expected)) ** 2, atol=1e-7)
    positions, ratios, matrix = basis.sample_coupled_mode_operator(taper=taper)
    np.testing.assert_allclose([taper.at(z=z).scale for z in positions], ratios)
    assert np.isfinite(matrix).all()
    transfer = basis.transfer_matrix(taper=taper)
    np.testing.assert_allclose(abs(transfer.amplitudes[:, 0]), [0, 1], atol=1e-7)


@pytest.mark.parametrize("options", [{"twist": 1.0}, {"pitch_ratio": 0.7}, {"fusion_degree": (0, 0.5)}])
def test_shape_changes_require_a_new_modal_basis(options):
    """Prevent scalar propagation from silently discarding geometry changes."""
    bundle = FiberBundle.circular(fiber=Fiber.from_catalog(name="SMF28"), count=1)
    basis = modes(grid=np.linspace(1, 0.5, 9), betas=[5e6] * 2)
    with pytest.raises(ValueError, match="uniform transverse scaling"):
        basis.sample_coupled_mode_operator(taper=bundle.taper(length=1e-3, waist_ratio=0.5, **options))


if __name__ == "__main__":
    raise SystemExit(pytest.main([__file__]))
