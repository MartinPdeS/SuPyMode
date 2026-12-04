"""Analytic phase, coupling, and mode-continuity references."""

from types import SimpleNamespace
import numpy as np
import pytest
from scipy.optimize import linear_sum_assignment
from SuPyMode.eigensolver import _match_modes
from SuPyMode.superset import SuperSet
from SuPyMode.taper import AlphaProfile


def taper(*, symmetric=False):
    """Build a taper whose waist lies between modal slices."""
    profile = AlphaProfile(symmetric=symmetric, add_end_of_taper_section=False)
    profile.add_taper_segment(
        alpha=0.1, initial_heating_length=200e-6, stretching_length=100e-6
    )
    profile.initialize()
    return profile


def modes(*, grid, betas, coupling=0j):
    """Construct a modal basis with known propagation and coupling coefficients."""
    group = SuperSet(
        model_parameters=SimpleNamespace(itr_list=grid, wavelength=1.55e-6)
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
            )
        )
    return group


@pytest.mark.parametrize("rotating_frame", [False, True])
def test_relative_phase(rotating_frame):
    """Resolve absolute phase and two-mode beating at several distances."""
    profile = taper()
    grid = np.linspace(1, 0.6, 8)
    beta = np.array([5.8e6, 5.85e6])
    group = modes(grid=grid, betas=beta)
    distance = np.linspace(0, profile.distance[-1], 9)
    launch = np.array([1.0, -0.5])
    result = group.propagate(
        profile=profile,
        initial_amplitude=launch,
        add_coupling=False,
        rotating_frame=rotating_frame,
        t_eval=distance,
    )
    expected = launch[:, None] * np.exp(1j * beta[:, None] * distance)
    np.testing.assert_allclose(result.amplitudes, expected, atol=1e-7)
    np.testing.assert_allclose(
        result.amplitudes[1] / result.amplitudes[0],
        expected[1] / expected[0],
        atol=1e-7,
    )


@pytest.mark.parametrize("symmetric", [False, True])
def test_power_transfer(symmetric, caplog, monkeypatch):
    """Track a nonunit launch through complete transfer at the waist and reciprocal return."""
    import matplotlib.pyplot as plt

    profile = taper(symmetric=symmetric)
    grid = np.linspace(1, 0.5, 6)
    waist = min(profile.itr_list)
    coupling = np.pi / (2 * np.log(1 / waist))
    group = modes(grid=grid, betas=[5.8e6] * 2, coupling=1j * coupling)
    _, ratios, matrix = group.get_transmision_matrix_from_profile(profile=profile)
    assert ratios[-1] == waist
    assert np.isfinite(matrix).all()
    result = group.propagate(
        profile=profile,
        initial_amplitude=[2.0, 0.0],
        t_eval=profile.distance,
        rtol=1e-10,
    )
    angle = coupling * np.log(1 / np.asarray(profile.itr_list))
    np.testing.assert_allclose(
        abs(result.amplitudes[1]) ** 2, 4 * np.sin(angle) ** 2, atol=4e-5
    )
    assert result.distance[-1] == profile.distance[-1]
    assert "Power drift" not in caplog.text
    monkeypatch.setattr(plt, "show", lambda: None)
    result.plot()
    np.testing.assert_allclose(plt.gca().lines[-1].get_ydata(), 4, atol=1e-6)
    plt.close()


def test_failed_integration(monkeypatch):
    """A failed integrator cannot return a plausible partial propagation."""
    monkeypatch.setattr(
        "SuPyMode.superset.solve_ivp",
        lambda **kwargs: SimpleNamespace(success=False, message="failed step"),
    )
    group = modes(grid=np.array([1, 0.6]), betas=[2.0])
    with pytest.raises(RuntimeError, match="failed step"):
        group.propagate(profile=taper(), initial_amplitude=[1.0])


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
        profile=profile, initial_amplitude=[1.0, 0.0], t_eval=distance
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
            profile=profile, initial_amplitude=[1.0, 0.0], rtol=1e-10
        )
        powers.append(abs(result.amplitudes[1, -1]) ** 2)
    assert 0.1 < powers[-1] < 0.9
    np.testing.assert_allclose(powers, powers[-1], atol=2e-5)


if __name__ == "__main__":
    raise SystemExit(pytest.main([__file__]))
