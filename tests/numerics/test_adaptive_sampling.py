"""Check adaptive slice decisions against analytic eigenpairs."""

import numpy
import pytest

if __name__ == "__main__":
    raise SystemExit(pytest.main([__file__]))

from SuPyMode import ureg
from SuPyMode._adaptive import solve_adaptive
from SuPyMode.model_parameters import ModelParameters


_WAVELENGTH = 1550 * ureg.nanometer


class _AnalyticSolver:
    """Supply analytic modes in place of the transverse eigensolver."""

    def __init__(self, *, propagation_constants, fields=None):
        """Set up a small native grid and record the coordinates evaluated."""
        coordinates = numpy.arange(3) * ureg.micrometer
        self.model_parameters = ModelParameters(
            dx=1 * ureg.micrometer,
            dy=1 * ureg.micrometer,
            mesh=numpy.full((3, 3), 1.45),
            x_vector=coordinates,
            y_vector=coordinates,
        )
        self.model_parameters.initialize(
            wavelength=_WAVELENGTH, itr_initial=1.0, itr_final=0.5, n_step=2
        )
        self.propagation_constants = propagation_constants
        self.fields = fields
        self.probes = []

    def _probe_slice(self, ratio, guess_index):
        """Return native-style eigenvalues for the prescribed beta in inverse metres."""
        self.probes.append(ratio)
        beta = numpy.asarray(self.propagation_constants(ratio), dtype=float)
        fields = numpy.eye(9, beta.size) if self.fields is None else self.fields(ratio)
        return fields, -((ratio * beta) ** 2)

    def _finish_adaptive(self, parameters, fields, eigenvalues, overlaps, auto_label):
        """Capture the sampled grid and tracked fields supplied to the backend."""
        self.retained_grid = parameters.itr_list.copy()
        self.retained_fields = numpy.stack(fields, axis=1)

    def collect_modes(self, *, mode_set, n_modes):
        """Leave the mode set empty because these tests inspect sampling decisions."""


def _solve(*, solvers, seed_grid=(1.0, 0.5), n_modes=1, max_slices=20):
    """Run the real refinement algorithm on deterministic candidate fields."""
    return solve_adaptive(
        solvers=solvers,
        wavelength=_WAVELENGTH,
        seed_grid=numpy.asarray(seed_grid),
        n_modes=n_modes,
        beta_tolerance=50,
        min_overlap=0.99,
        max_slices=max_slices,
        auto_label=False,
    )


@pytest.mark.parametrize(
    ("curvature", "expected_grid", "expected_probes"),
    [
        (0, [1.0, 0.5], [1.0, 0.5, 0.75]),
        (1280, [1.0, 0.75, 0.5], [1.0, 0.5, 0.75, 0.875, 0.625]),
    ],
    ids=["steep-linear", "curved"],
)
def test_midpoint_curvature_controls_refinement(
    curvature, expected_grid, expected_probes
):
    """One bisection cuts the analytic quadratic's midpoint error from 80 to 20."""
    solver = _AnalyticSolver(
        propagation_constants=lambda ratio: [
            6e6 + 40000 * ratio + curvature * (ratio - 0.5) * (1 - ratio)
        ]
    )
    result = _solve(solvers=[solver])

    numpy.testing.assert_array_equal(result.model_parameters.itr_list, expected_grid)
    numpy.testing.assert_array_equal(solver.probes, expected_probes)
    assert result.solve_settings["eigensolver_calls"] == len(expected_probes)
    assert result.solve_settings["adaptive_unresolved_intervals"] == []


def test_gap_can_trigger_refinement_on_its_own():
    """Opposite 30 m⁻¹ midpoint errors give a 60 m⁻¹ gap error."""

    def propagation_constants(ratio):
        """Give each mode half of the total gap curvature, with opposite signs."""
        deviation = 480 * (ratio - 0.5) * (1 - ratio)
        return [6e6 + deviation, 5.99e6 - deviation]

    solver = _AnalyticSolver(propagation_constants=propagation_constants)
    result = _solve(solvers=[solver], n_modes=2)

    numpy.testing.assert_array_equal(result.model_parameters.itr_list, [1.0, 0.75, 0.5])
    assert result.solve_settings["adaptive_unresolved_intervals"] == []


@pytest.mark.parametrize(
    ("gap", "expected_grid"),
    [(100, [1.0, 0.75, 0.5]), (10, [1.0, 0.5])],
    ids=["distinct-modes", "near-degenerate-span"],
)
def test_field_rotation_refines_when_modes_are_distinct(gap, expected_grid):
    """Track a rotating pair as a subspace only when its beta values are close."""

    def fields(ratio):
        """Rotate the two candidate fields by 14 degrees over the complete interval."""
        angle = numpy.deg2rad(28 * (1 - ratio))
        cosine, sine = numpy.cos(angle), numpy.sin(angle)
        basis = numpy.zeros((9, 2))
        basis[:2, :] = [[cosine, -sine], [sine, cosine]]
        return basis

    solver = _AnalyticSolver(
        propagation_constants=lambda ratio: [6e6, 6e6 - gap], fields=fields
    )
    result = _solve(solvers=[solver], n_modes=2)

    numpy.testing.assert_array_equal(result.model_parameters.itr_list, expected_grid)
    assert result.solve_settings["adaptive_unresolved_intervals"] == []


def test_mode_matching_handles_reordered_candidates_and_signs():
    """Track a constant basis through changes in native candidate order and sign."""
    basis = numpy.eye(9, 2)
    beta = numpy.array([6e6, 5.99e6])
    solver = _AnalyticSolver(
        propagation_constants=lambda ratio: beta if ratio == 1.0 else beta[::-1],
        fields=lambda ratio: basis if ratio == 1.0 else -basis[:, ::-1],
    )
    result = _solve(solvers=[solver], n_modes=2)

    numpy.testing.assert_array_equal(result.model_parameters.itr_list, [1.0, 0.5])
    numpy.testing.assert_array_equal(
        solver.retained_fields, numpy.repeat(basis[:, :, None], 2, axis=2)
    )
    assert result.solve_settings["adaptive_unresolved_intervals"] == []


def test_probe_budget_keeps_later_seed_intervals_covered(caplog):
    """Keep a failing midpoint in either sector and still check the other interval."""
    stable = _AnalyticSolver(propagation_constants=lambda ratio: [6e6])
    curved = _AnalyticSolver(
        propagation_constants=lambda ratio: [
            6e6 + 5120 * max(ratio - 0.75, 0) * (1 - ratio)
        ],
    )
    result = _solve(solvers=[stable, curved], seed_grid=(1.0, 0.75, 0.5), max_slices=5)

    for solver in (stable, curved):
        numpy.testing.assert_array_equal(solver.probes, [1.0, 0.75, 0.875, 0.5, 0.625])
        numpy.testing.assert_array_equal(solver.retained_grid, [1.0, 0.875, 0.75, 0.5])
    assert result.solve_settings["eigensolver_calls"] == 10
    assert result.solve_settings["adaptive_unresolved_intervals"] == [[1.0, 0.75]]
    assert "after 5 probes per boundary" in caplog.text
