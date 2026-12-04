"""Check the workflow entry points using a real two-mode solve."""

import numpy
import pytest
from SuPyMode.workflow import (
    AlphaProfile,
    Boundaries,
    BoundaryValue,
    DomainAlignment,
    Workflow,
    fiber_loader,
)


def fiber_workflow():
    """Create an independent workflow on the same deterministic fiber geometry."""
    fiber = fiber_loader.load_fiber("test_multimode_fiber", clad_refractive_index=1.4444, remove_cladding=False)
    return Workflow(
        fiber_list=[fiber],
        wavelength=1.55e-6,
        resolution=40,
        background_index=1.4444,
        x_bounds=DomainAlignment.LEFT,
        y_bounds=DomainAlignment.BOTTOM,
        boundaries=[Boundaries(right=BoundaryValue.SYMMETRIC, top=BoundaryValue.SYMMETRIC)],
        n_sorted_mode=2,
        n_added_mode=2,
        n_step=7,
        itr_final=0.9,
        debug_mode=0,
        auto_label=True,
    )


@pytest.fixture(scope="module")
def solved_workflows():
    """Solve identical fibers using the explicit and single-call entry points."""
    manual = fiber_workflow()
    geometry = manual.initialize_geometry()
    assert geometry is manual.geometry
    manual.run_solver()
    workflow = fiber_workflow()
    assert workflow.solve() is workflow.superset
    return manual, workflow


def test_solve_matches_explicit_geometry_and_modes(solved_workflows):
    """Match the mesh, labels, mode ordering, and beta at every taper slice."""
    manual, workflow = solved_workflows
    numpy.testing.assert_array_equal(workflow.geometry.mesh, manual.geometry.mesh)
    for mode, expected in zip(workflow.superset, manual.superset, strict=True):
        assert (mode.mode_number, mode.label) == (expected.mode_number, expected.label)
        numpy.testing.assert_allclose(
            mode.beta.data,
            expected.beta.data,
            rtol=1e-10,
            atol=0,
            err_msg=f"Propagation constant for mode {mode.label} (rad/m)",
        )


def test_repeated_mode_queries_preserve_the_propagation_basis():
    """Query twice and verify a disjoint, exhaustive partition with stable mode IDs."""
    modes = fiber_workflow().solve()
    basis = list(modes.supermodes)
    numbers = [mode.mode_number for mode in basis]
    for _ in range(2):
        fundamental = modes.fundamental_supermodes
        complement = modes.non_fundamental_supermodes
        members = [id(mode) for mode in fundamental + complement]
        assert sorted(members) == sorted(map(id, basis)), "Each solved mode must occur in exactly one group"
        assert modes.supermodes == basis, "Mode inspection changed the propagation order"
        assert [mode.mode_number for mode in basis] == numbers, "Mode inspection renumbered the basis"


def test_solve_reuses_prepared_geometry():
    """Explicit geometry preparation must survive a subsequent solve."""
    workflow = fiber_workflow()
    geometry = workflow.initialize_geometry()
    assert workflow.solve() is workflow.superset
    assert workflow.geometry is geometry


@pytest.fixture(scope="module")
def taper_profile():
    """Create a taper spanning a subset of the solved inverse taper ratios."""
    profile = AlphaProfile(symmetric=False, add_end_of_taper_section=False)
    profile.add_taper_segment(alpha=0.1, initial_heating_length=100e-6, stretching_length=10e-6)
    profile.initialize()
    return profile


@pytest.fixture(scope="module")
def propagation_pair(solved_workflows, taper_profile):
    """Propagate a nonunit launch through the same taper on both workflows."""
    manual, workflow = solved_workflows
    profile = taper_profile
    options = dict(profile=profile, initial_amplitude=[2.0, 0.0], t_eval=profile.distance)
    return manual.superset.propagate(**options), workflow.superset.propagate(**options)


def test_modal_power_matches_explicit_propagation(propagation_pair):
    """Compare every mode at every sampled distance against the explicit workflow."""
    reference, result = propagation_pair
    numpy.testing.assert_allclose(result.modal_power, abs(reference.amplitudes) ** 2, atol=1e-8)
    for index, mode in enumerate(result.supermodes):
        numpy.testing.assert_array_equal(result.power_for(mode), result.modal_power[index])


def test_total_power_conserves_nonunit_launch(propagation_pair):
    """A lossless launch of amplitude two must retain power four along the taper."""
    _, result = propagation_pair
    assert result.total_power.shape == result.distance.shape
    numpy.testing.assert_allclose(
        result.total_power,
        4.0,
        rtol=1e-5,
        atol=0,
        err_msg="Total power must equal the launch power (4.0) at every distance.",
    )


def test_power_for_rejects_mode_from_another_solve(propagation_pair):
    """Matching mode numbers from different solves must remain distinguishable."""
    reference, result = propagation_pair
    with pytest.raises(ValueError, match="this propagation"):
        result.power_for(reference.supermodes[1])


def test_named_launch_follows_mode_after_sorting(taper_profile):
    """Follow the same physical mode and rebuild the matrix after reordering."""
    modes = fiber_workflow().solve()
    input_mode = modes.by_label("LP01")
    assert input_mode is modes[0]

    modes.supermodes.reverse()
    for mode_number, mode in enumerate(modes):
        mode.mode_number = mode_number
    options = dict(profile=taper_profile, t_eval=taper_profile.distance)
    reversed_launch = modes.propagate(**options, launch=input_mode)
    numpy.testing.assert_array_equal(reversed_launch.amplitudes[:, 0], [0, 1])

    modes.sort_modes(sorting_method="symmetry+beta")
    assert modes.by_label("LP01") is input_mode is modes[0]
    named_launch = modes.propagate(**options, launch=input_mode)
    vector_launch = modes.propagate(**options, initial_amplitude=[1, 0])
    numpy.testing.assert_array_equal(named_launch.amplitudes[:, 0], [1, 0])
    numpy.testing.assert_allclose(named_launch.amplitudes, vector_launch.amplitudes)
    numpy.testing.assert_allclose(named_launch.amplitudes, reversed_launch.amplitudes[::-1], atol=1e-10)


def test_mode_lookup_rejects_missing_or_ambiguous_labels():
    """Require a label to identify exactly one current mode."""
    modes = fiber_workflow().solve()
    with pytest.raises(KeyError, match="LP99"):
        modes.by_label("LP99")
    modes[1].label = modes[0].label
    with pytest.raises(ValueError, match="Multiple solved modes"):
        modes.by_label("LP01")


def test_launch_requires_one_input_from_the_current_solve(solved_workflows, taper_profile):
    """Reject missing or conflicting launch inputs and equivalent foreign modes."""
    manual, workflow = solved_workflows
    modes = workflow.superset
    with pytest.raises(ValueError, match="exactly one"):
        modes.propagate(profile=taper_profile)
    with pytest.raises(ValueError, match="exactly one"):
        modes.propagate(profile=taper_profile, launch=modes[0], initial_amplitude=[1, 0])
    with pytest.raises(ValueError, match="from this solved mode set"):
        modes.propagate(profile=taper_profile, launch=manual.superset[0])


if __name__ == "__main__":
    raise SystemExit(pytest.main([__file__]))
