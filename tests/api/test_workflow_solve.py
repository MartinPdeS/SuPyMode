"""Check the workflow entry points using a real two-mode solve."""

import numpy
import pytest
from SuPyMode.grid import FiniteDifference
from SuPyMode import ureg
from SuPyMode import ModeSet, Taper, Boundaries, BoundaryValue, DomainAlignment, ModeSolver, CrossSection


def fiber_workflow():
    """Create an independent workflow on the same deterministic fiber geometry."""
    cross_section = CrossSection(
        background_index=1.4444, x_bounds=DomainAlignment.LEFT, y_bounds=DomainAlignment.BOTTOM,
    )
    cross_section.add_fiber(name="test_multimode_fiber", clad_refractive_index=1.4444)
    return ModeSolver(
        cross_section=cross_section,
        wavelength=1550 * ureg.nanometer,
        grid=FiniteDifference(resolution=40),
        boundaries=[Boundaries(right=BoundaryValue.SYMMETRIC, top=BoundaryValue.SYMMETRIC)],
        n_modes=2,
        n_extra_candidates=2,
        n_slices=7,
        inverse_taper_ratio_end=0.9,
        debug_mode=0,
        auto_label=True,
    )


@pytest.fixture(scope="module")
def solved_workflows():
    """Solve identical fibers using the explicit and single-call entry points."""
    solver = fiber_workflow()
    return solver.solve(), solver.solve()


def test_solve_matches_explicit_geometry_and_modes(solved_workflows):
    """Match the mesh, labels, mode ordering, and beta at every taper slice."""
    manual, workflow = solved_workflows
    numpy.testing.assert_array_equal(workflow.model_parameters.mesh, manual.model_parameters.mesh)
    for mode, expected in zip(workflow, manual, strict=True):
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


def test_cross_section_mesh_matches_solve():
    """The solver samples the configured cross-section at the requested resolution."""
    solver = fiber_workflow()
    geometry = solver.cross_section.build_mesh(resolution=solver.grid.resolution)
    result = solver.solve()
    numpy.testing.assert_array_equal(geometry.mesh, result.model_parameters.mesh)


@pytest.fixture(scope="module")
def taper_profile():
    """Create a taper spanning a subset of the solved inverse taper ratios."""
    profile = Taper(initial_radius=62.5 * ureg.micrometer, symmetric=False, add_end_of_taper_section=False)
    profile.add_taper_segment(alpha=0.1, initial_heating_length=100 * ureg.micrometer, stretching_length=10 * ureg.micrometer)
    profile.initialize()
    return profile


@pytest.fixture(scope="module")
def propagation_pair(solved_workflows, taper_profile):
    """Propagate a nonunit launch through the same taper on both workflows."""
    manual, workflow = solved_workflows
    profile = taper_profile
    options = dict(taper=profile, initial_amplitude=[2.0, 0.0], t_eval=profile.distance * ureg.meter)
    return manual.propagate(**options), workflow.propagate(**options)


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
    options = dict(taper=taper_profile, t_eval=taper_profile.distance * ureg.meter)
    reversed_launch = modes.propagate(**options, launch=input_mode)
    numpy.testing.assert_array_equal(reversed_launch.amplitudes[:, 0], [0, 1])

    modes.sort_modes(sorting_method="symmetry+beta")
    assert modes.by_label("LP01") is input_mode is modes[0]
    named_launch = modes.propagate(**options, launch=input_mode)
    vector_launch = modes.propagate(**options, initial_amplitude=[1, 0])
    numpy.testing.assert_array_equal(named_launch.amplitudes[:, 0], [1, 0])
    numpy.testing.assert_allclose(named_launch.amplitudes, vector_launch.amplitudes)
    numpy.testing.assert_allclose(
        named_launch.z_to_itr(taper_profile.distance * ureg.meter), taper_profile.itr_list
    )
    with pytest.raises(ValueError, match="distance"):
        named_launch.z_to_itr(0.0)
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
    modes = workflow
    with pytest.raises(ValueError, match="exactly one"):
        modes.propagate(taper=taper_profile)
    with pytest.raises(ValueError, match="exactly one"):
        modes.propagate(taper=taper_profile, launch=modes[0], initial_amplitude=[1, 0])
    with pytest.raises(ValueError, match="from this solved mode set"):
        modes.propagate(taper=taper_profile, launch=manual[0])




@pytest.mark.parametrize(("name", "value"), [("t_eval", [0.0]), ("first_step", 1e-6), ("max_step", 1e-6)])
def test_propagation_requires_length_quantities(solved_workflows, taper_profile, name, value):
    """Reject bare output distances and integration step sizes."""
    _, workflow = solved_workflows
    modes = workflow
    with pytest.raises(ValueError, match=name):
        modes.propagate(taper=taper_profile, launch=modes[0], **{name: value})


def test_archive_reconstructs_a_propagatable_basis(solved_workflows, taper_profile, tmp_path):
    """Replay a solved field basis and its physical coupling after loading from disk."""
    expected, _ = solved_workflows
    filename = expected.save(filename=tmp_path / "modes.npz")
    with numpy.load(filename, allow_pickle=False) as archive:
        assert archive["fields_0"].dtype == numpy.float64
    restored = ModeSet.load(filename=filename)
    assert restored.solve_settings == expected.solve_settings
    assert len(restored) == len(expected)
    numpy.testing.assert_array_equal(restored.model_parameters.mesh, expected.model_parameters.mesh)
    for saved_mode, loaded_mode in zip(expected, restored, strict=True):
        assert saved_mode.label == loaded_mode.label
        assert saved_mode.boundaries == loaded_mode.boundaries
        numpy.testing.assert_array_equal(saved_mode.fields, loaded_mode.fields)
        numpy.testing.assert_array_equal(saved_mode.beta.data, loaded_mode.beta.data)
    vector = dict(taper=taper_profile, initial_amplitude=[0.6j, 0.8])
    numpy.testing.assert_allclose(
        restored.propagate(**vector).amplitudes, expected.propagate(**vector).amplitudes, atol=1e-10,
    )


def test_convergence_reports_independent_refinements(taper_profile):
    """Keep the other two settings fixed while comparing output power."""
    solver = fiber_workflow()
    baseline_modes = solver.solve()
    output_label = baseline_modes[1].label
    report = solver.convergence(
        taper=taper_profile, launch_label="LP01", output_label=output_label,
        resolutions=[44], slice_counts=[9, 13], mode_counts=[3],
    )
    from dataclasses import replace

    assert [(point.parameter, point.value) for point in report.points] == [
        ("resolution", 44), ("n_slices", 9), ("n_slices", 13), ("n_modes", 3),
    ]
    baseline = baseline_modes.propagate(taper=taper_profile, launch=baseline_modes.by_label("LP01"))
    assert report.baseline_power == pytest.approx(baseline.power_for(baseline_modes[1])[-1], abs=1e-12)
    previous = {}
    for point in report.points:
        if point.parameter == "resolution":
            reference = replace(solver, grid=FiniteDifference(resolution=point.value)).solve()
        else:
            reference = replace(solver, **{point.parameter: point.value}).solve()
        result = reference.propagate(taper=taper_profile, launch=reference.by_label("LP01"))
        assert point.output_power == pytest.approx(result.power_for(reference.by_label(output_label))[-1], abs=1e-12)
        assert point.change == abs(point.output_power - previous.get(point.parameter, report.baseline_power))
        assert point.total_power == pytest.approx(1, abs=1e-6)
        previous[point.parameter] = point.output_power


def test_archive_rejects_an_unknown_schema(tmp_path):
    """Report unsupported versions before interpreting the stored arrays."""
    filename = tmp_path / "future.npz"
    numpy.savez(filename, metadata='{"format_version": 999}')
    with pytest.raises(ValueError, match="Unsupported"):
        ModeSet.load(filename=filename)


def test_build_fused_cross_section_with_quantities():
    """Build fused cladding and a capillary through the public builder."""
    section = CrossSection()
    section.add_fused_cladding(
        number_of_fibers=2, fiber_radius=62.5 * ureg.micrometer,
        fusion_degree=0.3, refractive_index=1.4444,
    )
    section.add_capillary(radius=150 * ureg.micrometer, refractive_index=1.4294)
    for core in range(2):
        section.add_fiber(name="SMF28", clad_refractive_index=1.4444, core=core)
    mesh = section.build_mesh(resolution=120)
    assert numpy.isclose(mesh.mesh, 1.4294).any()
    assert numpy.isclose(mesh.mesh, 1.4444).any()
    assert mesh.mesh.max() > 1.4444


def test_grid_configuration_and_preview():
    """Inspect an FD mesh independently of the eigenmode solve."""
    solver = fiber_workflow()
    mesh = solver.build_grid()
    assert mesh.cells is None and mesh.points is None
    assert mesh.n_nodes == len(mesh.x) * len(mesh.y)
    assert mesh.n_elements == (len(mesh.x) - 1) * (len(mesh.y) - 1)
    numpy.testing.assert_array_equal(mesh.refractive_index, solver.solve().grid.refractive_index)
    with pytest.raises(ValueError, match="accuracy"):
        FiniteDifference(resolution=40, accuracy=3)
    with pytest.raises(ValueError, match="resolution"):
        FiniteDifference(resolution=1)
    with pytest.raises(TypeError):
        ModeSolver(cross_section=solver.cross_section, boundaries=solver.boundaries, wavelength=solver.wavelength, resolution=40)


if __name__ == "__main__":
    raise SystemExit(pytest.main([__file__]))
