#!/usr/bin/env python
# -*- coding: utf-8 -*-

import pytest
from SuPyMode.grid import FiniteDifference
from SuPyMode import ureg
from SuPyMode import ModeSolver, Boundaries, BoundaryValue, TransverseStructure, StructureType, DomainAlignment, CrossSection
from FiberFusing.fiber import FiberLoader

fiber_loader = FiberLoader()


@pytest.fixture(scope="module")
def precomputed_workflow():
    """
    Fixture to initialize the SuPyMode workflow for reuse across multiple tests.
    """
    fibers = [
        fiber_loader.load_fiber("SMF28", clad_refractive_index=1.4444),
        fiber_loader.load_fiber("SMF28", clad_refractive_index=1.4444),
    ]
    fused_structure = TransverseStructure()

    fused_structure.add_structure(
        structure_type=StructureType.CIRCULAR,
        number_of_fibers=2,
        fusion_degree=0.3,
        fiber_radius=62.5e-6,
    )

    fused_structure.refractive_index = 1.4444

    workflow = ModeSolver(
        cross_section=CrossSection(
            fibers=fibers,
            cladding=fused_structure,
            x_bounds=DomainAlignment.LEFT,
            y_bounds=DomainAlignment.CENTERING,
        ),
        wavelength=1550 * ureg.nanometer,
        grid=FiniteDifference(resolution=20),
        debug_mode=0,
        auto_label=True,
        boundaries=[Boundaries(right=BoundaryValue.SYMMETRIC)],
        n_modes=2,
        n_extra_candidates=2,
    )

    return workflow.cross_section, workflow.solve()


def test_load_fibers(precomputed_workflow):
    """
    Test loading fibers from the fiber catalogue.
    """
    fibers = precomputed_workflow[0].fibers
    assert fibers is not None, "Failed to load fibers from the catalogue."
    assert len(fibers) == 2, "Incorrect number of fibers loaded."


def test_initialize_workflow(precomputed_workflow):
    """
    Test initializing a SuPyMode workflow with specific parameters.
    """
    assert precomputed_workflow is not None, "Workflow initialization failed."


def test_solver_properties(precomputed_workflow):
    """
    Test accessing solver properties and performing eigenvalue conversion.
    """
    modes = precomputed_workflow[1]
    assert modes.model_parameters.wavelength > 0
    assert len(modes) == 2


def test_mode_properties(precomputed_workflow):
    """
    Test accessing and validating properties of the first mode in the superset.
    """
    mode = precomputed_workflow[1][0]
    assert mode.itr_list is not None, "Mode ITR list not accessible."
    assert mode.model_parameters is not None, "Mode model parameters not accessible."
    assert mode.binding_number is not None, "Mode binding number not accessible."


def test_field_interpolation(precomputed_workflow):
    """
    Test field interpolation for a mode using ITR and slice number.
    """
    mode = precomputed_workflow[1][0]
    assert (
        mode.get_field_interpolation(itr=1.0) is not None
    ), "Field interpolation by ITR failed."


def test_superset_operations(precomputed_workflow):
    """
    Test labeling, resetting labels, sorting, and exporting supermodes.
    """
    precomputed_workflow[1].label_supermodes("a", "b")
    precomputed_workflow[1].reset_labels()
    precomputed_workflow[1].sort_modes("beta")
    precomputed_workflow[1].sort_modes("symmetry+beta")
    precomputed_workflow[1].export_data(filename="test_data")


if __name__ == "__main__":
    pytest.main(["-W error", __file__])
