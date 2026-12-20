#!/usr/bin/env python
# -*- coding: utf-8 -*-

from unittest.mock import patch
import numpy
import pytest
import matplotlib.pyplot as plt
from SuPyMode.grid import FiniteDifference
from SuPyMode import ureg
from SuPyMode import TransverseStructure, ModeSolver, Boundaries, StructureType, DomainAlignment, BoundaryValue, CrossSection
from FiberFusing.fiber import FiberLoader

fiber_loader = FiberLoader()


SINGULAR_PLOTS = [
    "index",
    "beta",
    "field",
    "eigen_value",
]

COUPLED_PLOTS = ["normalized_coupling", "adiabatic", "beating_length"]


@pytest.fixture(scope="module")
def setup_workflow():
    """
    Set up a common workflow instance for testing purposes.

    This fixture initializes a Workflow instance using standard fibers and a specific fused structure.
    The workflow is set up with common parameters such as resolution, wavelength, boundaries, etc.
    It is used across multiple tests to avoid recomputation and ensure consistent test conditions.

    Returns
    -------
    Workflow
        An instance of the Workflow class configured with predefined parameters for testing.
    """
    fibers = [
        fiber_loader.load_fiber("SMF28", clad_refractive_index=1.4444) for _ in range(2)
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
        grid=FiniteDifference(resolution=30),
        debug_mode=0,
        boundaries=[Boundaries(right=BoundaryValue.SYMMETRIC)],
        n_modes=2,
        n_extra_candidates=2,
    )

    return workflow.solve()


@pytest.mark.parametrize("plot_type", SINGULAR_PLOTS)
@patch("matplotlib.pyplot.show")
def test_superset_plot(mock_show, setup_workflow, plot_type):
    """
    Test plotting functionalities for various superset properties.

    Uses a mocked display to verify that plots for different properties of the superset can be
    invoked without actually displaying the GUI, ensuring that the plot functions are called correctly.

    Parameters
    ----------
    mock_show : MagicMock
        Mock for `matplotlib.pyplot.show` to prevent GUI display during testing.
    setup_workflow : Workflow
        A Workflow instance set up via a fixture to standardize test setup.
    plot_type : str
        Type of plot to generate and test (e.g., 'index', 'beta').
    """
    superset = setup_workflow

    superset.plot(plot_type=plot_type, mode_of_interest="fundamental")
    mock_show.assert_called_once()
    mock_show.reset_mock()
    plt.close()


@pytest.mark.parametrize("plot_type", SINGULAR_PLOTS)
@patch("matplotlib.pyplot.show")
def test_representation_plot(mock_show, setup_workflow, plot_type):
    """
    Test plotting functionalities for individual modes within the superset.

    This function ensures that each mode-specific attribute plot can be called and displayed.
    For properties like 'normalized-coupling' and 'adiabatic', which require comparing two modes,
    the test uses a second mode for completeness.

    Parameters
    ----------
    mock_show : MagicMock
        Mock for `matplotlib.pyplot.show` to prevent GUI display during testing.
    setup_workflow : Workflow
        A Workflow instance set up via a fixture.
    plot_type : str
        Type of mode-specific plot to generate and test (e.g., 'index', 'beta', 'normalized-coupling').
    """
    mode = setup_workflow[0]  # Use the first mode from the superset

    representation_name = "eigenvalue" if plot_type == "eigen_value" else plot_type
    representation = getattr(mode, representation_name, None)

    representation.plot()

    mock_show.assert_called_once()
    mock_show.reset_mock()
    plt.close()


@pytest.mark.parametrize("plot_type", COUPLED_PLOTS)
@patch("matplotlib.pyplot.show")
def test_coupled_representation_plot(mock_show, setup_workflow, plot_type):
    """
    Test plotting functionalities for individual modes within the superset.

    This function ensures that each mode-specific attribute plot can be called and displayed.
    For properties like 'normalized-coupling' and 'adiabatic', which require comparing two modes,
    the test uses a second mode for completeness.

    Parameters
    ----------
    mock_show : MagicMock
        Mock for `matplotlib.pyplot.show` to prevent GUI display during testing.
    setup_workflow : Workflow
        A Workflow instance set up via a fixture.
    plot_type : str
        Type of mode-specific plot to generate and test (e.g., 'index', 'beta', 'normalized-coupling').
    """
    mode = setup_workflow[0]  # Use the first mode from the superset

    representation = getattr(mode, plot_type, None)

    other_mode = setup_workflow[1]
    representation.plot(other_supermode=other_mode)

    mock_show.assert_called_once()
    mock_show.reset_mock()
    plt.close()


def test_superset_plot_reuses_axes_and_saves_without_showing(
    setup_workflow, tmp_path, monkeypatch
):
    """Preserve axes, limits, and export options through the public plotting API."""
    fig, axes = plt.subplots()
    destination = tmp_path / "effective-index.png"

    def unexpected_display():
        """Fail if a plot requested with show=False opens the display."""
        pytest.fail("A plot with show=False called pyplot.show.")

    monkeypatch.setattr(plt, "show", unexpected_display)
    try:
        result = setup_workflow.plot_index(
            axes=axes, xlim=(0.5, 1.0), show=False, save_as=destination
        )
        assert result is fig
        assert axes.get_autoscaley_on()
        lower, upper = axes.get_ylim()
        for line in axes.lines:
            assert lower <= min(line.get_ydata()) <= max(line.get_ydata()) <= upper
        assert axes.get_xlim() == (0.5, 1.0)
        assert len(axes.lines) == len(setup_workflow.supermodes)
        assert destination.read_bytes().startswith(b"\x89PNG\r\n\x1a\n")
    finally:
        plt.close(fig)


if __name__ == "__main__":
    pytest.main(["-W error", __file__])


def test_geometry_grid(setup_workflow):
    """Show only the solved FD domain, with lines opt-in and scaled to the slice."""
    parameters = setup_workflow.model_parameters
    plain = setup_workflow.plot_geometry(show=False)
    assert len(plain.axes[0].collections) == 1
    plt.close(plain)
    figure = setup_workflow.plot(plot_type="geometry", slice_number=-1, show_grid=True, show=False)
    try:
        x = parameters.x_vector * parameters.itr_list[-1]
        y = parameters.y_vector * parameters.itr_list[-1]
        expected = [((value, y[0]), (value, y[-1])) for value in x]
        expected.extend(((x[0], value), (x[-1], value)) for value in y)
        numpy.testing.assert_allclose(figure.axes[0].collections[1].get_segments(), expected)
    finally:
        plt.close(figure)
