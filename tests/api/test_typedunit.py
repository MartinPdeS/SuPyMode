"""Validate unit contracts before native conversions and Pydantic coercion."""

import numpy as np
import pint
import pytest
import TypedUnit
from SuPyMode.grid import FiniteDifference
from SuPyMode.model_parameters import ModelParameters
from SuPyMode.taper import Taper
from SuPyMode import ureg
from SuPyMode._solver import _EigenmodeSolver
from SuPyMode import Boundaries, ModeSolver, CrossSection


def test_shared_registry_and_workflow_preserve_quantities() -> None:
    """Typed quantities survive configuration without being silently stripped."""
    assert ureg is TypedUnit.ureg
    wavelength = 1550 * ureg.nanometer
    rotation = 15 * ureg.degree
    workflow = ModeSolver(
        cross_section=CrossSection(
            cladding_rotation=rotation,
        ),
        wavelength=wavelength,
        boundaries=[Boundaries()],
        grid=FiniteDifference(resolution=20),
    )
    assert workflow.wavelength is wavelength
    assert workflow.cross_section.cladding_rotation is rotation
    assert workflow.wavelength.units == ureg.nanometer


@pytest.mark.parametrize(
    "value",
    [True, np.nan, 1.4 * ureg.dimensionless, 1.4 * pint.UnitRegistry().dimensionless],
)
def test_workflow_rejects_nonplain_refractive_indices(value: object) -> None:
    """Pydantic must not coerce dimensionless quantities to optical scalars."""
    with pytest.raises(ValueError, match="background_index"):
        ModeSolver(
            cross_section=CrossSection(
                background_index=value,
            ),
            wavelength=1550 * ureg.nanometer,
            boundaries=[Boundaries()],
            grid=FiniteDifference(resolution=20),
        )


@pytest.mark.parametrize(
    "value",
    [0, 1550e-9, np.nan, 1 * ureg.second, [1.55e-6], 1550 * pint.UnitRegistry().nanometer],
)
def test_invalid_wavelengths_are_rejected(value: object) -> None:
    """Dimensionality, shape, registry, finite values and positivity are checked."""
    with pytest.raises(ValueError):
        ModeSolver(
            cross_section=CrossSection(),
            wavelength=value,
            boundaries=[Boundaries()],
            grid=FiniteDifference(resolution=20),
        )


def test_native_model_matches_equivalent_quantities() -> None:
    """Converting coordinate and wavelength units preserves native model values."""
    x = np.linspace(-2, 2, 7)
    y = np.linspace(-1, 1, 5)
    mesh = np.full((5, 7), 1.45)
    physical = ModelParameters(
        mesh=mesh,
        x_vector=x * ureg.micrometer,
        y_vector=y * ureg.micrometer,
        dx=(x[1] - x[0]) * ureg.micrometer,
        dy=(y[1] - y[0]) * ureg.micrometer,
    )
    metres = ModelParameters(
        mesh=mesh,
        x_vector=x * 1e-6 * ureg.meter,
        y_vector=y * 1e-6 * ureg.meter,
        dx=(x[1] - x[0]) * 1e-6 * ureg.meter,
        dy=(y[1] - y[0]) * 1e-6 * ureg.meter,
    )
    physical.initialize(
        wavelength=1550 * ureg.nanometer, itr_initial=1.0, itr_final=0.8, n_step=3
    )
    metres.initialize(wavelength=1.55e-6 * ureg.meter, itr_initial=1.0, itr_final=0.8, n_step=3)
    assert physical.wavenumber == pytest.approx(metres.wavenumber)
    assert physical.dx == pytest.approx(metres.dx)
    np.testing.assert_allclose(physical.mesh_gradient, metres.mesh_gradient)


@pytest.mark.parametrize(
    "coordinates",
    [np.arange(3), np.arange(3) * ureg.second, np.arange(3) * pint.UnitRegistry().meter],
)
def test_solver_rejects_invalid_coordinate_quantities(coordinates: object) -> None:
    """Solver validation happens before stripping registry and unit information."""
    with pytest.raises(ValueError):
        _EigenmodeSolver(
            mesh=np.full((3, 3), 1.45), x=coordinates, y=np.arange(3) * ureg.micrometer
        )


def test_solver_supports_explicit_coordinate_and_wavelength_units() -> None:
    """The Python solver delegates validated magnitudes to the native model."""
    coordinates = np.linspace(-1, 1, 5) * ureg.micrometer
    solver = _EigenmodeSolver(mesh=np.full((5, 5), 1.45), x=coordinates, y=coordinates)
    solver.initialize_modes(wavelength=1550 * ureg.nanometer, n_step=3)
    assert solver.model_parameters.wavelength == pytest.approx(1.55e-6)
    assert coordinates.units == ureg.micrometer


def test_taper_matches_equivalent_quantities() -> None:
    """Explicit lengths reproduce the original taper arrays after SI conversion."""
    physical = Taper(initial_radius=62.5 * ureg.micrometer)
    metres = Taper(initial_radius=62.5e-6 * ureg.meter)
    physical.add_taper_segment(
        alpha=0.0,
        initial_heating_length=10 * ureg.millimeter,
        stretching_length=20 * ureg.millimeter,
    )
    metres.add_taper_segment(
        alpha=0.0, initial_heating_length=0.01 * ureg.meter, stretching_length=0.02 * ureg.meter
    )
    physical.initialize()
    metres.initialize()
    np.testing.assert_allclose(physical.distance, metres.distance)
    np.testing.assert_allclose(physical.radius, metres.radius)
    np.testing.assert_allclose(physical.itr_list, metres.itr_list)
    with pytest.raises(ValueError, match="alpha"):
        physical.add_taper_segment(
            alpha=0.1 * ureg.dimensionless,
            initial_heating_length=0.01 * ureg.meter,
            stretching_length=0.02 * ureg.meter,
        )


@pytest.mark.parametrize(
    ("name", "value"),
    [
        ("cladding_rotation", 5),
        ("cladding_rotation", 5 * ureg.dimensionless),
        ("cladding_rotation", 5 * ureg.percent),
        ("x_bounds", (-1e-6, 1e-6)),
        ("y_bounds", (-1e-6, 1e-6)),
    ],
)
def test_workflow_requires_units_for_physical_settings(name, value) -> None:
    """Reject missing units for rotations and explicit coordinate bounds."""
    with pytest.raises(ValueError, match=name):
        CrossSection(**{name: value})


def test_native_taper_requires_length_quantities() -> None:
    """Reject bare lengths and accept explicitly unitful distance queries."""
    with pytest.raises(ValueError, match="initial_radius"):
        Taper(initial_radius=62.5e-6)
    profile = Taper(initial_radius=62.5 * ureg.micrometer)
    with pytest.raises(ValueError, match="initial_heating_length"):
        profile.add_taper_segment(
            alpha=0, initial_heating_length=0.01, stretching_length=20 * ureg.millimeter
        )
    with pytest.raises(ValueError, match="length"):
        profile.add_constant_segment(length=0.01)
    profile.add_taper_segment(
        alpha=0, initial_heating_length=10 * ureg.millimeter,
        stretching_length=20 * ureg.millimeter
    )
    profile.initialize()
    distance_to_itr = profile.get_itr_vs_distance_interpolation()
    with pytest.raises(ValueError, match="explicit quantity"):
        distance_to_itr(0.0)
    assert distance_to_itr(0 * ureg.millimeter) == pytest.approx(1.0)
    np.testing.assert_allclose(
        distance_to_itr(profile.distance * ureg.meter), profile.itr_list
    )


def test_native_model_rejects_bare_wavelength() -> None:
    """Require a quantity when a model is initialized through pybind11."""
    coordinates = np.arange(3) * ureg.micrometer
    model = ModelParameters(
        mesh=np.full((3, 3), 1.45), x_vector=coordinates, y_vector=coordinates,
        dx=1 * ureg.micrometer, dy=1 * ureg.micrometer,
    )
    with pytest.raises(ValueError, match="wavelength"):
        model.initialize(wavelength=1550e-9, itr_initial=1, itr_final=0.9, n_step=3)
