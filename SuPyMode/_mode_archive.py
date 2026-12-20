"""Versioned, object-free storage for solved modal bases."""

import json
import platform
from pathlib import Path
from tempfile import NamedTemporaryFile
import numpy
from SuPyMode._version import version
from SuPyMode.boundaries import Boundaries, BoundaryValue
from SuPyMode.grid import Mesh
from SuPyMode.model_parameters import ModelParameters
from SuPyMode.supermode import SUPERMODE
from SuPyMode.units import ureg

_FORMAT_VERSION = 3
_BOUNDARY_SIDES = ("left", "right", "top", "bottom")
_ARRAY_UNITS = {
    "mesh": "dimensionless",
    "x": "meter",
    "y": "meter",
    "itr": "dimensionless",
    "fields": "1 / meter",
    "beta": "1 / meter",
    "index": "dimensionless",
    "eigenvalues": "1 / meter ** 2",
}


def save_modes(*, mode_set, filename: Path | str) -> Path:
    """Write the mesh, modal arrays, and provenance without serializing Python objects."""
    destination = Path(filename)
    if not mode_set.supermodes:
        raise ValueError("An archive requires at least one solved mode.")
    parameters = mode_set.model_parameters
    arrays = {
        "mesh": parameters.mesh,
        "x": parameters.x_vector,
        "y": parameters.y_vector,
        "itr": parameters.itr_list,
    }
    if mode_set.grid.cells is not None:
        arrays["permittivity"] = mode_set[0].basis.permittivity
        arrays["points_meter"] = mode_set.grid.points
        arrays["cells"] = mode_set.grid.cells
    if mode_set.grid.element_index is not None:
        arrays["element_index"] = mode_set.grid.element_index
    channels = []
    for mode in mode_set.supermodes:
        index = len(channels)
        channels.append(
            {
                "label": mode.label,
                "solver_number": mode.solver_number,
                "boundaries": {side: getattr(mode.boundaries, side).name for side in _BOUNDARY_SIDES},
            }
        )
        arrays[f"fields_{index}"] = mode.fields
        arrays[f"index_{index}"] = mode.index.data
        arrays[f"beta_{index}"] = mode.beta.data
        arrays[f"eigenvalues_{index}"] = mode.eigenvalue.data
    mode_indices = {id(mode): index for index, mode in enumerate(mode_set.supermodes)}
    metadata = {
        "format_version": _FORMAT_VERSION,
        "supymode_version": version,
        "numpy_version": numpy.__version__,
        "python_version": platform.python_version(),
        "platform": platform.platform(),
        "wavelength_meter": parameters.wavelength,
        "dx_meter": parameters.dx,
        "dy_meter": parameters.dy,
        "array_units": _ARRAY_UNITS,
        "field_axes": ["node" if mode_set.grid.cells is not None else "grid_point", "itr_slice"],
        "solve_settings": mode_set.solve_settings,
        "modes": channels,
        "weak_matches": [{"mode_index": mode_indices[id(match.mode)], "slice_index": match.slice_index, "overlap": match.overlap} for match in mode_set.weak_mode_matches if id(match.mode) in mode_indices],
    }
    archive = NamedTemporaryFile(dir=destination.parent, delete=False)
    temporary = Path(archive.name)
    try:
        with archive:
            numpy.savez_compressed(archive, metadata=json.dumps(metadata, allow_nan=False), **arrays)
        temporary.replace(destination)
    finally:
        temporary.unlink(missing_ok=True)
    return destination


def load_modes(*, mode_set_type, filename: Path | str):
    """Validate an archive and restore modal data on its original numerical grid."""
    from SuPyMode.modes import WeakModeMatch

    with numpy.load(filename, allow_pickle=False) as archive:
        metadata = json.loads(archive["metadata"].item())
        if metadata.get("format_version") != _FORMAT_VERSION or metadata.get("array_units") != _ARRAY_UNITS:
            raise ValueError("Unsupported SuPyMode archive format or units.")
        ratios = archive["itr"]
        if ratios.ndim != 1 or ratios.size < 2 or not numpy.isfinite(ratios).all() or numpy.any(ratios <= 0) or ratios[0] == ratios[-1]:
            raise ValueError("The archived inverse taper ratio grid is invalid.")
        parameters = ModelParameters(
            mesh=archive["mesh"],
            x_vector=ureg.Quantity(archive["x"], "meter"),
            y_vector=ureg.Quantity(archive["y"], "meter"),
            dx=ureg.Quantity(metadata["dx_meter"], "meter"),
            dy=ureg.Quantity(metadata["dy_meter"], "meter"),
        )
        parameters.initialize_grid(
            wavelength=ureg.Quantity(metadata["wavelength_meter"], "meter"),
            itr=ratios,
        )
        mode_set = mode_set_type(model_parameters=parameters, solve_settings=metadata["solve_settings"])
        grid_type = mode_set.solve_settings["grid_type"]
        if grid_type not in ("FiniteDifference", "FiniteElement"):
            raise ValueError("Unknown archived grid type.")
        triangular = grid_type == "FiniteElement"
        mode_set.grid = Mesh(
            x=parameters.x_vector, y=parameters.y_vector, refractive_index=parameters.mesh,
            points=archive["points_meter"] if triangular else None,
            element_index=archive.get("element_index"),
            cells=archive["cells"] if triangular else None,
        )
        if triangular:
            import OptiFEM
            from SuPyMode._fem_mode import ElementBasis, ElementMode

            origin = numpy.array([parameters.x_vector[0], parameters.y_vector[0]])
            space = OptiFEM.FunctionSpace(points=mode_set.grid.points - origin, cells=mode_set.grid.cells)
            basis = ElementBasis(space=space, origin=origin, permittivity=archive["permittivity"])
        for index, channel in enumerate(metadata["modes"]):
            if type(channel["solver_number"]) is not int or channel["solver_number"] < 0:
                raise ValueError("An archived solver number must be a nonnegative integer.")
            boundaries = Boundaries(**{side: getattr(BoundaryValue, channel["boundaries"][side]) for side in _BOUNDARY_SIDES})
            if triangular:
                mode = ElementMode(basis=basis, model_parameters=parameters, boundaries=boundaries,
                                   mode_number=index, solver_number=channel["solver_number"], label=channel["label"],
                                   fields=archive[f"fields_{index}"], eigenvalues=archive[f"eigenvalues_{index}"])
            else:
                mode = SUPERMODE._from_solution(
                    mode_number=index,
                    fields=archive[f"fields_{index}"],
                    index=archive[f"index_{index}"],
                    betas=archive[f"beta_{index}"],
                    eigenvalues=archive[f"eigenvalues_{index}"],
                    model_parameters=parameters,
                    boundaries=boundaries,
                )
                mode.label = channel["label"]
                mode.solver_number = channel["solver_number"]
            mode_set.supermodes.append(mode)
        if not mode_set.supermodes:
            raise ValueError("The archive contains no modes.")
        for match in metadata["weak_matches"]:
            slice_index = match["slice_index"]
            mode_index = match["mode_index"]
            overlap = match["overlap"]
            if type(slice_index) is not int or type(mode_index) is not int or not (1 <= slice_index < ratios.size and 0 <= mode_index < len(mode_set) and 0 <= overlap < 0.5):
                raise ValueError("An archived weak match is outside the solved basis.")
            mode_set._weak_mode_matches.append(
                WeakModeMatch(
                    slice_index=slice_index,
                    inverse_taper_ratio=float(ratios[slice_index]),
                    mode=mode_set[mode_index],
                    overlap=overlap,
                )
            )
        return mode_set
