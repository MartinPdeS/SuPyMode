"""Numerical diagnostics of the retained scalar basis."""

from dataclasses import dataclass
import numpy as np
from SuPyMode.grid.stencil import Boundaries, BoundaryValue, laplacian


@dataclass(frozen=True, kw_only=True)
class ValidationReport:
    """Maximum relative residual, orthogonality defect and tracking diagnostics.

    A missing convergence study or propagation check is recorded as None.
    Passing the measured checks does not bound physical modelling errors.
    """

    residual: float
    orthogonality: float
    minimum_overlap: float
    unresolved_intervals: int
    weak_matches: int
    mesh_converged: bool | None
    power_drift: float | None
    passed: bool


def reliable(*, modes):
    """Require reliable tracking and no failed automatic refinement."""
    return (
        not modes.weak_mode_matches
        and not modes.solve_settings.get("adaptive_unresolved_intervals")
        and modes.solve_settings.get("converged", True)
    )


def assess(
    *,
    modes,
    propagation=None,
    residual_tolerance=1e-7,
    orthogonality_tolerance=1e-5,
    minimum_overlap=0.5,
    power_tolerance=1e-5,
):
    """Reassemble the reference problem and check each sector and taper slice."""
    if not len(modes) or modes.solve_settings.get("storage") in ("observables", "checkpoints", "streaming"):
        raise ValueError("Validation needs a full or disk-backed basis.")
    params = modes.model_parameters
    residual = orthogonality = 0.0
    weakest = 1.0
    for sector in {mode.solver_number for mode in modes}:
        group = [mode for mode in modes if mode.solver_number == sector]
        first = group[0]
        weakest = min(weakest, float(np.nanmin(modes.tracking_overlaps(modes=group)[0])))
        fem = hasattr(first, "basis")
        if fem:
            from SuPyMode._operators import free_nodes

            space = first.basis.space
            nodes = free_nodes(space=space, boundaries=first.boundaries)
            stiffness = space.stiffness()
            weighted = space.mass(coefficient=first.basis.permittivity)
            mass = first.basis.mass
        else:
            mapping = {
                "Zero": BoundaryValue.ZERO,
                "Symmetric": BoundaryValue.SYMMETRIC,
                "AntiSymmetric": BoundaryValue.ANTI_SYMMETRIC,
            }
            boundary = Boundaries(
                **{
                    side: mapping[getattr(first.boundaries, side).name]
                    for side in ("left", "right", "bottom", "top")
                }
            )
            col, row, values = laplacian(
                shape=(params.nx, params.ny),
                spacing=(params.dx, params.dy),
                accuracy=modes.solve_settings["accuracy"],
                boundaries=boundary,
            ).T
            row, col = row.astype(int), col.astype(int)
            index_squared = modes.grid.refractive_index.ravel() ** 2
        fields = [mode.fields for mode in group]
        eigenvalues = np.stack([mode.eigenvalue.data for mode in group])
        for step, ratio in enumerate(params.itr_list):
            vectors = np.column_stack([field[:, step] for field in fields])
            scale = (params.wavenumber * ratio) ** 2
            if fem:
                right = mass @ vectors
                gram = vectors.T @ right
                left = (stiffness @ vectors - scale * (weighted @ vectors))[nodes]
                right = right[nodes] * eigenvalues[:, step]
            else:
                left = -scale * index_squared[:, None] * vectors
                np.add.at(left, row, -values[:, None] * vectors[col])
                right = vectors * eigenvalues[:, step]
                gram = vectors.T @ vectors
            norms = np.sqrt(gram.diagonal())
            defect = gram / norms[:, None] / norms - np.eye(len(group))
            error = np.linalg.norm(left - right, axis=0) / (
                np.linalg.norm(left, axis=0) + np.linalg.norm(right, axis=0)
            )
            if not np.isfinite(error).all() or not np.isfinite(defect).all():
                raise ValueError("Nonfinite numerical diagnostics.")
            residual = max(residual, float(error.max()))
            orthogonality = max(orthogonality, float(abs(defect).max()))
    drift = None
    if propagation is not None:
        if propagation.mode_set is not modes:
            raise ValueError("Propagation must use this basis.")
        drift = float(np.max(abs(propagation.total_power - propagation.launch_power)))
    passed = (
        reliable(modes=modes)
        and residual <= residual_tolerance
        and orthogonality <= orthogonality_tolerance
        and weakest >= minimum_overlap
        and (drift is None or drift <= power_tolerance)
    )
    return ValidationReport(
        residual=residual,
        orthogonality=orthogonality,
        minimum_overlap=weakest,
        unresolved_intervals=len(modes.solve_settings.get("adaptive_unresolved_intervals", [])),
        weak_matches=len(modes.weak_mode_matches),
        mesh_converged=modes.solve_settings.get("converged"),
        power_drift=drift,
        passed=bool(passed),
    )
