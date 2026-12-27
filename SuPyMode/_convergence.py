"""Successive transverse refinements for scalar mode observables."""
from dataclasses import dataclass, replace
from itertools import combinations
import logging
import numpy as np
from SuPyMode._numerics import interp1d
from SuPyMode.grid import FiniteElement


@dataclass(frozen=True, kw_only=True)
class Convergence:
    """Absolute dimensionless tolerances on successive transverse solves.

    Parameters
    ----------
    effective_index, mode_splitting, normalized_coupling : float, optional
        Maximum changes over all modes or pairs and the union of retained
        taper samples. Coupling compares magnitudes to remove arbitrary signs.
        None disables that observable. Splitting means effective-index gap.
    max_refinements : int
        Maximum number of additional meshes after the first solve.
    consecutive : int
        Number of successive passing changes required. This measures mesh
        sensitivity at fixed padding, not the error of the physical model.
    """

    effective_index: float | None = None
    mode_splitting: float | None = None
    normalized_coupling: float | None = None
    max_refinements: int = 3
    consecutive: int = 2

    def __post_init__(self):
        if not self.targets:
            raise ValueError("Select at least one convergence tolerance.")
        for name, value in self.targets.items():
            if isinstance(value, bool) or not isinstance(value, (int, float)) or not np.isfinite(value) or value <= 0:
                raise ValueError(f"{name} must be finite and positive.")
        if type(self.consecutive) is not int or type(self.max_refinements) is not int or not 1 <= self.consecutive <= self.max_refinements:
            raise ValueError("Require 1 <= consecutive <= max_refinements.")

    @property
    def targets(self):
        """Return the requested absolute tolerances."""
        return {name: getattr(self, name) for name in ("effective_index", "mode_splitting", "normalized_coupling")
                if getattr(self, name) is not None}

    def run(self, *, solver):
        """Return the finest solve with the refinement history in solve_settings."""
        if solver.n_modes < 2 and (self.mode_splitting or self.normalized_coupling):
            raise ValueError("Pairwise convergence requires at least two modes per sector.")
        section = solver.cross_section
        if getattr(section, "core_position_scrambling", 0) or getattr(section, "index_scrambling", 0):
            raise ValueError("Disable random perturbations before automatic convergence.")
        grid = solver.grid
        history = []
        previous = None
        streak = 0
        for level in range(self.max_refinements + 1):
            current = replace(solver, grid=grid, auto_convergence=None).solve()
            ratios = current.model_parameters.itr_list
            indices = np.stack([mode.index.data for mode in current])
            data = {}
            if self.effective_index:
                data["effective_index"] = indices
            if self.mode_splitting:
                data["mode_splitting"] = np.stack([abs(a - b) for a, b in combinations(indices, 2)])
            if self.normalized_coupling:
                data["normalized_coupling"] = np.stack([abs(a.normalized_coupling.get_values(b))
                                                        for a, b in combinations(current, 2) if a.solver_number == b.solver_number])
            if any(not np.isfinite(values).all() for values in data.values()):
                raise ValueError("Cannot assess a nonfinite convergence observable.")
            reliable = not current.weak_mode_matches and not current.solve_settings.get("adaptive_unresolved_intervals")
            changes = {}
            if previous is not None:
                old_ratios, old_data, old_reliable = previous
                common = np.union1d(ratios, old_ratios)
                for name, values in data.items():
                    delta = interp1d(ratios, values)(common) - interp1d(old_ratios, old_data[name])(common)
                    changes[name] = float(np.max(np.abs(delta)))
                passed = reliable and old_reliable and all(changes[name] <= value for name, value in self.targets.items())
                streak = streak + 1 if passed else 0
            history.append(dict(level=level, nodes=current.grid.n_nodes, elements=current.grid.n_elements,
                                resolution=grid.resolution, changes=changes, reliable=bool(reliable)))
            if streak >= self.consecutive or level == self.max_refinements:
                break
            previous = ratios, data, reliable
            sizes = {}
            if isinstance(grid, FiniteElement):
                for name in ("minimum_element_size", "maximum_element_size", "boundary_tolerance"):
                    value = getattr(grid, name)
                    if value is not None:
                        sizes[name] = value / 2
            if not ("minimum_element_size" in sizes or "maximum_element_size" in sizes):
                sizes["resolution"] = 2 * grid.resolution - 1
            grid = replace(grid, **sizes)
        current.solve_settings.update(converged=streak >= self.consecutive, convergence_history=history,
                                      convergence_targets=self.targets)
        if streak < self.consecutive:
            logging.getLogger(__name__).warning("Transverse convergence targets not met after %d refinements.", level)
        return current
