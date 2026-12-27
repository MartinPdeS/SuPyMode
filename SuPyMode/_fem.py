"""Scalar finite elements on the sampled SuPyMode cross section."""

import numpy
from SuPyMode._solver import _EigenmodeSolver
from SuPyMode._fem_mode import ElementBasis, ElementMode
from SuPyMode._reduction import Projection
from SuPyMode.storage import SliceStore
from SuPyMode.modes import WeakModeMatch
import OptiFEM
from SuPyMode._operators import free_nodes, mirror_modes, restrict
from SuPyMode._numerics import bilinear


class GradientJumps:
    """Integrate normal derivative jumps on straight P1 or P2 triangles.

    Parameters
    ----------
    linear : OptiFEM.FunctionSpace
        Linear parent mesh in metres, with the same cell order as the solve.
    """

    def __init__(self, *, linear):
        """Pair interior edges and orient both traces by global vertex index."""
        self.gradients = OptiFEM.AffineElements(space=linear).gradients
        endpoints = numpy.array([[0, 1], [1, 2], [2, 0]])
        edges = linear.cells[:, endpoints].reshape(-1, 2)
        ordered = numpy.sort(edges, axis=1)
        permutation = numpy.lexsort(ordered.T)
        paired = numpy.all(numpy.diff(ordered[permutation], axis=0) == 0, axis=1)
        sides = numpy.column_stack((permutation[:-1][paired], permutation[1:][paired]))
        self.cells = sides // 3
        self.local = endpoints[sides % 3]
        reverse = edges[sides, 0] > edges[sides, 1]
        self.local[reverse] = self.local[reverse][:, ::-1]
        start, end = ordered[sides[:, 0]].T
        tangent = linear.points[end] - linear.points[start]
        # Length-weighted normal folds h_e times the integration length into the square.
        self.normal = tangent[:, ::-1] * [1, -1]

    def squared(self, *, values):
        """Return one squared jump contribution per cell and mode.

        Parameters
        ----------
        values : numpy.ndarray
            Local nodal fields of shape (triangles, 3 or 6, modes), with
            quadratic edge nodes ordered 01, 12, 20.

        Returns
        -------
        numpy.ndarray
            Shape (triangles, modes). Each edge contributes half to each side.
        """
        vertices = values[:, :3]
        slopes = numpy.einsum("tvd,tvm->tdm", self.gradients, vertices)
        gradients = numpy.repeat(slopes[:, None], 3, axis=1)
        if values.shape[1] == 6:
            # The quadratic correction on edge ij is 4 * deviation * lambda_i * lambda_j.
            for edge, (left, right) in enumerate(((0, 1), (1, 2), (2, 0))):
                deviation = 4 * values[:, 3 + edge] - 2 * (vertices[:, left] + vertices[:, right])
                gradients[:, left] += self.gradients[:, right, :, None] * deviation[:, None]
                gradients[:, right] += self.gradients[:, left, :, None] * deviation[:, None]

        traces = gradients[self.cells[:, :, None], self.local]
        first, last = numpy.einsum("evdm,ed->vem", traces[:, 0] - traces[:, 1], self.normal)
        # Exact integral of a squared linear jump, shared by two neighbors.
        contribution = (first**2 + first * last + last**2) / 6
        squared = numpy.zeros((len(values), values.shape[2]))
        for side in self.cells.T:
            numpy.add.at(squared, side, contribution)
        return squared


class FiniteElementSolver(_EigenmodeSolver):
    """Reuse OptiFEM operators throughout a uniformly scaled taper."""

    def prepare_boundary(self, *, boundaries, n_modes, n_candidates, grid, linear, element_index, reduction, accelerated):
        """Assemble interior operators on a zero-field rectangular domain."""
        self.count = n_candidates
        self.set_boundaries(**{face: getattr(boundaries, face).value.lower() for face in ("left", "right", "top", "bottom")})
        for axis, pair in zip((self.model_parameters.x_vector, self.model_parameters.y_vector), boundaries.pairs[:2]):
            for edge, face in zip((axis[0], axis[-1]), pair):
                if face.name != "ZERO" and abs(edge) > numpy.ptp(axis) * 1e-10:
                    raise ValueError("A mirror edge must lie on the symmetry axis.")
        self.accelerated = accelerated
        self.projection = None
        self.full_solves = 0
        # Initialize common boundary metadata without building an FD stencil.
        self.initialize(model_parameters=self.model_parameters, finit_matrix=numpy.empty((3, 0)), n_computed_mode=n_candidates, n_sorted_mode=n_modes)
        height, width = self.mesh.shape
        # Multiplying a rounded Cartesian step can put the last sample outside the mesh.
        extent = linear.points.max(axis=0)
        self.x = numpy.linspace(0, extent[0], width)
        self.y = numpy.linspace(0, extent[1], height)
        spacing = numpy.array([self.x[1], self.y[1]])
        self.refinement_history = []
        self.pilot_calls = 0
        for step in range(grid.field_refinement_steps + 1):
            space = grid.function_space(linear=linear)
            self.space = space
            self.interior = free_nodes(space=space, boundaries=boundaries)
            self.mirror = any(face.name == "SYMMETRIC" for pair in boundaries.pairs[:2] for face in pair)
            if n_candidates >= len(self.interior):
                raise ValueError("Increase FEM resolution or request fewer mode candidates.")

            self.element_index = element_index
            if element_index is not None:
                permittivity = element_index**2
            else:
                coordinates = space.points / spacing
                nodal = bilinear(data=self.mesh**2, coordinates=coordinates)
                # Cell averages of a linear or quadratic interpolant use vertices or edge midpoints.
                nodes = space.cells[:, :3] if grid.element_order == 1 else space.cells[:, 3:]
                permittivity = nodal[nodes].mean(axis=1)
            self.maximum = permittivity.max()
            self.mass, self.weighted, self.stiffness = [
                restrict(matrix=operator, nodes=self.interior)
                for operator in (space.mass(), space.mass(coefficient=permittivity), space.stiffness())
            ]
            self.indices = numpy.sqrt(permittivity)
            if step == grid.field_refinement_steps:
                break

            jumps = GradientJumps(linear=linear)
            indicator = numpy.zeros(len(linear.cells))
            ratios = self.model_parameters.itr_list
            for ratio in numpy.linspace(ratios[0], ratios[-1], 3):
                fields, _ = self._probe_slice(ratio, 0.0)
                self.pilot_calls += 1
                retained = fields[:, :n_modes]
                energy = numpy.sum(retained * (self.stiffness @ retained), axis=0)
                full = numpy.zeros((len(space.points), n_modes))
                full[self.interior] = retained
                scores = jumps.squared(values=full[space.cells]) / energy
                # Equal weight per mode and position, independent of normalization.
                indicator += scores.mean(axis=1) / 3

            total = float(indicator.sum())
            if not numpy.isfinite(total):
                raise RuntimeError("Nonfinite FEM field refinement indicator.")
            record = {"triangles": len(linear.cells), "relative_jump": float(numpy.sqrt(total)), "marked": 0}
            self.refinement_history.append(record)
            if record["relative_jump"] <= grid.field_refinement_tolerance:
                break
            # Bulk marking with tied cells kept together to avoid biasing symmetric modes.
            ranked = numpy.sort(indicator)[::-1]
            cumulative = numpy.cumsum(ranked)
            cutoff = ranked[numpy.searchsorted(cumulative, grid.field_refinement_fraction * cumulative[-1])]
            marked = (indicator > 0) & (indicator >= cutoff * (1 - 1e-10))
            record["marked"] = int(marked.sum())
            linear = linear.refine(marked=marked)
            if element_index is not None:
                element_index = element_index[linear.parent_cells]

        self.basis = ElementBasis(space=space, origin=numpy.array([self.model_parameters.x_vector[0],
                                                                  self.model_parameters.y_vector[0]]),
                                  permittivity=permittivity)
        if reduction is not None:
            self.projection = Projection(solver=self, settings=reduction)

    def _probe_slice(self, ratio, guess_index):
        """Compute mass-orthonormal candidates on the reference mesh."""
        squared = (self.model_parameters.wavenumber * ratio) ** 2
        if self.projection is not None:
            reduced = self.projection.solve(squared=squared)
            if reduced is not None:
                return reduced
        self.full_solves += 1
        if self.mirror:
            values, fields = mirror_modes(
                operator=self.stiffness - squared * self.weighted, mass=self.mass,
                shift=-squared * self.maximum, count=self.count,
            )
        else:
            effective, nodal = OptiFEM.solve_modes(
                space=self.space, wavelength=self.model_parameters.wavelength / ratio,
                refractive_index=self.indices, count=self.count, workers=2 if self.accelerated else 1,
            )
            fields = nodal[self.interior]
            values = -squared * effective**2
        if not numpy.isfinite(values).all() or numpy.any(values >= 0):
            raise ValueError("FEM candidate has nonpositive beta squared. Reduce the candidate count or enlarge the domain.")
        if self.projection is not None:
            self.projection.enrich(fields=fields)
        return fields, values

    def _finish_adaptive(self, parameters, fields, eigenvalues, overlaps, auto_label):
        """Restore zero boundary nodes and normalize on the physical triangles."""
        self.solved = []
        self.matches = []
        labels = [f"LP{azimuthal}{radial}{suffix}"
                  for azimuthal, radial in ((0, 1), (1, 1), (2, 1), (0, 2), (3, 1), (1, 2), (4, 1),
                                            (2, 2), (0, 3), (5, 1), (3, 2), (1, 3), (6, 1))
                  for suffix in (("_a", "_b") if azimuthal else ("",))]
        store = fields if isinstance(fields, SliceStore) else None
        if store is not None:
            mapped = store.finalize(sector=self.solver_number, shape=(len(parameters.itr_list),len(eigenvalues),len(self.space.points)))
        for rank, index in enumerate(numpy.argsort(eigenvalues[:, -1], kind="stable")):
            if store is None:
                full = numpy.zeros((len(self.space.points), len(parameters.itr_list)))
                full[self.interior] = fields[index] / parameters.itr_list
            else:
                full = None if mapped is None else mapped[:, index, :].T
            number = self.mode_number + rank
            mode = ElementMode(basis=self.basis, store=store, tracked_index=index, fields=full, eigenvalues=eigenvalues[index],
                               model_parameters=parameters, boundaries=self.boundaries,
                               solver_number=self.solver_number, mode_number=number,
                               label=labels[rank] if auto_label and rank < len(labels) else f"mode_{number}")
            self.solved.append(mode)
            for step in numpy.flatnonzero(overlaps[index] < 0.5):
                self.matches.append(WeakModeMatch(mode=mode, slice_index=int(step),
                                                  inverse_taper_ratio=float(parameters.itr_list[step]),
                                                  overlap=float(overlaps[index, step])))

    def collect_modes(self, *, mode_set, n_modes):
        """Attach the nodal basis and its weak assignments."""
        mode_set.supermodes.extend(self.solved)
        mode_set._weak_mode_matches.extend(self.matches)
