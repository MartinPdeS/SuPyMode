"""Scalar finite elements on the sampled SuPyMode cross section."""

import numpy
from SuPyMode._solver import _EigenmodeSolver

try:
    import OptiFEM
    from scipy.sparse.linalg import eigsh
    from scipy.ndimage import map_coordinates
except ImportError as error:
    raise ImportError("Install SuPyMode[fem] to use FiniteElement.") from error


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

    def prepare_boundary(self, *, boundaries, n_modes, n_candidates, grid, linear, element_index):
        """Assemble interior operators on a zero-field rectangular domain."""
        self.count = n_candidates
        self.set_boundaries(**{face: getattr(boundaries, face).value.lower() for face in ("left", "right", "top", "bottom")})
        # Initialize the native ModeSet exporter without building an FD stencil.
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
            interior = numpy.ones(len(space.points), dtype=bool)
            interior[space.boundary_facets.ravel()] = False
            self.interior = numpy.flatnonzero(interior)
            if n_candidates >= len(self.interior):
                raise ValueError("Increase FEM resolution or request fewer mode candidates.")

            self.element_index = element_index
            if element_index is not None:
                permittivity = element_index**2
            else:
                coordinates = space.points / spacing
                nodal = map_coordinates(self.mesh**2, coordinates.T[::-1], order=1, mode="nearest")
                # Cell averages of a linear or quadratic interpolant use vertices or edge midpoints.
                nodes = space.cells[:, :3] if grid.element_order == 1 else space.cells[:, 3:]
                permittivity = nodal[nodes].mean(axis=1)
            self.maximum = permittivity.max()
            self.mass, self.weighted, self.stiffness = [
                operator.to_scipy()[interior][:, interior]
                for operator in (space.mass(), space.mass(coefficient=permittivity), space.stiffness())
            ]
            self.start = numpy.random.default_rng(42).standard_normal(len(self.interior))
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

        self.grid_nodes = None
        if element_index is None and not grid.refinement_levels and not self.refinement_history and len(space.points) == self.mesh.size:
            columns, rows = numpy.rint(coordinates).astype(int).T
            self.grid_nodes = numpy.argsort(rows * width + columns)

    def _probe_slice(self, ratio, guess_index):
        """Return mass-orthonormal columns and negative squared scaled betas."""
        squared = (self.model_parameters.wavenumber * ratio) ** 2
        # The maximum material index bounds every effective index from above.
        values, fields = eigsh(self.stiffness - squared * self.weighted, M=self.mass, k=self.count, sigma=-squared * self.maximum, v0=self.start, tol=1e-11)
        if numpy.any(values >= 0):
            raise ValueError("FEM candidate has nonpositive beta squared. Reduce the candidate count or enlarge the domain.")
        return fields, values

    def _finish_adaptive(self, parameters, fields, eigenvalues, overlaps, auto_label):
        """Sample tracked fields on the original Cartesian grid for ModeSet."""
        sampled = []
        for mode in fields:
            full = numpy.zeros((len(self.space.points), mode.shape[1]))
            full[self.interior] = mode
            if self.grid_nodes is not None:
                sampled.append(full[self.grid_nodes])
            else:
                sampled.append(numpy.column_stack([self.space.sample_grid(values=column, x=self.x, y=self.y).ravel() for column in full.T]))
        if any(not numpy.isfinite(field).all() for field in sampled):
            raise RuntimeError("FEM interpolation failed on the Cartesian output grid.")
        super()._finish_adaptive(parameters, sampled, eigenvalues, overlaps, auto_label)
