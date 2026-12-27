"""Interior OptiFEM operators and scalar mirror boundary conditions."""

import numpy as np
from OptiFEM import SparseMatrix


def free_nodes(*, space, boundaries):
    """Keep natural Neumann traces on even mirrors and constrain all other faces."""
    points = space.points
    free = np.ones(len(points), dtype=bool)
    for axis, pair in enumerate((("left", "right"), ("bottom", "top"))):
        coordinate = points[:, axis]
        for face, edge in zip(pair, (coordinate.min(), coordinate.max())):
            if getattr(boundaries, face).name.lower() != "symmetric":
                free[np.abs(coordinate - edge) <= np.ptp(coordinate) * 1e-12] = False
    return np.flatnonzero(free)


def restrict(*, matrix, nodes):
    """Restrict the OptiFEM CSR storage to unconstrained degrees of freedom."""
    data, columns, offsets = matrix._operator.csr()
    indices = np.full(matrix.shape[0], -1, dtype=int)
    indices[nodes] = np.arange(len(nodes))
    rows = np.repeat(indices, np.diff(offsets))
    columns = indices[columns]
    active = (rows >= 0) & (columns >= 0)
    return SparseMatrix.from_coo(size=len(nodes), rows=rows[active], columns=columns[active], values=data[active])


def mirror_modes(*, operator, mass, shift, count):
    """Block shift-invert iteration with a mass-orthogonal Rayleigh–Ritz step."""
    factor = (operator - shift * mass).factorize()
    size = mass.shape[0]
    vectors = np.random.default_rng(42).normal(size=(size, min(size, count + 10)))
    for _ in range(160):
        vectors = factor.solve(rhs=mass @ vectors)
        vectors, _ = np.linalg.qr(vectors)
        lower = np.linalg.cholesky(vectors.T @ (mass @ vectors))
        basis = np.linalg.solve(lower, vectors.T).T
        values, rotation = np.linalg.eigh(basis.T @ (operator @ basis))
        vectors = basis @ rotation
        fields = vectors[:, :count]
        left, right = operator @ fields, (mass @ fields) * values[:count]
        if np.all(np.linalg.norm(left - right, axis=0) <= 1e-11 * np.linalg.norm(right, axis=0)):
            return values[:count], fields
    raise RuntimeError("Mirror eigenproblem did not reach the residual tolerance.")
