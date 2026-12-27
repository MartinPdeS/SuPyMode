"""Refinement and tracking on a common inverse taper ratio grid."""

from dataclasses import dataclass
import logging
import numpy
from SuPyMode.eigensolver import _match_modes
from SuPyMode.modes import ModeSet


@dataclass(frozen=True)
class _Sample:
    """Eigenpairs in tracking order or in native candidate order."""

    ratio: float
    fields: numpy.ndarray
    eigenvalues: numpy.ndarray
    mass: object | None = None

    @property
    def beta(self) -> numpy.ndarray:
        """Propagation constants in inverse metres."""
        return numpy.sqrt(numpy.abs(self.eigenvalues)) / self.ratio


@dataclass(frozen=True)
class _Match:
    """Tracked eigenpairs and their overlaps with the preceding basis."""

    sample: _Sample
    overlaps: numpy.ndarray


def _match(*, previous: _Sample, candidates: _Sample) -> _Match:
    """Assign candidate columns and align their signs to the previous slice."""
    previous_fields = previous.fields
    candidate_fields = candidates.fields
    if previous.mass is None:
        previous_norm = numpy.linalg.norm(previous_fields, axis=0)
        candidate_norm = numpy.linalg.norm(candidate_fields, axis=0)
        overlaps = (previous_fields.T @ candidate_fields) / previous_norm[:, None] / candidate_norm
    else:
        # Generalized symmetric eigenvectors are already mass-orthonormal.
        overlaps = previous_fields.T @ (previous.mass @ candidate_fields)
    indices = numpy.asarray(_match_modes(overlaps), dtype=int)
    selected_overlaps = overlaps[numpy.arange(len(indices)), indices]
    signs = numpy.where(selected_overlaps < 0, -1.0, 1.0)
    aligned = candidate_fields[:, indices] * signs
    selected = candidates.eigenvalues[indices]
    # Only rotate numerically degenerate eigenvectors. Near a resolved
    # crossing a rotation would no longer solve the eigenproblem.
    if previous.mass is not None:
        remaining = set(range(len(indices)))
        while remaining:
            first = min(remaining)
            group = sorted(i for i in remaining if abs(selected[i] - selected[first]) <= 64 * numpy.spacing(abs(selected[first])))
            remaining.difference_update(group)
            if len(group) < 2:
                continue
            block = overlaps[numpy.ix_(group, indices[group])]
            left, singular, right = numpy.linalg.svd(block)
            aligned[:, group] = candidate_fields[:, indices[group]] @ (right.T @ left.T)
            selected_overlaps[group] = numpy.diag((left * singular) @ left.T)
    return _Match(
        _Sample(
            candidates.ratio,
            aligned,
            candidates.eigenvalues[indices],
            candidates.mass,
        ),
        numpy.abs(selected_overlaps),
    )


def _continuous(
    *, left: _Sample, match: _Match, min_overlap: float, beta_tolerance: float
) -> bool:
    """Accept weak individual matches only inside a continuous near-degenerate span."""
    weak = set(numpy.flatnonzero(match.overlaps < min_overlap))
    if not weak:
        return True

    right = match.sample
    left_beta = left.beta
    right_beta = right.beta
    close = (numpy.abs(left_beta[:, None] - left_beta) <= beta_tolerance) & (
        numpy.abs(right_beta[:, None] - right_beta) <= beta_tolerance
    )
    while weak:
        group = {min(weak)}
        frontier = group.copy()
        while frontier:
            neighbors = {
                candidate
                for mode in frontier
                for candidate in numpy.flatnonzero(close[mode])
            }
            frontier = neighbors - group
            group.update(frontier)
        if len(group) < 2:
            return False
        indices = sorted(group)
        left_basis = left.fields[:, indices]
        right_basis = right.fields[:, indices]
        if left.mass is None:
            left_basis = numpy.linalg.qr(left_basis, mode="reduced")[0]
            right_basis = numpy.linalg.qr(right_basis, mode="reduced")[0]
        else:
            right_basis = left.mass @ right_basis
        singular = numpy.linalg.svd(left_basis.T @ right_basis, compute_uv=False)
        if singular[-1] < min_overlap:
            return False
        weak.difference_update(group)
    return True


def _needs_refinement(
    *,
    left: _Sample,
    middle: _Match,
    right: _Match,
    direct: _Match,
    beta_tolerance: float,
    min_overlap: float,
) -> bool:
    """Check midpoint curvature, relative phase, and consistency of mode assignment."""
    error = middle.sample.beta - (left.beta + right.sample.beta) / 2
    if max(numpy.max(numpy.abs(error)), numpy.ptp(error)) > beta_tolerance:
        return True
    if numpy.max(numpy.abs(direct.sample.beta - right.sample.beta)) > beta_tolerance:
        return True
    return not (
        _continuous(
            left=left,
            match=direct,
            min_overlap=min_overlap,
            beta_tolerance=beta_tolerance,
        )
        and _continuous(
            left=left,
            match=middle,
            min_overlap=min_overlap,
            beta_tolerance=beta_tolerance,
        )
        and _continuous(
            left=middle.sample,
            match=right,
            min_overlap=min_overlap,
            beta_tolerance=beta_tolerance,
        )
    )


def solve_adaptive(
    *,
    solvers,
    wavelength,
    seed_grid,
    n_modes,
    beta_tolerance,
    min_overlap,
    max_slices,
    auto_label,
    adaptive=True,
    store=None,
) -> ModeSet:
    """Probe each candidate slice once and finalize the accepted common grid.

    The work limit counts distinct slice coordinates, including midpoint probes
    omitted from the output. Each coordinate is evaluated once per boundary.
    """
    evaluated = 0

    def probe(*, ratio, index_guesses):
        """Solve every boundary sector at one inverse taper ratio."""
        nonlocal evaluated
        evaluated += 1
        samples = []
        for native, guess in zip(solvers, index_guesses, strict=True):
            try:
                fields, eigenvalues = native._probe_slice(ratio, guess)
            except RuntimeError as error:
                raise RuntimeError(
                    f"Adaptive eigensolve failed at inverse taper ratio {ratio:.12g}: {error}"
                ) from error
            samples.append(_Sample(ratio, fields, eigenvalues, getattr(native, "mass", None)))
        return samples

    def guesses(*, samples):
        """Predict the highest effective index in each boundary sector."""
        return [
            float(sample.beta.max() / native.model_parameters.wavenumber)
            for native, sample in zip(solvers, samples, strict=True)
        ]

    first = probe(ratio=seed_grid[0], index_guesses=[0.0] * len(solvers))
    first = [
        _Sample(s.ratio, s.fields[:, :n_modes].copy(), s.eigenvalues[:n_modes].copy(), s.mass)
        for s in first
    ]
    accepted = []
    def accept(matches):
        """Keep tracking metadata after writing the current fields."""
        if store is not None:
            for sector, match in enumerate(matches):
                store.append(solver=solvers[sector], sample=match.sample, sector=sector, step=len(accepted))
            matches = [_Match(_Sample(m.sample.ratio, None, m.sample.eigenvalues), m.overlaps) for m in matches]
        accepted.append(matches)
    accept([_Match(sample, numpy.ones(n_modes)) for sample in first])
    unresolved = []
    # Cap bisection depth independently of the overall budget so a single
    # crossing cannot consume every available probe.
    max_depth = 8

    def refine(*, left, raw_right, probe_limit, depth=0):
        """Track an interval and refine it within the remaining probe allowance."""
        right = [
            _match(previous=a, candidates=b)
            for a, b in zip(left, raw_right, strict=True)
        ]
        if not adaptive:
            accept(right)
            return [match.sample for match in right]
        start, end = left[0].ratio, right[0].sample.ratio
        midpoint = (start + end) / 2
        if evaluated >= probe_limit or midpoint in (start, end):
            unresolved.append([float(start), float(end)])
            accept(right)
            return [match.sample for match in right]

        endpoint_guesses = (
            numpy.asarray(guesses(samples=left))
            + guesses(samples=[match.sample for match in right])
        ) / 2
        raw_middle = probe(ratio=midpoint, index_guesses=endpoint_guesses)
        middle = [
            _match(previous=a, candidates=b)
            for a, b in zip(left, raw_middle, strict=True)
        ]
        via_middle = [
            _match(previous=a.sample, candidates=b)
            for a, b in zip(middle, raw_right, strict=True)
        ]
        if any(
            _needs_refinement(
                left=a,
                middle=b,
                right=c,
                direct=d,
                beta_tolerance=beta_tolerance,
                min_overlap=min_overlap,
            )
            for a, b, c, d in zip(left, middle, via_middle, right, strict=True)
        ):
            if depth < max_depth and evaluated < probe_limit:
                new_left = refine(
                    left=left,
                    raw_right=raw_middle,
                    probe_limit=probe_limit,
                    depth=depth + 1,
                )
                return refine(
                    left=new_left,
                    raw_right=raw_right,
                    probe_limit=probe_limit,
                    depth=depth + 1,
                )
            unresolved.append([float(start), float(end)])
            accept(middle)
            right = via_middle

        accept(right)
        return [match.sample for match in right]

    previous = first
    for index, ratio in enumerate(seed_grid[1:], start=1):
        raw = probe(ratio=ratio, index_guesses=guesses(samples=previous))
        # Reserve the remaining seed coordinates and, where possible, their midpoints.
        remaining = len(seed_grid) - index - 1
        probe_limit = min(
            max_slices - remaining, max(evaluated + 1, max_slices - 2 * remaining)
        )
        previous = refine(left=previous, raw_right=raw, probe_limit=probe_limit)

    grid = numpy.array([matches[0].sample.ratio for matches in accepted])
    parameters = solvers[0].model_parameters
    parameters.initialize_grid(wavelength=wavelength, itr=grid)
    mode_set = ModeSet(model_parameters=parameters)
    for sector, native in enumerate(solvers):
        tracked = [matches[sector] for matches in accepted]
        fields = store if store is not None else [
            numpy.column_stack([match.sample.fields[:, mode] for match in tracked])
            for mode in range(n_modes)
        ]
        values = numpy.column_stack([match.sample.eigenvalues for match in tracked])
        overlaps = numpy.column_stack([match.overlaps for match in tracked])
        native.mode_number = len(mode_set)
        native.solver_number = sector
        native._finish_adaptive(parameters, fields, values, overlaps, auto_label)
        native.collect_modes(mode_set=mode_set, n_modes=n_modes)
    mode_set.solve_settings.update(
        eigensolver_calls=evaluated * len(solvers),
        adaptive_unresolved_intervals=unresolved,
    )
    if unresolved:
        logging.getLogger(__name__).warning(
            "Adaptive slice refinement left %d intervals unchecked or above tolerance after %d probes per boundary.",
            len(unresolved),
            evaluated,
        )
    return mode_set
