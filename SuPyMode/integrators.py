"""Exponential integration of a linear modal system in SI coordinates."""

from types import SimpleNamespace
import numpy as np


def exponential_solve(*, generator, initial, knots, method, max_step, rtol, atol, t_eval=None):
    """Advance a modal vector or matrix between axial knots in metres.

    Fixed methods use max_step. Adaptive Magnus uses local step doubling.
    Only requested positions are stored when t_eval is supplied.
    """
    targets = np.asarray(knots if t_eval is None else t_eval, dtype=float)
    if (
        targets.ndim != 1
        or not targets.size
        or not np.isfinite(targets).all()
        or np.any(np.diff(targets) <= 0)
        or targets[0] < knots[0]
        or targets[-1] > knots[-1]
    ):
        raise ValueError("t_eval must increase within the taper.")
    if not (np.isfinite([atol, rtol]).all() and atol > 0 and rtol > 0):
        raise ValueError("Use finite positive integration tolerances.")

    def advance(position, step, state):
        midpoint = position + step / 2
        if method == "midpoint":
            return expm(step * generator(midpoint)) @ state
        offset = step * np.sqrt(3) / 6
        left, right = generator(midpoint - offset), generator(midpoint + offset)
        omega = step / 2 * (left + right) + step**2 * np.sqrt(3) / 12 * (right @ left - left @ right)
        return expm(omega) @ state

    position = knots[0]
    state = initial
    proposed = max_step
    samples = []
    for stop in np.union1d(knots, targets):
        if stop > targets[-1]:
            break
        while position < stop:
            step = min(stop - position, proposed)
            if position + step <= position:
                raise RuntimeError("Integration step underflow.")
            trial = advance(position, step, state)
            if method == "adaptive_magnus":
                half = advance(position, step / 2, state)
                refined = advance(position + step / 2, step / 2, half)
                error = np.max(np.abs(trial - refined) / (15 * (atol + rtol * np.abs(refined))))
                if not np.isfinite(error):
                    raise RuntimeError("Nonfinite Magnus error.")
                proposed = min(max_step, step * np.clip(0.9 * max(error, 1e-12) ** (-0.2), 0.2, 4))
                if error > 1:
                    continue
                trial = refined
            state = trial
            position = stop if step == stop - position else position + step
        if stop == targets[len(samples)]:
            samples.append(state.reshape(-1))
    return SimpleNamespace(success=True, t=targets, y=np.stack(samples, axis=1))


def expm(generator):
    """Exponentiate a skew-Hermitian generator by unitary diagonalization."""
    if not np.allclose(generator, -generator.conj().T, atol=1e-12):
        raise ValueError("Exponential propagation requires a lossless Hermitian operator.")
    values, basis = np.linalg.eigh(-1j * generator)
    return (basis * np.exp(1j * values)) @ basis.conj().T


def solve_ivp(*, fun, y0, t_span, method, max_step, vectorized, rtol, atol, knots, t_eval=None, first_step=None):
    """Integrate a complex vector using the Dormand–Prince 5(4) pair.

    Distances are in metres. End steps land exactly on requested samples.
    """
    if method != "RK45":
        raise ValueError("Use RK45, midpoint, magnus4 or adaptive_magnus.")
    start, end = t_span
    if not np.isfinite([atol, rtol]).all() or min(atol, rtol) <= 0:
        raise ValueError("Use positive finite tolerances.")
    targets = np.asarray([end] if t_eval is None else t_eval)
    if (
        targets.ndim != 1
        or not targets.size
        or np.any(np.diff(targets) <= 0)
        or not np.isfinite(targets).all()
        or targets[0] < start
        or targets[-1] > end
    ):
        raise ValueError("t_eval must increase within the taper.")
    times, states = ([], []) if t_eval is not None else ([start], [y0])
    step = min(max_step, first_step or (end - start) / 10)
    position, state = start, y0
    k1 = fun(position, state)
    for stop in np.union1d(targets, knots):
        if stop > targets[-1]:
            break
        if position != start:
            k1 = fun(position, state)
        while position < stop:
            h = min(step, stop - position)
            if position + h <= position:
                raise RuntimeError("Integration step underflow.")
            finish = stop if h == stop - position else position + h
            k2 = fun(position + h / 5, state + h * k1 / 5)
            k3 = fun(position + 3 * h / 10, state + h * (3 * k1 + 9 * k2) / 40)
            k4 = fun(position + 4 * h / 5, state + h * (44 * k1 / 45 - 56 * k2 / 15 + 32 * k3 / 9))
            k5 = fun(
                position + 8 * h / 9,
                state + h * (19372 * k1 / 6561 - 25360 * k2 / 2187 + 64448 * k3 / 6561 - 212 * k4 / 729),
            )
            endpoint = np.nextafter(finish, position) if finish == stop else finish
            k6 = fun(
                endpoint,
                state
                + h * (9017 * k1 / 3168 - 355 * k2 / 33 + 46732 * k3 / 5247 + 49 * k4 / 176 - 5103 * k5 / 18656),
            )
            trial = state + h * (
                35 * k1 / 384 + 500 * k3 / 1113 + 125 * k4 / 192 - 2187 * k5 / 6784 + 11 * k6 / 84
            )
            k7 = fun(endpoint, trial)
            defect = h * (
                71 * k1 / 57600 - 71 * k3 / 16695 + 71 * k4 / 1920 - 17253 * k5 / 339200 + 22 * k6 / 525 - k7 / 40
            )
            error = np.max(np.abs(defect) / (atol + rtol * np.maximum(np.abs(state), np.abs(trial))))
            if not np.isfinite(error):
                raise RuntimeError("Nonfinite RK45 error.")
            step = min(max_step, h * np.clip(0.9 * max(error, 1e-12) ** (-0.2), 0.2, 5))
            if error <= 1:
                position, state, k1 = finish, trial, k7
                if t_eval is None:
                    times.append(position)
                    states.append(state)
        if t_eval is not None and stop == targets[len(times)]:
            times.append(stop)
            states.append(state)
    return SimpleNamespace(success=True, t=np.asarray(times), y=np.stack(states, axis=1))
