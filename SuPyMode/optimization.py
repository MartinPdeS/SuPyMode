"""Deterministic design of uniformly scaled, monotone scalar tapers."""

from dataclasses import dataclass
import numpy as np
from SuPyMode._longitudinal import BundleProfile
from SuPyMode._numerics import interp1d
from SuPyMode.ports import Port, _length


class LinearProfile(BundleProfile):
    """Piecewise linear ratio with axial breakpoints in metres."""

    def __init__(self, *, lengths, ratios):
        self.distance = np.r_[0.0, np.cumsum(lengths)]
        self.itr_list = np.asarray(ratios)
        self.slopes = np.diff(ratios) / lengths

    def ratio(self, distance):
        """Return the radius scale at axial positions in metres."""
        return np.interp(distance, self.distance, self.itr_list)

    def gradient(self, distance):
        """Return the piecewise slope in inverse metres."""
        return self.slopes[np.searchsorted(self.distance[1:-1], distance, side="right")]


@dataclass(frozen=True, kw_only=True)
class TaperDesign:
    """Optimized profile, accepted loss history and independent propagation check."""

    taper: LinearProfile
    history: np.ndarray
    status: str
    power: np.ndarray
    propagation: object

    def plot_profile(self):
        """Plot the inverse taper ratio against axial distance in metres."""
        import matplotlib.pyplot as plt

        _, ax = plt.subplots()
        ax.plot(self.taper.distance, self.taper.itr_list)
        ax.set(xlabel="Distance (m)", ylabel="Radius ratio")
        return ax

    def plot_power(self):
        """Plot the validated modal power along the taper."""
        return self.propagation.plot_power()

    def plot_convergence(self):
        """Plot the sampled design objective after accepted steps."""
        import matplotlib.pyplot as plt

        _, ax = plt.subplots()
        ax.plot(self.history)
        ax.set(xlabel="Iteration", ylabel="Objective")
        return ax


class TaperOptimizer:
    """Fit segment lengths with OptiFEM projected L-BFGS and a discrete adjoint.

    Parameters
    ----------
    modes : ModeSet
        Fixed solved basis, ordered from large to small radius.
    input_port : Port or int
        Physical launch or zero-based modal channel.
    target_power : array_like
        Desired power fractions in modal order or specified output ports.
    maximum_length : Quantity
        Total length budget shared between positive segments.
    output_ports : sequence of Port, optional
        Coherent spatial projections evaluated independently at the waist.
    minimum_radius, initial_radius : Quantity, optional
        Supply both to set the final physical radius within the solved range.
    segments, subdivisions : int
        Independent lengths and exponential midpoint samples per segment.
    length_penalty : float
        Weight on the fraction of total length used.
    """

    def __init__(
        self,
        *,
        modes,
        input_port,
        target_power,
        maximum_length,
        output_ports=None,
        minimum_radius=None,
        initial_radius=None,
        segments=4,
        subdivisions=8,
        length_penalty=0.0,
    ):
        if any(type(n) is not int or n < 1 for n in (segments, subdivisions)):
            raise ValueError("Positive segment counts required.")
        if not np.isfinite(length_penalty) or length_penalty < 0:
            raise ValueError("Expected a nonnegative length penalty.")
        self.modes = modes
        self.maximum = _length(maximum_length)
        self.penalty = length_penalty
        self.steps = subdivisions
        grid = modes.model_parameters.itr_list
        if (minimum_radius is None) != (initial_radius is None):
            raise ValueError("Supply both initial_radius and minimum_radius.")
        end = grid[-1] if minimum_radius is None else grid[0] * _length(minimum_radius) / _length(initial_radius)
        if not grid[-1] <= end < grid[0]:
            raise ValueError("Use a contracting taper inside the solved range.")
        self.ratios = np.linspace(grid[0], end, segments + 1)
        if isinstance(input_port, Port):
            self.launch = input_port.project(modes=modes, ratio=grid[0])
        else:
            if type(input_port) is not int or not 0 <= input_port < len(modes):
                raise ValueError("Select an input port or retained modal index.")
            self.launch = np.eye(len(modes), dtype=complex)[input_port]
        self.collect = (
            np.eye(len(modes))
            if output_ports is None
            else np.stack([port.project(modes=modes, ratio=end).conj() for port in output_ports])
        )
        self.target = np.asarray(target_power, float)
        if self.target.shape != (len(self.collect),) or not np.all((self.target >= 0) & (self.target <= 1)):
            raise ValueError("Provide one target power fraction per output.")
        samples = np.linspace(grid[0], end, segments * subdivisions + 1)
        centers = (samples[:-1] + samples[1:]) / 2
        diagonal = modes.transmission_matrix
        coupling = modes.add_coupling_to_t_matrix(t_matrix=np.zeros_like(diagonal), adiabatic_factor=1.0)
        self.beta = np.moveaxis(interp1d(grid, diagonal)(centers), -1, 0) / subdivisions
        self.beta -= np.trace(self.beta, axis1=1, axis2=2)[:, None, None] * np.eye(len(modes)) / len(modes)
        self.rotation = np.moveaxis(interp1d(grid, coupling)(centers) * (-np.diff(samples) / centers), -1, 0)

    def _lengths(self, parameters):
        # A softmax slack variable reserves unused length.
        weights = np.exp(parameters)
        return self.maximum * weights / (1 + weights.sum())

    def _evaluate(self, parameters):
        """Differentiate the ordered product using a reverse pass through unitary steps."""
        lengths = self._lengths(parameters)
        state = self.launch
        tape = []
        for beta, rotation, length in zip(self.beta, self.rotation, np.repeat(lengths, self.steps), strict=True):
            values, basis = np.linalg.eigh(beta * length + rotation)
            step = (basis * np.exp(1j * values)) @ basis.conj().T
            # Divided difference of exp(i*x), continuous at repeated eigenvalues.
            gap = values[:, None] - values
            divided = 1j * np.exp(0.5j * (values[:, None] + values)) * np.sinc(gap / (2 * np.pi))
            derivative = basis @ ((basis.conj().T @ beta @ basis) * divided) @ (basis.conj().T @ state)
            tape.append((step, derivative))
            state = step @ state
        output = self.collect @ state
        error = abs(output) ** 2 - self.target
        adjoint = self.collect.conj().T @ (4 * error * output)
        gradients = []
        for step, derivative in reversed(tape):
            gradients.append(np.vdot(adjoint, derivative).real)
            adjoint = step.conj().T @ adjoint
        gradient = (
            np.array(gradients[::-1]).reshape(len(lengths), self.steps).sum(axis=1) + self.penalty / self.maximum
        )
        return error @ error + self.penalty * lengths.sum() / self.maximum, lengths * (
            gradient - lengths @ gradient / self.maximum
        )

    def optimize(self, *, iterations=30, tolerance=1e-7):
        """Fit the profile and independently propagate it with adaptive Magnus."""
        return self._fit(designs=[self], iterations=iterations, tolerance=tolerance)

    def _fit(self, *, designs, iterations, tolerance):
        """Average the discrete adjoints for one shared physical profile."""
        from OptiFEM import optimize_design

        def evaluate(parameters):
            values, gradients = zip(*(design._evaluate(parameters) for design in designs))
            return float(np.mean(values)), np.mean(gradients, axis=0)

        count = len(self.ratios) - 1
        result = optimize_design(
            evaluate=evaluate,
            initial=np.zeros(count),
            bounds=[(-4.0, 4.0)] * count,
            iterations=iterations,
            tolerance=tolerance,
        )
        taper = LinearProfile(lengths=self._lengths(result.parameters), ratios=self.ratios)
        powers = []
        for design in designs:
            result_at_wave = design.modes.propagate(
                taper=taper, initial_amplitude=design.launch, method="adaptive_magnus"
            )
            powers.append(abs(design.collect @ result_at_wave.amplitudes[:, -1]) ** 2)
            if design is self:
                propagation = result_at_wave
        return TaperDesign(
            taper=taper,
            history=result.objectives,
            status=result.status,
            propagation=propagation,
            power=powers[0] if len(powers) == 1 else np.stack(powers),
        )
