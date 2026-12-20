# Scalar two-core taper benchmark

Run `development/benchmark_fem.py` from the SuPyMode checkout with the
`fem` extra installed. Set OMP_NUM_THREADS, OPENBLAS_NUM_THREADS,
MKL_NUM_THREADS and VECLIB_MAXIMUM_THREADS to 1 before launching Python.

The comparison uses two 4.5 µm radius cores at x = ±7 µm, n = 1.453
in a 1.444 background, a 64 µm square domain and a 1550 nm vacuum wavelength.
Each solve retains two of six candidates at 32 uniform inverse taper ratios
from 1 to 0.55. The script rejects weak assignments. A preliminary nine-slice
sweep lost the target modes with finite differences and was excluded.

Timing covers ModeSolver.solve(), including geometry, operator assembly,
eigensolves, tracking and ModeSet construction. It excludes imports,
propagation and plotting. Each case had one warm-up and five measurements
with alternating execution order. These local measurements used macOS
27.2.1 arm64, Python 3.13.7, NumPy 2.2.6, SciPy 1.16.2 and OptiFEM 0.12.0.

| Grid | Backend | Median seconds (min–max) | Max index difference | Max splitting difference |
|---|---|---:|---:|---:|
| 41² | FD | 0.240 (0.239–0.247) | 2.71e-4 | 4.91e-5 |
| 41² | Linear FEM | 0.339 (0.337–0.555) | 3.62e-4 | 3.82e-5 |
| 41² | Quadratic FEM | 0.434 (0.431–0.473) | 4.42e-4 | 5.78e-5 |
| 81² | FD | 1.223 (1.203–1.262) | 7.91e-5 | 2.63e-5 |
| 81² | Linear FEM | 1.391 (1.379–1.781) | 9.98e-5 | 5.42e-6 |
| 81² | Quadratic FEM | 2.033 (1.995–2.080) | 1.46e-4 | 3.21e-6 |
| 121² | FD | 3.306 (3.290–3.542) | 2.36e-5 | 2.09e-6 |
| 121² | Linear FEM | 3.528 (3.500–3.814) | 5.46e-5 | 1.07e-5 |
| 121² | Quadratic FEM | 5.325 (5.302–5.474) | 6.13e-5 | 4.73e-6 |

Differences are absolute maxima over all slices against a 201² FD solve.
Splitting is the absolute effective-index difference of the two modes.
This comparison favors the FD discretization as the reference and cannot
establish absolute accuracy. The sampled interfaces change under refinement,
so splitting differences can be nonmonotonic. FD was fastest at every grid
size tested. This compares the current native FD and OptiFEM/SciPy workflows
at equal output grid sizes. It does not isolate element cost or establish
speed at equal physical accuracy.

## Local refinement

Run `development/benchmark_refinement.py` with the same thread settings
and two-core geometry. The reference here is uniform quadratic FEM at
161 × 161, with 12,800 triangles. All cases use quadratic elements.
Each timed case includes meshing, solving, tracking, and field export for
32 slices. The table gives five warmed runs in alternating order and the
largest relative difference in effective-index splitting across all slices.

| Index grid | Refinement levels | Triangles | Interior nodes | Seconds median (min–max) | Max relative difference |
|---|---:|---:|---:|---:|---:|
| 41² | 0 | 800 | 1,521 | 0.438 (0.432–0.497) | 25.43% |
| 81² | 0 | 3,200 | 6,241 | 2.034 (1.999–2.090) | 7.80% |
| 81² | 2 | 728 | 1,417 | 0.459 (0.454–0.590) | 9.70% |
| 161² | 2 | 1,936 | 3,793 | 1.266 (1.263–1.289) | 0.104% |

At 81² the smaller mesh reduced solve time at the cost of a larger
splitting difference. At 161² local refinement retained finer sampling
around the cores while reducing the number of unknowns below uniform 81².
The 161² comparison shares the same sampled interfaces as the reference.
It measures sensitivity to mesh coarsening and cannot establish the
accuracy of the physical interface or coupling coefficients.

## Field-driven refinement

Repeat the two-level runs with two field passes, a marking fraction of 0.5
and zero stopping tolerance. Timing includes six pilot solves for the field
cases, plus the 32 production slices for every case. The reference remains
the uniform 161 × 161 quadratic FEM calculation. The table gives five warmed
runs on the same machine and the maximum relative splitting difference.

| Index grid | Field passes | Triangles | Seconds median (min–max) | Max relative difference |
|---|---:|---:|---:|---:|
| 81² | 0 | 728 | 0.454 (0.453–0.459) | 9.70% |
| 81² | 2 | 1,016 | 0.717 (0.708–0.748) | 2.37% |
| 161² | 0 | 1,936 | 1.267 (1.252–1.284) | 0.104% |
| 161² | 2 | 2,608 | 2.091 (2.084–2.218) | 2.53% |

The extra passes improved agreement on the smaller grid. The 161² case
without field passes already had very similar interface spacing to the
reference. Further bisection changes the material averages near interfaces
and can move the result away from that reference. A decreasing gradient
jump alone cannot establish convergence of the modal splitting.
