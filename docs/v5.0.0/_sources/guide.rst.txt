Choose a workflow
=================

Start with a fiber workflow, then inspect fields and effective indices before
computing coupling or propagation. The inverse taper ratio describes transverse
scaling; it is not a longitudinal distance. Define a taper profile when relating
modal results to a physical propagation length.

.. grid:: 1 2 2 2
   :gutter: 3

   .. grid-item-card:: Geometry and grids
      :link: /gallery/workflow/index
      :link-type: doc

      Inspect a rasterized cross-section and solve its supermodes.

   .. grid-item-card:: Taper profiles
      :link: /gallery/alpha_profile/index
      :link-type: doc

      Define the taper used for propagation analysis.

   .. grid-item-card:: Numerical validation
      :link: /gallery/validation/index
      :link-type: doc

      Check boundaries, mode order and convergence.

   .. grid-item-card:: Power and propagation
      :link: /gallery/propagation/index
      :link-type: doc

      Launch a superposition and animate the intensity.

   .. grid-item-card:: Convergence
      :link: /gallery/numerics/index
      :link-type: doc

      Check mode splitting and reduced solutions.

   .. grid-item-card:: Understand the equations
      :link: theory
      :link-type: doc

      Read the model and its assumptions.

See :doc:`examples` for single fibers and fused couplers.

Choose a transverse grid
------------------------

.. list-table::
   :header-rows: 1
   :widths: 32 34 34

   * - Input and grid
     - Material representation
     - What to check
   * - ``FiberBundle`` with ``FiniteDifference``
     - Conservative cell averages of relative permittivity, including diffused profiles.
     - Samples across each core and gap, then padding around the bundle.
   * - ``FiberBundle`` with ``FiniteElement``
     - Triangles fitted to the ordered material boundaries. Each triangle has one index.
     - Boundary fit, field refinement and zero-field outer boundaries.
   * - ``CrossSection`` with ``FiniteElement``
     - Triangle coefficients interpolated from a sampled index map.
     - Resolve all layers on the input map before refining the triangles.

.. figure:: ../images/bundle-grids.png
   :alt: The fitted triangular edges trace the circular core while Cartesian samples average over it.

   Left core of a scaled two-fiber SMF28 bundle at 1550 nm. The dashed
   circle shows the physical boundary. Both grids have 81 output samples
   per axis. The lines show the actual grid edges on the geometry.

Compare the complete grids and inspect the field-refined mesh in
:doc:`/gallery/workflow/plot_bundle_grids`.

Solve a FiberFusing bundle
--------------------------

Pass a FiberFusing bundle directly to ``ModeSolver``. The solver uses its
vacuum wavelength for the material indices. Preview the sampled index map
before computing two modes at three taper ratios. The example
starts with cladding, pitch and cores reduced to 15% of their original
dimensions. The taper ratios below are relative to that input section.

.. code-block:: python

    from FiberFusing import Fiber, FiberBundle
    from SuPyMode import Boundaries, ModeSolver, ureg
    from SuPyMode.grid import FiniteDifference

    fiber = Fiber.from_catalog(name="SMF28")
    bundle = FiberBundle.linear(fiber=fiber, count=2, fusion_degree=0.4, scale=0.15, pitch_scale=0.15, core_scale=0.15)
    solver = ModeSolver(
        cross_section=bundle,
        wavelength=1550 * ureg.nanometer,
        grid=FiniteDifference(resolution=41),
        boundaries=[Boundaries()],
        n_modes=2,
        n_slices=3,
        slice_algorithm="linear",
        inverse_taper_ratio_end=0.97,
        auto_label=False,
    )
    initial = solver.build_grid()
    print(initial.n_nodes, initial.n_elements)
    initial.plot()
    modes = solver.solve()
    print(modes[0].beta.data)  # Propagation constants in rad/m

This small grid illustrates the workflow. Check convergence with finer grids
and a larger surrounding domain before using the results quantitatively.
Finite differences use conservative sampling. Both grid types accept
``padding=10 * ureg.micrometer`` to add a margin on each side of a bundle.
The default margin is zero. Changing the solver wavelength reevaluates
the material indices.

Compare scalar finite elements
------------------------------

OptiFEM is installed by default on Python 3.12 and later. Check that the active FiberFusing package exposes
``FiberBundle.material_regions``. When working with sibling checkouts,
you can run the gallery example directly from the SuPyMode repository::

    PYTHONPATH=../FiberFusing python docs/examples/workflow/plot_bundle_grids.py

Reuse the full-domain solver above to compare effective
indices at the same taper ratios::

    from dataclasses import replace
    import numpy

    from SuPyMode.grid import FiniteElement

    grid = FiniteElement(resolution=41, element_order=2)
    fem_solver = replace(solver, grid=grid)
    fem_modes = fem_solver.solve()
    print(fem_modes.solve_settings["interior_nodes"])
    print(numpy.max(abs(fem_modes[0].index.data - modes[0].index.data)))

Inspect the rectangular finite-difference grid or triangular finite-element
mesh on the refractive-index map. The mode plots stay clear::

    modes.grid.plot()
    fem_modes.plot_geometry(show_grid=True, slice_number=-1)
    fem_modes.plot_field(slice_list=[0, -1])

Without a slice number the geometry uses the original dimensions.
The overlay covers the solved domain. Finite-difference lines pass through
the sample coordinates. FEM lines trace the actual triangle edges. Quadratic edge midpoints stay on the same edges.
Use ``fem_modes.grid.segments(scale=fem_modes.model_parameters.itr_list[-1])``
to retrieve line endpoints in metres at the final taper slice.

The grid configuration on ``solver.grid`` is immutable. Use
``replace(solver.grid, resolution=81)`` to change only the resolution.
``solver.build_grid()`` samples the geometry and applies interface refinement
without an eigensolve. Each solve samples the geometry afresh, so previews
can differ when random perturbations are enabled. Inspect ``modes.grid``
for the actual final mesh. Node counts include the boundary. Element counts
refer to rectangular cells for finite differences and triangles for FEM.

``FiniteDifference`` uses a NumPy Cartesian stencil. Omitting ``grid`` selects
``FiniteElement(resolution=81)`` on Python 3.12 and later and
``FiniteDifference(resolution=81)`` on Python 3.11. Supply the grid explicitly
to reproduce results across environments.

OptiFEM solves the scalar eigenproblem on the reference triangles at the
vacuum wavelength divided by the taper ratio. Material indices are evaluated
at the original physical wavelength. Use zero exterior traces for fitted
bundles. A reduced ``CrossSection`` can put a mirror on x or y equal to zero.
For example, use ``x_bounds=DomainAlignment.LEFT`` with
``Boundaries(right=BoundaryValue.SYMMETRIC)`` for the even sector. An even
mirror leaves the trace unconstrained (zero normal derivative). An odd
mirror sets the trace to zero. The mixed problem uses OptiFEM sparse
factorization and block shift-invert iteration. Compare each sector against
a full-domain reference before using the reduction on a new geometry.

Tracking uses mass-weighted overlaps. Choose
``element_order=1`` for linear triangles or ``2`` for quadratic triangles.
For bundles, FiberFusing 3 exposes the material boundaries through ``material_regions``.
The fitted mesh follows polygonal approximations of the cladding, holes,
layers and inserts. Each triangle has one refractive index, stored in
``modes.grid.element_index``. Geometry plots color the triangles directly.
Diffused bundles require finite differences.

By default, resolution controls the output axes and target interface spacing.
The solver can resolve a core between output samples. Check convergence
of the interface approximation and field separately. For sampled
``CrossSection`` inputs, triangles use cell averages of interpolated
squared index and can only resolve features in the input map.
FEM modes retain nodal values in ``mode.fields`` with shape (nodes, slices).
Normalization and overlaps use the physical mass matrix. Coupling integrates
the jump in squared index across shared triangle edges. The outer boundary
has zero field. Individual couplings inside an exactly degenerate group
are undefined. Accessing ``mode.field.data`` samples the field on the output
axes. The scalar model omits polarization and radiation loss.

Choose mesh sizes and monitor accuracy
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

For a fitted bundle, set lengths on the untapered geometry. The minimum
is a target along interfaces. Curvature, small gaps and field refinement
can require shorter edges. The maximum bounds triangle edges. Boundary
tolerance limits simplification of the supplied polygons and cannot restore
detail lost in the source geometry. With either element size specified,
``resolution`` sets only the output sampling.

.. code-block:: python

    from dataclasses import replace
    from SuPyMode import Convergence, ReducedBasis
    from SuPyMode.grid import FiniteElement

    grid = FiniteElement(
        resolution=81,
        minimum_element_size=1 * ureg.micrometer,
        maximum_element_size=4 * ureg.micrometer,
        boundary_tolerance=10 * ureg.nanometer,
    )
    targets = Convergence(effective_index=1e-5, mode_splitting=1e-6, max_refinements=2)
    modes = replace(solver, grid=grid, auto_convergence=targets, reduction=ReducedBasis()).solve()
    print(modes.solve_settings["converged"], modes.solve_settings["convergence_history"])
    modes.grid.plot_interactive()
    modes.plot_field_interactive(mode=0)
    modes.plot_tracking_interactive()

Both grids support automatic transverse convergence. Each pass halves
physical targets or doubles the number of grid intervals. Compare absolute
changes in effective index, pairwise index splitting and optionally
``normalized_coupling`` magnitude on the union of taper samples using linear
interpolation. The default requires two consecutive passes. A weak assignment
or unresolved adaptive interval prevents acceptance. At the limit the solver
warns and returns the finest result with ``converged=False``. Check mode
ordering across meshes, especially near crossings. Test padding, taper
sampling and propagation separately. Refinement can multiply memory use.

Full-domain FEM uses two assembly workers by default.
Use ``accelerated=False`` for one worker. Optional ``ReducedBasis()`` projects
onto previous full solutions. Each candidate must pass a full residual check.
Rejected steps and periodic refreshes use the full solver. A small residual
cannot establish that every branch was found. Compare against a full sweep
near crossings. The tracking plot compares individual overlaps with the
least aligned direction of the retained subspace. The solver aligns rotations
only for numerically indistinguishable FEM eigenvalues.

Run ``python development/benchmark_native.py`` for five timed sweeps per
configuration after warm-up, including mesh construction. The script compares
effective indices and their splitting on the same mesh.

Run ``python development/benchmark_fem.py`` to compare complete solves of
a 32-slice two-core taper. Set ``OMP_NUM_THREADS``, ``OPENBLAS_NUM_THREADS``,
``MKL_NUM_THREADS`` and ``VECLIB_MAXIMUM_THREADS`` to 1 before launching Python
for a single-thread comparison. The script reports five timed runs per case
after warm-up and differences from a finer finite-difference calculation.
See ``development/benchmark_fem.md`` for measurements and limitations.

Refine the mesh near index changes
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

To resolve core boundaries and narrow gaps, choose the index sampling
resolution first. Then allow larger triangles in uniform material::

    grid = FiniteElement(resolution=161, element_order=2, refinement_levels=2)
    refined = replace(solver, grid=grid).solve()
    refined.plot_geometry(show_grid=True)
    print(refined.solve_settings["triangle_count"], refined.solve_settings["interior_nodes"])

Each level doubles the target background spacing. For bundles the solver
keeps the interface points and adds points in and around small cores.
For sampled cross sections the solver detects changes in the sampled
index map, starts from a coarser rectangle mesh and bisects nearby triangles
twice per level. A buffer around each interface shrinks with each level.
OptiFEM also splits neighboring triangles to keep shared edges aligned.
The solver adds quadratic nodes after refinement and reuses the mesh at
every taper ratio. Archives include node coordinates in metres and triangle connectivity.

Refining a sampled cross section cannot recover an interface absent
from the sampled map or detect field variation in homogeneous material.
A constant index keeps the uniform mesh. A graded profile can trigger
refinement throughout the domain. Compare splitting and coupling with
``refinement_levels=0`` and increase ``resolution`` to check convergence.
Longitudinal sampling remains controlled by ``slice_algorithm``.

Run ``python development/benchmark_refinement.py`` to compare uniform and
locally refined meshes against a uniform 161 × 161 quadratic FEM solve.

Refine from computed fields
~~~~~~~~~~~~~~~~~~~~~~~~~~~

Use field refinement when the optical mode extends through material with
little index variation. Start with one or two passes and check the quantity
of interest against a finer calculation. For example, reuse the full-domain
solver above::

    grid = FiniteElement(
        resolution=81,
        element_order=2,
        refinement_levels=2,
        field_refinement_steps=2,
        field_refinement_fraction=0.5,
    )
    adaptive = replace(solver, grid=grid).solve()
    print(adaptive.solve_settings["field_refinement_history"])
    adaptive.grid.plot()

The two controls for mesh density act in sequence. ``refinement_levels``
sets the initial spacing away from interfaces. ``field_refinement_steps``
limits additional passes and defaults to zero. Set the first to zero to
start from a uniform mesh. Each field pass solves at the start, midpoint
and end of the inverse taper ratio interval. It uses the leading
``n_modes`` at each position. These pilot modes are selected independently
and can miss a branch near a crossing. The final sweep tracks modes on
one fixed mesh, including when using adaptive longitudinal sampling.

For each pilot field the solver integrates the squared jump in its normal
derivative across each interior edge, multiplies by edge length and shares
the contribution equally between the two triangles. It divides by the
integrated squared transverse gradient of that field and averages across
modes and positions. The square root of the total is ``relative_jump``.
If it is at most ``field_refinement_tolerance`` (default zero), refinement
stops before splitting. Otherwise the highest scoring triangles accounting
for ``field_refinement_fraction`` of the total are bisected, including ties.
Neighbors may also split to keep the mesh conforming.

Each history entry reports the pre-split triangle count, relative jump and
number marked. A zero marked count means the threshold was met. Exhausting
the pass budget gives no final indicator check. ``field_refinement_calls``
counts pilot solves and is included in ``eigensolver_calls``. The jump
indicator does not bound the error in splitting or coupling. Refinement
can change the cell averages of the interpolated squared index, but cannot
add material detail beyond the original sampling resolution.

Use the FiberFusing longitudinal profile
----------------------------------------

Continue with the same bundle and solved modes. FiberFusing sets the shape
along the device. SuPyMode uses the local radius ratio and its logarithmic
derivative to propagate the modal amplitudes.

.. code-block:: python

    taper = bundle.taper(
        length=50 * ureg.micrometer,
        waist_ratio=0.97,
        profile="exponential",
    )
    taper.plot_longitudinal(show=False).show()
    result = modes.propagate(taper=taper, launch=modes[0])
    print(result.modal_power[:, -1])  # Output power per mode for unit input

With the new FiberFusing profile API, SuPyMode reads the analytical
radius ratio and its derivative at each integration position. The physical radius ratio must stay
inside the solved range throughout the device.

A symmetric pull with a constant heated length gives two shoulders
and a straight waist. The following example contracts to about 0.9802
and returns to one. The solved interval above extends down to 0.97.

.. code-block:: python

    device = bundle.pull(heating_length=1 * ureg.millimeter, stretching_length=40 * ureg.micrometer)
    result = modes.propagate(taper=device, launch=modes[0])
    print(device.breaks * 1e3)   # Axial segment boundaries in mm
    print(result.total_power[-1])

For a custom assembly of built-in profiles, create
``FiberFusing.Taper(bundle=bundle)`` and append transitions before solving.
The same assembly can be used in ``modes.transfer_matrix`` and
``solver.convergence``. Multiple positions can share one radius ratio.
At the waist the coupling slope vanishes. On the return its sign reverses.

The modal basis assumes uniform transverse scaling. Twist, changing fusion,
independent pitch or core scaling and dopant diffusion require a different
basis. Use ``SuPyMode.Taper`` for heating and stretching schedules.

Sampling the taper
------------------

``ModeSolver`` defaults to ``slice_algorithm="adaptive"``. It starts with nine
uniform inverse taper ratio (ITR) slices, then solves at interval midpoints.
It retains more slices where the propagation constants or their gaps within
a boundary solve depart from linear interpolation, or where the fields are
hard to track. Nearly degenerate modes can be tracked as a subspace. All
boundary conditions share the same final grid.

Set ``n_slices`` to change the initial grid density. Set
``adaptive_beta_tolerance`` as an inverse-length quantity (the default is
``50 / ureg.meter``) and ``adaptive_min_overlap`` as a fraction (the default
is ``0.99``). Use ``adaptive_max_slices`` to bound the number of ITR coordinates
evaluated per boundary, including midpoint probes omitted from the final
grid. By default, the budget is at least 257 coordinates and allows a
midpoint probe for each initial interval.

Read the retained coordinates from ``modes.model_parameters.itr_list``.
``modes.solve_settings`` records ``retained_slices``, ``eigensolver_calls``
(across all boundaries), and ``adaptive_unresolved_intervals``, which lists
intervals that could not be checked or still exceeded a threshold when
refinement stopped. The midpoint tolerance controls sampling of the
eigenmode solution. Propagated power accuracy also depends on the taper
and the retained mode basis.

Use ``slice_algorithm="linear"`` for a uniform ITR grid with exactly
``n_slices`` samples. Linear sampling defaults to 500 slices.

Checking modal propagation
--------------------------

Propagation constants are in radians per meter. For an uncoupled mode the
returned complex amplitude accumulates phase as :math:`\exp(i\int \beta\,dz)`.
By default, propagation subtracts a constant common propagation constant during
integration and restores the optical phase at every output distance. Use
``rotating_frame=False`` to compare with direct laboratory-frame integration.
Use a length array for ``t_eval``, for example ``profile.distance * ureg.meter``,
to specify output distances when plotting the real part of an optical field. Adaptive envelope samples can undersample
the restored carrier.

For a lossless calculation, compare the sum of squared modal amplitudes at
each distance with the launch power. The returned distance spans the full
profile, including the expanding half of a symmetric taper. Integration
failure raises a runtime error.

To inspect two nearly degenerate modes from the same boundary solve::

    matched, subspace = modes.tracking_overlaps(modes=[modes[0], modes[1]])

Each column of ``matched`` compares fields at consecutive ITR slices.
A subspace overlap near one means the selected span persists, even when the
individual fields rotate. The first slice has no predecessor and reports NaN.

Inspect assignments below the solver's absolute overlap threshold of 0.5::

    for match in modes.weak_mode_matches:
        print(match.mode.label, match.slice_index, match.inverse_taper_ratio, match.overlap)

Each match identifies the returned mode and the later of the two slices. Compare
individual and subspace overlaps around that slice. If both are low, try
increasing ``n_slices`` to bring slices closer together, or ``n_extra_candidates`` to include
more candidate fields. If only the individual overlap is low, inspect the modes
together, especially when their propagation constants are nearly equal.


A propagation result stores distance as a length quantity. Access modal power as an
array of shape (number of modes, number of distances), or select the curve
for one of the modes used in the solve::

    input_mode = modes.by_label("LP01")
    result = modes.propagate(taper=taper, launch=input_mode)
    output_power = result.power_for(input_mode)[-1]
    total_power = result.total_power
    ax = result.plot_power()

Use ``auto_label=True`` in the workflow to assign physical labels such as
``LP01``. If a label occurs more than once, select the intended mode by index.
For a coherent superposition, pass ``initial_amplitude`` with a complex
amplitude for every mode in the current mode order. Power uses the launch
amplitude normalization, so a single launch amplitude of 2 gives an initial
total power of 4.


Animate the propagated intensity
--------------------------------

Use a uniform distance grid for steady playback. For a SuPyMode taper
initialized with ``taper.initialize()``, sample the complex amplitudes at
the actual frame positions. Here 120 frames at 24 frames per second give
five seconds of playback.

.. code-block:: python

    import numpy as np

    distance = np.linspace(0, taper.distance[-1], 120) * ureg.meter
    result = modes.propagate(taper=taper, launch=modes[0], t_eval=distance)
    figure = result.animate_3d(filename="propagation.html", frames=120, fps=24)

Open the standalone HTML and press Play. Drag the surface to rotate it.
Height and color give the squared magnitude of the coherent sum, divided
by its largest displayed value. The marker below tracks distance along the
taper. The vertical axis measures intensity. The two horizontal coordinates
span the solved domain in micrometres, including any symmetry restriction.
For a two-mode basis, replace the launch argument with
``initial_amplitude=np.array([1, 1]) / np.sqrt(2)`` to see interference.
Use enough samples to resolve the shortest beat length of interest.
A sparse set of distances can hide or alias power transfer.

For GIF and MP4 export, install ``SuPyMode[animation]`` and run
``python -m playwright install chromium``. MP4 also requires FFmpeg with
H.264 support on PATH. Run the export from a Python script.

.. code-block:: python

    result.animate_3d(filename="propagation.mp4", frames=120, fps=24)
    result.animate_3d(filename="propagation.gif", frames=60, fps=12)

Reuse or compare solved modes
-----------------------------

Save a mode set once, then load it to propagate a different taper or launch::

    from SuPyMode import ModeSet

    modes.save(filename="solved-modes.npz")
    restored = ModeSet.load(filename="solved-modes.npz")
    result = restored.propagate(taper=taper, launch=restored.by_label("LP01"))

Version 3 archives store the final mesh, labelled modal basis,
boundary conditions, units, solver settings, and tracking diagnostics. Loading
reconstructs the numerical model from arrays and JSON metadata. The archive
preserves the solved mesh for replay. FEM replay requires OptiFEM and uses the stored nodal fields and triangle permittivities. Earlier archive versions are unsupported.

For a fixed taper, compute the output for every unit launch in the retained basis::

    transfer = modes.transfer_matrix(taper=taper)
    print([channel.label for channel in transfer.output_modes])
    print([channel.label for channel in transfer.input_modes])
    print(transfer.power)

Rows represent output modes and columns represent input modes. Multiply
``transfer.amplitudes`` by a complex input vector in column order to obtain
the output amplitudes. The matrix describes coupling within the solved basis.
Radiation and modes outside that basis are outside this model.

Check changes in an output mode while refining one numerical setting at a time::

    report = solver.convergence(
        taper=taper,
        launch_label="LP01",
        output_label="LP01",
        resolutions=[60, 80],
        slice_counts=[75, 100],
        power_tolerance=1e-3,
    )
    for point in report.points:
        print(point.parameter, point.value, point.output_power, point.change)

A slice-count sweep varies the initial grid under adaptive sampling and the
final grid under linear sampling. Each sweep starts from the same baseline.
The report compares consecutive
output powers as fractions of unit launch power, which remains meaningful
near zero crosstalk. Check the mode labels and reported weak overlaps across
the sweep, especially near degeneracies. The tolerance describes measured
changes between the tested settings. It supplies no bound on the remaining
discretization error.

Design a scalar device
----------------------

On Python 3.12 or later run ``python development/design_coupler.py`` from the
checkout for a complete example. Use a full-domain fitted bundle for the
spatial projections below. The sampled profiles use the physical coordinates
at each ratio. A supplied waist is a fixed 1/e amplitude radius. Without a
waist the core template scales with the physical core radius.

.. code-block:: python

    from SuPyMode import Port, TaperOptimizer, WavelengthSweep, ureg
    import numpy as np

    ports = [Port.from_core(core=i, waist=4 * ureg.um) for i in range(2)]
    print(ports[0].efficiency(modes=modes, ratio=1.0))
    optimizer = TaperOptimizer(
        modes=modes, input_port=ports[0], output_ports=ports,
        target_power=[0.3, 0.2], maximum_length=4 * ureg.mm,
        segments=3, subdivisions=16,
    )
    design = optimizer.optimize(iterations=30)
    print(design.status, design.power)
    print(modes.validate(propagation=design.propagation))
    transfer = modes.port_transfer(
        taper=design.taper, inputs=ports, outputs=ports, method="adaptive_magnus",
    )
    print(transfer.crosstalk_db(desired_outputs=[0, 1]))
    transfer.plot().show()

``Port.from_core`` and ``Port.from_fiber`` use Gaussian approximations to LP01
and an x-oriented first-order Gaussian for LP11. For measured profiles use
``Port.from_field(field=complex_array, grid=mesh)`` with shape (y, x).
The field is normalized on the numerical domain, then projected using the
FEM mass matrix or Cartesian samples. The projection preserves any shortfall
in retained power. Check the launch efficiency before selecting targets.
The powers collected by overlapping profiles need not sum to unity. A core
port needs the original live FiberBundle for its positions.

The optimizer holds the cross-section, taper ratios and material properties
fixed and fits positive segment lengths subject to a total length limit.
Specify both ``initial_radius`` and ``minimum_radius`` to select the final
radius. The default uses the last solved ratio. A positive ``length_penalty``
adds a cost proportional to length. The objective uses exponential midpoint
steps and a discrete adjoint gradient. OptiFEM performs the bounded local
search. Check the termination status and compare the final objective with
the independently integrated ``design.power``. Repeat with more subdivisions,
modes, slices and transverse resolution before interpreting a design.

Propagation accepts ``RK45``, ``midpoint``, ``magnus4`` and ``adaptive_magnus``.
The fixed exponential methods use ``max_step`` for accuracy. Adaptive Magnus
uses step doubling. Exponential methods require a Hermitian modal operator.
All launch columns of a transfer matrix share an integration. The NumPy RK45
implementation supports ``first_step``, ``max_step``, ``t_eval``, ``rtol`` and
``atol``. Other SciPy methods and callbacks are unavailable. FiberFusing still
installs SciPy indirectly.

Spectral results
~~~~~~~~~~~~~~~~

.. code-block:: python

    sweep = WavelengthSweep(
        solver=solver, wavelengths=np.linspace(1540, 1560, 5) * ureg.nm,
    ).solve()
    power = sweep.transmission(taper=design.taper, inputs=ports, outputs=ports)
    sweep.plot_group_index()
    sweep.plot_dispersion()
    print(sweep.coupling_length(first=0, second=1))
    print(sweep.differential_group_delay(first=0, second=1))

Fit one device across the sampled band with a shared set of axial lengths.
The objective averages squared port errors over wavelength. You can also
supply a target array of shape (wavelengths, outputs).

.. code-block:: python

    broadband = sweep.optimize_taper(
        input_port=ports[0], output_ports=ports, target_power=[0.3, 0.2],
        maximum_length=4 * ureg.mm, segments=3, subdivisions=16,
    )
    print(broadband.status, broadband.power)

The returned power array includes an independent propagation at each
wavelength. The propagation plot uses the central sampled wavelength.
Differential delay is local in seconds per metre. Half the beat length
corresponds to full transfer only for an ideal symmetric two-mode coupler.

Each wavelength recomputes its material distribution. Launch-plane overlaps
match adjacent wavelengths within each symmetry sector. Inspect
``sweep.overlaps`` before interpreting derivatives near crossings. Indices
use the union of the retained ratio grids. OptiFEM computes group index and
dispersion (s/m²) from at least three increasing wavelengths. Check endpoint
accuracy by reducing the wavelength spacing. A sweep retains all solutions.

Validation and storage
~~~~~~~~~~~~~~~~~~~~~~

``modes.validate()`` measures eigenpair residuals, orthogonality and the
weakest adjacent overlap. Supplying ``propagation`` adds power drift at
the sampled distances. A missing mesh study is reported as ``None``.
Use ``solver.convergence(..., paddings=[1 * ureg.um, 2 * ureg.um])`` to
test a bundle's outer margin. Failed mesh convergence, weak mode matches,
unresolved intervals and excessive power drift prevent a passing power report.

For scalar FEM with automatic transverse convergence disabled, choose a
storage policy in ``solver.solve``. All policies retain propagation constants
and interface overlap integrals for subsequent propagation.

* ``storage="observables"`` discards accepted fields after integration.
* ``storage="checkpoints", checkpoint_stride=10`` keeps every tenth slice
  and the endpoints. Read ``modes[0].nodal_field(step=0)``.
* ``storage="disk", storage_path="run-01"`` creates a new directory of raw
  double-precision memory maps, one per sector, ordered by slice, tracked
  mode and node. These are working files. Use ``modes.save`` for an archive.
* ``storage="streaming", on_slice=callback`` calls the callback with keyword
  arguments ``sector``, ``step``, ``ratio``, ``fields`` and ``beta``. Fields
  have shape (nodes, tracked modes) before the final beta ordering.

Spatial projections, field archives and residual checks require full or
disk-backed fields. Install ``SuPyMode[data]`` to use ``modes.to_xarray()`` or
``sweep.to_xarray()`` and save a dataset with ``.to_zarr("result.zarr")``.
Adding ``include_fields=True`` materializes the Cartesian fields in memory.
