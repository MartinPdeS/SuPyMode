Choose a workflow
=================

Start with a fiber workflow, then inspect fields and effective indices before
computing coupling or propagation. The inverse taper ratio describes transverse
scaling; it is not a longitudinal distance. Define a taper profile when relating
modal results to a physical propagation length.

.. grid:: 1 2 2 2
   :gutter: 3

   .. grid-item-card:: Fiber workflows
      :link: /gallery/workflow/index
      :link-type: doc

      Build a geometry and solve its supermodes.

   .. grid-item-card:: Taper profiles
      :link: /gallery/alpha_profile/index
      :link-type: doc

      Define the taper used for propagation analysis.

   .. grid-item-card:: Numerical validation
      :link: /gallery/validation/index
      :link-type: doc

      Check boundaries, mode order and convergence.

   .. grid-item-card:: Understand the equations
      :link: theory
      :link-type: doc

      Read the model and its assumptions.

.. toctree::
   :hidden:

   theory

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


Reuse or compare solved modes
-----------------------------

Save a mode set once, then load it to propagate a different taper or launch::

    from SuPyMode import ModeSet

    modes.save(filename="solved-modes.npz")
    restored = ModeSet.load(filename="solved-modes.npz")
    result = restored.propagate(taper=taper, launch=restored.by_label("LP01"))

The archive stores the sampled refractive-index mesh, labelled modal basis,
boundary conditions, units, solver settings, and tracking diagnostics. Loading
reconstructs the numerical model from arrays and JSON metadata. The archive
preserves the solved mesh, so replay does not regenerate the transverse geometry.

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
