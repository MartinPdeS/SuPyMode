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

Checking modal propagation
--------------------------

Propagation constants are in radians per meter. For an uncoupled mode the
returned complex amplitude accumulates phase as :math:`\exp(i\int \beta\,dz)`.
By default, propagation subtracts a constant common propagation constant during
integration and restores the optical phase at every output distance. Use
``rotating_frame=False`` to compare with direct laboratory-frame integration.
Use ``t_eval`` (meters) to specify output distances, especially when plotting
the real part of an optical field. Adaptive envelope samples can undersample
the restored carrier.

For a lossless calculation, compare the sum of squared modal amplitudes at
each distance with the launch power. The returned distance spans the full
profile, including the expanding half of a symmetric taper. Integration
failure raises a runtime error.

To inspect two nearly degenerate modes from the same boundary solve::

    matched, subspace = superset.tracking_overlaps(modes=[superset[0], superset[1]])

Each column of ``matched`` compares fields at consecutive ITR slices.
A subspace overlap near one means the selected span persists, even when the
individual fields rotate. The first slice has no predecessor and reports NaN.
