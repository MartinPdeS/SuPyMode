Examples
========

**First simulation** — :doc:`Inspect the grid </gallery/workflow/plot_rasterization>`,
:doc:`solve two supermodes </gallery/workflow/plot_two_core_taper>` and
:doc:`animate propagation </gallery/propagation/plot_mode_animation>`.

**Explore FEM meshes** — :doc:`Fit a ring </gallery/couplers/plot_fitted_ring>`,
:doc:`compare unequal cores </gallery/couplers/plot_unequal_cores>` and
:doc:`inspect a capillary before propagation </gallery/propagation/plot_propagation>`.

.. figure:: ../images/bundle-grids.png
   :alt: Cartesian samples and fitted triangle edges at the same SMF28 core.
   :width: 760px
   :target: gallery/workflow/plot_bundle_grids.html

   The dashed circle marks the same physical core in both panels. Zoom in
   before choosing a grid for the full taper.

.. grid:: 1 2 2 2
   :gutter: 3

   .. grid-item-card:: Geometry and grids
      :link: /gallery/workflow/index
      :link-type: doc

      Start with a two-core fiber. See how a Cartesian grid samples the index and how triangles follow a material boundary.

   .. grid-item-card:: Single fibers
      :link: /gallery/fibers/index
      :link-type: doc

      Use symmetry to isolate mode families. Compare a step-index fiber with a graded core.

   .. grid-item-card:: Fused couplers
      :link: /gallery/couplers/index
      :link-type: doc

      Compare fitted triangles, locally refined grids and symmetry-reduced Cartesian grids in fused arrays.

   .. grid-item-card:: Taper profiles
      :link: /gallery/alpha_profile/index
      :link-type: doc

      Choose heating and stretching lengths, inspect the radius and slope, and sample the waist along the device.

   .. grid-item-card:: Power and propagation
      :link: /gallery/propagation/index
      :link-type: doc

      Launch modes into a taper, follow power exchange and animate the coherent field in three dimensions.

   .. grid-item-card:: Convergence and solver accuracy
      :link: /gallery/numerics/index
      :link-type: doc

      Refine the transverse grid, compare mode splitting and check a reduced solve against a full sweep.

   .. grid-item-card:: Reference calculations
      :link: /gallery/validation/index
      :link-type: doc

      Check effective indices against PyFiberModes and compare a sampled taper with its analytical radius.

Each example includes a Python script and a notebook. The transverse
examples show the input index map on the simulated domain. A symmetry
boundary can reduce that domain to half or a quarter of the fiber.

.. toctree::
   :maxdepth: 2
   :hidden:

   /gallery/workflow/index
   /gallery/fibers/index
   /gallery/couplers/index
   /gallery/alpha_profile/index
   /gallery/propagation/index
   /gallery/numerics/index
   /gallery/validation/index
