Getting started
===============

Install and verify
------------------

.. code-block:: console

   $ python -m pip install SuPyMode
   $ python -c "import SuPyMode; print(SuPyMode.__version__)"

To run the downloadable examples, install the documentation extra.
The optional FEM examples need OptiFEM and a FiberFusing build exposing
``material_regions``. Movie export also uses Playwright Chromium and, for
MP4, FFmpeg. See :doc:`/gallery/propagation/plot_mode_animation` for the
interactive version, which runs in the browser without movie export.

.. code-block:: console

   $ python -m pip install "SuPyMode[documentation]"

Units and validation
--------------------

SuPyMode shares TypedUnit's registry, available as ``SuPyMode.ureg``.
Wavelengths, coordinate vectors, grid spacings, taper radii, segment lengths,
and propagation distances and step sizes require length quantities. Cladding
rotations require angle quantities. Specify the initial radius when creating a
taper profile.

Pass Pint quantities directly when defining the geometry. A position or
shift accepts a two-element length vector or a pair of lengths in different
units. The geometry converts coordinates to metres and rotations to degrees
when calling FiberFusing.

.. code-block:: python

   from SuPyMode import TransverseStructure, ureg
   from SuPyMode.cross_section import GenericFiber

   capillary = TransverseStructure()
   capillary.add_center_fiber(fiber_radius=150 * ureg.micrometer)
   fiber = GenericFiber(position=(7 * ureg.micrometer, 0 * ureg.nanometer))
   fiber.create_and_add_new_structure(name="core", radius=4.5 * ureg.micrometer, refractive_index=1.453)

TypedUnit validates inputs before conversion. Native model data, taper arrays,
and numerical outputs retain their existing SI conventions. Supplied quantity
objects and their display units are preserved; the conversion happens at the
numerical or external geometry boundary.

Refractive indices, taper ratios, alpha parameters, and amplitudes require plain
numbers. ``NoUnit`` contracts reject Pint quantities for these values, even if
the quantity is dimensionless. Shape, finiteness, and positivity checks use
TypedUnit; geometry, interpolation, and solver relationships stay in SuPyMode.
The generic interpolators continue to operate on numerical SI arrays.

.. code-block:: python

   from SuPyMode import ureg
   from SuPyMode import Taper

   taper = Taper(initial_radius=62.5 * ureg.micrometer)

   taper.add_taper_segment(
       alpha=0.0,
       initial_heating_length=10 * ureg.millimeter,
       stretching_length=20 * ureg.millimeter,
   )

   taper.initialize()

Run a first fiber model
-----------------------

Use explicit quantities from ``SuPyMode.ureg`` to set up the cross-section, mode
solve, and taper. The small grid and short taper interval below are intended
for learning the API.

.. code-block:: python

   from SuPyMode.grid import FiniteDifference
   from SuPyMode import (
       Boundaries, BoundaryValue, CrossSection, DomainAlignment, ModeSolver, Taper, ureg,
   )

   cross_section = CrossSection(
       x_bounds=DomainAlignment.LEFT,
       y_bounds=DomainAlignment.BOTTOM,
   )
   cross_section.add_fiber(
       name="SMF28", clad_refractive_index=1.4444, remove_cladding=False,
   )
   solver = ModeSolver(
       cross_section=cross_section,
       wavelength=1550 * ureg.nanometer,
       grid=FiniteDifference(resolution=40),
       n_modes=2,
       n_extra_candidates=2,
       inverse_taper_ratio_end=0.8,
       boundaries=[
           Boundaries(right=BoundaryValue.SYMMETRIC, top=BoundaryValue.SYMMETRIC),
       ],
   )
   mesh = solver.build_grid()
   mesh.plot(show_grid=True)

   modes = solver.solve()
   modes.plot_index()

   taper = Taper(
       initial_radius=62.5 * ureg.micrometer, add_end_of_taper_section=False,
   )
   taper.add_taper_segment(
       alpha=0.1,
       initial_heating_length=100 * ureg.micrometer,
       stretching_length=10 * ureg.micrometer,
   )
   input_mode = modes.by_label("LP01")
   result = modes.propagate(taper=taper, launch=input_mode)
   output_power = result.power_for(input_mode)[-1]
   result.plot_power()

The launch puts unit amplitude in ``LP01`` and zero amplitude in the other modes.
``output_power`` is the fraction of launch power in ``LP01`` at the taper output.
``result.distance`` is a length quantity that can also be passed as ``t_eval``.

The first figure shows the simulated quadrant. Grid lines pass through
the sample coordinates. Check that the core spans multiple samples and
repeat with finer spacing before interpreting the coupling. See
:doc:`/gallery/workflow/plot_rasterization` for a resolution comparison.
Use ``modes.plot_field()`` to inspect the solved fields.

For a full-domain bundle, compare the Cartesian cells and fitted triangles
in :doc:`/gallery/workflow/plot_bundle_grids`. The fitted example requires
Python 3.12 or later, the FEM extra and FiberFusing 3.

Continue with :doc:`guide` for transfer matrices, archived modes, and convergence
studies. See :doc:`theory` for an illustrated example that connects the mode
fields and propagation constants to power transfer. If installation or rendering
fails, see :doc:`troubleshooting`.
