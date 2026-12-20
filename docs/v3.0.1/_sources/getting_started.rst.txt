Getting started
===============

Install and verify
------------------

.. code-block:: console

   $ python -m pip install SuPyMode
   $ python -c "import SuPyMode; print(SuPyMode.__version__)"

Units and validation
--------------------

SuPyMode shares TypedUnit's registry, available as ``SuPyMode.ureg``.
Wavelengths, coordinate vectors, grid spacings, taper radii, segment lengths,
and propagation distances and step sizes require length quantities. Cladding
rotations require angle quantities. Specify the initial radius when creating a
taper profile.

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

To inspect the mesh before solving, use
``solver.build_grid().plot()``. To inspect
mode shapes after solving, use ``modes.plot_field()``.

For a full-domain bundle, compare the Cartesian cells and fitted triangles
in :doc:`/gallery/workflow/plot_bundle_grids`. The fitted example requires
Python 3.12 or later, the FEM extra and FiberFusing 3.

Continue with :doc:`guide` for transfer matrices, archived modes, and convergence
studies. See :doc:`theory` for an illustrated example that connects the mode
fields and propagation constants to power transfer. If installation or rendering
fails, see :doc:`troubleshooting`.
