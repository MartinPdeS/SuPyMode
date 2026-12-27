SuPyMode usage guide
====================

Quick example
-------------

Build a transverse cross-section, solve its modes, and inspect them along the
inverse taper ratio sweep.

.. code-block:: python

   from SuPyMode import Boundaries, BoundaryValue, CrossSection, DomainAlignment, ModeSolver, ureg
   from SuPyMode.grid import FiniteDifference

   cross_section = CrossSection(
       x_bounds=DomainAlignment.LEFT, y_bounds=DomainAlignment.BOTTOM,
   )
   cross_section.add_fiber(name="SMF28", clad_refractive_index=1.4444)
   modes = ModeSolver(
       cross_section=cross_section, wavelength=1550 * ureg.nanometer,
       grid=FiniteDifference(resolution=40), n_slices=50, n_modes=2, inverse_taper_ratio_end=0.8,
       boundaries=[Boundaries(right=BoundaryValue.SYMMETRIC, top=BoundaryValue.SYMMETRIC)],
   ).solve()
   modes.plot_field()
   modes.plot_index()

Inspect a fitted mesh
---------------------

For a full-domain ``FiberBundle``, choose ``FiniteDifference`` or
``FiniteElement`` on the solver. Python 3.12 and later install OptiFEM by default.
Fitted bundles use zero outer traces. On a reduced CrossSection the symmetry
settings above work with scalar FEM too. On Python 3.11 use finite differences.

Run the `two-core grid comparison <docs/examples/workflow/plot_bundle_grids.py>`__
from the SuPyMode checkout.

.. code-block:: bash

   python -m pip install -e ".[fem]"
   python docs/examples/workflow/plot_bundle_grids.py

Compare ``solver.build_grid()`` with ``modes.grid`` to see the effect of
field refinement. ``modes.plot_geometry(show_grid=True)`` overlays the
final grid on the material distribution. FEM coupling uses material edges. Field plots
sample the nodal solution on the display grid.

Design a coupler
----------------

Run ``python development/design_coupler.py`` on Python 3.12 or later to fit
a monotone taper, verify its port powers and sweep five wavelengths. See the
`device design guide <docs/source/guide.rst#design-a-scalar-device>`__ for
profile assumptions, validation and storage options.

Building from source
--------------------

For development or manual compilation, clone the repository and run:

.. code-block:: bash

   git submodule update --init
   mkdir build && cd build
   cmake ../ -G"Unix Makefiles"
   sudo make install
   cd ..
   python -m pip install .

Citing SuPyMode
---------------

If you use SuPyMode in academic work, please cite:

.. code-block:: text

   @article{de2024supymode,
      title={SuPyMode: an open-source library for design and optimization of fiber optic components},
      author={de Sivry-Houle, Martin Poinsinet and Becerra Deana, Rodrigo Itzamna and Virally, St{\'e}phane and Godbout, Nicolas and Boudoux, Caroline},
      journal={Optics Continuum},
      volume={3},
      number={2},
      pages={242--255},
      year={2024},
      publisher={Optica Publishing Group}
   }
