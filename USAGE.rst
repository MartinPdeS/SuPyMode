SuPyMode usage guide
====================

Quick example
-------------

Build a transverse cross-section, solve its modes, and inspect them along the
inverse taper ratio sweep.

.. code-block:: python

   from SuPyMode import Boundaries, BoundaryValue, CrossSection, DomainAlignment, ModeSolver, ureg

   cross_section = CrossSection(
       x_bounds=DomainAlignment.LEFT, y_bounds=DomainAlignment.BOTTOM,
   )
   cross_section.add_fiber(name="SMF28", clad_refractive_index=1.4444)
   modes = ModeSolver(
       cross_section=cross_section, wavelength=1550 * ureg.nanometer,
       resolution=40, n_slices=50, n_modes=2, inverse_taper_ratio_end=0.8,
       boundaries=[Boundaries(right=BoundaryValue.SYMMETRIC, top=BoundaryValue.SYMMETRIC)],
   ).solve()
   modes.plot_field()
   modes.plot_index()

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
