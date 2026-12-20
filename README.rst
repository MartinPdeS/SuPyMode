SuPyMode
========

.. image:: https://raw.githubusercontent.com/MartinPdeS/SuPyMode/HEAD/docs/images/logo-light.svg#gh-light-mode-only
   :alt: SuPyMode logo
   :width: 100%

.. image:: https://raw.githubusercontent.com/MartinPdeS/SuPyMode/HEAD/docs/images/logo-dark.svg#gh-dark-mode-only
   :alt: SuPyMode logo
   :width: 100%

A package for light propagation in fiber optics.

|mps-pypi| |mps-downloads| |mps-pypi-release|

|mps-conda| |mps-conda-downloads| |mps-conda-release|

Compute guided supermodes along a tapered optical component and study how a changing
cross-section couples them. Preview Cartesian finite differences or fit
triangular finite elements to a FiberFusing bundle before solving.

See the `usage guide <https://github.com/MartinPdeS/SuPyMode/blob/HEAD/USAGE.rst>`__ for further examples and implementation details.
Open the `project notebook in Colab <https://colab.research.google.com/github/MartinPdeS/SuPyMode/blob/master/notebook.ipynb>`__.

|mps-docs| |mps-python|

Installation
------------

Requires Python ``>=3.11``.

**PyPI**

.. code-block:: bash

   python -m pip install SuPyMode

**Conda · martinpdes channel**

.. code-block:: bash

   conda install -c martinpdes supymode

Solve a two-core fiber taper
----------------------------

Follow the two lowest-order supermodes of a symmetric two-core fiber at 1550 nm.
The taper scales both the core radius and the core spacing down to 55% of
their input values. The solver computes local fields and effective indices
at 32 cross-sections.

.. code-block:: python

   # %%
   import matplotlib.pyplot as plt
   from matplotlib.patches import Circle
   from SuPyMode.grid import FiniteDifference
   from SuPyMode import Boundaries, CrossSection, ModeSolver, ureg
   from SuPyMode.cross_section import GenericFiber

   cladding_index = 1.444
   core_radius = 4.5 * ureg.micrometer
   core_centers_um = (-7, 7)
   fibers = []
   for center_um in core_centers_um:
       fiber = GenericFiber(position=(center_um * 1e-6, 0.0))
       fiber.create_and_add_new_structure(
           name="core", radius=core_radius.m_as("meter"), refractive_index=1.453
       )
       fibers.append(fiber)

   bounds = ureg.Quantity([-32, 32], "micrometer")
   modes = ModeSolver(
       cross_section=CrossSection(
           fibers=fibers, background_index=cladding_index, x_bounds=bounds, y_bounds=bounds
       ),
       wavelength=1550 * ureg.nanometer,
       boundaries=[Boundaries()],
       grid=FiniteDifference(resolution=111),
       n_modes=2,
       auto_label=False,
       slice_algorithm="linear",
       n_slices=32,
       inverse_taper_ratio_end=0.55,
   ).solve()

   # %%
   # Compare the even-mode intensity at both ends on the same transverse scale.
   inverse_taper_ratio = modes.model_parameters.itr_list
   even_mode, odd_mode = modes
   figure, (entrance_axis, waist_axis, index_axis) = plt.subplots(
       1, 3, figsize=(11, 3.8), width_ratios=(1, 1, 1.35), layout="constrained"
   )
   for axis, slice_number, title in (
       (entrance_axis, 0, "Untapered"),
       (waist_axis, len(inverse_taper_ratio) - 1, "Waist"),
   ):
       scale = inverse_taper_ratio[slice_number]
       field = even_mode.field.get_field(slice_number=slice_number)
       x, y = even_mode.field.get_axis(supermode=even_mode, slice_number=slice_number)
       intensity = abs(field) ** 2
       image = axis.pcolormesh(
           x * 1e6, y * 1e6, intensity / intensity.max(),
           cmap="magma", vmin=0, vmax=1, shading="auto", rasterized=True,
       )
       for center_um in core_centers_um:
           axis.add_patch(Circle(
               (center_um * scale, 0), core_radius.m_as("micrometer") * scale,
               fill=False, edgecolor="white", linewidth=1, linestyle="--", alpha=0.8,
           ))
       axis.set(
           title=f"{title}  ·  scale {scale:.2f}", xlabel="x (µm)",
           xlim=(-17, 17), ylim=(-17, 17), aspect="equal",
       )
   entrance_axis.set_ylabel("y (µm)")
   waist_axis.tick_params(labelleft=False)
   figure.colorbar(
       image, ax=[entrance_axis, waist_axis], location="bottom", shrink=0.82,
       aspect=35, ticks=(0, 0.5, 1), label="Even-mode intensity / peak",
   )

   for mode, label, color, linestyle in (
       (even_mode, "Even", "#087f8c", "-"),
       (odd_mode, "Odd", "#7645a4", "--"),
   ):
       index_axis.plot(
           inverse_taper_ratio, mode.index.data, label=label,
           color=color, linestyle=linestyle, linewidth=2.2,
       )
   index_axis.set(
       title="Supermode effective indices", xlabel="Inverse taper ratio",
       ylabel="Effective index", xlim=(1.0, inverse_taper_ratio[-1]),
       xticks=(1.0, 0.85, 0.70, 0.55),
   )
   index_axis.ticklabel_format(axis="y", style="plain", useOffset=False)
   index_axis.grid(alpha=0.22)
   index_axis.legend(frameon=False)
   figure.suptitle("Light in a two-core fiber taper", fontsize=17, fontweight="semibold")
   plt.show()

.. figure:: https://raw.githubusercontent.com/MartinPdeS/SuPyMode/HEAD/docs/images/two_core_taper.png

   The dashed circles mark the cores. Each field map shows the even-mode
   intensity normalized to its own peak. As the cores approach each other,
   more of the even-mode field extends across the gap and the effective-index
   separation between the even and odd modes grows.

`View the example source <https://github.com/MartinPdeS/SuPyMode/blob/HEAD/docs/examples/workflow/plot_two_core_taper.py>`__.

Documentation
-------------

Use the `SuPyMode documentation <https://martinpdes.github.io/SuPyMode/>`__ to work through
examples and look up the inputs and return values of individual functions.

Compare grids on the same core
------------------------------

.. figure:: https://raw.githubusercontent.com/MartinPdeS/SuPyMode/HEAD/docs/images/bundle-grids.png
   :alt: Cartesian samples and fitted triangles around the same circular SMF28 core.
   :width: 100%

   Both grids use 81 output samples per axis at 1550 nm. The dashed
   circle marks the physical core. The left panel shows conservative
   sampling. On the right each triangle carries one material index.

Use SuPyMode 4 with FiberFusing 3. FEM requires Python 3.12 or later.
Install the optional solver with
``python -m pip install "SuPyMode[fem]"``.

.. code-block:: python

   from dataclasses import replace
   from FiberFusing import Fiber, FiberBundle
   from SuPyMode import Boundaries, ModeSolver, ureg
   from SuPyMode.grid import FiniteDifference, FiniteElement

   bundle = FiberBundle.linear(
       fiber=Fiber.from_catalog(name="SMF28"), count=2,
       fusion_degree=0.4, scale=0.15, pitch_scale=0.15, core_scale=0.15,
   )
   solver = ModeSolver(
       cross_section=bundle, wavelength=1550 * ureg.nanometer,
       boundaries=[Boundaries()], grid=FiniteDifference(resolution=81),
       n_modes=2, n_extra_candidates=2, auto_label=False,
       n_slices=3, slice_algorithm="linear", inverse_taper_ratio_end=0.97,
   )
   solver.build_grid().plot()
   fitted = FiniteElement(resolution=81, refinement_levels=1, field_refinement_steps=1)
   fem_solver = replace(solver, grid=fitted)
   initial = fem_solver.build_grid()
   modes = fem_solver.solve()
   print(initial.n_elements, modes.grid.n_elements)
   modes.plot_geometry(show_grid=True)

``build_grid()`` previews the geometry before any field solves.
``modes.grid`` includes the field refinement pass. Check convergence
with finer grids and more padding. FEM coupling uses material edges and
normalization uses the triangle mass matrix. Diffused bundles require
finite differences.

Set ``minimum_element_size`` and ``maximum_element_size`` in physical units
to control the fitted mesh independently of display resolution. Pass
``auto_convergence=Convergence(effective_index=1e-5)`` to the solver and
check ``modes.solve_settings["converged"]``. For long FEM sweeps, try
``reduction=ReducedBasis()``. Import both classes from ``SuPyMode``.

Explore the solution with Plotly using ``modes.grid.plot_interactive()``,
``modes.plot_field_interactive()`` and ``modes.plot_tracking_interactive()``.

See the `runnable grid comparison <https://github.com/MartinPdeS/SuPyMode/blob/HEAD/docs/examples/workflow/plot_bundle_grids.py>`__ for the core close-up.

Citation
--------

Cite the `SuPyMode paper in Optics Continuum <https://opg.optica.org/optcon/abstract.cfm?uri=optcon-3-2-242>`__ when using the solver in a publication.

Contributing
------------

|mps-ci| |mps-coverage|

For an editable source installation:

.. code-block:: bash

   git clone https://github.com/MartinPdeS/SuPyMode.git
   cd SuPyMode
   python -m pip install -e .

For development setup, tests, and pull requests, see the `contributing guide <https://github.com/MartinPdeS/SuPyMode/blob/HEAD/CONTRIBUTING.md>`__.

Contact
-------

For questions, contact `Martin Poinsinet de Sivry-Houle <mailto:martin.poinsinet.de.sivry@gmail.com?subject=SuPyMode>`__.

License
-------

Read the `SuPyMode license <https://github.com/MartinPdeS/SuPyMode/blob/HEAD/LICENSE>`__.

.. |mps-python| image:: https://img.shields.io/pypi/pyversions/supymode.svg?style=flat&labelColor=282D35&logoColor=white&label=Python&logo=python&color=505E70
   :height: 22px
   :alt: Supported Python versions
   :target: https://pypi.org/project/supymode/

.. |mps-pypi| image:: https://img.shields.io/pypi/v/supymode.svg?style=flat&labelColor=282D35&logoColor=white&label=PyPI&logo=pypi&color=23679C
   :width: 110px
   :height: 22px
   :alt: PyPI version
   :target: https://pypi.org/project/supymode/

.. |mps-downloads| image:: https://img.shields.io/badge/dynamic/xml?url=https%3A%2F%2Fpepy.tech%2Fbadge%2Fsupymode&query=%28%2F%2F%2A%5Blocal-name%28%29%3D%27text%27%5D%29%5Blast%28%29%5D%2Ftext%28%29&style=flat&labelColor=282D35&logoColor=white&label=Total+downloads&logo=simpleanalytics&color=23679C
   :width: 165px
   :height: 22px
   :alt: Total PyPI downloads
   :target: https://pepy.tech/projects/supymode

.. |mps-pypi-release| image:: https://img.shields.io/badge/dynamic/xml?url=https%3A%2F%2Fpypi.org%2Frss%2Fproject%2Fsupymode%2Freleases.xml&query=substring%28%2Frss%2Fchannel%2Fitem%5B1%5D%2FpubDate%2C+6%2C+11%29&style=flat&labelColor=282D35&logoColor=white&label=Released&logo=pypi&color=23679C
   :width: 167px
   :height: 22px
   :alt: Latest PyPI release date
   :target: https://pypi.org/project/supymode/#history

.. |mps-docs| image:: https://img.shields.io/github/actions/workflow/status/MartinPdeS/SuPyMode/deploy_documentation.yml?style=flat&labelColor=282D35&logoColor=white&label=Docs&logo=readthedocs
   :height: 22px
   :alt: Documentation
   :target: https://martinpdes.github.io/SuPyMode/

.. |mps-ci| image:: https://img.shields.io/github/actions/workflow/status/MartinPdeS/SuPyMode/tests.yml?style=flat&labelColor=282D35&logoColor=white&label=Tests&logo=githubactions
   :height: 22px
   :alt: Tests
   :target: https://github.com/MartinPdeS/SuPyMode/actions/workflows/tests.yml

.. |mps-coverage| image:: https://img.shields.io/badge/dynamic/xml?url=https%3A%2F%2Fraw.githubusercontent.com%2FMartinPdeS%2FSuPyMode%2Fpython-coverage-comment-action-data%2Fbadge.svg&query=%28%2F%2F%2A%5Blocal-name%28%29%3D%27text%27%5D%29%5Blast%28%29%5D%2Ftext%28%29&style=flat&labelColor=282D35&logoColor=white&label=Coverage&logo=codecov&color=505E70
   :height: 22px
   :alt: Test coverage
   :target: https://htmlpreview.github.io/?https://github.com/MartinPdeS/SuPyMode/blob/python-coverage-comment-action-data/htmlcov/index.html

.. |mps-conda| image:: https://img.shields.io/conda/vn/martinpdes/supymode?style=flat&labelColor=282D35&logoColor=white&label=Conda&logo=anaconda&color=286A50
   :width: 110px
   :height: 22px
   :alt: Conda version
   :target: https://anaconda.org/martinpdes/supymode

.. |mps-conda-downloads| image:: https://img.shields.io/conda/dn/martinpdes/supymode?style=flat&labelColor=282D35&logoColor=white&label=Total+downloads&logo=simpleanalytics&color=286A50
   :width: 165px
   :height: 22px
   :alt: Total Conda downloads
   :target: https://anaconda.org/martinpdes/supymode

.. |mps-conda-release| image:: https://img.shields.io/badge/dynamic/xml?url=https%3A%2F%2Fanaconda.org%2Fmartinpdes%2Fsupymode%2Fbadges%2Flatest_release_date.svg&query=%28%2F%2F%2A%5Blocal-name%28%29%3D%27text%27%5D%29%5Blast%28%29%5D%2Ftext%28%29&style=flat&labelColor=282D35&logoColor=white&label=Released&logo=anaconda&color=286A50
   :width: 167px
   :height: 22px
   :alt: Latest Conda release date
   :target: https://anaconda.org/martinpdes/supymode
