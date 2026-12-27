SuPyMode
========

.. image:: https://raw.githubusercontent.com/MartinPdeS/SuPyMode/HEAD/docs/images/logo-light.svg#gh-light-mode-only
   :alt: SuPyMode logo
   :width: 100%

.. image:: https://raw.githubusercontent.com/MartinPdeS/SuPyMode/HEAD/docs/images/logo-dark.svg#gh-dark-mode-only
   :alt: SuPyMode logo
   :width: 100%

Simulate light propagation and design tapered fiber-optic devices in Python.

|mps-pypi| |mps-downloads| |mps-pypi-release|

|mps-conda| |mps-conda-downloads| |mps-conda-release|

How much light launched into one fiber reaches its neighbor? SuPyMode solves
the guided supermodes of a tapered device, tracks their coupling and predicts
the complex field at each output. Reuse the same modes to compare taper
profiles or fit a device to target port powers.

`Device design guide <https://github.com/MartinPdeS/SuPyMode/blob/HEAD/docs/source/guide.rst#design-a-scalar-device>`__ ·
`Runnable examples <https://github.com/MartinPdeS/SuPyMode/tree/HEAD/docs/examples>`__ ·
`Paper <https://opg.optica.org/optcon/abstract.cfm?uri=optcon-3-2-242>`__

|mps-docs| |mps-python|

.. figure:: https://raw.githubusercontent.com/MartinPdeS/SuPyMode/HEAD/docs/images/port-transfer.png

   Light beating between two fused SMF28 cores. The upper panel shows the
   simulated intensity through the center of the fiber. The curves show
   power collected by each Gaussian port as a fraction of the incident power.

Installation
------------

Requires Python ``>=3.11``.

**PyPI**

.. code-block:: bash

   python -m pip install SuPyMode

**Conda · martinpdes channel**

.. code-block:: bash

   conda install -c martinpdes supymode

Launch light into one core
--------------------------

Use Python 3.12 or later for this example. Start with two SMF28 fibers
scaled to 15% of catalog size. Reduce their transverse dimensions by
another 3% along a 4 mm taper and sample the field at 201 positions.

.. code-block:: python

   import numpy as np
   from FiberFusing import Fiber, FiberBundle
   from SuPyMode import Boundaries, ModeSolver, Port, ureg
   from SuPyMode.grid import FiniteElement

   bundle = FiberBundle.linear(
       fiber=Fiber.from_catalog(name="SMF28"), count=2, fusion_degree=0.4,
       scale=0.15, pitch_scale=0.15, core_scale=0.15,
   )
   solver = ModeSolver(
       cross_section=bundle, wavelength=1550 * ureg.nm,
       grid=FiniteElement(resolution=61), boundaries=[Boundaries()],
       n_modes=2, inverse_taper_ratio_end=0.97, auto_label=False,
   )
   modes = solver.solve()
   taper = bundle.taper(length=4e-3, waist_ratio=0.97)
   ports = [Port.from_core(core=i, waist=4 * ureg.um) for i in range(2)]
   result = modes.propagate(
       taper=taper, launch=ports[0], method="magnus4",
       t_eval=np.linspace(0, 4, 201) * ureg.mm,
   )
   print([round(float(result.power_for(port)[-1]), 3) for port in ports])

`View the example source <https://github.com/MartinPdeS/SuPyMode/blob/HEAD/development/quickstart.py>`__.

Documentation
-------------

Use the `SuPyMode documentation <https://martinpdes.github.io/SuPyMode/>`__ to work through
examples and look up the inputs and return values of individual functions.

Read the result
---------------

Expect about **9.7% at port 0** and **42.0% at port 1**. The two retained
supermodes capture about 70% of the incident Gaussian launch. Each output
port measures an overlap with its own profile, so summing the readings
does not measure total guided power. Check conservation within the
retained basis separately.

.. code-block:: python

   print(result.total_power[[0, -1]])
   print(modes.validate(propagation=result))

Why does the light switch cores?
--------------------------------

The even supermode has the same sign in both cores. The odd supermode
changes sign between them. At the input, the two weighted fields
reinforce each other on the left and partly cancel on the right.
Their phase difference changes along the taper, shifting the bright
spot from one core to the other.

.. figure:: https://raw.githubusercontent.com/MartinPdeS/SuPyMode/HEAD/docs/images/port-parity.png
   :alt: Weighted even and odd supermode fields add to a launch concentrated in the left core.

   Orange and cyan indicate opposite signs. All three panels use the same scale.

Project the input onto the two modes and estimate the distance for
their relative phase to change by π at the entrance.

.. code-block:: python

   weights = ports[0].project(modes=modes, ratio=1.0)
   beta = np.array([mode.beta.data[0] for mode in modes])
   print(abs(weights)**2)
   print(np.pi / abs(beta[0] - beta[1]) * 1e3, "mm")

The local estimate is about **1.26 mm**. The beat length varies as
the taper narrows, so use propagation for the complete device.

Design a coupler across a wavelength band
-----------------------------------------

Continue from the quickstart. Solve at five wavelengths, then fit one
taper profile to the same pair of power targets across the band.

.. code-block:: python

   from SuPyMode import WavelengthSweep

   spectrum = WavelengthSweep(
       solver=solver, wavelengths=np.linspace(1540, 1560, 5) * ureg.nm,
   ).solve()
   design = spectrum.optimize_taper(
       input_port=ports[0], output_ports=ports,
       target_power=[0.30, 0.20], maximum_length=4 * ureg.mm,
   )
   print(design.status, design.power)
   design.plot_profile()

.. figure:: https://raw.githubusercontent.com/MartinPdeS/SuPyMode/HEAD/docs/images/port-spectrum.png
   :alt: At five wavelengths the fitted output powers approach the 30 and 20 percent targets.

   Dashed curves show the original 4 mm taper. Colored curves show the
   fitted taper, about 0.535 mm long. Dotted lines mark the targets.

At 1550 nm the fitted design collects about **30.9% and 20.9%**.
Check ``design.status`` and the independently propagated powers at
every wavelength. Refine the mesh, retained modes and longitudinal
sampling before interpreting small differences between designs.

Map all 49 paths through a seven-core bundle
--------------------------------------------

Arrange six fibers around a central fiber. Compute one transfer matrix
for the entire bundle, then read down any column to follow one launch.

.. figure:: https://raw.githubusercontent.com/MartinPdeS/SuPyMode/HEAD/docs/images/seven-port-routing.png
   :alt: Seven numbered core positions and a power matrix highlighting input 1 and output 6.

   For input 1 the strongest response is across the bundle at port 6.
   It collects about 27% of the incident power in this seven-mode calculation.

.. code-block:: python

   from dataclasses import replace

   fiber = Fiber.from_catalog(name="SMF28")
   hexagon = FiberBundle.hexagonal(
       center=fiber, surrounding=fiber, rings=1, fusion_degree=0.4,
       scale=0.15, pitch_scale=0.15, core_scale=0.15,
   )
   seven = replace(
       solver, cross_section=hexagon, n_modes=7,
       n_slices=7, slice_algorithm="linear",
   ).solve()
   channels = [Port.from_core(core=i, waist=4 * ureg.um) for i in range(7)]
   transfer = seven.port_transfer(
       taper=hexagon.taper(length=4e-3, waist_ratio=0.97),
       inputs=channels, outputs=channels, method="adaptive_magnus",
   )
   print(transfer.power[:, 1].round(3))
   print(transfer.power[:, 1].argmax())

Run the `quickstart figure script <https://github.com/MartinPdeS/SuPyMode/blob/HEAD/development/plot_quickstart.py>`__
and the `three device experiments <https://github.com/MartinPdeS/SuPyMode/blob/HEAD/development/plot_device_examples.py>`__
to regenerate the plots.

Choose your next calculation
----------------------------

* **Compare discretizations.** `Preview fitted triangles and Cartesian grids <https://github.com/MartinPdeS/SuPyMode/blob/HEAD/docs/examples/workflow/plot_bundle_grids.py>`__ on the same bundle.
* **Measure crosstalk.** Call ``modes.port_transfer(taper=taper, inputs=ports, outputs=ports)`` for the complex matrix in output-by-input order.
* **Study dispersion.** Plot ``spectrum.plot_group_index()`` or ``spectrum.plot_dispersion()`` and check tracking with ``spectrum.overlaps``.
* **Reduce memory use.** Use ``solver.solve(storage="observables")`` for modal propagation without saved fields. Keep full fields for spatial ports.
* **Export results.** Install ``SuPyMode[data]`` and use ``spectrum.to_xarray().to_zarr("spectrum.zarr")``.

Moving to SuPyMode 5
--------------------

On Python 3.12 and later, omitting ``grid`` selects scalar OptiFEM.
Python 3.11 retains finite differences. Set the grid explicitly for
reproducibility. Import ``Boundaries`` and ``BoundaryValue`` from ``SuPyMode``.
The built-in propagators are ``RK45``, ``midpoint``, ``magnus4`` and
``adaptive_magnus``. SciPy-specific integration callbacks are unsupported.

The scalar model assumes uniform transverse scaling and excludes
polarization and radiation loss. Core ports use Gaussian templates.
Use ``Port.from_field`` for a measured or independently solved input.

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
