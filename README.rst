SuPyMode
========

.. image:: https://raw.githubusercontent.com/MartinPdeS/SuPyMode/HEAD/docs/source/_static/logo.png
   :alt: SuPyMode logo
   :width: 100%

A package for light propagation in fiber optics.

|mps-pypi| |mps-downloads| |mps-pypi-release|

|mps-conda| |mps-conda-downloads| |mps-conda-release|

Compute guided supermodes along a tapered optical component and study how a changing
cross-section couples them. Start by comparing taper profiles at fixed stretch before
solving for optical propagation.

See the `usage guide <https://github.com/MartinPdeS/SuPyMode/blob/HEAD/USAGE.rst>`__ for further examples and implementation details.
Open the `project notebook in Colab <https://colab.research.google.com/github/MartinPdeS/SuPyMode/blob/master/notebook.ipynb>`__.

|mps-docs| |mps-python|

.. figure:: https://raw.githubusercontent.com/MartinPdeS/SuPyMode/HEAD/docs/images/mode_propagation.gif

   Mode propagation in a tapered photonic lantern.

Installation
------------

Requires Python ``>=3.11``.

**PyPI**

.. code-block:: bash

   python -m pip install SuPyMode

**Conda · martinpdes channel**

.. code-block:: bash

   conda install -c martinpdes supymode

Compare taper heating lengths
-----------------------------

For the same stretch, a longer hot zone produces a gentler radius reduction.
Heating lengths are specified in millimetres. The sampled radius is
normalised to its initial value.

.. code-block:: python

   import matplotlib.pyplot as plt
   from SuPyMode import Taper, ureg

   # %%
   fig, ax = plt.subplots()
   for heating_length_mm in (4, 8, 12):
       heating_length = heating_length_mm * ureg.millimeter
       taper = Taper(
           initial_radius=1 * ureg.meter, symmetric=False, add_end_of_taper_section=False
       )
       taper.add_taper_segment(
           alpha=0.2, initial_heating_length=heating_length, stretching_length=4 * ureg.millimeter
       )
       taper.initialize()
       ax.plot(
           taper.distance * 1e3, taper.itr_list, label=f"{heating_length_mm:g} mm"
       )
   ax.set(
       xlabel="Distance (mm)",
       ylabel="Inverse taper ratio",
       title="Effect of heating length",
   )
   ax.legend(title="Heating length")
   plt.show()

`View the example source <https://github.com/MartinPdeS/SuPyMode/blob/HEAD/docs/examples/alpha_profile/plot_heating_length.py>`__.

Documentation
-------------

Use the `SuPyMode documentation <https://martinpdes.github.io/SuPyMode/>`__ to work through
examples and look up the inputs and return values of individual functions.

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
