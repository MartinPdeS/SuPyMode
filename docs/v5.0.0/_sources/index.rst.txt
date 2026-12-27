.. title:: SuPyMode

.. image:: ../images/logo-light.svg
   :alt: SuPyMode — Optical supermode simulations
   :align: center
   :width: 520px
   :class: only-light

.. image:: ../images/logo-dark.svg
   :alt: SuPyMode — Optical supermode simulations
   :align: center
   :width: 520px
   :class: only-dark

Model optical supermodes in tapered fiber components. Build a cross-section, solve the modes along a taper, and inspect effective indices, coupling and propagation.

**Version:** |version|

.. grid:: 1 2 2 2
   :gutter: 3

   .. grid-item-card:: Get started
      :link: getting_started
      :link-type: doc

      Install the package and run a first model.

   .. grid-item-card:: Choose a workflow
      :link: guide
      :link-type: doc

      Find the approach that matches your scientific question.

   .. grid-item-card:: Explore examples
      :link: examples
      :link-type: doc

      Run worked examples and inspect their outputs.

   .. grid-item-card:: Look up the API
      :link: code
      :link-type: doc

      Find public classes, parameters and result helpers.

Before you interpret results
----------------------------

Mesh resolution, taper sampling and boundary symmetries affect mode tracking.
Check convergence before interpreting coupling or propagation. See :doc:`theory`.

.. toctree::
   :maxdepth: 2
   :hidden:

   Start <getting_started>
   Guide <guide>
   Theory <theory>
   Examples <examples>
   API <code>
   Resources <resources>
