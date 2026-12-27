.. _theory:

Theory of tapered waveguides
============================

SuPyMode solves for local optical modes at a sequence of transverse
cross-sections. A separate longitudinal calculation uses those modes to
propagate a launch through a physical taper. The same transverse solution
can therefore describe a short taper and a long taper that pass through
the same cross-sectional sizes.

The figures on this page come from
:ref:`sphx_glr_gallery_propagation_plot_local_mode_theory.py`, a four-mode
calculation for a multimode fiber at 1550 nm.

Cross-section scaling and local modes
-------------------------------------

Let :math:`z` be the propagation distance in metres and :math:`\rho(z)` a
reference radius of the taper. SuPyMode calls the dimensionless ratio
:math:`s(z)=\rho(z)/\rho_0` the **inverse taper ratio** (ITR), where
:math:`\rho_0` is the input radius. The input has :math:`s=1`, and the
cross-section shrinks as :math:`s` decreases. The model scales all
transverse lengths together. If :math:`n_{\rm ref}` is the input index
map, the index at a physical transverse coordinate
:math:`\mathbf r=(x,y)` is :math:`n_s(\mathbf r)=n_{\rm ref}(\mathbf r/s)`.

At each :math:`s`, :class:`~SuPyMode.ModeSolver` uses the selected grid to
discretize the scalar transverse Helmholtz equation with finite differences
or triangular finite elements.

.. math::

   \left[\nabla_\perp^2+k_0^2 n_s^2(\mathbf r)\right]
   \psi_j(\mathbf r;s) = \beta_j(s)^2\,\psi_j(\mathbf r;s),
   \qquad k_0=\frac{2\pi}{\lambda_0}.

Here :math:`\lambda_0` is the vacuum wavelength, :math:`\beta_j` is the
forward propagation constant in radians per metre, and
:math:`n_{\mathrm{eff},j}=\beta_j/k_0` is the effective index. The fields
:math:`\psi_j` are normalized on the physical mesh of each slice so that
the discretized integral of :math:`|\psi_j|^2` is one over the solved
domain. Symmetric and antisymmetric boundaries select the transverse
parity of the fields. The example uses a quadrant with even symmetry
about both axes and reconstructs the full fields for display.

.. figure:: /_static/theory/local-fields.png
   :alt: Four transverse intensity maps showing LP01 and LP02 at the input and final inverse taper ratios.
   :width: 90%
   :align: center

   Local LP01 and LP02 fields at the input and the final slice. The plots
   share physical axes and each panel is normalized to its own peak.
   The radial node of LP02 separates its central lobe from its outer ring.

Slice placement and mode identity
---------------------------------

The transverse grid is sampled in :math:`s`. Given a physical taper
:math:`s(z)`, a uniform ITR grid can map to uneven distances along
:math:`z`. In adaptive mode, SuPyMode starts with nine ITR samples. It
probes intervals at their midpoint and bisects where the propagation
constants or their within-boundary gaps depart from linear interpolation
by more than the chosen tolerance, or where the tracked fields change too
much. A midpoint that passes the checks can be omitted from the final
grid. With ``slice_algorithm="linear"``, ``n_slices`` gives the exact
number of evenly spaced ITR samples.

A mode is tracked by field overlap between slices. The sign of a real
eigenfield is arbitrary, so SuPyMode aligns signs along the tracked
branch. Nearly degenerate modes can rotate within a shared span. In that
case, the span may be tracked reliably even when individual field
overlaps are low. Inspect :meth:`~SuPyMode.ModeSet.tracking_overlaps`
and ``modes.solve_settings["adaptive_unresolved_intervals"]`` when a
result depends on mode identity through a close approach. See
:doc:`guide` for sampling controls and convergence checks.

From local modes to coupling
----------------------------

The separation :math:`\Delta\beta_{ij}=\beta_i-\beta_j` controls how
quickly two modes accumulate relative phase. Over a uniform section,
their relative phase advances by :math:`2\pi` in one **beat length**,
:math:`L_{\mathrm b,ij}=2\pi/|\Delta\beta_{ij}|`.

A longitudinal change in index can transfer amplitude between fields that
overlap where the index changes. For uniform transverse scaling,
the index derivative at fixed :math:`\mathbf r` factors as
:math:`\partial_z n_s^2=g(z)\,\mathbf r\cdot\nabla_\perp n_s^2`,
where :math:`g(z)=-\mathrm d\ln s/\mathrm dz`. The real-field overlap
used by SuPyMode gives the dimensionless normalized coupling.

.. math::

   \widehat C_{ij}(s) =
   -\frac{\mathrm i\,k_0^2}
   {2\sqrt{\beta_i\beta_j}\,\Delta\beta_{ij}}
   \int_A \psi_i(\mathbf r;s)\,\psi_j(\mathbf r;s)\,
            \big[\mathbf r\cdot\nabla_\perp n_s^2(\mathbf r)\big]\,
            \mathrm dA.

The integration area :math:`A` is the solved transverse domain. The
magnitude of the physical coupling is
:math:`|g(z)\widehat C_{ij}(s(z))|` in inverse metres. It vanishes on a
constant-radius section, where :math:`g=0`. Modes from different symmetry
sectors have zero coupling in the symmetry-preserving model.

.. figure:: /_static/theory/local-coupling.png
   :alt: Two graphs of the LP01 to LP02 propagation-constant gap and normalized coupling versus inverse taper ratio with retained slices marked.
   :width: 95%
   :align: center

   Local gap and normalized coupling for LP01 and LP02. Each marker is a
   retained ITR slice. The lines connect the sampled values, with the input
   on the left. Slice placement considers all four retained modes.

Adiabaticity and propagated power
---------------------------------

A local way to assess the transition between two modes is to compare
the coupling magnitude with the propagation-constant gap. In SuPyMode,
``mode.adiabatic.get_values(other_mode)`` returns the **characteristic
taper rate** :math:`g_{\mathrm{crit},ij}=|\Delta\beta_{ij}|/|\widehat C_{ij}|`
in inverse metres. When the ratio :math:`|g|/g_{\mathrm{crit},ij}`
is much less than one, the pair is locally in the weak-coupling regime.
The output power also depends on the phase accumulated across the complete
taper and on coupling to other retained modes.

For propagation, collect the complex amplitudes in a vector :math:`a(z)`.
SuPyMode integrates the forward system

.. math::

   \frac{\mathrm d a}{\mathrm dz}
      =\mathrm i\,\big[\operatorname{diag}(\beta_j(s(z)))+g(z)K(s(z))\big],a,
   \qquad K_{ij}=-\widehat C_{ij},\quad K_{ji}=+\widehat C_{ij}\quad(i<j).

The diagonal of :math:`K` is zero. In this convention, :math:`g` is positive
on the contracting half and negative on the expanding half. The matrix
:math:`K` is Hermitian because :math:`\widehat C_{ij}` is imaginary for real
fields. A mode with no coupling acquires the phase
:math:`\exp\!\big(\mathrm i\int_{z_0}^{z}\beta_j(s(z'))\,\mathrm dz'\big)`.
The default rotating frame removes a constant common propagation
constant during integration and restores its phase in the output.

:meth:`~SuPyMode.ModeSet.propagate` returns the modal powers
:math:`|a_j(z)|^2`. For a unit launch these are fractions of the input
power. The sum over the retained modes is conserved by the lossless
equations, up to numerical integration error.

.. figure:: /_static/theory/taper-power.png
   :alt: A common inverse taper ratio profile and the LP01 and LP02 powers for short and long tapers.
   :width: 95%
   :align: center

   Both taper profiles reach the same final radius and coincide when
   plotted against fractional distance :math:`z/L`. The longer taper
   changes the radius more slowly in physical distance and transfers
   less power out of LP01 in this example. The output LP02 power is 34.4%
   for the 81 µm taper and 3.2% for the 648 µm taper. The curves show two
   of the four modes in the propagation basis.

Model limits and convergence
----------------------------

The scalar calculation describes spatial modes with a truncated
forward-propagating basis. Its power balance covers the retained modes.
Devices where polarization, reflections, absorption, or radiation are
important require a model that includes those effects. A small or
vanishing gap also makes the pairwise coupling expression sensitive to
numerical errors and to the basis chosen within a degeneracy.

For a quantitative power result, refine the transverse mesh, the ITR
grid, and the number of retained modes independently. Check the mode
fields and compare output powers on the same physical taper. A small
midpoint error controls interpolation of the sampled propagation
constants. Propagated-power accuracy is assessed separately by convergence.

Further reading
---------------

* Gonthier, Hénault, Lacroix, Black and Bures compare coupled local modes
  with beam propagation in `Mode coupling in nonuniform fibers
  <https://doi.org/10.1364/JOSAB.8.000416>`_.
* Love and colleagues discuss taper-rate and beat-length criteria in
  `Tapered single-mode fibres and devices. I. Adiabaticity criteria
  <https://doi.org/10.1049/ip-j.1991.0060>`_.
