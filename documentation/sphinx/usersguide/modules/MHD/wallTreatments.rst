.. _usersguide_MHD_wallTreatments:

Electrical wall conditions
==========================

In MHD duct flow the current that closes through the walls sets the current
distribution in the whole fluid, and with it the Lorentz force and the
pressure drop. The electrical treatment of each wall is therefore a modelling
choice of the first order. The module offers five options, set by the
boundary condition of ``Pot`` (and of ``U``) on the wall patch.

.. list-table::
   :widths: 22 26 14 38
   :header-rows: 1

   * - Wall
     - ``Pot`` condition
     - ``U`` condition
     - Notes
   * - Insulating
     - ``zeroGradient``
     - ``noSlip``
     - No current through the wall.
   * - Perfectly conducting, known potential
     - ``fixedValue``
     - ``noSlip``
     - Equipotential wall at a known level, e.g. by symmetry (Hunt's flow).
   * - Thin conducting wall, insulated outside
     - :ref:`thinConductiveWall <thinConductiveWallFvPatchField>`
     - ``noSlip``
     - No wall mesh. Thin, uniform wall; no corner with another conducting
       thin wall.
   * - Thin wall at a Hartmann wall, layer not resolved
     - :ref:`integralHartmann <integralHartmannFvPatchField>`
     - ``slip``
     - Coarse mesh toward the wall. High Ha; field nearly normal to the wall.
   * - Any wall (reference)
     - :ref:`electricallyCoupledMixed <electricallyCoupledMixedFvPatchScalarField>`
       to an :ref:`electricalConduction <electricalConduction>` region
       (plus an ``extendedThermoMechanics`` region for a heated wall)
     - ``noSlip``
     - Explicit wall mesh; thermal coupling included; more iterations.

.. toctree::
   :maxdepth: 1
   :glob:

   ../../../cppapi/generated/fvPatchFields/MHD/**

-------------------------------------------------------------------------------

.. rubric:: How to choose

The thesis (:ref:`Morozov, 2026 <MOROZOV2026>`, §3.2.4) gives the following
guidance.

* **The explicit solid region is the reference.** It needs no assumption on
  the wall, gives the thermal and the electrical behaviour, and works for any
  geometry and material. It is the default choice when the cost is
  acceptable. It needs a solid mesh and more coupling iterations
  (:ref:`usersguide_MHD_multiRegion`).
* **thinConductiveWall** removes the wall from the mesh when the wall is
  thin, uniform, of high conductance ratio and insulated on the outside, and
  when its thermal behaviour can be described by ordinary temperature
  conditions. These conditions are common in MHD duct flows.
* **integralHartmann** with a ``slip`` velocity also removes the
  Hartmann-layer refinement. It inherits the limits of the thin wall and
  applies only to Hartmann walls at high Ha. Slanted or curved walls are
  possible but need care.
* Choose, for each wall, the condition whose assumptions hold, and prefer the
  one that simplifies the mesh most. When only the accuracy matters, use an
  explicit solid.

In the thesis duct tests, the thin-wall run took about half the CPU time of
the explicit-wall run (smaller mesh, fewer iterations), and the core-flow run
(``integralHartmann``, 80 × 40 instead of 80 × 80 cells) about half again.

-------------------------------------------------------------------------------

.. rubric:: Validity of the thin-wall conditions

* The wall is thin compared with the duct and with its radius of curvature;
  its conductance :math:`\Sigma_w = \sigma_w t_w` varies slowly along it.
* The outside of the wall is insulating: all the current that enters the
  wall returns to the fluid.
* ``cwall`` is dimensional, :math:`\Sigma_w` in S. A wall conductance ratio
  :math:`c` from the literature converts as ``cwall`` :math:`= c\,\sigma L`,
  with the length :math:`L` used in the definition of :math:`c`. A negative
  ``cwall`` stops the run. ``cwall uniform 0`` gives an insulating wall with
  ``thinConductiveWall``; with ``integralHartmann`` the Hartmann layer still
  conducts.
* The thesis verified the thin wall for :math:`c = 10^{-3}` and :math:`c = 10`
  at Ha = 1000. The October 2026 tests cover :math:`c = 10^{-3}` to 10 at
  Ha = 500-1000 with ``thinConductiveWall``, and
  :math:`c = 0` to :math:`0.05` at Ha = 500-5000 with ``integralHartmann``.
  In fusion blankets :math:`c` is of the order of 0.1 (thesis).
* The wall thickness that the thin-wall model neglects is a small effect for
  thin walls: in the tutorial ``2D_HuntFlowExplicitWalls``
  (:math:`c = 10^{-3}`, Ha = 1000), an explicit wall of thickness
  :math:`t_w = 0.02\,a` gave a pressure-drop coefficient 0.16 % below that
  of ``thinConductiveWall`` on the same fluid mesh, and :math:`t_w = 0.05\,a`
  about 0.6 % below.
* The conditions need an ``onePhaseMHD`` region, which adds their wall
  conductances to its potential matrix, and cannot be used on a mapped
  interface. The wall cells of neighbouring wall faces must share a face
  (hexahedral or prism layers along the wall).

.. warning::

   **Corners.** In a cell with current-carrying thin-wall conditions on two
   faces (``integralHartmann``, or ``thinConductiveWall`` with ``cwall`` > 0)
   the two walls share the potential of the cell, and the current from one
   wall to the other crosses the cell as fluid current. Such corners have
   not been verified. ``onePhaseMHD`` checks the potential conditions at
   start-up and stops with a fatal error that gives the number of such cells
   and their patches. ``allowThinWallCorners true;`` in the ``onePhaseMHD``
   sub-dictionary of ``fvSolution`` lets the run continue with a warning. A
   cell with one such face and a face whose potential condition fixes a
   value other than ``fixedValue`` (e.g. ``electricallyCoupledMixed``) gives
   a warning only: this configuration has not been verified. A thin wall
   that ends on a ``fixedValue`` face of its wall cell, e.g. on a plane of
   antisymmetry of the potential, is connected to that face (verified on a
   half duct). The thin-wall conditions stop the run at convex corners.

   A cell with one thin-wall face and one insulating face (thin conducting
   Hartmann walls; insulating side walls, ``zeroGradient`` or
   ``thinConductiveWall`` with ``cwall uniform 0``) is the verified
   configuration. If two conducting walls meet at a corner, model them as
   solid regions. Do not move only the corner faces to an insulating patch
   to pass the check: the wall then ends before the corner, and its current
   returns through the fluid.

-------------------------------------------------------------------------------

.. rubric:: Validity of integralHartmann

* High Ha and high interaction parameter, so that the flow outside the
  layers is inviscid and inertialess, and a Hartmann layer much thinner than
  the wall-adjacent cell.
* Walls with a large normal field component. The layer conductance grows
  without bound as :math:`\mathbf{B}_0\cdot\hat{\mathbf{n}} \to 0`: on walls
  parallel to the field the flow rate was 99.4 % too low in a test. A
  practical limit is :math:`|\hat{\mathbf{B}}_0\cdot\hat{\mathbf{n}}|
  \gtrsim 0.3` (recommended after the October 2026 tests, not a verified
  threshold). At the first potential solution the condition warns once per
  patch about faces below this bound, and about faces where the Hartmann
  layer is thicker than the distance to the centre of the wall cell (a layer
  resolved by the mesh, which the model would add a second time). The run
  continues.
* The side walls (parallel to the field) still need a resolved side layer.
* With conducting walls, grade the mesh toward the Hartmann walls: 20 cells
  along :math:`\mathbf{B}_0` graded 10:1 gave errors within 0.35 % for
  :math:`c = 0.01` at Ha = 500-5000.
* The integral model has a bias of order :math:`1/\mathrm{Ha}`
  (about :math:`+2/\mathrm{Ha}` on the flow rate for insulating walls).
* On curved walls the thesis found an over-predicted velocity where
  :math:`\mathbf{B}_0\cdot\hat{\mathbf{n}}` is small, and the condition gave
  inaccurate results on a breeding-blanket slice where the field is mostly
  parallel to the walls.

-------------------------------------------------------------------------------

.. rubric:: Perfectly conducting and insulating walls

``zeroGradient`` gives :math:`\partial\phi/\partial n = 0`, i.e. no current
through a no-slip wall. At a wall where the velocity is not zero (``slip``),
it lets the current :math:`\sigma(\mathbf{u}\times\mathbf{B}_0)\cdot\hat{\mathbf{n}}`
through; ``thinConductiveWall`` with ``cwall uniform 0`` imposes
:math:`j_n = 0` there. A slip wall that stands for an unresolved Hartmann
layer needs ``integralHartmann`` instead, also when the wall itself is
insulating. ``fixedValue`` fixes the wall potential. A perfect
conductor is an equipotential surface, but its potential is in general not
known in advance; ``fixedValue`` is correct only when the level is known, for
example by symmetry, as for the Hartmann walls of Hunt's flow
(``2D_HuntFlow``). An explicit wall with a very high conductivity is the
general alternative.

When no potential patch fixes a value (all walls ``zeroGradient``, thin-wall
or ``integralHartmann``), the potential needs a reference:
``PotRefCell`` and ``PotRefValue`` in the ``onePhaseMHD`` sub-dictionary of
``fvSolution`` (the solver stops with a message that says so if they are
missing). The reference cell then collects any net current through the
boundary (:ref:`usersguide_MHD_formulation`).
