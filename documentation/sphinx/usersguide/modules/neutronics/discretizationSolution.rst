.. _userguide_neutronics_numerics:

Numerics: discretisation and solution
=====================================

The neutronics equations are discretised with the finite-volume schemes of
``system/<region>/fvSchemes`` and solved with the linear solvers of
``system/<region>/fvSolution``. The iteration between energy groups and
precursors is controlled by the sub-dictionary ``neutronTransport`` of
*fvSolution*, and the time step by ``system/controlDict``.

-------------------------------------------------------------------------------

Linear solvers (*fvSolution*, ``solvers``)
------------------------------------------

Each matrix below needs an entry in ``solvers``, usually through a regular
expression.

.. list-table::
   :widths: 30 30 40
   :header-rows: 1

   * - Matrix
     - Solver
     - Properties
   * - ``fluxStar<g>``
     - diffusion, SP3
     - symmetric (PCG, GAMG)
   * - ``fluxStar2<g>`` (``fluxStar2nd<g>`` with 21 or more groups)
     - SP3
     - symmetric
   * - ``angularFlux_<g>_d<d>``
     - SN
     - asymmetric (PBiCGStab)
   * - ``prec<k>``
     - diffusion, SP3, SN; solid fuel
     - diagonal
   * - ``precStar<k>``
     - diffusion, SP3, SN; liquid fuel
     - asymmetric (convection)
   * - ``precPKStar<k>``
     - PK, liquid fuel
     - asymmetric
   * - ``adjointFluxStar<g>``
     - adjoint
     - symmetric
   * - ``adjointPrec<k>``, ``adjointPrecStar<k>``
     - adjoint; solid, liquid fuel
     - diagonal, asymmetric

Entries that cover all solvers:

.. code-block:: cpp

   solvers
   {
       "flux.*|adjointFlux.*"
       {
           solver          PCG;
           preconditioner  DIC;
           tolerance       1e-6;
           relTol          1e-3;
       }
       "prec.*|adjointPrec.*"          // also matches precStar and precPKStar
       {
           solver          PBiCGStab;
           preconditioner  DILU;
           tolerance       1e-6;
           relTol          1e-3;
       }
       "angularFlux.*"
       {
           solver          PBiCGStab;
           preconditioner  DILU;
           tolerance       1e-7;
           relTol          1e-1;
       }
   }

The tutorials use the patterns ``"flux.*|adjoint_flux.*"`` and
``"prec.*|precStar.*|adjoint_prec.*"``; ``adjoint_flux.*`` and
``adjoint_prec.*`` match no field of the adjoint solver, which needs
``adjointFlux.*`` and ``adjointPrec.*``.

-------------------------------------------------------------------------------

Iterations (*fvSolution*, ``neutronTransport``)
-----------------------------------------------

The sub-dictionary ``neutronTransport`` is required by diffusion, SP3, SN,
adjoint and liquid-fuel point kinetics; solid-fuel point kinetics does not read
it. All entries are optional.

.. list-table::
   :widths: 27 9 10 18 36
   :header-rows: 1

   * - Keyword
     - Type
     - Default
     - Solvers
     - Meaning
   * - ``neutronIterationResidual``
     - scalar
     - 1e-5
     - all five
     - the sweeps over groups and precursors stop when the largest initial
       residual of the equations of a sweep is below this value (PK liquid
       fuel: residual of the precursor equations)
   * - ``maxNeutronIterations``
     - integer
     - 10
     - all five
     - maximum number of sweeps per call. In transient mode the first call
       of a run that stops at this limit with the residual above
       ``neutronIterationResidual`` prints a warning (diffusion, SP3, SN:
       solver, region, time, sweeps, residual; later calls that stop there
       show it only in their ``neutroResidual`` lines; PK liquid fuel: one
       line at each later call)
   * - ``integralPredictor``
     - bool
     - ``false``
     - diffusion, SP3
     - before the sweeps, rescales the fluxes so that their integral over the
       region is that predicted by an integral neutron balance (transient
       only; SP3: balance of the scalar fluxes, both moments rescaled)
   * - ``implicitPredictor``
     - bool
     - ``false``
     - diffusion, SP3
     - before the sweeps, solves in each cell the coupled group balance with
       the leakage of the previous iterate (transient only; not to be used
       with SP3, see :ref:`limitations <userguide_neutronics_limitations>`)
   * - ``aitkenAcceleration``
     - bool
     - ``false``
     - diffusion, SP3
     - Aitken extrapolation of the group flux integrals over three successive
       sweeps, applied when the ratio of successive changes is below 0.975
       (transient only). SP3 extrapolates the integrals of the zeroth moments
       and scales both moments of the group.
   * - ``aitkenAccelerationEigenvalue``
     - bool
     - ``false``
     - SN
     - Aitken extrapolation of :math:`k_\mathrm{eff}` over three successive
       eigenvalue iterations, applied when the ratio of successive changes is
       below 0.95
   * - ``innToOutTolerance``
     - scalar
     - 0.01
     - SN
     - the inner iterations of a group stop when their residual is below this
       value times the outer residual
   * - ``maxInnerIter``
     - integer
     - 3
     - SN
     - maximum number of inner iterations per group

In eigenvalue mode each call makes one sweep, whatever these values.
``integralPredictor``, ``implicitPredictor`` and ``aitkenAcceleration`` have
no effect there. ``ROMAcceleration``, written by the Python API, is not read
(``true`` gives a warning at start-up).
SN is not accelerated in transient mode: in a 5-step SN transient of
``3D_SmallESFR`` with ``neutronIterationResidual 1e-6``, every time step
stopped at the limit of 50 sweeps with a residual between
:math:`1.5 \times 10^{-3}` and :math:`2.8 \times 10^{-3}`.

Example (tutorial ``reactorCases/3D_SmallESFR``):

.. code-block:: cpp

   neutronTransport
   {
       integralPredictor           false;
       implicitPredictor           false;
       aitkenAcceleration          false;
       neutronIterationResidual    1e-6;
       maxNeutronIterations        50;
   }

Diffusion, SP3 and adjoint solve each group equation once per sweep (SP3:
each of its two moments). The largest initial residual of these solves is the
residual of the sweep (``neutroResidual`` line, compared with
``neutronIterationResidual``). The residual passed to a coupling loop of
``regionsDict`` (compared with its ``maxResidual``) is the largest residual of
all the sweeps of the call, in general that of the first sweep, which measures
how far the flux of the previous call (time step or coupling iteration) is
from the equations of this call. SN does the same with the residuals of its
direction solves.

-------------------------------------------------------------------------------

Schemes (*fvSchemes*)
---------------------

All terms use the ``default`` entries of *fvSchemes*, except two named terms:

* ``div(phi_,precStar_)``: convection of the liquid-fuel precursors (spatial
  solvers and point kinetics). ``Gauss upwind`` is recommended; without an
  entry the ``default`` divergence scheme is used.
* ``div(facePhi_,angularFlux_)``: streaming term of SN. The tutorials use
  ``Gauss upwind``.

The names of the other terms are built from temporary fields (for example
``laplacian((D0|discFactor0),fluxStar0)``), so only ``default`` entries apply
to them. The tutorials use:

.. code-block:: cpp

   ddtSchemes            { default Euler; }
   gradSchemes           { default Gauss linear; }
   divSchemes
   {
       default                         Gauss linear;
       "div(phi_,precStar_)"           Gauss upwind;     // liquid fuel
       "div(facePhi_,angularFlux_)"    Gauss upwind;     // SN
   }
   laplacianSchemes      { default Gauss linear corrected; }
   interpolationSchemes  { default linear; }
   snGradSchemes         { default corrected; }

In eigenvalue mode the equations have no time derivative: the ``ddtSchemes``
entry is not used by the neutronics, and no old-time level of the fluxes and
precursors is stored or written (no files ``fluxStar<g>_0``, ``prec<k>_0`` or
``ddt0(...)`` with ``backward`` or ``CrankNicolson``). A transient that
starts from an eigenvalue result therefore starts from its fields alone: with
``backward`` the first time step takes them as both old-time levels. Earlier
versions multiplied the time derivatives by 0, which stored an old-time copy of
every flux and precursor field (for ``Godiva_SN``, of its 736 angular fluxes)
and, with ``backward``, gave the first step of such a transient the fluxes and
precursors of the last but one eigenvalue iteration as second old-time level.

-------------------------------------------------------------------------------

Time step (*controlDict*)
-------------------------

With ``adjustTimeStep true`` GeN-Foam takes the smallest time step proposed by
the region solvers. Each neutronics solver proposes

.. math::

   \Delta t_\mathrm{new} = \min\left( f\,\Delta t,\ \Delta t_\mathrm{max} \right),
   \qquad
   f = \min\left( \frac{m}{v},\ 1 + 0.1\,\frac{m}{v},\ 1.2 \right),
   \qquad
   v = \frac{|P - P_\mathrm{old}|}{P_\mathrm{old}}

where :math:`m` = ``maxPowerVariation`` (default 0.025, i.e. 2.5 % power
change per time step), :math:`\Delta t_\mathrm{max}` = ``maxDeltaT`` [s]
(default unlimited), :math:`P` the power at the end of the time step and
:math:`P_\mathrm{old}` the power at its beginning, before the first neutronics
solve of the step. Inside a coupling loop (``picardLoop``,
``picardLoopNoFluid``, FMU iterations) the later calls of a step keep
:math:`P_\mathrm{old}`, so that :math:`v` is the power change over the whole
step. In transients, in all solvers, from the second time step of a run on,
the power change over each time step limits the next one. After the first time
step of a run (a start, or a restart
such as a transient restarted at t = 200 s), whose :math:`P_\mathrm{old}` is
the power of the initial state before any solve, and at every step in
eigenvalue mode, where each call normalises the power to the target, the
neutronics proposes :math:`\Delta t_\mathrm{max}`. The time step of an
eigenvalue run then grows by 20 % per step (the largest growth GeN-Foam
allows) up to ``maxDeltaT`` and the limits of the other solvers. Each time
step of an eigenvalue run is one power iteration (one update of
:math:`k_\mathrm{eff}`), so ``deltaT``, ``endTime`` and these limits set the
number of iterations; ``adjustTimeStep false`` fixes it at ``endTime`` minus
the start time, divided by ``deltaT``.

Earlier versions also applied the power criterion after the first time step
of a run: SP3, SN, adjoint and point kinetics in every run, diffusion in runs
that do not start at t = 0. In eigenvalue runs this could cut the time step
after the first iteration by many orders of magnitude, so the same ``deltaT``
and ``endTime`` now give fewer iterations (stage steadyStateN of 3D_KIWI-B-4E
with the settings of those versions: 23 instead of 297). Check that
:math:`k_\mathrm{eff}` has converged, or set ``adjustTimeStep false``. In
transients the neutronics no longer limits the second time step, which can be
1.2 times the first whatever the power change in the first. A diffusion run
from t = 0 whose first time step is the ``deltaT`` of *controlDict* behaves
as before. With a shorter first time step (a smaller ``deltaT`` in
``0/uniform/time``) earlier versions skipped the criterion until the time
passed that ``deltaT``, and with a first time step that OpenFOAM lengthens to
reach a write time they applied it after that step; in both cases, from the
second time step on, the power change over each time step now limits the next
one.

-------------------------------------------------------------------------------

Log lines
---------

The spatial solvers print, at each call:

.. code-block:: text

   Solving neutronics
   Neutron iteration no:  0
   neutroResidual (neutroIter: 1): 3.2e-04
   power: 3.0006e+09
   Final neutroResidual at neutroIter no 1: 3.2e-04 - pow:3.0006e+09
   Target power = 3e+09
   keff_ previous = 1.0021
   keff_ = 1.0023

``power:`` is printed by diffusion and adjoint; the last three lines appear in
eigenvalue mode, where ``keff_`` is ``keff_ previous`` times ``power`` divided
by ``Target power`` (here :math:`1.0021 \times 1.0002 = 1.0023`). SP3 and SN
add ``after Aitken no: <n>`` to the ``neutroResidual`` line. The tool
``tools/residualsPlot`` and several ``Alltest`` scripts parse
``Final neutroResidual``, ``power:``, ``Target power =`` and ``keff_ =``; these
labels are kept stable. Point kinetics prints its own block
(:ref:`userguide_neutronics_pointKinetics`).
