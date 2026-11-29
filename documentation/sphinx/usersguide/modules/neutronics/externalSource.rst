.. _userguide_neutronics_externalSource:

The *externalSource* dictionary
===============================

An external neutron source is available in two solvers:

* ``diffusionNeutronics``: a source field per group, added to the group
  equations;
* ``pointKinetics`` with solid fuel: a source power in the power equation
  (subcritical systems driven by an accelerator).

In both, it is activated by ``externalSourceNeutronics true`` in
*neutronicsProperties*. SP3, SN and adjoint ignore the source without a
message. Liquid-fuel point kinetics leaves the source out of the power
equation; it still requires a valid ``externalSourceMode`` (the run stops
otherwise) and prints the source power and beam lines in its log, which then
do not describe the solution. ``constant/<region>/externalSource`` is optional
and holds the parameters of the source.

-------------------------------------------------------------------------------

Keywords
--------

.. list-table::
   :widths: 30 14 12 10 34
   :header-rows: 1

   * - Keyword
     - Type
     - Default
     - Unit
     - Read by, meaning
   * - ``externalSourceModulationTimeProfile``
     - time profile
     - absent (1)
     - \-
     - diffusion, and PK with ``externalSourceMode transient``: multiplier
       :math:`m(t)` of the source. Format:
       :ref:`timeProfile <timeProfile>`.
   * - ``externalSourceMode``
     - word
     - none
     - \-
     - PK: ``transient`` (modulation from the time profile) or
       ``powerMonitoring`` (modulation that keeps the power at its initial
       value). Required with ``externalSourceNeutronics true``.
   * - ``modulationFactor``
     - scalar
     - 0
     - 1/s
     - PK, ``powerMonitoring``: gain :math:`k_m` of the modulation
   * - ``powerModulationDelay``
     - scalar
     - 0
     - s
     - PK, ``powerMonitoring``: delay :math:`\tau` of the measured power
   * - ``nuSource``
     - scalar
     - 0
     - \-
     - PK: neutrons per source particle (beam diagnostics)
   * - ``beamEnergy``
     - scalar
     - 0
     - J
     - PK: energy per source particle (beam diagnostics)

Keywords that no code reads: ``isExternalSource`` (the source is activated by
``externalSourceNeutronics``) and ``externalSourceModulationNameFromFMU``
(use a time profile of type ``fmi``, below).

-------------------------------------------------------------------------------

Diffusion
---------

The source of group :math:`g` is the field ``externalSourceFlux<g>``
[1/(m\ :sup:`3` s)], read from the start time; the field
``defaultExternalSourceFlux`` gives the initial value and boundary conditions
of every group without its own file (default 0). The term
:math:`m(t)\,S_{\mathrm{ext},g}` is added to the right-hand side of the group
equation (see :ref:`userguide_neutronics_formulation`). The source fields are
written at write times when the source is active.

For a fixed-source calculation use ``eigenvalueNeutronics false`` and
``keff 1`` in *reactorState*. With ``ddtSchemes { default steadyState; }`` each
time step is a fixed-source iteration of the steady problem; with ``Euler`` the
run is a source-driven transient. The tutorial
``featureCases/2D_externalSourceDiffusion`` uses the first option, with
``defaultExternalSourceFlux`` and no *externalSource* file.

.. note::

   Known defect: the run accepts ``eigenvalueNeutronics true`` together with
   ``externalSourceNeutronics true``; the computed :math:`k_\mathrm{eff}` is
   then not an eigenvalue of the multiplying system.

-------------------------------------------------------------------------------

Point kinetics
--------------

The source power is :math:`S = \zeta P_f m`, set by the subcriticality
(``ksrc`` or ``subcriticalIndex`` in *reactorState*) and the modulation
:math:`m`. The equations, the two modes and the beam diagnostics are described
in :ref:`userguide_neutronics_pointKinetics`. Example (tutorial
``featureCases/2D_onePhaseAndSubcriticalPointKineticsCoupling``, with
``ksrc 0.98`` in *reactorState*):

.. code-block:: cpp

   externalSourceMode  transient;
   beamEnergy          1.28160e-10;    // J per proton (800 MeV)
   nuSource            15.5;           // neutrons per proton

   externalSourceModulationTimeProfile
   {
       type        table;
       startTime   1500000000;         // the table time is t - startTime
       table       table
       (
           ( 0    1 )
           ( 20   2 )
       );
   }

For ``powerMonitoring`` (values for illustration):

.. code-block:: cpp

   externalSourceMode    powerMonitoring;
   modulationFactor      0.5;      // 1/s
   powerModulationDelay  1.0;      // s

-------------------------------------------------------------------------------

Source modulation from an FMU
-----------------------------

In a co-simulation through an FMU (:doc:`FMU coupling <../../fmu>`), the modulation can be received
from another model with a time profile of type ``fmi``:

.. code-block:: cpp

   externalSourceModulationTimeProfile
   {
       type            fmi;
       nameFromFMU     gfExternalSourceMod;    // name of the FMU input
       initialValue    1;
   }

``initialValue`` is the value used before the first exchange; its default is
0, which switches the source off until the FMU sends a value. With
``type fmi`` and no ``nameFromFMU`` the profile is invalid and the modulation
stays 1, without a message. For point kinetics, use
``externalSourceMode transient``.
