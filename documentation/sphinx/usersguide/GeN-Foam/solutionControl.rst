.. _solutionControlGF:


Solution Control
================

Solution control is mostly achived using the ``controlDict``, which is in GeN-Foam an extended version of the one that is normally used in other OpenFOAM solvers. 

The *controlDict* dictionary
----------------------------

The ``controlDict`` file, located in the ``system/`` directory, is the central configuration dictionary for controlling the execution of any OpenFOAM-based solver, including foamForNuclear applications such as GeN-Foam. It defines global simulation parameters, time control, output settings, and optional function objects.


Purpose
~~~~~~~

The ``controlDict`` governs:

- **Simulation time control**: Start and end times, time-step size, and write intervals.
- **Output management**: How often results are written to disk and in which format.
- **Function objects**: Post-processing utilities executed during the run (see :ref:`postProcessing <postProcessing>`).


Typical Entries
~~~~~~~~~~~~~~~

A standard ``controlDict`` includes the following keys:

.. list-table::
   :header-rows: 1
   :widths: 25 75

   * - Entry
     - Description
   * - ``application``
     - Name of the solver to run (e.g., ``Gen-Foam``).
   * - ``startFrom``
     - How the simulation starts: ``startTime``, ``latestTime``, or ``firstTime``.
   * - ``startTime``
     - Initial simulation time.
   * - ``stopAt``
     - When to stop: ``endTime`` or ``writeNow``.
   * - ``endTime``
     - Final simulation time.
   * - ``deltaT``
     - Time-step size.
   * - ``writeControl``
     - Controls output frequency: ``timeStep``, ``runTime``, or ``adjustableRunTime``.
   * - ``writeInterval``
     - Interval for writing results.
   * - ``purgeWrite``
     - Number of old time directories to keep.
   * - ``functions``
     - Subdictionary for function objects (e.g., probes, field sampling).


The *controlDict* extensions
----------------------------

Compared to a standard OpenFOAM controlDict, it includes
several  specialized keywords including:

.. list-table::
   :header-rows: 1
   :widths: 25 75

   * - Entry
     - Description
   * - ``adjustTimeStep``
     - Whether or not to adjust the time step based on the conditions below.
   * - ``maxDeltaT``
     - Largest time step [s]: upper limit of the time step proposed by each
       region solver.
   * - ``maxCo``
     - Courant number that sets the time step of the single-phase fluid
       solvers onePhase (with the interstitial velocity) and rhoPimpleFoam,
       with ``adjustTimeStep true``. Default 1. The time step grows by at
       most a factor 1.2 per step (see
       :ref:`userguide_thermalhydraulics_timeStep`).
   * - ``maxPowerVariation``
     - Maximum relative power increment in a time step. The neutronics
       applies it in transients only: from the second time step of a run
       (start or restart) on, the power change over each time step limits
       the next one; the second time step itself can be 1.2 times the
       first.
   * - ``maxCoTwoPhase``
     - Maximum Courant number for two-phase flow solvers.
   * - ``marginToPhaseChange``
     - Temperature margin before triggering phase change. 
   * - ``useStoredDeltaT``
     - With ``adjustTimeStep true``: if ``true``, a run whose start time has a stored time step (*uniform/time*, i.e. a time written by a previous run) starts with that step. By default (``false``) the first step is the smaller of the stored step and ``deltaT``, so that a transient started from a steady state begins with the small ``deltaT``. Set it to ``true`` to continue an interrupted transient with its own time-step sequence. (Without ``adjustTimeStep`` every run uses ``deltaT``.)
   * - ``writeContinuityErrors``
     - Write the continuity error ``contErr`` of the fluid of the
       porous-medium solvers. Default ``false``; onePhase writes it also with
       ``writeRestartFields``.
   * - ``includeKineticEnergy``
     - Include the kinetic energy in the energy equation of onePhase.
       Default ``true``.
   * - ``writeRestartFields``
     - Write, at each write time, the thermal-hydraulic state that a restart reads back besides the usual fields (fluxes; for the onePhase solver also the energy and the continuity error, see its documentation). With it, a onePhase restart continues the interrupted run exactly (``writePrecision 17`` and ``timePrecision 17``, also in binary format, and ``useStoredDeltaT true``). Default ``true``.

An additional option for mesh manipulation called ``removeBaffles``. This allows to select the physics that require the creation of a ghost mesh without baffles. This ghost mesh allows for better mesh-to-mesh projections between different physics. 

Example:

.. code :: cpp

    // In system/controlDict

    removeBaffles
    {
        fluidRegion     true;
    }

.. warning ::
    The parallel execution of the removeBaffles option is not fully tested. The user is encouraged to verify the correctness of the projection process. 


Example controlDict
~~~~~~~~~~~~~~~~~~~

Relatively complete examples of *controlDict* for single-phase flow can be found in
`2D_FFTF <https://gitlab.com/foamForNuclear/foamForNuclear/-/tree/master/tutorials/verificationAndValidation/validation/thermalHydraulics/2D_FFTF/rootCase/system/controlDict>`_
and
`3D_SmallESFR <https://gitlab.com/foamForNuclear/foamForNuclear/-/tree/master/tutorials/reactorCases/3D_SmallESFR/system/controlDict>`_,
while an explanation of the two-phase flow options can be found in
`1D_boiling <https://gitlab.com/foamForNuclear/foamForNuclear/-/tree/master/tutorials/featureCases/1D_boiling/system/controlDict>`_.

The example for the 2D_FFTF tutorial is reported below with a reduced number of function objects.

.. code-block:: foam

    //- General

    application         GeN-Foam;

    startFrom           latestTime; // startTime;

    // startTime           0;

    stopAt              endTime;

    endTime             100;

    deltaT              0.001;

    writeControl        adjustableRunTime;

    writeInterval       100;

    purgeWrite          0;

    writeFormat         ascii;

    writePrecision      7;

    writeCompression    false;

    timeFormat          general;

    timePrecision       8;

    runTimeModifiable   true;


    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    //- Solution control

    adjustTimeStep      true;

    maxDeltaT           2;

    maxCo               500;

    maxPowerVariation   0.025;

    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    //- Mesh control

    // removeBaffles   true;

    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    //- Field write options

    writeContinuityErrors true;

    removeBaffles
    {
        // fluidRegion     1;
        // neutroRegion    0;
    }

    // ************************************************************************* //

    functions
    {
        mFlowPrimary
        {
            type            massFlow;
            libs            ( "libfieldFunctionObjects.so" );
            log             true;
            writeFields     false;
            region          "fluidRegion";
            regionType      faceZone;
            regionName      "pumpMiddleCutPrimary";
            alphaRhoPhiName "alphaRhoPhi";
            scaleFactor     180;
        }
        TCoreInlet
        {
            type            TBulk;
            libs            ( "libfieldFunctionObjects.so" );
            log             true;
            writeFields     false;
            region          "fluidRegion";
            regionType      faceZone;
            regionName      "coreInlet";
            thermoName      "thermophysicalProperties";
            alphaRhoPhiName "alphaRhoPhi";
        }
    }

//-






