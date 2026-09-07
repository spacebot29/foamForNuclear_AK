.. _userguide_thermalhydraulics_turbulenceProperties:

The *turbulenceProperties* dictionary
-------------------------------------

*turbulenceProperties* is a standard OpenFOAM dictionary used to define the
turbulence model or models. For imported solvers such as
:ref:`rhoPimpleFoam <rhoPimpleFoam>`, the commonly available turbulence models
can be used. For solvers that support one- or two-phase porous-medium
capabilities (:ref:`onePhase <onePhase>`, :ref:`onePhaseLegacy <onePhaseLegacy>`,
and :ref:`twoPhase <twoPhase>`), foamForNuclear provides the models described
below.

When porous zones are present in a one-phase simulation, using *porousKEpsilon*
is recommended (see :ref:`porousKEpsilon <porousKEpsilon>`). The Lahey model
(see :ref:`LaheyKEpsilon <LaheyKEpsilon>`) and the mixture model (see
:ref:`mixtureKEpsilon <mixtureKEpsilon>`) can be used for clear-fluid
simulations or for simulations combining clear-fluid and porous-medium regions.
These models are suitable for strongly advective two-phase flow scenarios in
which turbulent mixing may be neglected.

In addition, a simple extension of the *porousKEpsilon* model has been
implemented. It corrects the turbulent intensity using a term proportional to
the fraction of the other phase (see
:ref:`porousKEpsilon2PhaseCorrected <porousKEpsilon2PhaseCorrected>`).


.. raw:: html

   <br><br>


.. note ::
  Multiphase simulations require a ``turbulenceProperties`` dictionary for every phase (e.g., ``turbulenceProperties.liquid`` and ``turbulenceProperties.vapour``).