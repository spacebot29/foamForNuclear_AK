.. _usersguide_corrosion:

Corrosion
=========

The ``corrosion`` model computes the growth of the waterside oxide (ZrO\ :sub:`2`)
on the outer surface of Zircaloy cladding. The oxide matters for two reasons:

* it is a thermal resistance between the cladding metal and the coolant: as it
  grows, the metal/oxide interface becomes hotter, which in turn speeds up the
  oxidation;
* the oxidation reaction Zr + 2 H\ :sub:`2`\ O → ZrO\ :sub:`2` + 2 H\ :sub:`2`
  releases hydrogen, a fraction of which enters the cladding (see
  :ref:`hydrogenTransport`).

The oxide thickness is stored in the face field ``oxideThickness`` (m); only
its values on the corroding patches are used. The cladding mesh is not
changed: the oxide is a thin layer on the patch, not a meshed region.

-------------------------------------------------------------------------------

.. rubric:: Selection in ``solverDict``

``corrosion`` holds one dictionary per corroding patch, named after the patch
(like ``boundaryField``); ``type`` selects the patch model:

.. code-block:: cpp

   corrosion
   {
       cladOuter
       {
           type                oxideLayer;
           kinetics            EpriKwuCe;

           // Optional, default Kingery
           oxideConductivity   MATPRO;
       }
   }

A model with inputs is given as a dictionary with ``type``:

.. code-block:: cpp

   kinetics            { type EpriSli; highT BakerJust; Li 2.2; Sn 1.3; Fe 50; }
   oxideConductivity   { type constant; k 1.5; }

Without a ``corrosion`` dictionary (or with ``corrosion none;``) no oxide is
computed and an oxide read from ``oxideThickness`` has no effect. For a fixed
oxide layer, e.g. a pre-oxidised rod, use ``oxideLayer`` with
``kinetics none;``: the thickness of the start time is kept and its thermal
resistance applied.

The former layout (``corrosion { type byPatch; patches { ... } }`` with
``ZircaloyOuterCorrosion`` and ``oxidationKinetics { type "<lowT>|<highT>"; }``)
is still read, with a deprecation warning that prints the new input.

-------------------------------------------------------------------------------

.. rubric:: What happens in each outer iteration

For each patch listed in ``corrosion``, ``oxideLayer``:

#. computes the heat transfer coefficient of the oxide layer from its thickness
   and conductivity, counting the metal consumed by oxidation (one unit of
   metal thickness becomes 1.56 units of oxide for Zircaloy, the
   Pilling–Bedworth ratio given by the kinetics model);
#. passes it to the ``resistiveLayer`` boundary condition of the conductivity
   ``k`` on the patch, so that the oxide resistance enters the thermal
   solution. The model installs this condition itself: no ``0/k`` file is
   needed;
#. computes the metal/oxide interface temperature and advances the oxide
   thickness with the selected kinetics.

The temperature boundary condition on the patch is therefore the temperature
of the outer oxide surface (coolant side). With ``fixedTemperature`` on that
patch the oxide resistance is counted once, through ``k``.

The oxide thickness is relaxed with the ``oxideThickness`` relaxation factor of
``fvSolution`` if one is given.

-------------------------------------------------------------------------------

.. rubric:: Oxidation kinetics

``kinetics`` selects a low-temperature model for normal operation, with its
option ``highT`` naming the high-temperature model for accidents (default
``CathcartPawelPraterCourtright``, best estimate, printed in the log; set
``BakerJust`` for 10 CFR 50 Appendix K analyses). Below the upper limit of the
low-temperature model only that model is used; above it both are evaluated
and the larger oxide thickness is kept. A high-temperature model can also be
selected alone; it is then used at all temperatures.

.. list-table::
   :header-rows: 1
   :widths: 35 20 45

   * - Model
     - Range
     - Notes
   * - ``EpriKwuCe``
     - 500–673 K
     - cubic then linear growth; depends on the fast flux
   * - ``EpriSli``
     - 500–673 K
     - needs ``Li`` (ppm), ``Sn`` (wt.%), ``Fe`` (%); uses the heat flux
       through the oxide; the effect of hydrogen in the cladding is not
       included
   * - ``MatproCorrosPwr``, ``MatproCorrosBwr``
     - 523–673 K
     - cubic then linear growth
   * - ``BakerJust``, ``CathcartPawelPraterCourtright``,
       ``LeistikovPraterCourtright``
     - above 673 K
     - parabolic growth

-------------------------------------------------------------------------------

.. rubric:: Oxide thermal conductivity

``oxideConductivity`` selects the conductivity of the oxide layer (a word, or
a dictionary with ``type`` for ``constant``):

* ``Kingery`` (default): cubic fit of the older MATPRO version to Kingery's
  data, about 2.0 W/m/K at 600 K;
* ``MATPRO``: linear fit for black oxide, about 0.94 W/m/K at 600 K; it gives a
  hotter interface and a thicker oxide (about 10% after 1000 days in the
  ``fixedInnerHeatFlux`` verification case);
* ``constant``: a fixed value, keyword ``k`` (W/m/K).

-------------------------------------------------------------------------------

.. rubric:: Hydrogen pickup

To send part of the hydrogen released by the oxidation into the cladding, use
the ``oxidePickupFraction`` condition for ``Css`` on the corroding patch
(``pickupFraction``, default 0.15) together with the ``HNGD`` hydrogen solver;
see :ref:`hydrogenTransport`.

-------------------------------------------------------------------------------

.. rubric:: Verification

The cases in ``tutorials/offbeat/Verification/corrosion`` compare the oxide
thickness with references that integrate the same rate equations (fixed
interface temperature, imposed heat flux, the four low-temperature and the
three high-temperature models); see :ref:`offbeat_verification`.

-------------------------------------------------------------------------------

Class Reference
---------------

.. toctree::
   :maxdepth: 1
   :glob:

   ../../../../../cppapi/generated/offbeatLib/corrosion/*
   ../../../../../cppapi/generated/offbeatLib/corrosion/corrosionModel/*
   ../../../../../cppapi/generated/offbeatLib/corrosion/corrosionModel/oxidationKineticsModel/*
   ../../../../../cppapi/generated/offbeatLib/corrosion/corrosionModel/oxideConductivityModel/*
