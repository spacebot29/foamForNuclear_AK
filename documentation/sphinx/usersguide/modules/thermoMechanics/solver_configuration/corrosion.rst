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

.. code-block:: cpp

   corrosion
   {
       type    byPatch;

       patches
       {
           cladOuter
           {
               type    ZircaloyOuterCorrosion;

               oxidationKinetics
               {
                   type    "EPRI-KWU-CE|Cathcart-Pawel-Prater-Courtright";
               }

               // Optional, default Kingery
               oxideConductivity
               {
                   type    MATPRO;
               }
           }
       }
   }

Without a ``corrosion`` dictionary (or with ``corrosion none;``, formerly
``constant`` or ``fromLatestTime``) no oxide is computed and an oxide read from
``oxideThickness`` has no effect. For a fixed oxide layer, e.g. a pre-oxidised
rod, use ``ZircaloyOuterCorrosion`` with ``oxidationKinetics { type none; }``:
the thickness of the start time is kept and its thermal resistance applied.

-------------------------------------------------------------------------------

.. rubric:: What happens in each outer iteration

For each patch listed in ``patches``, ``ZircaloyOuterCorrosion``:

#. computes the heat transfer coefficient of the oxide layer from its thickness
   and conductivity, counting the metal consumed by oxidation (one unit of
   metal thickness becomes 1.56 units of oxide, the Pilling–Bedworth ratio);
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

The kinetics are selected as ``"<lowT>|<highT>"``: a low-temperature model for
normal operation and a high-temperature model for accidents. Below the upper
limit of the low-temperature model only that model is used; above it both are
evaluated and the larger oxide thickness is kept.

.. list-table::
   :header-rows: 1
   :widths: 35 20 45

   * - Model
     - Range
     - Notes
   * - ``EPRI-KWU-CE``
     - 500–673 K
     - cubic then linear growth; depends on the fast flux
   * - ``EPRI-SLI``
     - 500–673 K
     - needs ``Li`` (ppm), ``Sn`` (wt.%), ``Fe`` (%); uses the heat flux
       through the oxide; the effect of hydrogen in the cladding is not
       included
   * - ``MATPRO-CORROS-PWR``, ``MATPRO-CORROS-BWR``
     - 523–673 K
     - cubic then linear growth
   * - ``Baker-Just``, ``Cathcart-Pawel-Prater-Courtright``,
       ``Leistikov-Prater-Courtright``
     - above 673 K
     - parabolic growth

-------------------------------------------------------------------------------

.. rubric:: Oxide thermal conductivity

``oxideConductivity`` selects the conductivity of the oxide layer:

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
