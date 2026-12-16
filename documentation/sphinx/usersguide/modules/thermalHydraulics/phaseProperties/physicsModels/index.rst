.. _modules_thermalHydraulics_porousMedium_physicsModels:

The *physicsModels* sub-dictionary
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The *physicsModels* sub-dictionary is used in one-phase simulations to define the models that describe the effect of the structure on the fluid flow. Two types of models are defined, both required: drag models in the ``dragModels`` sub-dictionary and heat transfer models in the ``heatTransferModels`` sub-dictionary. Each of these two sub-dictionaries consists of a series of other sub-dictionaries whose entries are applied to the cell zones named by their keys (several zones separated by ``:``). For both the drag models and the heat transfer models, three options exist:

- ``type constant`` with the keyword ``value``: the Darcy friction factor for drag, the heat-transfer coefficient in W/(m\ :sup:`2` K) for heat transfer.
- A correlation, selected with ``type`` (list below).
- ``type byRegime``, with a model for every regime of a :ref:`regime map <modules_thermalHydraulics_porousMedium_regimeMapModels>`.

For drag, a zone dictionary can instead give a directional drag, with the
sub-dictionaries ``localX``, ``localY`` and/or ``localZ`` (each with one of the
three options above) for the axes of the local frame of the zone (see
:ref:`structureProperties <modules_thermalHydraulics_porousMedium_structureProperties>`).
A direction without a sub-dictionary has no drag. A zone dictionary with
neither ``type`` nor any of ``localX``, ``localY``, ``localZ`` stops the run.

Conventions of the fluid-structure models (details on the pages
:ref:`FSDragCoefficientModel <FSDragCoefficientModel>`,
:ref:`FSDragFactor <FSDragFactor>` and :ref:`FSPair <FSPair>`):

- Every drag correlation returns the Darcy friction factor :math:`f`. The drag
  per unit volume is :math:`K_d \mathbf{U}` with
  :math:`K_d = (1-\alpha_s)\,\rho\,\max(|\mathbf{U}|, U_\mathrm{min})\,f/(2 D_h)`,
  :math:`\mathbf{U}` the interstitial velocity, :math:`\alpha_s` the
  structure volume fraction and :math:`D_h` the ``Dh`` of the zone.
- The Reynolds number is :math:`Re = |\mathbf{U}| D_h/\nu`, limited from
  below by ``residualFluidStructureRe`` (top level of *phaseProperties*,
  default 10). The correlations of ``localX``, ``localY``, ``localZ`` use the
  Reynolds number of their axis, built with the magnitude of the velocity
  component along it (and *localDhAnisotropy*).
- The heat-transfer correlations give :math:`h = Nu\,\kappa/D_h`.
- ``minMagU`` (:math:`U_\mathrm{min}`, m/s, default 0) and ``minKdFS`` (lower
  limit of each diagonal component of :math:`K_d`, default 0) are read from
  the ``PIMPLE`` dictionary of *fvSolution*.
- No correlation checks its validity range.

The drag correlations are ``ReynoldsPower``, ``Churchill``, ``Colebrook``,
``Engel``, ``modifiedEngel``, ``Rehme``, ``NoKazimi`` and ``BaxiDalleDonne``;
the single-phase heat-transfer correlations are ``NusseltReynoldsPrandtlPower``,
``NusseltAndWall`` and ``NusseltWallAndHfromFMU``.

Available run-time selection models include:

.. toctree::
   :maxdepth: 1

   Fluid-structure drag models <../../../../../cppapi/generated/porousMediaModels/physicsModels/dragModels/FSDragCoefficientModels/FSDragCoefficientModel>
   Fluid-structure heat transfer models <../../../../../cppapi/generated/porousMediaModels/physicsModels/heatTransferModels/FSHeatTransferCoefficientModels/FSHeatTransferCoefficientModel>

.. raw:: html

   <div style="margin-top: 1.5em;"></div>


Two examples of dictionaries are reported below. 

.. code :: cpp
   
   physicsModels
   {
      dragModels
      {
         "diagrid:axialReflector:radialReflector:follower:controlRod:innerCore:outerCore"
         {
               type    ReynoldsPower;
               coeff   0.687;
               exp     -0.25;
         }
         "heatExchanger"
         {
               type    constant;
               value   0.05;     // Darcy friction factor
         }
      }

      heatTransferModels
      {
         "diagrid:axialReflector:radialReflector:follower:controlRod:innerCore:outerCore"
         {
               type        byRegime;
               regimeMap   "lamTurb";

               "laminar"
               {
                  // Nu = const + coeff * Re^expRe * Pr^expPr
                  type    NusseltReynoldsPrandtlPower;
                  const   4;
                  coeff   0;
                  expRe   0;
                  expPr   0;
               }
               "turbulent"
               {
                  type    NusseltReynoldsPrandtlPower;
                  const   4.82;
                  coeff   0.0185;
                  expRe   0.827;
                  expPr   0.827;
               }
         }
         "heatExchanger"
         {
               type    constant;
               value   5000;     // W/(m2 K)
         }
      }
   }


.. code :: cpp

    physicsModels
    {
        dragModels
        {
            [nameOfCellZone]
            {
                localX
                {
                    type    ReynoldsPower;
                    coeff   1.84;
                    exp     -0.2;
                }
                localY
                {
                    type    ReynoldsPower;
                    coeff   1.84;
                    exp     -0.2;
                }
                localZ
                {
                    type    ReynoldsPower;
                    coeff   0.184;
                    exp     -0.2;
                }

            }
        }
    }



.. note::

    Anisotropic pressure drops are set with three correlations for the three
    local axes. Each uses the Reynolds number of its axis; the hydraulic
    diameter in that Reynolds number can be scaled per axis with
    *localDhAnisotropy* (see :ref:`the structureProperties sub-dictionary
    <modules_thermalHydraulics_porousMedium_structureProperties>`), while the
    factor :math:`1/D_h` of the drag keeps the ``Dh`` of the zone.
