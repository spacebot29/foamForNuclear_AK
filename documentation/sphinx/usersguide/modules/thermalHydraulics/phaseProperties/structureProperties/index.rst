.. _modules_thermalHydraulics_porousMedium_structureProperties:

The *structureProperties* sub-dictionary
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

A coarse-mesh porous-medium treatment  implies that the cell zone is
modeled without resolving the sub-scale structure (e.g., the fuel rods or the
heat exchanger tubes). This means that dedicated models are needed to describe their behavior. foamForNuclear allows
modeling simultaneously in the same region both a "passive
structure" and a "power model" . Passive
structures are simply modeled as a heat capacity and they can be used for
instance to model assembly wrappers or reflector structures. In essence, the
fluid will interact cell-by-cell with these passive structures: they will take
energy from the fluid if the temperature of the fluid is higher than that of the
surface of the structure, and vice versa. Power models are more complex and are typically used to model components that produce power (either nuclear or electrical).  An example of a power model is the
nuclearFuelPin, which can be used to model a standard pin-type fuel. This power
model is capable of getting the power density from neutronics, solving a 1-D
model for heat transfer in the fuel, and giving back to the fluid the
temperature at the surface of the cladding. The fluid will then be capable of
calculating the heat transfer with the fuel based on the cladding surface
temperature and the Nusselt number. The equations of each power model as
coded, the power it reads and per which volume, its coupling to the fluid
and to the neutronics, and what it reads at a restart are on the page
:ref:`userguide_thermalhydraulics_powerModels`.

The *structureProperties* sub-dictionary consists of a series of
sub-dictionaries whose entries are applied to the cell zones named by their
keys. If several cell zones share the same properties, their names can be
grouped in one key with a colon as separator (``"zoneA:zoneB"``). Cells of no
listed zone have no structure: volume fraction 0 and hydraulic diameter
:math:`10^{-15}` m. The class and all its entries are described on the page
:ref:`structure <structure>`.

Possible keys include:

.. list-table::
   :header-rows: 1
   :widths: 25 15 60

   * - Entry
     - Mandatory
     - Description
   * - ``volumeFraction``
     - Y
     - Volume fraction occupied by the structure. Not read (and not needed)
       when the field ``alpha.structure`` is in the start time.
   * - ``Dh``
     - Y
     - Hydraulic diameter of the structure [m], used in the Reynolds number
       and in the drag and heat-transfer coefficients.
   * - ``localX`` and ``localZ``
     - N
     - X and Z axes of the local frame, in global coordinates. Default
       (1 0 0) and (0 0 1). Local Y is computed with the right-hand rule. If
       only one is given, the other is made orthogonal to it.
   * - ``localDhAnisotropy``
     - N
     - Factors (local frame) of ``Dh`` in the three directional Reynolds
       numbers used by the drag models of ``localX``, ``localY`` and
       ``localZ``. Default (1 1 1). They do not change the ``Dh`` of the
       drag, of the isotropic Reynolds number or of the heat transfer, and
       have no effect on an isotropic drag (``type``). A component 0 sets that
       Reynolds number to its floor (``residualFluidStructureRe``, default
       10).
   * - ``localTortuosity``
     - N
     - Tortuosity of the porous structure (in this cellZone) expressed in the local reference frame. This vector quantifies the deformation of diffusion lines (i.e. the path along which a quantity diffuses) for each of the three local axes. This only impacts the diffusion of heat and momentum, not their advection. For example, for a fluid in a bundle of pins, the tortuosity will be 1 along the bundle axis and less than 1 for directions transversal to the bundle axis. Defaults to (1 1 1).
   * - ``powerModel``
     - N
     - See :doc:`../../../../../cppapi/generated/porousMediaModels/phaseModels/structureModels/powerModels/powerModel`
       (entries) and :ref:`userguide_thermalhydraulics_powerModels`
       (equations)
   * - ``passiveProperties``
     - N
     - Properties of the passive structure: ``volumetricArea`` [m\ :sup:`2`/m\ :sup:`3`], either ``rho`` [kg/m\ :sup:`3`] and ``Cp`` [J/(kg K)] or ``rhoCp`` [J/(m\ :sup:`3` K)], ``volumeFraction`` (if different from that of the zone), ``T`` (initial temperature [K], not read when ``T.passiveStructure`` is in the start time).
   * - ``pump``
     - N
     - Momentum source of the zone, see :ref:`pump <pump>`.

The entry ``heatExchangers`` at the top level of *structureProperties* (beside
the zone dictionaries) defines heat exchangers between zones, see
:ref:`heatExchanger <heatExchanger>`.

.. toctree::
   :maxdepth: 1
   :hidden:

   ../../../../../cppapi/generated/porousMediaModels/phaseModels/structureModels/powerModels/powerModel

Two examples of *structureProperties* dictionaries are reported below. *diagrid*, *axialReflector*, etc. are name of cell zones. 

.. code :: cpp

    structureProperties
    {
        "diagrid:axialReflector:radialReflector:follower:controlRod"
        {
            volumeFraction      0.718520968;
            Dh                  0.00365; //hydraulic diameter

            passiveProperties 
            {
                volumetricArea  5;
                rhoCp           4.8e6;
                T               668;
            }

        }

        "innerCore"
        {
            volumeFraction      0.718520968;
            Dh                  0.00365;

            powerModel 
            {
                type                nuclearFuelPin;

                cellPowerDensity    0;  //- fields on disk have priority, if they
                                        //  are not found, this value is used
                fuelInnerRadius     0.0012;
                fuelOuterRadius     0.004715;
                cladInnerRadius     0.004865;
                cladOuterRadius     0.005365;
                fuelMeshSize        30;
                cladMeshSize        5;
                fuelRho             10480;
                fuelCp              250;
                cladRho             7500;
                cladCp              500;
                gapH                3000;
                fuelK               3;
                cladK               20;
                fuelT               668;
                cladT               668;
            }

            passiveProperties // these are the properties of the metallic wrappers
            {
                volumetricArea  5;
                rhoCp           4.8e6;
                T               668;
            }

        }
    }


.. code :: cpp

    structureProperties
    {
        "lowIn:topIn"
        {
            volumeFraction  0.523128;
            Dh              0.005469;
            localTortuosity (0.6366197724 0.6366197724 1.0);
            localDhAnisotropy     (1 1 1);
            localX       (1 0 0);
            localZ       (0 0 1);

            powerModel
            {
                type            heatedPin;
                innerRadius     0;
                outerRadius     0.003;
                k               20;
                meshSize        6;
                T               653.15;
                Cp              500;
                rho             7700;
                powerDensity    7.5e8;  //- W/m3 of pin; not read when the
                                        //  field powerDensity.heatedPin is in
                                        //  the start time (2D_KNS37-L22 gives
                                        //  its axial profile there)

                powerOffCriterionModel
                {
                    type            timeThreshold;
                    time            12.475;
                }
            }
        }

    }



.. note::

    Anisotropic pressure drops are set with three correlations for the three
    local axes (``localX``, ``localY``, ``localZ`` in the drag dictionary of the
    zone, see :ref:`the physicsModels sub-dictionary
    <modules_thermalHydraulics_porousMedium_physicsModels>`). Each correlation
    uses the Reynolds number of its axis, built with the velocity component
    along the axis and :math:`a_i D_h`, with :math:`a_i` the component of
    *localDhAnisotropy*. The factor :math:`1/D_h` of the drag keeps the scalar
    ``Dh``, so *localDhAnisotropy* changes the drag only through the friction
    factor. A component 0 sets that Reynolds number to its floor (10 by
    default), so that the correlation of that axis is evaluated at Re = 10
    whatever the velocity. With a laminar-type correlation this gives a large
    friction factor, which can be used to block the cross flow.
    *localDhAnisotropy* has no effect on an isotropic drag (a drag dictionary
    with ``type``), which uses the isotropic Reynolds number.

.. note::

    The local frame of a zone is set by the keywords *localX* and *localZ* in
    the zone dictionary of *structureProperties*. It can be used when the
    pressure-drop correlation is known in a direction different from the x,
    y and z directions of the global frame. Besides the drag models, the local
    frame is used for the tortuosity (keyword *localTortuosity*, a vector in
    the local frame).
