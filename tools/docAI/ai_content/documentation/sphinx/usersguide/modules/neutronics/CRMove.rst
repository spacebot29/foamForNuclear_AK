.. _userguide_neutronics_crmove:

The *CRMove* dictionary
-----------------------

The *CRMove* dictionary can be found under *constant/neutroRegion/*. It is optional
and contains input data for control-rod movement in spatial neutronics solvers.
Control rods can be moved from their initial position to a new position by specifying
the initial and final times of the insertion or extraction, as well as the insertion
or extraction speed. A positive speed corresponds to insertion.

A commented example can be found in the tutorial
`3D_SmallESFR <https://gitlab.com/foamForNuclear/foamForNuclear/-/tree/master/tutorials/reactorCases/3D_SmallESFR/extendedThermoMechanics/constant/neutroRegion/CRmove>`_.
However, this option is not used in the tutorial.

The following keywords can be used to specify control-rod movement:

:startTime: Time at which the control rod starts moving.
:endTime: Time at which the control rod stops moving.
:speed: Control-rod movement speed in m/s.
:initialDistanceFromMeshCR: Initial distance of the control rod relative to its
                            initial position, defined in the mesh as a cellZone.
                            A positive value offsets the control rod along the
                            -Z axis.
:followerName: Name of the cellZone representing the domain that replaces the
               control rod as it moves out of its initial cellZone in the mesh.

.. code :: cpp

    zones
    (
        controlRod1
        {
            startTime       1001;
            endTime         1003;
            speed           0.5; // positive entering the core
            initialDistanceFromMeshCR 0.0; // distance from the position defined in the mesh (postive towards the core)
            followerName    follower; // name of the cellZone representing the follower
        }

        controlRod2
        ...
    );