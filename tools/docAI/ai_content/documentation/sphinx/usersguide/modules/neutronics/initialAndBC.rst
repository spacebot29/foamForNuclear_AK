.. _userguide_neutronics_initialAndBC:


Initial and boundary conditions
-------------------------------

Initial and boundary conditions (ICs and BCs) follow the usual OpenFOAM
logic. OpenFOAM provides most of the boundary conditions required for
neutronics models. In addition, the foamForNuclear neutronics module includes
several dedicated boundary conditions:

.. toctree::
   :maxdepth: 1
   :glob:

   ../../../cppapi/generated/fvPatchFields/neutronics/**

.. raw:: html

   <br><br>



For flux initial conditions, the user can either specify different ICs and BCs
for each energy group, using fields named *fluxStar0*, *fluxStar1*, etc., or
provide the same ICs and BCs for all fluxes by using the *defaultFlux* field.
For SP3 calculations, the ICs and BCs for the second moment can be imposed
separately for each energy group, using fields named *fluxStar20*,
*fluxStar21*, etc., or for all energy groups by using the *defaultFlux2*
field. When both *defaultFlux* and *fluxStar...* are present, the solver gives
priority to *fluxStar<g>*.

For SN calculations, it is recommended not to modify the boundary conditions
and to use the *defaultFlux* file. An example is provided in the
`Godiva_SN <https://gitlab.com/foamForNuclear/foamForNuclear/-/tree/master/tutorials/reactorCases/Godiva_SN/0/neutroRegion/defaultFlux>`_
tutorial. When using the adjoint solver, the user must add the
fields *adjointDefaultPrec* and *adjointDefaultFlux* at the initial time.


ICs and BCs for precursors do not need to be specified for standard reactors.
However, they should be specified for liquid-fuel reactors, such as Molten
Salt Reactors. This can be done by creating a *defaultPrec* field when the
same conditions apply to all precursor groups, or by creating fields named
*prec0*, *prec1*, etc., when different conditions must be specified for
different precursor groups.

.. note ::

    Boundary conditions must be applied to ``fluxStar<g>`` rather than to
    ``flux<g>`` because the neutronics module solves for these variables.
    ``fluxStar<g>`` represents the continuous flux, whereas ``flux<g>``
    represents the real flux. They differ only when discontinuity factors are
    used (see :ref:`FIORINA2016212 <FIORINA2016212>`).