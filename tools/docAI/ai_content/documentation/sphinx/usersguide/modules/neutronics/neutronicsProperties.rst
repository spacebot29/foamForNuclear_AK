The *neutronicsProperties* dictionary
-------------------------------------

The *neutronicsProperties* dictionary is located under
*constant/(nameOfNeutronicsRegion)/* and is used to configure the type of
neutronics simulation through the following keywords:

:eigenvalueNeutronics: Flag to activate eigenvalue-mode calculations. If
                        ``false``, a transient calculation is performed.
:externalSourceNeutronics: Set to ``true`` for calculations with an external
                            neutron source. In this case,
                            ``eigenvalueNeutronics`` should be set to ``false``,
                            and ``keff`` should be set to 1.
:fastNeutrons: Flag to activate reactivity feedback for fast-spectrum reactors
               in the point-kinetics sub-solver. If ``true``, use
               ``-coeffDoppler * log(TFuel/TFuelRef)``; otherwise, use
               ``coeffDoppler * (sqrt(TFuel) - sqrt(TFuelRef))``.
:legendreMoments: Number of Legendre moments used for SN calculations.
:adjustDiscFactors: If ``true``, the neutronics sub-solver automatically
                    adjusts the discontinuity factors based on the
                    ``integralFlux`` provided in the ``nuclearData`` dictionary.
                    Please refer to :ref:`FIORINA2016212 <FIORINA2016212>`.
:useGivenDiscFactors: If ``true``, the neutronics sub-solver uses the
                      homogeneous discontinuity factors provided in the
                      ``nuclearData`` dictionary. Please refer to
                      :ref:`FIORINA2016212 <FIORINA2016212>`.
:axialOrientation: Fuel axial-orientation vector used for thermomechanical
                   expansion.
:groupsWoDF: List of energy groups that are not affected by discontinuity-factor
             calculations.
:doNotParametrize: List of energy groups that are not parameterized.
:isLowMemory: Flag to enable low memory consumption for XS. This is useful for
              SN calculations.
:isReadXS: Flag indicating whether XS are read.
:isWriteXS: Flag indicating whether XS are written.


The following keywords apply to reactors with liquid fuel:

:liquidFuel: Set to ``true`` for liquid-fuel reactor calculations, such as
             Molten Salt Reactor calculations, and to ``false`` for solid fuel.
:initPrecursorsLiquidFuel: Flag to initialize the precursor concentration to its
                           equilibrium value at the beginning of the simulation
                           (default: ``false``).
:ScNo: Schmidt number for precursor diffusion (default: ``1``).


Detailed, commented examples can be found in most tutorials. See, for example,
`3D_SmallESFR <https://gitlab.com/foamForNuclear/foamForNuclear/-/tree/master/tutorials/reactorCases/3D_SmallESFR/extendedThermoMechanics/constant/neutroRegion/neutronicsProperties>`_
(single-phase).



.. note ::
 
    The *model* parameter, which defines the type of simulation to be
    performed, has been replaced by model selection in *system/regionsDict*
    (see :ref:`Coupling solvers <couplingGF>`).