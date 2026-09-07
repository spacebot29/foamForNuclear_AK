.. _couplingGF:


Achieving coupled solutions 
===========================

In GeN-Foam, the number of selected regions, each with its own mesh and solver,
is arbitrary and specified by the user in the *system/regionsDict* dictionary.
An example is shown below:

.. code :: cpp

    // In system/regionsDict

    regionSolvers
    {
        Level_0
        {
            fluidRegion     onePhase;
            neutroRegion    diffusionNeutronics;
        }
    }

If no additional coupling-specific settings are defined, the solutions for the
selected regions are obtained independently, without exchanging information
between them. The following sections describe the methods used to couple
different physics.

.. note ::
    The physics selected in *regionSolvers/Level_0* are solved only once per
    time step. Refer to the subsection on loops to learn how to perform
    multiple iterations per time step and achieve tighter coupling.


Coupling logic
--------------

Different physics can be coupled in GeN-Foam through two main mechanisms:
volumetric coupling, which relies on volumetric field mappings between
overlapping domains, and boundary coupling, which exchanges information across
a shared interface through boundary conditions. The choice between these
approaches depends on the geometrical relationship between the regions and on
how information must be exchanged between the corresponding solvers. Both
approaches rely on OpenFOAM-native mapping capabilities and are fully
configurable by the user.

.. figure:: ../../images/HetHom.png
    :width: 500
    :alt: Coupled meshes with overlapping and interface-based regions

    Example of coupled meshes with volumetric overlap and interface-based coupling.

.. note ::
    Hybrid approaches are also possible. Both volumetric and boundary coupling
    can be employed in the same simulation to exchange information between
    different subsets of regions.

Volumetric coupling
-------------------

Volumetric coupling is best suited to geometrically overlapping domains. It is
achieved by mapping fields volumetrically from one mesh to another using
OpenFOAM mapping algorithms. In this approach, coupling variables are projected
from the mesh on which they are computed to the mesh on which they are needed.

The coupling details are specified in *system/regionsDict*. Within the
``mappings`` sub-dictionary, each target region defines the fields mapped
*onto* it. This is done by creating a *subDict* named after the source region
*from* which the fields are mapped.

For example, if a field needs to be mapped from the *neutroRegion* into the
*fluidRegion*, the corresponding mapping configuration is defined under
*regionsDict/mappings/fluidRegion/neutroRegion*. Within this *subDict*, the
name of the field on the source mesh is specified in the *sourceFields* entry
(for example, ``powerDensity`` in the neutroRegion). The name of the field on
the target mesh is specified in the *targetFields* entry (for example,
``powerDensityStructure`` in the fluidRegion).

An example of a volumetric coupling setup is shown below:

.. code :: cpp

    // In system/regionsDict

    regionSolvers
    {
        Level_0
        {
            fluidRegion     onePhase;
            neutroRegion    diffusionNeutronics;
        }
    }

    mappings
    {
        fluidRegion
        {
            neutroRegion // to fluidRegion
            {
                sourceFields    ( powerDensity );
                targetFields    ( powerDensityStructure );
                mapMethod       cellVolumeWeight;
            }
        }
        neutroRegion
        {
            fluidRegion // to neutroRegion
            {
                sourceFields    ( T      thermo:rho );
                targetFields    ( TCool  rhoCool );
                mapMethod       mapNearest;
            }
        }
    }


This coupling routine is templated; therefore, the user does not need to
specify the field type (that is, scalar or vector). A detailed example of this
coupling approach can be found in any multiphysics tutorial, such as
`3D_SmallESFR <https://gitlab.com/foamForNuclear/foamForNuclear/-/tree/master/tutorials/reactorCases/3D_SmallESFR/extendedThermoMechanics/>`_.
The `2D_fullCoupling <https://gitlab.com/foamForNuclear/foamForNuclear/-/tree/master/tutorials/featureCases/2D_fullCoupling>`_
tutorial was created to allow users to experiment with volumetric coupling and
understand its logic.

The projection algorithm can be selected for each mapping with the optional
``mapMethod`` (or legacy alias ``method``) entry in
``mappings/<targetRegion>/<sourceRegion>``. Supported values are:

- ``cellVolumeWeight`` (default; quantity-preserving volumetric weighting);
- ``correctedCellVolumeWeight``;
- ``mapNearest``;
- ``direct``.

GeN-Foam stores the computed region-to-region addressing, weights, and any
required processor-distribution map as OpenFOAM IO objects. The metadata is
stored in a processor-local dictionary. When the top-level ``regionsDict``
entry ``enableMappingCache true;`` is set, GeN-Foam attempts to read these
objects with ``READ_IF_PRESENT`` during subsequent runs. The cache is disabled
by default.

When the mesh, selected mapping method, processor count, and decomposition
remain unchanged, the cache avoids recomputing the same mapping. In parallel,
each processor stores and reads its cache in its own
``processorN/constant/<targetRegion>/`` directory.
``correctedCellVolumeWeight`` remains selectable, but its mapping is recomputed
because its second-order correction data is not part of the cache.

For ``cellVolumeWeight`` mappings, ``sourceCellZones`` and
``targetCellZones`` can optionally be used to select a union of cell zones on
the source and target meshes. The source and target lists are independent, so
their zone names do not need to match. Contributions outside either selected
union are excluded. This is useful when a neutronics mesh contains overlapping
but separately zoned copies of fluid and solid meshes.

.. note ::
    GeN-Foam can map *any* scalar or vector field to any scalar or vector field
    on a different mesh. This enables arbitrarily coupled multiphysics
    simulations that use the available libraries.

.. note ::
    The domains do not need to be identical. GeN-Foam projects fields in a
    "clever" way even when there is no overlap between two domains.

.. note ::
    When using the *legacyThermoMechanics* solver, the treatment of structural
    temperatures depends on the geometrical overlap between the
    thermo-mechanics and thermal-hydraulics regions. If an overlap with the
    fluid region is detected, the structural temperature is taken directly from
    the porous-medium structure calculation performed by the thermal-hydraulics
    solver, and no heat diffusion equation is solved in the solid. If no
    overlap is present, the temperature field is computed by solving the heat
    diffusion equation in the solid domain. In the case of a partial overlap,
    the thermo-mechanics solver computes the temperature only in the regions
    where there is no overlap with the thermal-hydraulics mesh.


The following table lists the fields most commonly coupled across physics and
their names:

.. list-table:: Common field correspondence table
    :widths: 50 50 50 50
    :header-rows: 1

    * - Physics Field
      - Thermal-hydraulics
      - Neutronics
      - Thermo-mechanics
    * - Coolant temperature
      - T
      - TCool
      - N/A
    * - Coolant velocity
      - U
      - U
      - N/A
    * - Coolant density
      - thermo:rho
      - rhoCool
      - N/A
    * - Fuel temperature (avg)
      - T.fuelAvForNeutronics
      - TFuel
      - TFuel
    * - Clad temperature (avg)
      - T.cladAvForNeutronics
      - TClad
      - TFuel (if linked fuel)
    * - Structures temperature
      - T.passiveStructure
      - TStruct
      - TStructFromTH/T\*
    * - Power density (structures)
      - powerDensityStructure
      - powerDensity
      - powerDensityNeutronics
    * - Power density (liquid)
      - powerDensityLiquid
      - secondaryPowerDensity
      - N/A
    * - Displacement
      - N/A
      - disp
      - meshDisp/disp \*\*
    * - Coolant viscosity
      - mu
      - mu
      - N/A
    * - Coolant phase
      - alpha+phaseName e.g. alpha.liquid (twoPhase) alpha (onePhase)
      - alpha ***
      - N/A
    * - Thermal turbulent diffusivity
      - alphat (if exists)
      - alphat
      - N/A


\* In thermo-mechanics, the heat diffusion equation is solved only in the
non-porous zones, while the temperature from the thermal-hydraulics solver is
expected in the porous structures. Therefore, the structure temperatures must
be mapped onto the ``TStructFromTH`` field.

** The thermo-mechanics solver computes the displacement using the linear
elastic formulation. This results in the field named ``disp``. To compute the
neutronics deformation, the radial component of ``disp`` is combined with an
axial component computed as the thermal deformation of the fuel or control rods,
if available. Therefore, this is the field normally expected to be coupled to
the neutronics field named ``disp``.

*** Most MSR cases involving liquid fuel, and therefore requiring the coolant
phase to be mapped from thermal-hydraulics to neutronics, are single-phase.
Consequently, mapping ``alpha`` from thermal-hydraulics to ``alpha`` in
neutronics is sufficient. However, in a multiphysics liquid-fuel case, the
coolant fraction that must be mapped is the sum of ``alpha.liquid`` and
``alpha.vapour``. Such a field does not currently exist in the
thermal-hydraulics solver. However, a new field can be created using standard
OpenFOAM functions and mapped if needed. An example is shown below.

In the *controlDict*, add:

.. code :: cpp

    // In system/controlDict

    functions
    {
        newFieldCreation
        {
            type			coded;
            libs			("libutilityFunctionObjects.so");
            name			newFieldCreation;
            executeControl	timeStep;
            executeInterval 1;
            enabled			true;
            region          fluidRegion; //or whatever other region, but important to specify otherwise it is defaulted to region0 and the fields are not found

            codeExecute
            #{
                // Lookup the fields needed for the creation of the new field
                const volScalarField& field1 = mesh().lookupObjectRef<volScalarField>("field1"); // Use correct names of the fields
                const volScalarField& field2 = mesh().lookupObjectRef<volScalarField>("field2");

                // Creation of the new field

                static autoPtr<volScalarField> newField;

                if (!mesh().foundObject<volScalarField>("newField"))
                {
                    newField.reset
                    (
                        new volScalarField
                        (
                            IOobject
                            (
                                "newField",
                                mesh().time().timeName(),
                                mesh(),
                                IOobject::NO_READ,
                                IOobject::AUTO_WRITE
                            ),
                            field1 + field2 // here as an example the sum of the two fields is considered
                        )
                    );
                }
                else
                {
                    // Insert here any operation required
                    newField() = field1+field2;
                    newField().correctBoundaryConditions();
                }
            #};
        }
    }


Boundary coupling
-----------------

Boundary coupling is used when different physics are solved in distinct,
non-overlapping regions that share a common interface. In this case,
information is exchanged exclusively across the interface, and coupling is
enforced through mapped boundary conditions provided by OpenFOAM.

When boundary coupling is used, the user must explicitly define the coupled
boundaries in the *polyMesh/boundary* file. In addition, for each coupled
field, the coupling specifications must be provided in the corresponding field
files in the *0* directory. These specifications can involve simple mappings
or more advanced coupling strategies, such as conjugate heat transfer, in
which both temperature and heat flux are continuous at the interface. Many
such boundary-condition types are readily available in OpenFOAM.

The `2D_flowOverPlate <https://gitlab.com/foamForNuclear/foamForNuclear/-/tree/master/tutorials/featureCases/2D_flowOverPlate/boundaryCoupling>`_
tutorial shows an example of boundary coupling.


.. The loops
.. ---------

.. .. include:: ../../cppapi/generated/multiRegion/loop/loop.rst
..    :start-line: 7


The *loops*
-----------

Many multiphysics simulations require considerable flexibility in their
time-loop structure. For instance, some physics may be tightly coupled,
whereas others may be loosely coupled. This is often the case in multiscale
simulations, where physics are tightly coupled within a scale but loosely
coupled across scales.

To provide this flexibility, dedicated "loops" can be created. For example,
the ``picardLoop`` consists of a list of tightly coupled physics. During
runtime, when the physics are corrected, those that are part of a
``picardLoop`` are corrected iteratively until a user-defined convergence
criterion is met. At each loop iteration, volumetric and boundary field
exchanges are performed to update the coupling variables between the involved
regions.

In addition to the standard ``picardLoop``, other loop types are available.
These are designed for specific coupling strategies and may involve additional
field manipulations or residual evaluations tailored to the coupled physics.
*loops* are also defined in *system/regionsDict*, in the
``regionSolvers`` sub-dictionary. Each entry in the sub-dictionary corresponds
to a different ``loop``. It contains a list of subSolvers (that is, the
solvers that are tightly coupled), a minimum residual before the iterations
are stopped, a maximum number of iterations, and possibly additional keywords
depending on the selected *loop* type. Loops can be nested within one another,
possibly producing the tree-like structure shown below.


.. mermaid::

    graph TD
        A[GeN-Foam] --> B[Solver 1]
        A --> C[MultiPhysicsSolver 1]
        C --> D[Solver 2]
        C --> E[MultiPhysicsSolver 2]
        E --> F[Solver 3]
        E --> G[Solver 4]


This structure can be translated into *system/regionsDict* as follows:

.. code :: cpp

    // In system/regionsDict

    regionSolvers
    {
        Level_0
        {
            Solver1                 physicsB;
            MultiPhysicsSolver1     picardLoop;
        }
        MultiPhysicsSolver1
        {
            subSolvers
            {
                Solver2                 physicsD;
                MultiPhysicsSolver2     picardLoop;
            }
            maxResidual     0.00005;
            maxIterations   3;
        }
        MultiPhysicsSolver2
        {
            subSolvers
            {
                Solver3     physicsF;
                Solver4     physicsG;
            }
            maxResidual     0.00005;
            maxIterations   3;
        }
    }


Note that all physics specified in ``Level_0`` of the ``regionSolvers``
dictionary are loosely coupled. Only the physics specified within a
``picardLoop`` are tightly coupled.

The previous example corresponds to the time loop shown below.

.. mermaid::

    graph TD
        S@{ shape: sm-circ, label: "Small start" } --> A
        A[New time step] --> B[Solver 1]
        B --> C[Solver 2]
        C --> D[Solver 3]
        D --> E[Solver 4]
        E --> F{Is MultiPhysicsSolver 2 converged?}
        F -- No --> D
        F -- Yes --> G{Is MultiPhysicsSolver 1 converged?}
        G -- No --> C
        G -- Yes --> A
        G --> End@{ shape: framed-circle, label: "Stop" }

The current loops available in *GeN-Foam* include:

.. toctree::
   :maxdepth: 1
   :glob:



Typical coupling logic for a nuclear reactor
--------------------------------------------

The standard sequence used to solve multiphysics nuclear reactor problems is
summarized with reference to the figure below.

.. figure:: ../../images/couplingFields.png
    :width: 500
    :alt: Typical coupling for logic porous-medium  reactor calculations

    Typical coupling for logic porous-medium  reactor calculations.

Given an input volumetric power density :math:`q`, the thermal-hydraulics
sub-solver computes the resulting fields:

- fluid temperature :math:`T`;
- fluid density :math:`\rho`;
- fluid velocity :math:`U`; and
- structural temperatures :math:`T_s`.

For two-phase treatments, the fields :math:`T`, :math:`\rho`, and :math:`U`
represent mass-weighted mixture values. The velocity field :math:`U` is used
for solver coupling only in molten salt reactors (MSRs), where it is required
to advect delayed neutron precursors.

The power density :math:`q` may refer either to a sub-scale structure (for
example, a fuel rod) or to the fluid itself in liquid-fuel systems, depending
on the reactor type. The symbol :math:`T_s` collectively denotes the
temperatures of solid structures, including fuel, cladding, control-rod
drivelines, wrapper tubes, the diagrid, and other structures, depending on
which structural models are assigned to each cell zone.

The neutronics sub-solver computes the updated fuel volumetric power density
:math:`q` based on the coupling fields. Depending on the neutronics model
(diffusion, :math:`S_N`, or :math:`SP_3`), the solver may incorporate feedback
from:

- coolant temperature :math:`T` and density :math:`\rho`;
- average fuel and cladding temperatures :math:`T_s`;
- fuel axial expansion and core radial expansion, collectively denoted
  :math:`d`; and
- temperatures predicted by the thermal-mechanics sub-solver.

When macroscopic cross-sections are parameterized against these fields, the
solver can account for the associated reactivity feedbacks. For point kinetics,
feedback follows standard coefficient-based models.

The thermal-mechanics sub-solver computes temperatures in solid regions and an
overall displacement field used to deform the neutronics mesh. The displacement
is decomposed into axial and radial components, collectively denoted
:math:`d`, and passed to the neutronics module to model expansion-related
feedback.