Neutronics solver
=================

The ``neutronicsSubSolver`` class computes the neutron flux within fuel
pellets in the thermo-mechanics module of the OFFBEAT / GeN-Foam solid
region.

Fuel performance codes typically do not solve neutronics equations.
However, such calculations may be necessary when radial or symmetric flux
profiles cannot be assumed, as is commonly done in classical 1.5D
simulations. In these cases, solving a neutron transport approximation
directly in the fuel domain captures spatial variations in the neutron
flux.

In future developments, the neutron flux could also serve as input for
depletion calculations if a full depletion module is introduced.

-------------------------------------------------------------------------------

.. rubric:: Selection in ``solverDict``

The neutronics solver is selected in ``solverDict`` through the
``neutronicsSolver`` dictionary. This dictionary is located in
``constant/`` for OFFBEAT and in ``constant/<regionName>/`` for GeN-Foam:

.. code-block:: cpp

   neutronicsSolver
   {
       type diffusion;
       // additional options (if any)
   }

If the ``neutronicsSolver`` dictionary is not present in ``solverDict``,
the neutronics solution is deactivated, and no additional fields are
created.

-------------------------------------------------------------------------------

The thermo-mechanics module currently provides the following neutronics
solvers:

.. toctree::
   :maxdepth: 1
   :caption: Neutronics solver models
   :glob:

   ../../../../../cppapi/generated/offbeatLib/physicsSubSolvers/neutronicsSubSolver/*