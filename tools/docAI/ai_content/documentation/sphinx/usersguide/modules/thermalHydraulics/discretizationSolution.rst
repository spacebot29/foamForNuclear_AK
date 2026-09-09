.. _userguide_thermalhydraulics_discretizationSolution:


Discretization and solution
---------------------------

The discretization and solution of the equations follow standard OpenFOAM
conventions. They are specified in the *fvSolution* and *fvSchemes*
dictionaries located in *system/[nameOfTheFluidRegion]*. Note that additional
entries may be required depending on the specific
(:ref:`solver <userguide_thermalhydraulics_subsolvers>`).