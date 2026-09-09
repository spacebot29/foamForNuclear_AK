.. _userguide_modules_imported:

OpenFOAM-imported sub-solvers
=============================

The GeN-Foam structure allows users to include previously developed OpenFOAM
solvers. This requires transposing the solver application into a GeN-Foam
solver class. *compressibleInterFoam* demonstrates how to translate a standard
OpenFOAM solver into this format while accounting for all its dependencies.

The imported OpenFOAM-based standard solver currently available in GeN-Foam is
listed below.

:compressibleInterFoam: for two compressible, non-isothermal, immiscible fluids
    using a VOF (volume of fluid) phase-fraction-based interface-capturing
    approach. This standard solver has been transposed from OpenFOAM
    (`link <https://www.openfoam.com/documentation/guides/latest/man/compressibleInterFoam.html>`_)
    into the GeN-Foam solver structure (see :ref:`compressibleInterFoam <compressibleInterFoam>`).