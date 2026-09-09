Rheology model
==============

The ``rheology`` class handles the treatment of material rheological
properties — i.e. the constitutive mechanical model — in OFFBEAT.

In addition to dispatching the constitutive law computation, it manages
several framework-level settings via the ``rheology`` sub-dictionary of
``solverDict``:

* activation of thermal strains (``thermalExpansion``),
* the plane-stress approximation for r-θ 2D disc simulations
  (``planeStress``),
* the modified plane-strain (1.5D) approximation for axisymmetric
  fuel-rod simulations (``modifiedPlaneStrain``),
* an optional pressure-smoothing equation for the hydrostatic stress
  (``solvePressureEqn``).

-------------------------------------------------------------------------------

Currently OFFBEAT supports only one rheology type:

- **byMaterial** — constitutive laws are selected at the material level via a
  ``constitutiveLaw`` sub-dictionary inside each material entry. This is the
  default and recommended choice for all OFFBEAT simulations.

The constitutive models available for selection (elasticity, plasticity,
creep and their combinations) are documented in
:doc:`../materials/constitutive_behavior/index`.

-------------------------------------------------------------------------------

.. toctree::
   :maxdepth: 1
   :caption: Rheology models
   :glob:

   ../../../../../cppapi/generated/offbeatLib/rheology/*
