Rheology model
==============

The ``rheology`` class handles material rheological properties—that is, the
constitutive mechanical model—in OFFBEAT.

In addition to dispatching constitutive-law calculations, it manages several
framework-level settings through the ``rheology`` sub-dictionary in
``solverDict``:

* activation of thermal strains (``thermalExpansion``);
* the plane-stress approximation for r-θ 2D disc simulations
  (``planeStress``);
* the modified plane-strain (1.5D) approximation for axisymmetric fuel-rod
  simulations (``modifiedPlaneStrain``); and
* an optional pressure-smoothing equation for the hydrostatic stress
  (``solvePressureEqn``).

-------------------------------------------------------------------------------

Currently, OFFBEAT supports only one rheology type:

- **byMaterial** — constitutive laws are selected at the material level through
  a ``constitutiveLaw`` sub-dictionary within each material entry. This is the
  default and recommended choice for all OFFBEAT simulations.

The available constitutive models—including elasticity, plasticity, creep, and
their combinations—are documented in
:doc:`../materials/constitutive_behavior/index`.

-------------------------------------------------------------------------------

.. toctree::
   :maxdepth: 1
   :caption: Rheology models
   :glob:

   ../../../../../cppapi/generated/offbeatLib/rheology/*