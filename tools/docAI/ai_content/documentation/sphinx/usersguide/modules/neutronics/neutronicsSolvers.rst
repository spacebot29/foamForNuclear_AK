.. _userguide_neutronics_subsolvers:

Sub-solvers
-----------

Neutronics calculations are performed by classes derived from
:ref:`neutronics.H <neutronics>` that contain specific sub-solvers. For users,
these derived classes provide runtime-selectable models. The sub-solver used in
a simulation is normally selected at the application level. For example, in
GeN-Foam, the module is selected in ``regionsDict`` (see
:ref:`Achieving coupled solutions <couplingGF>`).

Neutronics calculations are performed by classes derived from *neutronics* that
contain specific sub-solvers:

.. toctree::
   :maxdepth: 1
   :glob:

   ../../../cppapi/generated/modules/neutronics/**


.. raw:: html

   <br><br>

The ``adjointDiffusion`` sub-solver has been developed only as an eigenvalue
solver. The other sub-solvers can be used for transient calculations. However,
the SN transient solver has not been tested. In addition, it is not currently
accelerated and is therefore extremely slow. It may require hundreds of
iterations per time step.


Subcritical point-kinetics
~~~~~~~~~~~~~~~~~~~~~~~~~~

To use subcritical point kinetics, add
*constant/neutroRegion/externalSource*. This file contains a flag,
``isExternalSource``, that activates the external neutron source.

The file also includes several parameters related to a spallation source,
including the energy per source particle in J/source particle and the neutron
yield of the reaction in neutrons/source particle.

A timetable for manually modulating the external-source strength is also
provided.

For FMI coupling, the ``externalSourceModulationNameFromFMU`` entry can be
used to change the external-source modulation through an FMI. To use this
entry, the mode must be ``transient``.


Power normalization
~~~~~~~~~~~~~~~~~~~

The spatial neutronics solvers always create *powerDensity* and
*secondaryPowerDensity* fields. By default, *secondaryPowerDensity* is set to
zero. The ``fuelFraction`` keyword in *nuclearData* is used to convert the
volume-averaged power density, normally calculated by multiplying
cross-sections and fluxes, into the fuel-averaged power density required by the
thermal-hydraulic sub-solver.

In some cases, *secondaryPowerDensity* may also be required. It can be used to
provide power to the coolant in a solid-fuel reactor and, more importantly, to
provide power to the graphite in a liquid-fuel reactor. To calculate a
*secondaryPowerDensity*, the neutronics solver must know both the fraction of
the total power assigned to *secondaryPowerDensity* and the volume fraction of
the secondary power-producing structure or liquid. These quantities can be
specified using the ``fractionToSecondaryPower`` and
``secondaryPowerVolumeFraction`` keywords in each cellZone in the
*nuclearData* sub-dictionary, in the same location as ``fuelFraction``. If
these keywords are present, the neutronics module calculates the power
densities as follows:

- :math:`\text{secondaryPowerDensity} = \frac{\text{powerDensity}}{\max(\text{secondaryPowerVolumeFraction}, \text{SMALL})} \times \text{fractionToSecondaryPower}`
- :math:`\text{powerDensity} = \frac{\text{powerDensity}}{\max(\text{fuelFraction}, SMALL)} \times (1.0 - \text{fractionToSecondaryPower})`


When the point-kinetics sub-solver is selected, the *powerDensity* and
*secondaryPowerDensity* fields in the initial time folder are rescaled. The
only exception occurs when ``liquidFuel`` is true and the
``initialPowerDensity`` keyword is used. In this case,
``initialPowerDensity`` takes priority, and this is the value that the
neutronics sub-solver rescales and prints.