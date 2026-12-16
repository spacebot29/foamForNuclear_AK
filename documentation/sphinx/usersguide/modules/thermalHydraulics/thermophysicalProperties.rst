.. _userguide_thermalhydraulics_thermophysicalProperties:

The *thermophysicalProperties* dictionary
-----------------------------------------

The *thermophysicalProperties* dictionary can be found under
*constant/fluidRegion/*. It is a standard OpenFOAM dictionary that allows
defining the thermo-physical properties of the coolant. When performing
two-phase flow analyses, two dictionaries must be employed named
*thermophysicalProperties.(name of fluid)*. The name of the two fluids is
defined in the *phaseProperties* dictionary.

The :ref:`onePhase <onePhase>` solver accepts the energy variables ``h`` and
``e`` (``energy`` in the ``thermoType``). With ``h``, the pressure work
:math:`-\alpha\,\partial p/\partial t` is included when ``dpdt`` is true
(default). With ``e``, the pressure work is that of the internal-energy form
and needs the scheme ``div(alphaPhi,p)`` in *fvSchemes*. A thermophysical
model whose name contains ``Boussinesq`` is treated as Boussinesq.

One can find detailed examples e.g. in the tutorials
`3D_SmallESFR <https://gitlab.com/foamForNuclear/foamForNuclear/-/tree/master/tutorials/reactorCases/3D_SmallESFR/constant/fluidRegion/thermophysicalProperties>`_ (one-phase),
`1D_boiling (liquid) <https://gitlab.com/foamForNuclear/foamForNuclear/-/tree/master/tutorials/featureCases/1D_boiling/constant/fluidRegion/thermophysicalProperties.liquid>`_ (two-phase, liquid)
`1D_boiling (vapour) <https://gitlab.com/foamForNuclear/foamForNuclear/-/tree/master/tutorials/featureCases/1D_boiling/constant/fluidRegion/thermophysicalProperties.vapour>`_ (two-phase, vapour)