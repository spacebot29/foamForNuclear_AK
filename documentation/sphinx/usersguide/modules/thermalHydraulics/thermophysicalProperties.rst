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

The :ref:`twoPhase <twoPhase>` solver also accepts ``h`` and ``e`` for each
fluid. With ``h``, the pressure work :math:`-\alpha_k\,\partial p/\partial t`
is included when ``dpdt`` is true in the dictionary of the fluid, with
:math:`\partial p/\partial t` limited to :math:`\pm` ``maxDpdt`` of
``PIMPLE`` (default :math:`10^6` Pa/s). With ``e``, the pressure work is that
of the internal-energy form, as in onePhase, and needs the scheme
``div(alphaPhi,p)`` in *fvSchemes*. With phase change, energy balances computed from the
enthalpies close only if the formation enthalpies ``Hf`` of the two fluids
make their enthalpies at saturation differ by the latent heat (see
:ref:`modules_thermalHydraulics_porousMedium_physicsModelsTwoPhase`).

One can find detailed examples e.g. in the tutorials
`3D_SmallESFR <https://gitlab.com/foamForNuclear/foamForNuclear/-/tree/master/tutorials/reactorCases/3D_SmallESFR/constant/fluidRegion/thermophysicalProperties>`_ (one-phase),
`1D_boiling (liquid) <https://gitlab.com/foamForNuclear/foamForNuclear/-/tree/master/tutorials/featureCases/1D_boiling/constant/fluidRegion/thermophysicalProperties.liquid>`_ (two-phase, liquid)
`1D_boiling (vapour) <https://gitlab.com/foamForNuclear/foamForNuclear/-/tree/master/tutorials/featureCases/1D_boiling/constant/fluidRegion/thermophysicalProperties.vapour>`_ (two-phase, vapour)