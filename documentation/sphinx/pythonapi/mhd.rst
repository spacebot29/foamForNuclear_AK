.. _pythonapi_mhd:

.. module:: foamForNuclear.solvers.mhd

---------------------------------------------------------------
:mod:`foamForNuclear.solvers.mhd` -- Magnetohydrodynamics (MHD)
---------------------------------------------------------------

.. contents:: Table of Contents
    :local:


Overview
========

The MHD module of GeN-Foam (I. Morozov, MSc thesis, ETH Zürich, 2026, and
G. Nervi, EPFL) has two region solvers:

- ``onePhaseMHD`` (:class:`OnePhaseMHD`): inductionless flow of a liquid
  metal in an imposed, static magnetic field B0, with the electric potential
  `Pot`;
- ``electricalConduction`` (:class:`ElectricalConduction`): the electric
  potential in a conducting solid region, e.g. a duct wall, coupled to the
  fluid through :class:`~foamForNuclear.boundaryConditions.ElectricallyCoupledMixed`
  conditions. A heated wall adds a second region on the same mesh, solved by
  ``extendedThermoMechanics``
  (:class:`~foamForNuclear.solvers.offbeat.Offbeat`), whose temperature can
  be mapped to the electrical region for sigma(T)
  (:meth:`~foamForNuclear.coupling.Coupling.add_field_transfer` with
  `mapMethod="mapNearest"`).

The electrical conductivity of both is a :class:`SigmaModel` (file
`sigmaProperties`). The walls of the fluid are, for the potential, insulating
(`ZeroGradient`), perfectly conducting (`FixedValue`), thin conducting walls
(:class:`~foamForNuclear.boundaryConditions.ThinConductiveWall`), Hartmann
walls with an unresolved layer
(:class:`~foamForNuclear.boundaryConditions.IntegralHartmann`), or coupled to
an :class:`ElectricalConduction` region. The MHD region solver
`solidConduction` has been removed from GeN-Foam: the API refuses it, with the
conversion to these two solvers.

A minimal fluid region (see the tutorials for complete cases) ::

    import foamForNuclear as ffn
    from foamForNuclear import solvers, fields, thermo, fvOptions

    fluid = solvers.mhd.OnePhaseMHD(mesh=fluid_mesh)
    fluid.thermophysicalProperties = thermo.LiquidPolynomial(
        molWeight=207, rho=9402, Cp=192.45, mu=1.8e-3, kappa=14.5)
    fluid.sigma = solvers.mhd.SigmaModel(sigmaCoeffs=7.89e5)
    fluid.fields += [fields.Pot(internalField=0), fields.B0(internalField=[0, 3.82, 0]), ...]
    fluid.fvOptions.append(fvOptions.MeanVelocityForce(Ubar=[0, 0, 0.01]))

Tutorials: `pythonapi/tutorials/featureCases/2D_HuntFlow` (Hunt's flow,
perfectly conducting Hartmann walls), `2D_HuntFlowExplicitWalls` (the walls
as an ``electricalConduction`` region, in a ``picardLoopNoFluid`` loop) and
`2D_HuntFlowHeatedWalls` (heated walls: a thermal region solved by
``extendedThermoMechanics`` and an electrical region on the same mesh, with
sigma(T) from the mapped temperature). They write the same cases as the
tutorials of the same name in `tutorials/featureCases`.


Region solvers and controls
===========================

.. autosummary::
    :toctree: generated
    :nosignatures:
    :template: myclass.rst

    OnePhaseMHD
    ElectricalConduction
    SigmaModel
    MHDOptions
    ElectricalConductionOptions

The time-step limit `maxMagneticDampingNumber` (with `adjustTimeStep`) is an
option of :class:`foamForNuclear.control.ControlDictFfn`.


Fields
======

.. currentmodule:: foamForNuclear.fields

.. autosummary::
    :toctree: generated
    :nosignatures:
    :template: myclass.rst

    Pot
    B0


Boundary conditions
===================

The conditions of the potential are listed with the other boundary
conditions (:ref:`pythonapi_boundaryConditions`, MHD Boundary Conditions):
:class:`~foamForNuclear.boundaryConditions.ThinConductiveWall`,
:class:`~foamForNuclear.boundaryConditions.IntegralHartmann` and
:class:`~foamForNuclear.boundaryConditions.ElectricallyCoupledMixed`.


Finite-volume options and properties
====================================

.. currentmodule:: foamForNuclear.fvOptions

.. autosummary::
    :toctree: generated
    :nosignatures:
    :template: myclass.rst

    FvOptions
    FvOption
    MeanVelocityForce

The liquid of the tutorials, :class:`~foamForNuclear.thermo.LiquidPolynomial`,
is listed with the thermophysical properties
(:ref:`pythonapi_thermophysicalProperty`).
