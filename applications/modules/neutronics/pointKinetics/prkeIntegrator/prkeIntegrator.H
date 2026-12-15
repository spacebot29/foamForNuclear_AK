/*--------------------------------------------------------------------------*\
|       ______ ______ _   __    |                                            |
|      / ____// ____// | / /    | foamForNuclear                             |
|     / /_   / /_   /  |/ /     | Website: https://gitlab.com/foamForNuclear |
|    / __/  / __/  / /|  /      |                                            |
|   /_/    /_/    /_/ |_/       |                                            |
|  Copyright (C) 2015 - 2022 EPFL                                            |
|                                                                            |
|  Built on OpenFOAM v2512                                                   |
|  Copyright 2011-2016 OpenFOAM Foundation, 2017-2025 OpenCFD Ltd.           |
------------------------------------------------------------------------------
License
    This file is part of foamForNuclear.

    foamForNuclear is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 2 of the License, or (at your
    option) any later version.

    foamForNuclear is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    This offering is not approved or endorsed by the OpenFOAM Foundation nor
    OpenCFD Limited, producer and distributor of the OpenFOAM(R)software via
    www.openfoam.com, and owner of the OPENFOAM(R) and OpenCFD(R) trademarks.

    This particular snippet of code is developed according to the developer's
    knowledge and experience in OpenFOAM. The users should be aware that
    there is a chance of bugs in the code, though we've thoroughly test it.
    The source code may not be in the OpenFOAM coding style, and it might not
    be making use of inheritance of classes to full extent.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

Class
    Foam::neutronicsModels::prkeIntegrator

Description
    Point-kinetics equations of the pointKinetics solver, for the fission
    power \f$P_f\f$ [W] and the precursor powers \f$C_i\f$ [W] of the
    delayed groups:

    \f[
        \frac{dP_f}{dt} = \frac{\rho - \zeta - \beta}{\Lambda} P_f
            + \sum_i \lambda_i C_i + \frac{S}{\Lambda} ,
        \qquad
        \frac{dC_i}{dt} = \frac{\beta_i}{\Lambda} P_f - \lambda_i C_i
    \f]

    with the reactivity \f$\rho\f$, the subcritical index \f$\zeta\f$ and
    the external source power \f$S\f$ given by the solver, and
    \f$\beta = \sum_i \beta_i\f$.

    Solid fuel (advance()): one implicit Euler step of \f$P_f\f$,
    \f$C_i\f$ and \f$S\f$, with \f$S\f$ kept at the source power of the
    time step, set at its first solve (in transient mode from the
    modulation at the end of the step). Liquid fuel (advanceLiquidFuel()):
    \f$P_f\f$ from the precursor powers \f$\hat{C}_i\f$ that the precursor
    transport equations give, weighted by the flux shape, with the same
    \f$\zeta\f$ and \f$S\f$:

    \f[
        P_f = \frac{P_f^n/\Delta t + \sum_i \lambda_i \hat{C}_i
            + S/\Lambda}
            {1/\Delta t - (\rho - \zeta - \beta)/\Lambda}
    \f]

    Both steps are first order and are not limited to stable step lengths:
    a step whose fission power is not positive (a prompt-supercritical state
    with \f$(\rho - \zeta - \beta) \Delta t/\Lambda\f$ above about 1)
    stops the run with an error that gives the data of the step and the
    bound \f$\Lambda/(\rho - \zeta - \beta)\f$ on \f$\Delta t\f$.

    Reads promptGenerationTime (\f$\Lambda\f$ [s]), Beta
    (\f$\beta_i\f$ [-]) and lambda (\f$\lambda_i\f$ [1/s]) from
    nuclearData, and precursorPowers from reactorState on a restart. Beta
    and lambda must have the same length, \f$\lambda_i > 0\f$ and
    \f$\beta_i \ge 0\f$ (FatalIOError naming the group otherwise); at a
    fresh start \f$C_i = \beta_i P_f/(\lambda_i \Lambda)\f$ (equilibrium).
    Writes fissionPower and, for solid fuel, precursorPowers into
    reactorState (write()).

\mainauthor
    Stefan Radman <stefanradman92@gmail.com; stefan.radman@epfl.ch;>;
    Carlo Fiorina <carlo.fiorina@outlook.com; carlo.fiorina@epfl.ch;>,
    EPFL (Switzerland); Thomas Guilbaud <thomas.guilbaud@epfl.ch>,
    EPFL/Transmutex SA (Switzerland): authors of the point-kinetics
    solver, from which the code was moved

\contribution
    Carlo Fiorina <carlo.fiorina@tamu.edu>, Texas A&M University (USA):
    class for the point-kinetics equations

SourceFiles
    prkeIntegrator.C

\par Documentation
    prkeIntegrator.yaml

\*---------------------------------------------------------------------------*/

#ifndef prkeIntegrator_H
#define prkeIntegrator_H

#include "scalarList.H"
#include "dictionary.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace neutronicsModels
{

/*---------------------------------------------------------------------------*\
                       Class prkeIntegrator Declaration
\*---------------------------------------------------------------------------*/

class prkeIntegrator
{
    // Private Data

        //- Prompt neutron generation time Lambda [s] (nuclearData
        //  promptGenerationTime, > 0)
        const scalar promptGenerationTime_;

        //- Delayed neutron fractions beta_i [-] (nuclearData Beta, >= 0)
        const scalarList betas_;

        //- Decay constants lambda_i [1/s] (nuclearData lambda, > 0, one
        //  per entry of Beta)
        const scalarList lambdas_;

        //- Total delayed neutron fraction, the sum of betas_ [-]
        const scalar beta_;

        //- Fission power P_f [W]
        scalar fissionPower_;

        //- Precursor powers C_i [W]: reactorState precursorPowers on a
        //  restart, else the equilibrium with the initial fission power
        scalarList precursorPowers_;

        //- Fission power at the start of the time step [W]
        scalar fissionPowerOld_;

        //- Precursor powers at the start of the time step [W]
        scalarList precursorPowersOld_;


    // Private Member Functions

        //- Sum of the delayed neutron fractions [-]
        static scalar sumBetas(const scalarList& betas);

        //- Stop with FatalError when the fission power after the step of
        //  length dt [s] with reactivity rho [-] and subcritical index zeta
        //  [-] is not positive, giving the data of the step and the bound
        //  promptGenerationTime/(rho - zeta - beta) on dt [s]
        void checkFissionPower
        (
            const scalar dt,
            const scalar rho,
            const scalar zeta
        ) const;


public:

    // Constructors

        //- Construct from nuclearData, the restart state of reactorState
        //  and the fission power at the start of the run [W]
        prkeIntegrator
        (
            const dictionary& nuclearData,
            const dictionary& reactorState,
            const scalar initialFissionPower
        );

        //- No copy construct
        prkeIntegrator(const prkeIntegrator&) = delete;

        //- No copy assignment
        void operator=(const prkeIntegrator&) = delete;


    //- Destructor
    ~prkeIntegrator() = default;


    // Member Functions

        //- Store the fission power and the precursor powers as the values
        //  at the start of the time step (first solve of a time step)
        void storeOldValues();

        //- One implicit Euler step of length dt [s] of P_f, C_i and the
        //  external source power, with the reactivity rho [-], the
        //  subcritical index zeta [-] and the external source power of
        //  the time step sourceOld [W]; FatalError when P_f is not
        //  positive after the step
        void advance
        (
            const scalar dt,
            const scalar rho,
            const scalar zeta,
            const scalar sourceOld
        );

        //- Liquid fuel: P_f after a step of length dt [s] with the
        //  reactivity rho [-] and the flux-weighted precursor powers of
        //  the precursor transport equations [W]; FatalError when P_f is
        //  not positive
        void advanceLiquidFuel
        (
            const scalar dt,
            const scalar rho,
            const scalar zeta,
            const scalar source,
            const scalarList& weightedPrecursors
        );

        //- Set fissionPower and, with withPrecursors, precursorPowers in
        //  reactorState
        void write
        (
            dictionary& reactorState,
            const bool withPrecursors
        ) const;


    // Access

        //- Number of delayed groups
        label nDelayedGroups() const noexcept
        {
            return betas_.size();
        }

        //- Total delayed neutron fraction [-]
        scalar beta() const noexcept
        {
            return beta_;
        }

        //- Prompt neutron generation time [s]
        scalar promptGenerationTime() const noexcept
        {
            return promptGenerationTime_;
        }

        //- Delayed neutron fractions [-]
        const scalarList& betas() const noexcept
        {
            return betas_;
        }

        //- Decay constants [1/s]
        const scalarList& lambdas() const noexcept
        {
            return lambdas_;
        }

        //- Fission power [W]
        scalar fissionPower() const noexcept
        {
            return fissionPower_;
        }

        //- Fission power at the start of the time step [W]
        scalar fissionPowerOld() const noexcept
        {
            return fissionPowerOld_;
        }

        //- Precursor powers [W]
        const scalarList& precursorPowers() const noexcept
        {
            return precursorPowers_;
        }

        //- Precursor powers at the start of the time step [W]
        const scalarList& precursorPowersOld() const noexcept
        {
            return precursorPowersOld_;
        }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace neutronicsModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
