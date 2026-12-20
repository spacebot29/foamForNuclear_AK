/*---------------------------------------------------------------------------*\
|       ______          _   __           ______                               |
|      / ____/  ___    / | / /          / ____/  ____   ____ _   ____ ___     |
|     / / __   / _ \  /  |/ /  ______  / /_     / __ \ / __ `/  / __ `__ \    |
|    / /_/ /  /  __/ / /|  /  /_____/ / __/    / /_/ // /_/ /  / / / / / /    |
|    \____/   \___/ /_/ |_/          /_/       \____/ \__,_/  /_/ /_/ /_/     |
|    Copyright (C) 2015 - 2022 EPFL                                           |
|                                                                             |
|    Built on OpenFOAM v2512                                                  |
|    Copyright 2011-2016 OpenFOAM Foundation, 2017-2025 OpenCFD Ltd.          |
-------------------------------------------------------------------------------
License
    This file is part of GeN-Foam.

    GeN-Foam is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 2 of the License, or (at your
    option) any later version.

    GeN-Foam is distributed in the hope that it will be useful, but WITHOUT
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

\*---------------------------------------------------------------------------*/

#include "fixedPower.H"
#include "addToRunTimeSelectionTable.H"
#include "structure.H"
#include "fvMatrix.H"
#include "fvmDdt.H"
#include "fvmSup.H"


// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace powerModels
{
    defineTypeNameAndDebug(fixedPower, 0);
    addToRunTimeSelectionTable
    (
        powerModel,
        fixedPower,
        powerModels
    );
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::powerModels::fixedPower::fixedPower
(
    structure& structureRef,
    const dictionary& dicts
)
:
    powerModel
    (
        structureRef,
        dicts
    ),
    powerDensity_
    (
        IOobject
        (
            IOobject::groupName("powerDensity", typeName),
            mesh_.time().timeName(),
            mesh_,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        mesh_,
        dimensionedScalar("", dimPower/dimVol, 0.0),
        zeroGradientFvPatchScalarField::typeName
    ),
    timeProfile_(this->toc().size()),
    timeDependent_(this->toc().size()),
    T_
    (
        IOobject
        (
            IOobject::groupName("T", typeName),
            mesh_.time().timeName(),
            mesh_,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        mesh_,
        dimensionedScalar("", dimTemperature, 0.0),
        zeroGradientFvPatchScalarField::typeName
    ),
    alphaRhoCp_
    (
        IOobject
        (
            IOobject::groupName("alphaRhoCp", typeName),
            mesh_.time().timeName(),
            mesh_
        ),
        mesh_,
        dimensionedScalar("", dimEnergy/dimVol/dimTemperature, 0.0),
        zeroGradientFvPatchScalarField::typeName
    ),
    implicit_(this->toc().size(), false),
    implicitCells_(mesh_.nCells(), false)
{
    this->setInterfacialArea();

    structure_.setRegionField(*this, powerDensity_, "powerDensity");
    structure_.setRegionField(*this, T_, "T");

    // Old-time temperature created here, at the time index of the start:
    // created in the first time step, at the first update, it was stored
    // again by the correctBoundaryConditions of that update, so that the
    // later outer iterations of the step integrated from the updated
    // temperature and the first step was applied twice
    T_.oldTime();

    forAll(this->toc(), regioni)
    {
        word region(this->toc()[regioni]);
        const dictionary& dict(this->subDict(region));

        // Setup cellToRegion_ mapping
        const labelList& regionCells
        (
            structure_.cellLists()[region]
        );
        scalar rhoCp(0);
        if (dict.found("rho") and dict.found("Cp"))
        {
            rhoCp =
                dict.get<scalar>("rho")*
                dict.get<scalar>("Cp");
        }
        else if (dict.found("rhoCp"))
        {
            rhoCp = dict.get<scalar>("rhoCp");
        }
        else
        {
            FatalErrorInFunction
                << "fixedPower region: " << region << " -> "
                << "specify either rhoCp or both rho and Cp"
                << exit(FatalError);
        }
        forAll(regionCells, i)
        {
            label celli(regionCells[i]);
            alphaRhoCp_[celli] = rhoCp;
        }

        // Newton update of the temperature with the derivative of the wall
        // heat flux with respect to the wall temperature (correctImplicit)
        implicit_[regioni] =
            dict.getOrDefault<bool>("implicitWallHeatFlux", false);
        if (implicit_[regioni])
        {
            forAll(regionCells, i)
            {
                implicitCells_[regionCells[i]] = true;
            }
        }

        // Preparing data to update power
        word timeProfileDictName("powerTimeProfile");
        timeDependent_[regioni] = false;
        if (dict.found(timeProfileDictName))
        {
            // Should I reuse the same IOdictionary strategy from pump.C?
            const dictionary& timeProfileDict(dict.subDict(timeProfileDictName));

            timeProfile_.set
            (
                regioni,
                new timeProfile(timeProfileDict, mesh_.time())
            );

            timeDependent_[regioni] = true;

            // Create the old-time power density here, so that it is stored
            // at the start of every time step. Created at the first update,
            // it was stored again, already scaled, at the next update of the
            // same time step: the factor of the first time step was applied
            // twice, and the power stayed off by it for the whole run
            powerDensity_.oldTime();
        }
    }

    // The alphaRhoCp is read as a rhoCp, alpha is multiplied at this step
    alphaRhoCp_ =
        max
        (
            alpha_*alphaRhoCp_,
            dimensionedScalar
            ("", dimEnergy/dimVol/dimTemperature, 1e-69)
        );
    alphaRhoCp_.correctBoundaryConditions();
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::powerModels::fixedPower::~fixedPower()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::powerModels::fixedPower::correctT(volScalarField& T) const
{
    forAll(cellList_, i)
    {
        label celli(cellList_[i]);
        T[celli] = T_[celli];
    }
    // Correct boundary conditions called on T in structure.C after it has
    // been set, cell-by-cell, by all powerModels
}


void Foam::powerModels::fixedPower::powerUpdate()
{
    forAll(this->toc(), regioni)
    {
        word region(this->toc()[regioni]);

        // Setup cellToRegion_ mapping
        const labelList& regionCells
        (
            structure_.cellLists()[region]
        );

        if (timeDependent_[regioni] && timeProfile_[regioni].valid())
        {
            // scalar t(mesh_.time().timeOutputValue()-t0_[regioni]);
            scalar t(mesh_.time().timeOutputValue());
            scalar timeDependentPowerDensity(timeProfile_[regioni].value(t));

            // The following assumes that each coefficient in the timeProfile_
            // array represents a scaling factor relative to the initial power
            // density value. For instance, a coefficient of 1 at position 'i'
            // implies that the power at time step 'i' is equal to the initial
            // value.

            // The power density at each cell and at time t is calculated using:
            //        powerDensity(t - deltat) =
            //                 initialPowerDensity * timeCoefficient(t - deltat)
            //
            //        powerDensity(t) = initialPowerDensity * timeCoefficient(t)

            // Using the previous relations, we can eliminate the initial
            // power value and derive the updated power density.

            const volScalarField& powerDensityOld = powerDensity_.oldTime();

            scalar tOld
            (
                mesh_.time().timeOutputValue() - mesh_.time().deltaT().value()
            );

            scalar timeDependentPowerDensityOld(
                timeProfile_[regioni].value(tOld));

            if (mag(timeDependentPowerDensityOld) < VSMALL)
            {
                FatalErrorInFunction
                    << "The powerTimeProfile of region " << region
                    << " is 0 at t = " << tOld << ". The power density is"
                    << " scaled by the ratio of the profile at t and t - dt,"
                    << " so it cannot be scaled from 0: start the profile"
                    << " from a non-zero value, with the powerDensity of"
                    << " that value"
                    << exit(FatalError);
            }

            forAll(regionCells, i)
            {
                label celli(regionCells[i]);

                powerDensity_[celli] =  timeDependentPowerDensity * (
                    powerDensityOld[celli]/timeDependentPowerDensityOld);
            }
        }

        // After updating the power density, print the total power so that
        // users can debug easier

        scalar totalPower(0.0);

        forAll(cellList_, i)
        {
            label celli(cellList_[i]);
            totalPower +=
                powerDensity_[celli] * alpha_[celli] * mesh_.V()[celli];
        }

        reduce(totalPower, sumOp<scalar>());
        Info<< "Total power in fixedPower model for region "
            << region << " = " << totalPower << " W" << endl;


    }
}

void Foam::powerModels::fixedPower::correct
(
    const volScalarField& HTSum,
    const volScalarField& HSum
)
{
    update(HTSum, HSum, nullptr);
}


void Foam::powerModels::fixedPower::correctImplicit
(
    const volScalarField& HTSum,
    const volScalarField& HSum,
    const volScalarField& dqdTw
)
{
    update(HTSum, HSum, &dqdTw);
}


bool Foam::powerModels::fixedPower::implicitWallHeatFlux() const
{
    return implicit_.found(true);
}


void Foam::powerModels::fixedPower::update
(
    const volScalarField& HTSum,  // == SUM_j [htc_j*T_j*frac_j]
    const volScalarField& HSum,   // == SUM_j [htc_j*frac_j]
    const volScalarField* dqdTwPtr
)
{
    this->powerUpdate();

    //  Power off: fixedPower heats with its own powerDensity_, which is set to
    //  zero here, after the update of the time profile so that the profile
    //  does not restore it (the power density of the neutronics is zeroed as
    //  in the other power models)
    forAll(this->toc(), regioni)
    {
        if(powerOffCriterionModelPtr_.set(regioni))
        {
            if(powerOffCriterionModelPtr_[regioni].powerOffCriterion())
            {
                word region(this->toc()[regioni]);
                const labelList& regionCells
                (
                    structure_.cellLists()[region]
                );
                forAll(regionCells, j)
                {
                    label cellj(regionCells[j]);
                    powerDensity_[cellj] = 0.0;
                    structure_.powerDensityNeutronics()[cellj] = 0.0;
                }
            }
        }
    }
    scalar dt(mesh_.time().deltaT().value());
    volScalarField& T0(T_.oldTime());

    forAll(cellList_, i)
    {
        label celli(cellList_[i]);
        scalar alphaRhoCpByDt(alphaRhoCp_[celli]/dt);
        const scalar& iA(iA_[celli]);
        if (dqdTwPtr && implicitCells_[celli])
        {
            // Newton step: the wall heat flux linearized about the current
            // temperature with its derivative S. S is at least HSum, the
            // slope of the update below, as where the heat flux falls with
            // the wall temperature (transition boiling)
            const scalar S(max((*dqdTwPtr)[celli], HSum[celli]));
            T_[celli] =
                (
                    iA*HTSum[celli]
                +   iA*(S - HSum[celli])*T_[celli]
                +   alpha_[celli]*powerDensity_[celli]
                +   alphaRhoCpByDt*T0[celli]
                )/
                (alphaRhoCpByDt + iA*S);
        }
        else
        {
            T_[celli] =
                (
                    iA*HTSum[celli]
                +   alpha_[celli]*powerDensity_[celli]
                +   alphaRhoCpByDt*T0[celli]
                )/
                (alphaRhoCpByDt + iA*HSum[celli]);
        }
    }
    T_.correctBoundaryConditions();

    /*
    What I did above is equivalent to doing this, but possibly faster, given
    that I might not have to solve the equation for the entire mesh, but only
    over the cells over which the fixedPower models exists. The time
    derivative was hardcoded to be forward Euler

    fvScalarMatrix EEqn
    (
            fvm::ddt(alphaRhoCp_, T_)
        ==
            iA_*HTSum
        -   fvm::Sp(iA_*HSum, T_)
        +   alpha_*powerDensity_
    );
    EEqn.solve();
    T_.correctBoundaryConditions();
    */
}


// ************************************************************************* //
