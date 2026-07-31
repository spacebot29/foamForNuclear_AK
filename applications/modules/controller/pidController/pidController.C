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

#include "pidController.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace logicBlocks
{
    defineTypeNameAndDebug(pidController, 0);
    addToRunTimeSelectionTable
    (
        logicBlock,
        pidController,
        dictionary
    );
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::logicBlocks::pidController::pidController
(
    dynamicFvMesh& mesh,
    const dictionary& dict,
    IOdictionary& controllerState
)
:
    logicBlock(mesh, dict, controllerState),
    gain_(dict.get<scalar>("gain")),
    integrationTimeConstant_(dict.lookupOrDefault<scalar>("integrationTimeConstant", 0.0)),
    derivativeTimeConstant_(dict.lookupOrDefault<scalar>("derivativeTimeConstant", 0.0)),
    error_(0),
    oldErrorM1_(error_),
    oldErrorM2_(error_),
    // cumulatedError_(0),
    // oldCumulatedError_(cumulatedError_),
    oldOutputValue_(outputValue_),
    dt_(runTime().deltaTValue()),
    oldDeltaT_(dt_),
    targetRegionType_(dict.get<word>("targetRegionType")),
    limiterMin_(dict.lookupOrDefault<scalar>("limiterMin", 0.0)),
    limiterMax_(dict.lookupOrDefault<scalar>("limiterMax", 0.0)),
    isAntiWindup_(false),
    oldTimeIndex_(-1),
    residual_(0)
{
    if (controllerState_.found(name_))
    {
        error_ = controllerState_
            .subDict(name_)
            .lookupOrDefault<scalar>("error", 0.0);

        oldErrorM1_ = controllerState_
            .subDict(name_)
            .lookupOrDefault<scalar>("oldErrorM1", error_);

        oldErrorM2_ = controllerState_
            .subDict(name_)
            .lookupOrDefault<scalar>("oldErrorM2", oldErrorM1_);

        oldDeltaT_ = controllerState_
            .subDict(name_)
            .lookupOrDefault<scalar>("oldDeltaT", oldDeltaT_);

        // oldOutputValue_ = controllerState_
        //     .subDict(name_)
        //     .lookupOrDefault<scalar>("oldOutputValue", outputValue_);
    }


    if (targetRegionType_ == "cellZone")
    {
        const cellZoneMesh& cellZones(mesh_.cellZones());
        const word cellZoneName(dict_.get<word>("targetRegionName"));
        const labelList& cellIds(cellZones[cellZoneName]);

        for (label cellI : cellIds)
        {
            targetCellZone_.append(cellI);
        }
    }

    if (limiterMin_ > limiterMax_)
    {
        FatalIOErrorInFunction(runTime_.constant())
            << "limiterMin must be lower than limiterMax, found min="
            << limiterMin_ << " and max=" << limiterMax_
            << exit(FatalIOError);
    }
    else if (limiterMax_ != limiterMin_)
    {
        isAntiWindup_ = true;

        Info<< "PID Controller " << name_ << " with anti-windup, limits: ["
            << limiterMin_ << "; " << limiterMax_ << "]"
            << endl;
    }
}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

// Solve according to flags
void Foam::logicBlocks::pidController::correct()
{
    if (oldTimeIndex_ != runTime().timeIndex())
    {
        // Start a new time step
        oldTimeIndex_ = runTime().timeIndex();
        oldOutputValue_ = outputValue_;
        oldErrorM2_ = oldErrorM1_;
        oldErrorM1_ = error_;
        oldDeltaT_ = dt_;
        // oldCumulatedError_ = cumulatedError_;
    }

    dt_ = runTime().deltaTValue();
    // const scalar oldInput = inputField_.oldTime()[0];
    const scalar newInput(getInputValue());
    const scalar targetField(getTargetValue());

    error_ = targetField - newInput;

    scalar coeff0( 1.0);
    scalar coeff1(-1.0);
    scalar coeff2( 0.0);
    if (integrationTimeConstant_ != 0)
    {
        coeff0 += dt_/integrationTimeConstant_;
        // coeff0 += 0.5*dt_/integrationTimeConstant_;
        // coeff1 += 0.5*dt_/integrationTimeConstant_;
    }
    if (derivativeTimeConstant_ != 0)
    {
        coeff0 += derivativeTimeConstant_/dt_;
        coeff1 += -derivativeTimeConstant_ * (1.0/dt_ + 1.0/oldDeltaT_);
        coeff2 += derivativeTimeConstant_/oldDeltaT_;
    }

    const scalar newOutput
    (
        oldOutputValue_ + gain_ * (
            coeff0 * error_ +
            coeff1 * oldErrorM1_ +
            coeff2 * oldErrorM2_
        )
    );

    /*
    scalar newOutput(gain_ * error_);
    if (integrationTimeConstant_ != 0)
    {
        // coeff0 += dt_/integrationTimeConstant_;
        // coeff0 += 0.5*dt_/integrationTimeConstant_;
        // coeff1 += 0.5*dt_/integrationTimeConstant_;
        cumulatedError_ = oldCumulatedError_ + gain_ * dt_/integrationTimeConstant_ * error_;

        newOutput += cumulatedError_;
    }
    if (derivativeTimeConstant_ != 0)
    {
        newOutput += gain_ * derivativeTimeConstant_/dt_ * (error_ - oldErrorM1_);
        // coeff1 += -derivativeTimeConstant_ * (1.0/dt_ + 1.0/oldDeltaT_);
        // coeff2 += derivativeTimeConstant_/oldDeltaT_;
    }
    */

    if (isAntiWindup_ && newOutput < limiterMin_)
    {
        outputValue_ = limiterMin_;
    }
    else if (isAntiWindup_ && limiterMax_ < newOutput)
    {
        outputValue_ = limiterMax_;
    }
    else
    {
        outputValue_ = newOutput;
    }

    // Print
    Info<< "PID Controller " << name_ << nl
        << tab << "Target: " << targetRegionType_ << " = " << targetField << nl
        << tab << "Input:  " << inputField_ << " = " << newInput << nl
        << tab << "Output: " << outputField_ << " = " << outputValue_
        << endl;

    // Write on disk
    dictionary tmpDict;
    tmpDict.set("error", error_);
    tmpDict.set("oldErrorM1", oldErrorM1_);
    tmpDict.set("oldErrorM2", oldErrorM2_);
    tmpDict.set("oldDeltaT", oldDeltaT_);

    controllerState_.set(inputField_, newInput);
    controllerState_.set(name_, tmpDict);
}


Foam::scalar Foam::logicBlocks::pidController::maxDeltaT()
{
    // #include "logicMaxDeltaT.H"

    // return(newDeltaT);
    return GREAT;
}


Foam::scalar Foam::logicBlocks::pidController::getTargetValue() const
{
    if (targetRegionType_ == "value")
    {
        return(dict_.get<scalar>("targetField"));
    }
    else if (targetRegionType_ == "uniform")
    {
        return
        (
            controllerState_.get<scalar>(dict_.get<word>("targetField"))
        );
    }
    else if (targetRegionType_ == "cellZone")
    {
        scalarField Vi(mesh_.V(), targetCellZone_);

        const volScalarField& field(mesh_.lookupObject<volScalarField>(dict_.get<word>("targetField")));

        scalar total(0);
        forAll(targetCellZone_, cellI)
        {
            total += field[targetCellZone_[cellI]] * Vi[cellI];
        }

        return(total / gSum(Vi));
    }
    else if (targetRegionType_ == "faceZone")
    {
        // label faceI(inputCellZone_[0]);
        const word zoneName(dict_.get<word>("targetRegionName"));
        label patchId = mesh_.boundaryMesh().findPatchID(zoneName);

        return
        (
            gAverage(mesh_.lookupObject<volScalarField>(inputField_).boundaryField()[patchId])
        );
    }
    else
    {
        FatalIOErrorInFunction(runTime_.constant())
            << "Available types 'value', 'uniform' or 'cellZone' or 'faceZone'"
            << exit(FatalIOError);
    }

    return(0);
}


// ************************************************************************* //