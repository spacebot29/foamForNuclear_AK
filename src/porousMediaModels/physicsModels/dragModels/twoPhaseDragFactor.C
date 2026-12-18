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

#include "twoPhaseDragFactor.H"
#include "myOps.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(twoPhaseDragFactor, 0);
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::twoPhaseDragFactor::twoPhaseDragFactor
(
    FSPair& F1SPair,
    FSPair& F2SPair,
    const dictionary& dict
)
:
    IOdictionary
    (
        IOobject
        (
            typeName,
            F1SPair.mesh().time().timeName(),
            F1SPair.mesh(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        dict
    ),
    mesh_(F1SPair.mesh()),
    F1SPair_(F1SPair),
    F2SPair_(F2SPair),
    KdTotU_
    (
        IOobject
        (
            "KdTotU",
            mesh_.time().timeName(),
            mesh_,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh_,
        dimensionedTensor
        (
            "",
            dimDensity*dimVelocity/dimTime,
            tensor
            (
                1, 0, 0,
                0, 1, 0,
                0, 0, 1
            )
        ),
        zeroGradientFvPatchTensorField::typeName
    ),
    KdOtherU_
    (
        IOobject
        (
            "KdOtherU",
            mesh_.time().timeName(),
            mesh_,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh_,
        dimensionedTensor("", dimDensity*dimVelocity/dimTime, Zero),
        zeroGradientFvPatchTensorField::typeName
    ),
    twoPhaseDragMultiplierPtr_
    (
        twoPhaseDragMultiplierModel::New
        (
            mesh_,
            dict.subDict
            (
                "physicsModels"
            ).subDict
            (
                "twoPhaseDragMultiplierModel"
            ),
            mesh_
        )
    )
{}

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::twoPhaseDragFactor::correct()
{
    bool notFirstTimeStep
    (
        (mesh_.time().timeIndex() != mesh_.time().startTimeIndex()+1)
    );

    if (notFirstTimeStep)
    {
        myOps::storePrevIterIfRelax(KdTotU_);
        myOps::storePrevIterIfRelax(KdOtherU_);
    }

    twoPhaseDragMultiplierPtr_->correctField(KdTotU_, KdOtherU_);

    if (notFirstTimeStep)
    {
        KdTotU_.relax();
        KdOtherU_.relax();
    }

    dimensionedScalar minMagU("", dimVelocity, 1e-9);

    //- The two-phase friction is shared by the contact partitions; the
    //  friction where the wall is dry goes to the other fluid alone
    const bool otherIs1
    (
        F1SPair_.fluidRef().name()
     == twoPhaseDragMultiplierPtr_->otherFluid().name()
    );
    F1SPair_.Kd() =
        (F1SPair_.f()*KdTotU_ + scalar(otherIs1)*KdOtherU_)
       /max(F1SPair_.fluidRef().magU(), minMagU);
    F2SPair_.Kd() =
        (F2SPair_.f()*KdTotU_ + scalar(!otherIs1)*KdOtherU_)
       /max(F2SPair_.fluidRef().magU(), minMagU);
}


// ************************************************************************* //
