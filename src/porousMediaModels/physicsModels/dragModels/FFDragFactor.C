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

#include "FFPair.H"
#include "FFDragFactor.H"
#include "myOps.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(FFDragFactor, 0);
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::FFDragFactor::FFDragFactor
(
    const FFPair& pair,
    const dictionary& dict
)
:
    IOdictionary
    (
        IOobject
        (
            "FFDragFactor."+typeName+"."+pair.name()+"."+dict.dictName(),
            pair.mesh().time().timeName(),
            pair.mesh(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        dict
    ),
    pair_(pair),
    coeffReg_(*this),
    rhoc_(pair_.rhoContinuous()),
    Dhd_(pair_.DhDispersed()),
    magUr_(pair_.magUr()),
    alphaDispersed_(pair_.alphaDispersed()),
    formulation_
    (
        dict.lookupOrDefault<word>
        (
            "formulation",
            "legacy"
        )
    )
{
    fdPtr_.reset
    (
        FFDragCoefficientModel::New
        (
            pair_,
            *this,
            coeffReg_
        )
    );

    if
    (
        formulation_ != "legacy"
     && formulation_ != "standardDispersed"
    )
    {
        FatalIOErrorInFunction(dict)
            << "Unknown fluid-fluid drag formulation "
            << formulation_ << nl
            << "Valid choices are legacy and standardDispersed"
            << exit(FatalIOError);
    }

    if
    (
        formulation_ == "standardDispersed"
     && !fdPtr_->supportsStandardDispersedDrag()
    )
    {
        FatalIOErrorInFunction(dict)
            << "Drag model " << dict.get<word>("type")
            << " does not explicitly support formulation "
            << "standardDispersed" << nl
            << "Use formulation legacy or a model exposing physical Cd."
            << exit(FatalIOError);
    }

    Info<< nl
        << "Fluid-fluid drag formulation" << nl
        << "    pair        : " << pair_.name() << nl
        << "    formulation : " << formulation_ << nl
        << endl;
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::FFDragFactor::correctField(volScalarField& Kd) const
{
    if (formulation_ == "standardDispersed")
    {
        forAll(pair_.mesh().cells(), i)
        {
            const scalar alphaD =
                max(alphaDispersed_[i], scalar(0.0));

            // Standard dispersed bubbly-flow drag:
            //
            // Kd = 3/4 alphaD rhoC Cd |Ur| / dB
            //
            // The force in the phase momentum equations is
            // Kd (Ud - Uc), with equal and opposite signs.
            Kd[i] =
                0.75
               *alphaD
               *rhoc_[i]
               *magUr_[i]
               *fdPtr_->physicalCd(i)
               /Dhd_[i];
        }
    }
    else
    {
        const volScalarField& a1(pair_.fluid1());
        const volScalarField& a2(pair_.fluid2());

        forAll(pair_.mesh().cells(), i)
        {
            // Historical GeN-Foam convention retained unchanged.
            Kd[i] =
                (a1[i]+a2[i])
               *(0.5/Dhd_[i])
               *rhoc_[i]
               *magUr_[i]
               *fdPtr_->value(i);
        }
    }
}


void Foam::FFDragFactor::correctCdReField
(
    volScalarField& CdRe
) const
{
    forAll(pair_.mesh().cells(), i)
    {
        CdRe[i] = fdPtr_->CdRe(i);
    }

    CdRe.correctBoundaryConditions();
}


// ************************************************************************* //
