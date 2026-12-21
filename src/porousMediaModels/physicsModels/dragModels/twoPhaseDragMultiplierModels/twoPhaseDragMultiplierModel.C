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

#include "twoPhaseDragMultiplierModel.H"
#include "dryoutWallFriction.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(twoPhaseDragMultiplierModel, 0);
    defineRunTimeSelectionTable
    (
        twoPhaseDragMultiplierModel,
        twoPhaseDragMultiplierModels
    );
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::twoPhaseDragMultiplierModel::twoPhaseDragMultiplierModel
(
    const fvMesh& mesh,
    const dictionary& dict,
    const objectRegistry& objReg
)
:
    IOdictionary
    (
        IOobject
        (
            typeName,
            mesh.time().timeName(),
            objReg,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        dict
    ),
    mesh_(mesh),
    mFluidPtr_(nullptr),
    oFluidPtr_(nullptr),
    mKd_(nullptr),
    maxPhi2_
    (
        dict.getOrDefault<scalar>("maxPhi2", 1000)
    ),
    oKd_(nullptr),
    DhPtr_(nullptr),
    filmBreakdown_(false),
    criticalFilmThickness_
    (
        dict.getOrDefault<scalar>("criticalFilmThickness", 25e-6)
    )
{
    //  Set ptr to multiplier fluid
    mFluidPtr_ =
        &(
            mesh_.lookupObject<fluid>
            (
                word("alpha."+this->get<word>("multiplierFluid"))
            )
        );

    //  Set ptr to other fluid
    HashTable<const fluid*> fluids(mesh_.lookupClass<fluid>());
    wordList fluidNames(fluids.toc());
    oFluidPtr_ = (fluidNames[0] == "alpha."+mFluidPtr_->name()) ?
        fluids[fluidNames[1]] : fluids[fluidNames[0]];

    //  Set ptr to mKd
    const FSPair& pair
    (
        mesh_.lookupObject<FSPair>(mFluidPtr_->name()+".structure")
    );
    mKd_ = &(pair.Kd());
    DhPtr_ = &(pair.structureRef().Dh());

    //  Drag of the other fluid, for its friction where the wall is dry
    const FSPair& oPair
    (
        mesh_.lookupObject<FSPair>(oFluidPtr_->name()+".structure")
    );
    if (!oPair.hasDragModels())
    {
        FatalIOErrorInFunction(dict)
            << "the wall friction of the two-phase multiplier needs the drag "
            << "of the other fluid alone at dryout: give a drag model for "
            << "\"" << oPair.name() << "\" in dragModels (for instance the "
            << "correlation of \"" << pair.name() << "\")"
            << exit(FatalIOError);
    }
    const label nUncovered(oPair.nCellsWithoutDragModel());
    if (nUncovered > 0)
    {
        FatalIOErrorInFunction(dict)
            << "the drag models of \"" << oPair.name() << "\" do not cover "
            << nUncovered << " cells of the mesh: the two-phase multiplier "
            << "acts in every cell and needs the drag of the other fluid "
            << "alone there; give a drag model for every zone"
            << exit(FatalIOError);
    }
    oKd_ = &(oPair.Kd());

    const word dryout
    (
        dict.getOrDefault<word>("dryoutModel", "vapourFloor")
    );
    if (dryout == "filmBreakdown")
    {
        filmBreakdown_ = true;
        if (!mFluidPtr_->isLiquid())
        {
            FatalIOErrorInFunction(dict)
                << "dryoutModel filmBreakdown describes the breakdown of a "
                << "liquid film: multiplierFluid " << mFluidPtr_->name()
                << " must have stateOfMatter liquid"
                << exit(FatalIOError);
        }
    }
    else if (dryout != "vapourFloor")
    {
        FatalIOErrorInFunction(dict)
            << "dryoutModel " << dryout << " not known: use vapourFloor or "
            << "filmBreakdown" << exit(FatalIOError);
    }
    if (criticalFilmThickness_ <= 0)
    {
        FatalIOErrorInFunction(dict)
            << "criticalFilmThickness must be positive"
            << exit(FatalIOError);
    }
}

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

bool Foam::twoPhaseDragMultiplierModel::onePhase(const label& celli) const
{
    return (mFluidPtr_->normalized()[celli] > 0.9999);
}

//  Default value
Foam::scalar Foam::twoPhaseDragMultiplierModel::phi2
(
    const label& celli
) const
{
    return 1.0;
}

Foam::tensor Foam::twoPhaseDragMultiplierModel::value
(
    const label& celli
) const
{
    //- Single-phase friction of the multiplier fluid with the hydraulic
    //  diameter of the structure: its drag model takes the prefactor from
    //  the diameter of the fluid, which is that of the drops or bubbles where
    //  the fluid is dispersed (equal to that of the structure where it is
    //  continuous, and then left unchanged)
    tensor mKdWall((*mKd_)[celli]);
    const scalar mDh(mFluidPtr_->Dh()[celli]);
    const scalar Dh((*DhPtr_)[celli]);
    if (mDh != Dh)
    {
        mKdWall *= mDh/Dh;
    }
    return
        tensor
        (
            min(maxPhi2_, phi2(celli))*mKdWall*
            sqr(max(mFluidPtr_->normalized()[celli], 1e-9))*
            mFluidPtr_->magU()[celli]
        );
}

Foam::scalar Foam::twoPhaseDragMultiplierModel::wettedFraction
(
    const label& celli
) const
{
    if (!filmBreakdown_)
    {
        return 1.0;
    }
    //- Film breakdown into rivulets of thickness delta_c (TRACE theory
    //  manual, eq. 4-181): fraction of the wall covered by the multiplier
    //  fluid, with the thin-film approximation
    return
        dryoutWallFriction::wettedFraction
        (
            mFluidPtr_->normalized()[celli],
            (*DhPtr_)[celli],
            criticalFilmThickness_
        );
}

void Foam::twoPhaseDragMultiplierModel::correctField
(
    volTensorField& KdTotU,
    volTensorField& KdOtherU
) const
{
    const volScalarField& oAlpha(oFluidPtr_->normalized());
    const volScalarField& oMagU(oFluidPtr_->magU());
    const volScalarField& oDh(oFluidPtr_->Dh());
    forAll(mesh_.cells(), i)
    {
        const tensor twoPhase(this->value(i));

        //- Drag of the other fluid with the hydraulic diameter of the
        //  structure: its drag model takes the prefactor from the diameter
        //  of the fluid, which is that of the bubbles or drops where the
        //  fluid is dispersed (the Reynolds number already uses the
        //  structure diameter)
        const tensor oKdWall((*oKd_)[i]*oDh[i]/(*DhPtr_)[i]);
        if (filmBreakdown_)
        {
            //- Wetted part of the wall: two-phase friction; dry part: the
            //  other fluid with its own friction factor and velocity (TRACE
            //  theory manual, eq. 4-182, 4-183)
            dryoutWallFriction::filmBreakdown
            (
                wettedFraction(i), twoPhase, oKdWall, oMagU[i],
                KdTotU[i], KdOtherU[i]
            );
        }
        else
        {
            //- Floor at the friction of the other fluid flowing alone at its
            //  own mass flux (the limit of the Lockhart-Martinelli form as
            //  the multiplier fluid vanishes); the part above the two-phase
            //  friction goes to the other fluid
            dryoutWallFriction::vapourFloor
            (
                twoPhase, oKdWall, oAlpha[i], oMagU[i],
                KdTotU[i], KdOtherU[i]
            );
        }
    }
    KdTotU.correctBoundaryConditions();
    KdOtherU.correctBoundaryConditions();
}

// ************************************************************************* //
