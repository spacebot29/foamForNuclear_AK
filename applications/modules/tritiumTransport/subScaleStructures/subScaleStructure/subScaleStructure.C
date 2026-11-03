/*---------------------------------------------------------------------------*\
|       ______          _   __           ______                               |
|      / ____/  ___    / | / /          / ____/  ____   ____ _   ____ ___     |
|     / / __   / _ \  /  |/ /  ______  / /_     / __ \ / __ `/  / __ `__ \    |
|    / /_/ /  /  __/ / /|  /  /_____/ / __/    / /_/ // /_/ /  / / / / / /    |
|    \____/   \___/ /_/ |_/          /_/       \____/ \__,_/  /_/ /_/ /_/     |
|    Copyright (C) 2015 - 2026 EPFL                                           |
|                                                                             |
|    Built on OpenFOAM v2606                                                  |
|    Copyright 2011-2016 OpenFOAM Foundation, 2017-2026 OpenCFD Ltd.          |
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

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

#include "subScaleStructure.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(subScaleStructure, 0);
    defineRunTimeSelectionTable(subScaleStructure, dictionary);
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::subScaleStructure::subScaleStructure
(
    const word& name,
    const dictionary& dict,
    const fvMesh& mesh
)
:
    name_(name),
    mesh_(mesh),
    cells_(),
    q0_(),
    q1_(),
    q_(),
    alpha_()
{
    const label zonei = mesh.cellZones().findZoneID(name);
    if (zonei < 0)
    {
        FatalIOErrorInFunction(dict)
            << "Sub-scale structure " << name << ": no cell zone " << name
            << " in region " << mesh.name() << nl
            << "    The structures are named after the cell zones they "
            << "line; zones: " << mesh.cellZones().names()
            << exit(FatalIOError);
    }

    cells_ = mesh.cellZones()[zonei];
    q0_.setSize(cells_.size(), Zero);
    q1_.setSize(cells_.size(), Zero);
    q_.setSize(cells_.size(), Zero);
    alpha_.setSize(cells_.size(), scalar(1));
}


// * * * * * * * * * * * * * * * * Selectors * * * * * * * * * * * * * * * //

Foam::autoPtr<Foam::subScaleStructure> Foam::subScaleStructure::New
(
    const word& name,
    const dictionary& dict,
    const fvMesh& mesh
)
{
    const word modelType(dict.get<word>("type"));

    auto* ctorPtr = dictionaryConstructorTable(modelType);

    if (!ctorPtr)
    {
        FatalIOErrorInLookup
        (
            dict,
            "subScaleStructure",
            modelType,
            *dictionaryConstructorTablePtr_
        ) << exit(FatalIOError);
    }

    return autoPtr<subScaleStructure>(ctorPtr(name, dict, mesh));
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::subScaleStructure::addSink(scalarField& Sp, scalarField& Su) const
{
    forAll(cells_, i)
    {
        Sp[cells_[i]] += q1_[i];
        Su[cells_[i]] -= q0_[i];
    }
}


void Foam::subScaleStructure::setAlpha(const scalarField& alpha)
{
    forAll(cells_, i)
    {
        alpha_[i] = alpha[cells_[i]];
    }
}


Foam::scalar Foam::subScaleStructure::uptake() const
{
    const scalarField& V = mesh_.V();

    scalar total = 0;
    forAll(cells_, i)
    {
        total += q_[i]*V[cells_[i]];
    }

    return returnReduce(total, sumOp<scalar>());
}


// ************************************************************************* //
