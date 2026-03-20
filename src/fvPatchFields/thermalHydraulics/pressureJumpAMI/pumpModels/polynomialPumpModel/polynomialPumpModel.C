/*---------------------------------------------------------------------------*\
|       ______          _   __           ______                               |
|      / ____/  ___    / | / /          / ____/  ____   ____ _   ____ ___     |
|     / / __   / _ \  /  |/ /  ______  / /_     / __ \ / __ `/  / __ `__ \    |
|    / /_/ /  /  __/ / /|  /  /_____/ / __/    / /_/ // /_/ /  / / / / / /    |
|    \____/   \___/ /_/ |_/          /_/       \____/ \__,_/  /_/ /_/ /_/     |
|    Copyright (C) 2015 - 2022 EPFL                                           |
|                                                                             |
|    Built on OpenFOAM v2506                                                  |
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

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

#include "polynomialPumpModel.H"
#include "fvMesh.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(polynomialPumpModel, 0);
    addToRunTimeSelectionTable(pumpModel, polynomialPumpModel, dictionary);
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::polynomialPumpModel::polynomialPumpModel
(
    const fvPatch& patch,
    const dictionary& dict
)
:
    pumpModel(patch, dict),
    coeffs_(dict.getOrDefault<scalarList>("coeffs", scalarList(1, Zero))),
    speedTable_(nullptr),
    nominalSpeed_(1)
{
    if (dict.found("speedTable"))
    {
        speedTable_ =
            Function1<scalar>::New
            (
                "speedTable",
                dict,
                &patch.boundaryMesh().mesh()
            );
        nominalSpeed_ = dict.get<scalar>("nominalSpeed");
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::scalar Foam::polynomialPumpModel::pumpHead
(
    scalar volFlow,
    scalar rhoMean,
    scalar magG
)
{
    scalarList correctedCoeffs(coeffs_);

    if (speedTable_.valid())
    {
        const scalar t = patch_.boundaryMesh().mesh().time().value();
        const scalar speedRatio = speedTable_->value(t) / nominalSpeed_;

        if (speedRatio < SMALL)
        {
            return 0;
        }

        forAll(correctedCoeffs, i)
        {
            correctedCoeffs[i] *= pow(speedRatio, scalar(2 - i));
        }
    }

    scalar head = 0;
    forAll(correctedCoeffs, i)
    {
        head += correctedCoeffs[i] * pow(volFlow, scalar(i));
    }

    return head * rhoMean * magG;
}


void Foam::polynomialPumpModel::write(Ostream& os) const
{
    os.writeEntry("type", type());
    coeffs_.writeEntry("coeffs", os);
    if (speedTable_.valid())
    {
        speedTable_->writeData(os);
        os.writeEntry("nominalSpeed", nominalSpeed_);
    }
}

// ************************************************************************* //
