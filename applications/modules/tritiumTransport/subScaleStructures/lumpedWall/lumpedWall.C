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

#include "lumpedWall.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(lumpedWall, 0);
    addToRunTimeSelectionTable(subScaleStructure, lumpedWall, dictionary);
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::lumpedWall::flux
(
    const scalar C,
    const scalar T,
    const scalar k,
    scalar& J,
    scalar& dJdC
) const
{
    J = 0;
    dJdC = 0;
    if (k <= 0)
    {
        return;
    }

    const scalar K = Kmedium_.K(T);
    const scalar Kwall = Kw(T);

    // Resistance of the medium and the wall in series, in units of
    // sqrt(pressure) per flux
    const scalar R = 1/(k*K) + thickness_/(Dw(T)*Kwall);

    // Driving "pressure" of the medium, C/K
    const scalar x = max(C, scalar(0))/K;

    if (outside_ == outsideType::sieverts)
    {
        J = (x - sqrt(pOut()))/R;
        dJdC = 1/(K*R);
        return;
    }

    // Recombination: J = (x - c_o/Kw)/R = Kr c_o^2 - Kd p, a quadratic in
    // the outer surface concentration c_o, solved in a form free of
    // cancellation
    const scalar a = Kr(T);
    const scalar b = 1/(Kwall*R);
    const scalar s = x/R + a*sqr(Kwall)*pOut();
    const scalar co = 2*s/(b + sqrt(sqr(b) + 4*a*s));

    // An empty wall facing vacuum has no slope (the flux grows as co^2), and
    // a steady state started from zero would be singular: take the outer
    // surface as a perfect sink for this iteration, the next ones linearise
    // the recombination
    if (co <= 0 && a > 0)
    {
        J = x/R;
        dJdC = 1/(K*R);
        return;
    }

    J = (x - co/Kwall)/R;

    const scalar dcodx = (1/R)/(2*a*co + b);
    dJdC = (1 - dcodx/Kwall)/(R*K);
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::lumpedWall::lumpedWall
(
    const word& name,
    const dictionary& dict,
    const fvMesh& mesh
)
:
    pipeWall(name, dict, mesh)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::lumpedWall::linearise
(
    const scalarField& C,
    const scalarField& T,
    const scalarField& magU,
    const scalarField& D,
    const scalar rDeltaT,
    const scalar lambda
)
{
    // Wetted area per unit volume of the medium
    const scalar aw = 4/Dh_;

    forAll(cells_, i)
    {
        const label celli = cells_[i];

        // magU is U*alpha so need to divide
        const scalar k =
            massTransfer(T[celli], magU[celli]/alpha_[i], D[celli]);
        const scalar awCell = alpha_[i]*aw;

        scalar J, dJdC;
        flux(C[celli], T[celli], k, J, dJdC);

        q1_[i] = awCell*dJdC;
        q0_[i] = awCell*J - q1_[i]*C[celli];
    }
}


void Foam::lumpedWall::update(const scalarField& C)
{
    forAll(cells_, i)
    {
        q_[i] = q0_[i] + q1_[i]*C[cells_[i]];
    }
}


// ************************************************************************* //
