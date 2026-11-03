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

#include "tritiumSolubility.H"
#include "IOdictionary.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::tritiumSolubility::tritiumSolubility(const dictionary& dict)
:
    K0_(dict.get<scalar>("KS0")),
    E_(dict.get<scalar>("ES")),
    n_(0.5)
{
    const word law(dict.getOrDefault<word>("solubilityLaw", "sieverts"));

    if (law == "henry")
    {
        n_ = 1;
    }
    else if (law != "sieverts")
    {
        FatalIOErrorInFunction(dict)
            << "Unknown solubilityLaw " << law
            << ". Valid choices: sieverts henry" << exit(FatalIOError);
    }
}


Foam::tritiumSolubility::tritiumSolubility(const objectRegistry& db)
:
    tritiumSolubility
    (
        db.lookupObject<IOdictionary>(tritium::propertiesName)
    )
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

Foam::tmp<Foam::scalarField> Foam::tritiumSolubility::K
(
    const scalarField& T
) const
{
    auto tK = tmp<scalarField>::New(T.size());
    scalarField& Kf = tK.ref();

    forAll(T, i)
    {
        Kf[i] = K(T[i]);
    }

    return tK;
}


Foam::tmp<Foam::scalarField> Foam::tritiumSolubility::concentration
(
    const scalarField& T,
    const scalar p
) const
{
    return K(T)*Foam::pow(max(p, scalar(0)), n_);
}


Foam::scalar Foam::tritiumSolubility::mixedFace
(
    const scalar G,
    const scalar K,
    const scalar n,
    const scalar Gm,
    const scalar Km,
    const scalar CP,
    const scalar cm,
    scalar& dCfdCP
)
{
    // Sieverts material (Cf = K x, cf = Km x^2):
    //   Gm Km x^2 + G K x - (G CP + Gm cm) = 0
    // Henry material (Cf = K x^2, cf = Km x):
    //   G K x^2 + Gm Km x - (G CP + Gm cm) = 0
    const bool sieverts = (n < 1);
    const scalar a = sieverts ? Gm*Km : G*K;
    const scalar b = sieverts ? G*K : Gm*Km;
    const scalar c = max(G*CP + Gm*cm, scalar(0));

    // Root free of cancellation
    const scalar x = (c > 0) ? 2*c/(b + Foam::sqrt(sqr(b) + 4*a*c)) : 0;
    const scalar dxdCP = G/max(2*a*x + b, VSMALL);

    if (sieverts)
    {
        dCfdCP = K*dxdCP;
        return K*x;
    }

    dCfdCP = 2*K*x*dxdCP;
    return K*sqr(x);
}


// ************************************************************************* //
