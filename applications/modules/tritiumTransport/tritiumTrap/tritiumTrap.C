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

#include "tritiumTrap.H"
#include "tritiumArrhenius.H"
#include "zeroGradientFvPatchFields.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::tritiumTrap::tritiumTrap
(
    const word& name,
    const dictionary& dict,
    const fvMesh& mesh
)
:
    name_(name),
    k0_(dict.get<scalar>("k0")),
    Ek_(dict.get<scalar>("Ek")),
    p0_(dict.get<scalar>("p0")),
    Ep_(dict.get<scalar>("Ep")),
    eta_(0),
    densityMax_(GREAT),
    A0_(0),
    EA_(0),
    n_
    (
        IOobject
        (
            "n_" + name,
            mesh.time().timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            dict.found("damage") ? IOobject::AUTO_WRITE : IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar(dimless/dimVolume, dict.get<scalar>("density")),
        fvPatchFieldBase::zeroGradientType()
    ),
    Ct_
    (
        IOobject
        (
            "Ct_" + name,
            mesh.time().timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar(dimless/dimVolume, Zero),
        fvPatchFieldBase::zeroGradientType()
    ),
    a_(mesh.nCells(), Zero),
    b_(mesh.nCells(), Zero)
{
    if (dict.found("damage"))
    {
        const dictionary& damageDict = dict.subDict("damage");
        eta_ = damageDict.get<scalar>("eta");
        densityMax_ = damageDict.get<scalar>("densityMax");
        A0_ = damageDict.getOrDefault<scalar>("A0", 0);
        EA_ = damageDict.getOrDefault<scalar>("EA", 0);
    }

    // If the trap density is given as field, then
    // make it AUTO_WRITE
    if
    (
        IOobject(n_.name(), mesh.time().timeName(), mesh)
            .typeHeaderOk<volScalarField>(true)
    )
    {
        n_.writeOpt(IOobject::AUTO_WRITE);
    }

    Info<< "    trap " << name_ << ": k0 " << k0_ << " Ek " << Ek_
        << " p0 " << p0_ << " Ep " << Ep_;
    if (evolving())
    {
        Info<< ", damage eta " << eta_ << " densityMax " << densityMax_
            << " A0 " << A0_ << " EA " << EA_;
    }
    Info<< endl;
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::tritiumTrap::updateDensity
(
    const scalarField& T,
    const scalarField& damageRate,
    const scalar rDeltaT
)
{
    if (!evolving())
    {
        return;
    }

    // Implicit Euler on dn/dt = eta phi (1 - n/nMax) - A n, from the
    // old-time density so that repeated calls in a time step agree
    const scalarField n0(n_.oldTime().primitiveField());
    scalarField& n = n_.primitiveFieldRef();

    forAll(n, celli)
    {
        const scalar creation = eta_*damageRate[celli];
        const scalar A = tritium::arrhenius(A0_, EA_, T[celli]);
        const scalar den = rDeltaT + creation/densityMax_ + A;

        if (den > VSMALL)
        {
            n[celli] = (rDeltaT*n0[celli] + creation)/den;
        }
    }

    n_.correctBoundaryConditions();
}


void Foam::tritiumTrap::linearise
(
    const scalarField& T,
    const scalarField& Cm,
    const scalar rDeltaT,
    const scalar lambda
)
{
    // Implicit Euler:
    //   (Ct - Ct0) rDeltaT = k Cm (n - Ct) - (p + lambda) Ct
    // gives Ct(Cm) = (rDeltaT Ct0 + k n Cm)/(rDeltaT + k Cm + p + lambda),
    // linearised around the last Cm (Newton): Ct = a + b Cm. The slope
    // accounts for the filling of the trap, so nearly full traps converge
    // as fast as empty ones
    const scalarField& Ct0 = Ct_.oldTime().primitiveField();
    const scalarField& n = n_.primitiveField();

    forAll(a_, celli)
    {
        const scalar k = tritium::arrhenius(k0_, Ek_, T[celli]);
        const scalar p = tritium::arrhenius(p0_, Ep_, T[celli]);
        const scalar C = max(Cm[celli], scalar(0));
        const scalar den = max(rDeltaT + k*C + p + lambda, VSMALL);

        const scalar Ct = (rDeltaT*Ct0[celli] + k*n[celli]*C)/den;

        // dCt/dCm; zero if the density dropped below the trapped amount
        b_[celli] =
            max
            (
                k*(rDeltaT*(n[celli] - Ct0[celli]) + n[celli]*(p + lambda))
               /sqr(den),
                scalar(0)
            );
        a_[celli] = Ct - b_[celli]*C;
    }
}


void Foam::tritiumTrap::addSink
(
    scalarField& Sp,
    scalarField& Su,
    const scalarField& alpha,
    const scalar rDeltaT,
    const scalar lambda
) const
{
    // Use the computed coefficients to account for traps
    // in the Cm matrix
    const scalarField& Ct0 = Ct_.oldTime().primitiveField();

    Sp += alpha*((rDeltaT + lambda)*b_);
    Su += alpha*(rDeltaT*Ct0 - (rDeltaT + lambda)*a_);
}


void Foam::tritiumTrap::update(const volScalarField& Cm)
{
    Ct_.primitiveFieldRef() = a_ + b_*Cm.primitiveField();
    Ct_.correctBoundaryConditions();
}


// ************************************************************************* //
