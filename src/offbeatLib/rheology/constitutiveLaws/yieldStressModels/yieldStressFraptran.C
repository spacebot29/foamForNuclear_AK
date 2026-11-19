/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2013 OpenFOAM Foundation
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

#include "yieldStressFraptran.H"
#include "addToRunTimeSelectionTable.H"

#include "fvm.H"
#include "fvc.H"
#include "PstreamReduceOps.H"
#include "Tuple2.H"
#include "globalFieldLists.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(yieldStressFraptran, 0);
    addToRunTimeSelectionTable
    (
        yieldStressModel, 
        yieldStressFraptran, 
        dictionary
    );
}

// * * * * * * * * * * * * * Static Member Functions * * * * * * * * * * * * //


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::yieldStressFraptran::flowStress
(
    const scalar K,
    const scalar n,
    const scalar m,
    const scalar E,
    const scalar epsilonPEqOld,
    const scalar ddtEpsilonEq,
    scalar& sigmaY,
    scalar& Hp
) const
{
    // MATPRO: sigma = K*eps^n*(rate/1e-3)^m, with eps = elastic limit strain
    // + equivalent plastic strain at the start of the time step
    const scalar Krate = K*pow(ddtEpsilonEq/1e-3, m);
    const scalar epsilonY = pow(Krate/E, 1/(1 - n));
    const scalar epsilonEq = epsilonY + epsilonPEqOld;

    sigmaY = Krate*pow(epsilonEq, n);
    Hp = n*Krate*pow(epsilonEq, n - 1);
}


// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::yieldStressFraptran::yieldStressFraptran
(
    const fvMesh& mesh,
    const dictionary& lawDict
)
:
    yieldStressModel(mesh, lawDict),
    fastFluenceName_(lawDict.lookupOrDefault<word>("fastFluenceName", "fastFluence")),
    fastFluence_(nullptr),
    CWValue_(readScalar(lawDict.lookup("CW"))),
    Kcoeff_(createOrLookup<scalar>(mesh, "Kcoeff", dimless, 0.0, "zeroGradient")),
    m_(createOrLookup<scalar>(mesh, "m", dimless, 0.0, "zeroGradient")),
    n_(createOrLookup<scalar>(mesh, "n", dimless, 0.0, "zeroGradient"))
{}

// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::yieldStressFraptran::~yieldStressFraptran()
{}


// * * * * * * * * * * * * * * * * Selectors  * * * * * * * * * * * * * * * * //

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::yieldStressFraptran::correctYieldStress
(
    const labelList& addr
)
{
    if (fastFluence_ == nullptr)
    {
        if (!mesh_.foundObject<volScalarField>(fastFluenceName_))
        {
            FatalErrorInFunction
                << "Fast fluence field '" << fastFluenceName_
                << "' not found. Select a fastFlux model in solverDict."
                << abort(FatalError);
        }

        fastFluence_ = &mesh_.lookupObject<volScalarField>(fastFluenceName_);
    }

    ///- Elastic modulus and temperature
    const volScalarField& E(mesh_.lookupObject<volScalarField>("E"));
    const volScalarField& Temp(mesh_.lookupObject<volScalarField>("T"));

    const volSymmTensorField& epsilonOld(mesh_.lookupObject<volSymmTensorField>("epsilon").oldTime());

    //- strain rate exponent m
    forAll(addr, addrI)
    {
        const label cellI = addr[addrI];
        scalar T = Temp.internalField()[cellI];

        if(T < 750)
        {
            m_[cellI] = 0.015;
        }
        if(750 <= T && T <= 800)
        {
            m_[cellI] = 7.458e-4*T - 0.544338;
        }   
        if(T > 800)
        {
            m_[cellI] = 3.24124e-4*T - 0.20701;
        }

        const cell& c = mesh_.cells()[cellI];  

        forAll(c, faceI)
        {
            const label patchID = mesh_.boundaryMesh().whichPatch(c[faceI]);
            
            if (patchID > -1 and sigmaY_.boundaryField()[patchID].size())
            {
                const label faceID = mesh_.boundaryMesh()[patchID].whichFace(c[faceI]);
                
                const scalarField& Tp = Temp.boundaryField()[patchID];
                scalarField& mp = m_.boundaryFieldRef()[patchID];

                T = Tp[faceID];
                
                if(T < 750)
                {
                    mp[faceID] = 0.015;
                }
                if(750 <= T && T <= 800)
                {
                    mp[faceID] = 7.458e-4*T - 0.544338;
                }   
                if(T > 800)
                {
                    mp[faceID] = 3.24124e-4*T - 0.20701;
                }
            }
        }

    }

    //- strain hardening exponent n
    forAll(addr, addrI)
    {
        const label cellI = addr[addrI];
        scalar T = Temp.internalField()[cellI];
        const scalar phi = fastFluence_ ? (*fastFluence_)[cellI] * 1e4 : 0.0;

        if(T < 419.4)
        {
            n_[cellI] = 0.11405;
        }
        else if(419.4 <= T && T <= 1099.0722)
        {
            n_[cellI] = -9.490e-2 + 1.165e-3*T - 1.992e-6*pow(T, 2) + 9.558e-10*pow(T, 3);
        }
        else if(1099.0722 <= T && T <= 1600)
        {
            n_[cellI] = -0.22655119 + 2.5e-4*T;
        }
        else if(T > 1600)
        {
            n_[cellI] = 0.17344880;
        }

        if(phi < 0.1e25){
            n_[cellI] *= 1.321 + 0.48e-25*phi;
        }
        else if(0.1e25 <= phi && phi < 2e25){
            n_[cellI] *= 1.369 + 0.096e-25*phi;
        }
        else if(2e25 <= phi && phi < 7.5e25){
            n_[cellI] *= 1.5435 + 0.008727e-25*phi;
        }
        else if(phi >= 7.5e25){
            n_[cellI] *= 1.608953;
        }

        const cell& c = mesh_.cells()[cellI];

        forAll(c, faceI)
        {
            const label patchID = mesh_.boundaryMesh().whichPatch(c[faceI]);

            if (patchID > -1 and sigmaY_.boundaryField()[patchID].size())
            {
                const label faceID = mesh_.boundaryMesh()[patchID].whichFace(c[faceI]);

                const scalarField& Tp = Temp.boundaryField()[patchID];
                scalarField& np = n_.boundaryFieldRef()[patchID];
                const scalar phiF = fastFluence_ ?
                    fastFluence_->boundaryField()[patchID][faceID] * 1e4 : 0.0;

                T = Tp[faceID];

                if(T < 419.4)
                {
                    np[faceID] = 0.11405;
                }
                else if(419.4 <= T && T <= 1099.0722)
                {
                    np[faceID] = -9.490e-2 + 1.165e-3*T - 1.992e-6*pow(T, 2) + 9.558e-10*pow(T, 3);
                }
                else if(1099.0722 <= T && T <= 1600)
                {
                    np[faceID] = -0.22655119 + 2.5e-4*T;
                }
                else if(T > 1600)
                {
                    np[faceID] = 0.17344880;
                }

                if(phiF < 0.1e25){
                    np[faceID] *= 1.321 + 0.48e-25*phiF;
                }
                else if(0.1e25 <= phiF && phiF < 2e25){
                    np[faceID] *= 1.369 + 0.096e-25*phiF;
                }
                else if(2e25 <= phiF && phiF < 7.5e25){
                    np[faceID] *= 1.5435 + 0.008727e-25*phiF;
                }
                else if(phiF >= 7.5e25){
                    np[faceID] *= 1.608953;
                }
            }
        }
    }

    //- Strength coefficient
    const scalar KCW = 0.546 * CWValue_;
    forAll(addr, addrI)
    {
        const label cellI = addr[addrI];
        scalar T = Temp.internalField()[cellI];
        const scalar phi = fastFluence_ ? (*fastFluence_)[cellI] * 1e4 : 0.0;

        if(T < 750)
        {
            Kcoeff_[cellI] = 1.17628e9 + 4.54859e5*T - 3.28185e3*pow(T, 2) + 1.72752*pow(T,3);
        }
        else if(750 <= T && T < 1090)
        {
            Kcoeff_[cellI] = 2.522488e6 * exp(2.8500027e6/pow(T, 2));
        }
        else if(1090 <= T && T < 1255)
        {
            Kcoeff_[cellI] = 1.841376039e8 -  1.4345448e5*T;
        }
        else if(1255 <= T && T < 2100)
        {
            Kcoeff_[cellI] = 4.330e7 - 6.685e4*T + 37.579*pow(T, 2) - 7.33e-3*pow(T, 3);
        }

        scalar Kphi = 0;
        if(phi < 0.1e25){
            Kphi = -0.1461 + 1.464e-25*phi * ((2.25 * exp(-20*CWValue_) * min(1, exp((T-550)/10))) + 1);
        }
        else if(0.1e25 <= phi && phi < 2e25){
            Kphi = 2.928e-26*phi;
        }
        else if(2e25 <= phi && phi < 12e25){
            Kphi = 0.53236 + 2.6618e-27*phi;
        }
        Kcoeff_[cellI] *= 1 + KCW + Kphi;

        const cell& c = mesh_.cells()[cellI];

        forAll(c, faceI)
        {
            const label patchID = mesh_.boundaryMesh().whichPatch(c[faceI]);

            if (patchID > -1 and sigmaY_.boundaryField()[patchID].size())
            {
                const label faceID = mesh_.boundaryMesh()[patchID].whichFace(c[faceI]);

                const scalarField& Tp = Temp.boundaryField()[patchID];
                scalarField& KcoeffP = Kcoeff_.boundaryFieldRef()[patchID];
                const scalar phiF = fastFluence_ ?
                    fastFluence_->boundaryField()[patchID][faceID] * 1e4 : 0.0;

                T = Tp[faceID];

                if(T < 750)
                {
                    KcoeffP[faceID] = 1.17628e9 + 4.54859e5*T - 3.28185e3*pow(T, 2) + 1.72752*pow(T,3);
                }
                else if(750 <= T && T < 1090)
                {
                    KcoeffP[faceID] = 2.522488e6 * exp(2.8500027e6/pow(T, 2));
                }
                else if(1090 <= T && T < 1255)
                {
                    KcoeffP[faceID] = 1.841376039e8 -  1.4345448e5*T;
                }
                else if(1255 <= T && T < 2100)
                {
                    KcoeffP[faceID] = 4.330e7 - 6.685e4*T + 37.579*pow(T, 2) - 7.33e-3*pow(T, 3);
                }

                scalar KphiF = 0;
                if(phiF < 0.1e25){
                    KphiF = -0.1461 + 1.464e-25*phiF * ((2.25 * exp(-20*CWValue_) * min(1, exp((T-550)/10))) + 1);
                }
                else if(0.1e25 <= phiF && phiF < 2e25){
                    KphiF = 2.928e-26*phiF;
                }
                else if(2e25 <= phiF && phiF < 12e25){
                    KphiF = 0.53236 + 2.6618e-27*phiF;
                }
                KcoeffP[faceID] *= 1 + KCW + KphiF;
            }
        }
    }

    // Strain rate of the last converged step, fixed during the outer iterations
    const volSymmTensorField& epsilonOldOld(epsilonOld.oldTime());
    const scalar deltaT0 = mesh_.time().deltaT0().value();

    const volScalarField& epsilonPEq(mesh_.lookupObject<volScalarField>("epsilonPEq"));
    const volScalarField& epsilonPEqOld(epsilonPEq.oldTime());

    //- yieldStress update
    forAll(addr, addrI)
    {
        const label cellI = addr[addrI];

        const scalar epsilonEqOld = sqrt((2.0/3.0)*magSqr(dev(epsilonOld[cellI])));
        const scalar epsilonEqOldOld = sqrt((2.0/3.0)*magSqr(dev(epsilonOldOld[cellI])));
        const scalar ddtEpsilonEq = max(mag(epsilonEqOld - epsilonEqOldOld)/deltaT0, 1e-3);

        flowStress
        (
            Kcoeff_[cellI], n_[cellI], m_[cellI], E[cellI],
            epsilonPEqOld[cellI], ddtEpsilonEq,
            sigmaY_[cellI], Hp_[cellI]
        );

        const cell& c = mesh_.cells()[cellI];

        forAll(c, faceI)
        {
            const label patchID = mesh_.boundaryMesh().whichPatch(c[faceI]);

            if (patchID > -1 and sigmaY_.boundaryField()[patchID].size())
            {
                const label faceID = mesh_.boundaryMesh()[patchID].whichFace(c[faceI]);

                const scalar epsilonEqOldF =
                    sqrt((2.0/3.0)*magSqr(dev(epsilonOld.boundaryField()[patchID][faceID])));
                const scalar epsilonEqOldOldF =
                    sqrt((2.0/3.0)*magSqr(dev(epsilonOldOld.boundaryField()[patchID][faceID])));
                const scalar ddtEpsilonEqF =
                    max(mag(epsilonEqOldF - epsilonEqOldOldF)/deltaT0, 1e-3);

                flowStress
                (
                    Kcoeff_.boundaryField()[patchID][faceID],
                    n_.boundaryField()[patchID][faceID],
                    m_.boundaryField()[patchID][faceID],
                    E.boundaryField()[patchID][faceID],
                    epsilonPEqOld.boundaryField()[patchID][faceID],
                    ddtEpsilonEqF,
                    sigmaY_.boundaryFieldRef()[patchID][faceID],
                    Hp_.boundaryFieldRef()[patchID][faceID]
                );
            }
        }
    }
}

// ************************************************************************* //