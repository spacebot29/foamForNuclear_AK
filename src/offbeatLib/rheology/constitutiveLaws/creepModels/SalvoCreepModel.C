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

#include "SalvoCreepModel.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(SalvoCreepModel, 0);
    addToRunTimeSelectionTable
    (
        creepModel,
        SalvoCreepModel,
        dictionary
    );
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

Foam::scalar Foam::SalvoCreepModel::creepIncrement
(
    const scalar sigmaTrEff,
    const scalar mu,
    const scalar T,
    const scalar deltaT
) const
{
    if (sigmaTrEff <= 0 or deltaT <= 0 or T <= 0)
    {
        return 0;
    }

    const scalar R = 8.314462618;
    const scalar Q = max(Q0_, Q1_ - Q2_*T);
    const scalar dtA = deltaT*K_*exp(-Q/(R*T));

    if (dtA <= 0)
    {
        return 0;
    }

    // End-of-step von Mises stress y in [0, sigmaTrEff]:
    // g(y) = (sigmaTrEff - y)/(3 mu) - dtA sinh(y/sigma0) = 0, g decreasing
    const scalar maxArg = 700;
    scalar lo = 0;
    scalar hi = sigmaTrEff;
    scalar y = min(sigmaTrEff, sigma0_*asinh(sigmaTrEff/(3*mu*dtA)));
    const scalar tol = 1e-10*max(sigmaTrEff, sigma0_);

    for (label iter = 0; iter < 200; iter++)
    {
        const scalar x = min(y/sigma0_, maxArg);
        const scalar g = (sigmaTrEff - y)/(3*mu) - dtA*sinh(x);
        const scalar dg = -1/(3*mu) - dtA*cosh(x)/sigma0_;

        if (g > 0)
        {
            lo = y;
        }
        else
        {
            hi = y;
        }

        scalar yNew = y - g/dg;

        if (yNew <= lo or yNew >= hi)
        {
            yNew = 0.5*(lo + hi);
        }

        const scalar dy = mag(yNew - y);
        y = yNew;

        if (dy < tol or (hi - lo) < tol)
        {
            break;
        }
    }

    return (sigmaTrEff - y)/(3*mu);
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::SalvoCreepModel::SalvoCreepModel
(
    const fvMesh& mesh,
    const dictionary& lawDict
)
:
    creepModel(mesh, lawDict),
    timeIndex_(0),
    relax_(lawDict.lookupOrDefault<scalar>("relax", 1.0)),
    K_(lawDict.lookupOrDefault<scalar>("K", 29130)),
    sigma0_(lawDict.lookupOrDefault<scalar>("sigma0", 5e6)),
    Q0_(lawDict.lookupOrDefault<scalar>("Q0", 482e3)),
    Q1_(lawDict.lookupOrDefault<scalar>("Q1", 876e3)),
    Q2_(lawDict.lookupOrDefault<scalar>("Q2", 240))
{}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::SalvoCreepModel::~SalvoCreepModel()
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::SalvoCreepModel::correctCreep
(
    volSymmTensorField& epsilonEl,
    const labelList& addr
)
{
    const volScalarField& mu(mesh_.lookupObject<volScalarField>("mu"));
    const volScalarField& lambda(mesh_.lookupObject<volScalarField>("lambda"));
    const volScalarField& Temp(mesh_.lookupObject<volScalarField>("T"));

    if (mesh_.time().timeIndex() > 0)
    {
        const scalar deltaT = mesh_.time().deltaTValue();

        const scalarField& epsilonCreepEqOld =
            epsilonCreepEq_.oldTime().internalField();

        const symmTensorField& epsilonCreepOld =
            epsilonCreep_.oldTime().internalField();

        // Trial elastic strain: total creep of the previous step removed
        forAll(addr, addrI)
        {
            const label cellI = addr[addrI];

            epsilonEl[cellI] -= epsilonCreepOld[cellI];

            const cell& c = mesh_.cells()[cellI];

            forAll(c, faceI)
            {
                const label patchID =
                    mesh_.boundaryMesh().whichPatch(c[faceI]);

                if (patchID > -1 and epsilonEl.boundaryField()[patchID].size())
                {
                    const label faceID =
                        mesh_.boundaryMesh()[patchID].whichFace(c[faceI]);

                    epsilonEl.boundaryFieldRef()[patchID][faceID] -=
                        epsilonCreep_.oldTime().boundaryField()[patchID][faceID];
                }
            }
        }

        // New time step: start the increments from zero
        if (mesh_.time().timeIndex() > timeIndex_)
        {
            forAll(addr, addrI)
            {
                const label cellI = addr[addrI];

                DepsilonCreepEq_[cellI] = 0;

                const cell& c = mesh_.cells()[cellI];

                forAll(c, faceI)
                {
                    const label patchID =
                        mesh_.boundaryMesh().whichPatch(c[faceI]);

                    if
                    (
                        patchID > -1
                    and epsilonEl.boundaryField()[patchID].size()
                    )
                    {
                        const label faceID =
                            mesh_.boundaryMesh()[patchID].whichFace(c[faceI]);

                        DepsilonCreepEq_.boundaryFieldRef()[patchID][faceID] = 0;
                    }
                }
            }

            timeIndex_ = mesh_.time().timeIndex();
        }

        forAll(addr, addrI)
        {
            const label cellI = addr[addrI];

            // Trial stress and its von Mises value
            const symmTensor sigmaI =
                2*mu[cellI]*epsilonEl[cellI]
              + lambda[cellI]*tr(epsilonEl[cellI])*I;

            const scalar sigmaTrEff = sqrt(1.5*magSqr(dev(sigmaI)));

            const scalar dEps =
                creepIncrement(sigmaTrEff, mu[cellI], Temp[cellI], deltaT);

            DepsilonCreepEq_[cellI] =
                (1 - relax_)*DepsilonCreepEq_[cellI] + relax_*dEps;

            epsilonCreepEq_[cellI] =
                epsilonCreepEqOld[cellI] + DepsilonCreepEq_[cellI];

            // Radial return: flow along the trial deviator
            DepsilonCreep_[cellI] =
                sigmaTrEff > SMALL
              ? symmTensor(1.5*DepsilonCreepEq_[cellI]*dev(sigmaI)/sigmaTrEff)
              : symmTensor::zero;

            epsilonCreep_[cellI] = epsilonCreepOld[cellI] + DepsilonCreep_[cellI];

            const cell& c = mesh_.cells()[cellI];

            forAll(c, faceI)
            {
                const label patchID =
                    mesh_.boundaryMesh().whichPatch(c[faceI]);

                if (patchID > -1 and epsilonEl.boundaryField()[patchID].size())
                {
                    const label faceID =
                        mesh_.boundaryMesh()[patchID].whichFace(c[faceI]);

                    const scalar muF = mu.boundaryField()[patchID][faceID];
                    const scalar lambdaF =
                        lambda.boundaryField()[patchID][faceID];
                    const symmTensor& epsElF =
                        epsilonEl.boundaryField()[patchID][faceID];

                    scalar& DepsEqF =
                        DepsilonCreepEq_.boundaryFieldRef()[patchID][faceID];

                    const symmTensor sigmaF =
                        2*muF*epsElF + lambdaF*tr(epsElF)*I;

                    const scalar sigmaTrEffF = sqrt(1.5*magSqr(dev(sigmaF)));

                    const scalar dEpsF = creepIncrement
                    (
                        sigmaTrEffF,
                        muF,
                        Temp.boundaryField()[patchID][faceID],
                        deltaT
                    );

                    DepsEqF = (1 - relax_)*DepsEqF + relax_*dEpsF;

                    epsilonCreepEq_.boundaryFieldRef()[patchID][faceID] =
                        epsilonCreepEq_.oldTime().boundaryField()[patchID][faceID]
                      + DepsEqF;

                    DepsilonCreep_.boundaryFieldRef()[patchID][faceID] =
                        sigmaTrEffF > SMALL
                      ? symmTensor(1.5*DepsEqF*dev(sigmaF)/sigmaTrEffF)
                      : symmTensor::zero;

                    epsilonCreep_.boundaryFieldRef()[patchID][faceID] =
                        epsilonCreep_.oldTime().boundaryField()[patchID][faceID]
                      + DepsilonCreep_.boundaryField()[patchID][faceID];
                }
            }
        }
    }

    // Elastic strain at the end of the step
    forAll(addr, addrI)
    {
        const label cellI = addr[addrI];

        epsilonEl[cellI] -= DepsilonCreep_[cellI];

        const cell& c = mesh_.cells()[cellI];

        forAll(c, faceI)
        {
            const label patchID = mesh_.boundaryMesh().whichPatch(c[faceI]);

            if (patchID > -1 and epsilonEl.boundaryField()[patchID].size())
            {
                const label faceID =
                    mesh_.boundaryMesh()[patchID].whichFace(c[faceI]);

                epsilonEl.boundaryFieldRef()[patchID][faceID] -=
                    DepsilonCreep_.boundaryField()[patchID][faceID];
            }
        }
    }
}


// ************************************************************************* //
