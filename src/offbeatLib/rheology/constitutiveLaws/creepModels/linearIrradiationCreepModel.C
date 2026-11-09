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

#include "linearIrradiationCreepModel.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(linearIrradiationCreepModel, 0);
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::linearIrradiationCreepModel::creepIncrement
(
    const symmTensor& epsilonEl,
    const scalar mu,
    const scalar lambda,
    const scalar a,
    symmTensor& DepsilonCreep,
    scalar& DepsilonCreepEq
) const
{
    //- Trial stress
    const symmTensor sigmaTr = 2*mu*epsilonEl + lambda*tr(epsilonEl)*I;
    const symmTensor sigmaTrDev = dev(sigmaTr);
    const scalar sigmaTrEff = sqrt((3.0/2.0)*magSqr(sigmaTrDev));
    const scalar pTr = tr(sigmaTr)/3.0;

    //- Bulk modulus
    const scalar kappa = lambda + 2.0*mu/3.0;

    //- Deviatoric part: Deps_dev = c*dev(sigmaTr) (backward Euler, linear law)
    const scalar c = (1 + nuC_)*a/(1 + 2*mu*(1 + nuC_)*a);

    //- Volumetric part (zero for nuC = 0.5)
    const scalar DthetaCreep =
        3*(1 - 2*nuC_)*a*pTr/(1 + 3*kappa*(1 - 2*nuC_)*a);

    DepsilonCreep = c*sigmaTrDev + DthetaCreep/3.0*I;

    //- Equivalent (von Mises) creep strain increment of the deviatoric part
    DepsilonCreepEq = 2.0/3.0*c*sigmaTrEff;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::linearIrradiationCreepModel::linearIrradiationCreepModel
(
    const fvMesh& mesh,
    const dictionary& lawDict
)
:
    creepModel(mesh, lawDict),
    relax_(lawDict.lookupOrDefault<scalar>("relax", 1.0)),
    fastFluxName_(lawDict.lookupOrDefault<word>("fastFluxName", "fastFlux")),
    densityName_(lawDict.lookupOrDefault<word>("densityName", "rho")),
    nuC_(lawDict.lookupOrDefault<scalar>("poissonRationForCreep", 0.5)),
    fcf_(lawDict.lookupOrDefault<scalar>("fluxConversionFactor", 1.0))
{}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::linearIrradiationCreepModel::~linearIrradiationCreepModel()
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::linearIrradiationCreepModel::correctCreep
(
    volSymmTensorField& epsilonEl,
    const labelList& addr
)
{
    if (mesh_.time().timeIndex() > 0)
    {
        const volScalarField& mu = mesh_.lookupObject<volScalarField>("mu");
        const volScalarField& lambda =
            mesh_.lookupObject<volScalarField>("lambda");
        const volScalarField& T = mesh_.lookupObject<volScalarField>("T");
        const volScalarField& rho =
            mesh_.lookupObject<volScalarField>(densityName_);
        const volScalarField& phi =
            mesh_.lookupObject<volScalarField>(fastFluxName_);

        //- Fluence increment per unit flux [s], flux converted to n/m2/s
        const scalar dPhi = 1e4*fcf_*mesh_.time().deltaTValue();

        const symmTensorField& epsilonCreepOldI =
            epsilonCreep_.oldTime().primitiveField();
        const scalarField& epsilonCreepEqOldI =
            epsilonCreepEq_.oldTime().primitiveField();

        forAll(addr, addrI)
        {
            const label cellI = addr[addrI];

            //- Trial elastic strain: remove the old creep strain
            epsilonEl[cellI] -= epsilonCreepOldI[cellI];

            symmTensor Deps;
            scalar DepsEq;

            creepIncrement
            (
                epsilonEl[cellI],
                mu[cellI],
                lambda[cellI],
                creepCoefficient(T[cellI], rho[cellI])*phi[cellI]*dPhi,
                Deps,
                DepsEq
            );

            DepsilonCreep_[cellI] =
                (1 - relax_)*DepsilonCreep_[cellI] + relax_*Deps;
            DepsilonCreepEq_[cellI] =
                (1 - relax_)*DepsilonCreepEq_[cellI] + relax_*DepsEq;

            epsilonCreep_[cellI] = epsilonCreepOldI[cellI] + DepsilonCreep_[cellI];
            epsilonCreepEq_[cellI] =
                epsilonCreepEqOldI[cellI] + DepsilonCreepEq_[cellI];

            //- Same update on the boundary faces of this cell
            const cell& c = mesh_.cells()[cellI];

            forAll(c, faceI)
            {
                const label patchID = mesh_.boundaryMesh().whichPatch(c[faceI]);

                if (patchID > -1 && epsilonEl.boundaryField()[patchID].size())
                {
                    const label faceID =
                        mesh_.boundaryMesh()[patchID].whichFace(c[faceI]);

                    symmTensorField& epsilonElP =
                        epsilonEl.boundaryFieldRef()[patchID];
                    symmTensorField& epsilonCreepP =
                        epsilonCreep_.boundaryFieldRef()[patchID];
                    symmTensorField& DepsilonCreepP =
                        DepsilonCreep_.boundaryFieldRef()[patchID];
                    scalarField& epsilonCreepEqP =
                        epsilonCreepEq_.boundaryFieldRef()[patchID];
                    scalarField& DepsilonCreepEqP =
                        DepsilonCreepEq_.boundaryFieldRef()[patchID];

                    const symmTensorField& epsilonCreepOldP =
                        epsilonCreep_.oldTime().boundaryField()[patchID];
                    const scalarField& epsilonCreepEqOldP =
                        epsilonCreepEq_.oldTime().boundaryField()[patchID];

                    epsilonElP[faceID] -= epsilonCreepOldP[faceID];

                    creepIncrement
                    (
                        epsilonElP[faceID],
                        mu.boundaryField()[patchID][faceID],
                        lambda.boundaryField()[patchID][faceID],
                        creepCoefficient
                        (
                            T.boundaryField()[patchID][faceID],
                            rho.boundaryField()[patchID][faceID]
                        )
                       *phi.boundaryField()[patchID][faceID]*dPhi,
                        Deps,
                        DepsEq
                    );

                    DepsilonCreepP[faceID] =
                        (1 - relax_)*DepsilonCreepP[faceID] + relax_*Deps;
                    DepsilonCreepEqP[faceID] =
                        (1 - relax_)*DepsilonCreepEqP[faceID] + relax_*DepsEq;

                    epsilonCreepP[faceID] =
                        epsilonCreepOldP[faceID] + DepsilonCreepP[faceID];
                    epsilonCreepEqP[faceID] =
                        epsilonCreepEqOldP[faceID] + DepsilonCreepEqP[faceID];
                }
            }
        }
    }

    //- Remove the creep increment from the elastic strain
    forAll(addr, addrI)
    {
        const label cellI = addr[addrI];

        epsilonEl[cellI] -= DepsilonCreep_[cellI];

        const cell& c = mesh_.cells()[cellI];

        forAll(c, faceI)
        {
            const label patchID = mesh_.boundaryMesh().whichPatch(c[faceI]);

            if (patchID > -1 && epsilonEl.boundaryField()[patchID].size())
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
