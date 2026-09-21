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

#include "burnupFromPower.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(burnupFromPower, 0);
    addToRunTimeSelectionTable
    (
        burnup, 
        burnupFromPower, 
        dictionary
    );
}

// * * * * * * * * * * * * * Static Member Functions * * * * * * * * * * * * //


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //


// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::burnupFromPower::burnupFromPower
(
    const fvMesh& mesh,
    const materials& mat,
    const dictionary& burnupDict
)
:
    constantBurnup(mesh, mat, burnupDict),
    heatSourceName_("Q"),
    lastCorrectTimeIndex_(-1),
    correctCallCount_(0),
    QLastCorrect_(),
    rhoLastCorrect_(),
    maxOuterCorrectors_
    (
        mesh.solutionDict().subDict("stressAnalysis")
       .subOrEmptyDict("maxOuterCorrectors")
       .lookupOrDefault<label>(Bu_.name(), labelMax)
    )
{
    if(      
#ifdef OPENFOAMFOUNDATION
        !burnupDict.isNull()
#elif OPENFOAMESI
        !burnupDict.isNullDict()
#endif  
    )      
    {
        heatSourceName_ = 
        burnupDict.lookupOrDefault<word>("heatSourceName", "Q");
    }
}

// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::burnupFromPower::~burnupFromPower()
{}

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //


void Foam::burnupFromPower::correct()
{
    if (lastCorrectTimeIndex_ != mesh_.time().timeIndex())
    {
        correctCallCount_ = 0;
    }
    correctCallCount_++;

    // TODO: Check whether the Bu update should be done at each iteration or
    // only at the beginning of the time step
    const volScalarField& Q_ =
    mesh_.lookupObject<volScalarField>(heatSourceName_);

    const scalarField& rhoi = mat_.rho().internalField();
    const scalarField& Qi = Q_.internalField();
    const scalarField& BuOldi = Bu_.oldTime().internalField();
    scalarField& Bui = Bu_.ref();        

    // Dt transformed to be in days
    scalar deltaT = mesh_.time().deltaT().value()/3600.0/24.0;

    forAll(Qi, i)
    {
        // Bu in MWd/MTUO2
        Bui[i] = BuOldi[i] + (Qi[i]*deltaT/rhoi[i]/1000);
    }

    Bu_.correctBoundaryConditions();

    // Remember what correct() actually ran on, so a later outer iteration
    // of this same time step can tell whether repeating it would change
    // anything (see needsCorrect())
    QLastCorrect_ = Qi;
    rhoLastCorrect_ = rhoi;
    lastCorrectTimeIndex_ = mesh_.time().timeIndex();
}


bool Foam::burnupFromPower::needsCorrect() const
{
    // Always run at least once per time step
    if (lastCorrectTimeIndex_ != mesh_.time().timeIndex())
    {
        return true;
    }

    // Hard user-set cap, independent of whether inputs are still moving
    if (correctCallCount_ >= maxOuterCorrectors_)
    {
        return false;
    }

    const volScalarField& Q_ =
    mesh_.lookupObject<volScalarField>(heatSourceName_);

    const scalarField& Qi = Q_.internalField();
    const scalarField& rhoi = mat_.rho().internalField();

    // Relative-change tolerance: tight enough that a genuinely unchanged
    // input (same deterministic recompute) reads as exactly unchanged,
    // loose enough to absorb solver round-off
    const scalar tol = 1e-6;

    const scalar dQ = gMax(mag(Qi - QLastCorrect_));
    const scalar Qscale = max(gMax(mag(Qi)), SMALL);

    const scalar dRho = gMax(mag(rhoi - rhoLastCorrect_));
    const scalar rhoScale = max(gMax(mag(rhoi)), SMALL);

    return (dQ > tol*Qscale) || (dRho > tol*rhoScale);
}
// ************************************************************************* //
