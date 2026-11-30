/*--------------------------------------------------------------------------*\
|       ______ ______ _   __    |                                            |
|      / ____// ____// | / /    | foamForNuclear                             |
|     / /_   / /_   /  |/ /     | Website: https://gitlab.com/foamForNuclear |
|    / __/  / __/  / /|  /      |                                            |
|   /_/    /_/    /_/ |_/       |                                            |
|  Copyright (C) 2015 - 2022 EPFL                                            |
|                                                                            |
|  Built on OpenFOAM v2512                                                   |
|  Copyright 2011-2016 OpenFOAM Foundation, 2017-2025 OpenCFD Ltd.           |
------------------------------------------------------------------------------
License
    This file is part of foamForNuclear.

    foamForNuclear is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 2 of the License, or (at your
    option) any later version.

    foamForNuclear is distributed in the hope that it will be useful, but WITHOUT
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

#include "prkeIntegrator.H"
#include "readReactorStateList.H"
#include "SquareMatrix.H"
#include "scalarMatrices.H"
#include "error.H"

// * * * * * * * * * * * * * Static Member Functions * * * * * * * * * * * * //

Foam::scalar Foam::neutronicsModels::prkeIntegrator::sumBetas
(
    const scalarList& betas
)
{
    scalar sum(0.0);
    forAll(betas, i)
    {
        sum += betas[i];
    }
    return sum;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::neutronicsModels::prkeIntegrator::prkeIntegrator
(
    const dictionary& nuclearData,
    const dictionary& reactorState,
    const scalar initialFissionPower
)
:
    promptGenerationTime_(nuclearData.get<scalar>("promptGenerationTime")),
    betas_(nuclearData.get<scalarList>("Beta")),
    lambdas_(nuclearData.get<scalarList>("lambda")),
    beta_(sumBetas(betas_)),
    fissionPower_(initialFissionPower),
    precursorPowers_
    (
        readReactorStateList<scalarList>
        (
            reactorState,
            "precursorPowers",
            scalarList(betas_.size(), 0.0)
        )
    ),
    fissionPowerOld_(fissionPower_),
    precursorPowersOld_(precursorPowers_)
{
    // Checked before the equilibrium precursor powers divide by it
    if (promptGenerationTime_ <= 0)
    {
        FatalErrorInFunction
            << "Set promptGenerationTime > 0 !"
            << exit(FatalError);
    }

    // Set precursorPowers so that, if they are not found in reactorState,
    // the system starts from a steady-state
    if (!reactorState.found("precursorPowers"))
    {
        for (int i = 0; i < nDelayedGroups(); i++)
        {
            precursorPowers_[i] =
                (betas_[i]*fissionPower_)
               /(lambdas_[i]*promptGenerationTime_);
        }
    }
    else if (precursorPowers_.size() != nDelayedGroups())
    {
        FatalIOErrorInFunction(reactorState)
            << "precursorPowers has " << precursorPowers_.size()
            << " entries, Beta has " << nDelayedGroups() << nl
            << exit(FatalIOError);
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::neutronicsModels::prkeIntegrator::storeOldValues()
{
    fissionPowerOld_ = fissionPower_;
    for (int i = 0; i < nDelayedGroups(); i++)
    {
        precursorPowersOld_[i] = precursorPowers_[i];
    }
}


void Foam::neutronicsModels::prkeIntegrator::advance
(
    const scalar dt,
    const scalar rho,
    const scalar zeta,
    const scalar sourceOld
)
{
    // +1 for fissionPower; +1 for external source
    const label n(nDelayedGroups()+1+1);

    // Coefficient matrix, source, solution field
    SquareMatrix<scalar> A(n, 0.0);
    List<scalar> B(n, 0.0);
    List<scalar> x(n, 0.0);

    // First line of matrix has the coefficients of the discretized power
    // differential equation, the first element of the solution vector is
    // the power, the last element is the external source power
    A[0][0] = 1.0/dt - (rho-zeta-beta_)/promptGenerationTime_;
    for (int i = 1; i < n-1; i++)
    {
        A[0][i] = -lambdas_[i-1];
        B[0] = fissionPowerOld_/dt;
    }
    // External Source
    A[0][n-1] = -1/promptGenerationTime_;
    A[n-1][n-1] = 1.0/dt;
    B[n-1] = sourceOld/dt;

    // Rest of the matrix for the precursor coefficients
    for (int i = 1; i < n-1; i++)
    {
        A[i][0] = -betas_[i-1]/promptGenerationTime_;
        A[i][i] = 1.0/dt + lambdas_[i-1];
        B[i] = precursorPowersOld_[i-1]/dt;
    }

    // Solve
    solve(x, A, B);
    fissionPower_ = x[0];
    for (int i = 1; i < n-1; i++)
    {
        precursorPowers_[i-1] = x[i];
    }
}


void Foam::neutronicsModels::prkeIntegrator::advanceLiquidFuel
(
    const scalar dt,
    const scalar rho,
    const scalarList& weightedPrecursors
)
{
    scalar sumPrecLamda = 0.0;
    forAll(weightedPrecursors, precI)
    {
        sumPrecLamda += weightedPrecursors[precI]*lambdas_[precI];
    }

    fissionPower_ = (fissionPowerOld_/dt+sumPrecLamda)/
    (
        1.0/dt - (rho-beta_)/promptGenerationTime_
    );
}


void Foam::neutronicsModels::prkeIntegrator::write
(
    dictionary& reactorState,
    const bool withPrecursors
) const
{
    // Read back instead of recomputed as power - decay power (round-off);
    // its presence also marks reactorState as a restart state
    reactorState.set("fissionPower", fissionPower_);

    if (withPrecursors)
    {
        reactorState.set("precursorPowers", precursorPowers_);
    }
}


// ************************************************************************* //
