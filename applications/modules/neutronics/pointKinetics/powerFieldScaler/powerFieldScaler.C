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

#include "powerFieldScaler.H"
#include "dynamicFvMesh.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::neutronicsModels::powerFieldScaler::powerFieldScaler
(
    PtrList<volScalarField>& fluxes,
    volScalarField& oneGroupFlux,
    volScalarField& powerDensity,
    volScalarField& secondaryPowerDensity,
    PtrList<volScalarField>& prec,
    const dictionary& nuclearData
)
:
    fluxes_(fluxes),
    oneGroupFlux_(oneGroupFlux),
    powerDensity_(powerDensity),
    secondaryPowerDensity_(secondaryPowerDensity),
    prec_(prec),
    otherRegionFields_()
{
    if (nuclearData.found("updatePowerFields"))
    {
        const dictionary& subDict = nuclearData.subDict("updatePowerFields");
        const wordList regions(subDict.toc());

        otherRegionFields_.resize(regions.size());
        forAll(regions, regI)
        {
            otherRegionFields_[regI] =
                Pair<word>(regions[regI], subDict.get<word>(regions[regI]));
        }
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::neutronicsModels::powerFieldScaler::scale
(
    const scalar fluxFactor,
    const scalar powerFactor
)
{
    forAll(fluxes_, i)
    {
        fluxes_[i] *= fluxFactor;
        fluxes_[i].correctBoundaryConditions();
    }
    oneGroupFlux_ *= fluxFactor;
    oneGroupFlux_.correctBoundaryConditions();

    powerDensity_ *= powerFactor;
    powerDensity_.correctBoundaryConditions();
    secondaryPowerDensity_ *= powerFactor;
    secondaryPowerDensity_.correctBoundaryConditions();
}


void Foam::neutronicsModels::powerFieldScaler::scalePrecursors
(
    const scalarList& C,
    const scalarList& Cold
)
{
    // The loop runs over prec_, since the number of delayed groups need not
    // equal the number of prec<k> fields read
    forAll(prec_, i)
    {
        if (Cold[i] != 0)
        {
            prec_[i] *= C[i]/Cold[i];
        }
    }
}


void Foam::neutronicsModels::powerFieldScaler::scaleOtherRegions
(
    const Time& runTime,
    const scalar powerFactor
) const
{
    for (const Pair<word>& regionField : otherRegionFields_)
    {
        const dynamicFvMesh& regionMesh =
            runTime.lookupObject<dynamicFvMesh>(regionField.first());
        volScalarField& powerField =
            regionMesh.lookupObjectRef<volScalarField>(regionField.second());
        powerField *= powerFactor;
    }
}


// ************************************************************************* //
