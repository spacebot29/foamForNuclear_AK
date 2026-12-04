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

#include "discontinuityFactors.H"
#include "fvcVolumeIntegrate.H"
#include "zeroGradientFvPatchFields.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::discontinuityFactors::discontinuityFactors
(
    const fvMesh& mesh,
    const dictionary& neutronicsProperties,
    const wordList& zoneNames,
    const label energyGroups
)
:
    mesh_(mesh),
    zoneNames_(zoneNames),
    energyGroups_(energyGroups),
    adjustDiscFactors_
    (
        neutronicsProperties.getOrDefault("adjustDiscFactors", false)
    ),
    useGivenDiscFactors_
    (
        neutronicsProperties.getOrDefault("useGivenDiscFactors", false)
    ),
    groupsWoDF_
    (
        neutronicsProperties.getOrDefault<List<int>>
        (
            "groupsWoDF",
            List<int>()
        )
    ),
    dfAdjust_(zoneNames.size(), true),
    factors_(zoneNames.size()),
    integralFlux_(zoneNames.size())
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::discontinuityFactors::readZone
(
    const label zoneI,
    const dictionary& zoneDict
)
{
    dfAdjust_[zoneI] = zoneDict.getOrDefault("dfAdjust", true);
    factors_[zoneI] = scalarField("discFactor", zoneDict, energyGroups_);
    integralFlux_[zoneI] = scalarField("integralFlux", zoneDict, energyGroups_);
}


void Foam::discontinuityFactors::adjust
(
    const PtrList<volScalarField>& fluxStar
)
{
    if (!adjustDiscFactors_)
    {
        return;
    }

    forAll(fluxStar, energyI)
    {
        bool adjustGroup(true);
        forAll(groupsWoDF_, groupI)
        {
            if (energyI == groupsWoDF_[groupI])
            {
                adjustGroup = false;
                Info<< "Not calculating DF for group: " << groupsWoDF_[groupI]
                    << endl;
                break;
            }
        }

        if (adjustGroup)
        {
            volScalarField integrateYesNo
            (
                IOobject
                (
                    "integrateYesNo",
                    mesh_.time().timeName(),
                    mesh_,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                mesh_,
                dimensionedScalar("", dimensionSet(0,0,0,0,0,0,0), 0.0),
                zeroGradientFvPatchScalarField::typeName
            );
            scalar totFluxSerpent(0);
            scalar totFluxGeNFoam(0);

            forAll(zoneNames_, zoneI)
            {
                const word& name = zoneNames_[zoneI];

                label zoneId = mesh_.cellZones().findZoneID(name);

                if (zoneId != -1)
                {
                    if (dfAdjust_[zoneI])
                    {
                        forAll(mesh_.cellZones()[zoneId], cellIlocal)
                        {
                            label cellIglobal =
                                mesh_.cellZones()[zoneId][cellIlocal];

                            integrateYesNo[cellIglobal] = 1.0;
                        }
                        totFluxSerpent += integralFlux_[zoneI][energyI];
                    }
                }
            }

            totFluxGeNFoam =
                fvc::domainIntegrate(integrateYesNo * fluxStar[energyI])
               .value();

            integrateYesNo *= 0.0;
            forAll(zoneNames_, zoneI)
            {
                const word& name = zoneNames_[zoneI];

                Info<< "Mesh zone: " << name << endl;

                label zoneId = mesh_.cellZones().findZoneID(name);

                if (zoneId == -1)
                {
                    Info<< "Warning: mesh zone: " << name << " does not exists"
                        << nl
                        << "Ignore this warning if it is a completely "
                        << "withdrawn control rod"
                        << endl;

                    continue;
                }

                if (dfAdjust_[zoneI])
                {
                    forAll(mesh_.cellZones()[zoneId], cellIlocal)
                    {
                        label cellIglobal =
                            mesh_.cellZones()[zoneId][cellIlocal];

                        integrateYesNo[cellIglobal] = 1.0;
                    }

                    factors_[zoneI][energyI] =
                    (
                        fvc::domainIntegrate
                        (
                            integrateYesNo*fluxStar[energyI]
                        ).value()/totFluxGeNFoam
                    )
                   /(integralFlux_[zoneI][energyI]/totFluxSerpent);
                }

                Info<< "discFactorList: zone " << zoneNames_[zoneI]
                    << ", energy " << energyI << ": "
                    << factors_[zoneI][energyI]
                    << endl;

                integrateYesNo *= 0.0;
            }
        }
    }
}


void Foam::discontinuityFactors::setFactor
(
    const label zoneI,
    const label energyI,
    const scalar value
)
{
    factors_[zoneI][energyI] = value;
}


bool Foam::discontinuityFactors::useZoneFactors() const
{
    return
        useGivenDiscFactors_
     || (mesh_.time().timeIndex() - mesh_.time().startTimeIndex() > 0);
}


// ************************************************************************* //
