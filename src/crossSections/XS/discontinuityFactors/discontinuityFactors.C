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

// * * * * * * * * * * * * * Static Member Functions * * * * * * * * * * * * //

Foam::List<int> Foam::discontinuityFactors::readGroupsWoDF
(
    const dictionary& neutronicsProperties,
    const label energyGroups
)
{
    const List<int> groups
    (
        neutronicsProperties.getOrDefault<List<int>>
        (
            "groupsWoDF",
            List<int>()
        )
    );

    // adjust() and readZone() compare each group with the listed indices,
    // which would ignore an index outside the groups
    for (const int groupI : groups)
    {
        if (groupI < 0 || groupI >= energyGroups)
        {
            FatalIOErrorInFunction(neutronicsProperties)
                << "groupsWoDF lists the group " << groupI
                << ", outside the energy groups 0 to " << energyGroups - 1
                << " (energyGroups " << energyGroups << " in nuclearData):"
                << " groups are numbered from 0"
                << exit(FatalIOError);
        }
    }

    return groups;
}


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
    neutronicsProperties_(neutronicsProperties),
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
    groupsWoDF_(readGroupsWoDF(neutronicsProperties, energyGroups)),
    readFromFile_
    (
        !useGivenDiscFactors_
     && IOobject
        (
            "discontinuityFactors",
            mesh.time().timeName(),
            "uniform",
            mesh.time(),
            IOobject::MUST_READ,
            IOobject::NO_WRITE,
            IOobject::NO_REGISTER
        ).typeHeaderOk<IOdictionary>(true)
    ),
    writes_(adjustDiscFactors_ || readFromFile_),
    restartFactors_
    (
        IOobject
        (
            "discontinuityFactors",
            mesh.time().timeName(),
            "uniform",
            mesh.time(),
            readFromFile_ ? IOobject::MUST_READ : IOobject::NO_READ,
            writes_ ? IOobject::AUTO_WRITE : IOobject::NO_WRITE
        )
    ),
    dfAdjust_(zoneNames.size(), true),
    factors_(zoneNames.size()),
    integralFlux_(zoneNames.size()),
    startFactors_(zoneNames.size()),
    warned_(zoneNames.size())
{
    if (readFromFile_)
    {
        Info<< "Discontinuity factors read from "
            << restartFactors_.objectRelPath().c_str() << endl;
    }
}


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

    const word& name = zoneNames_[zoneI];

    // The adjustment divides by integralFlux of each zone with dfAdjust true
    // in each group not listed in groupsWoDF
    if (adjustDiscFactors_ && dfAdjust_[zoneI])
    {
        forAll(integralFlux_[zoneI], energyI)
        {
            if
            (
                integralFlux_[zoneI][energyI] <= 0
             && !groupsWoDF_.contains(energyI)
            )
            {
                FatalIOErrorInFunction(zoneDict)
                    << "zone " << name << " of nuclearData: integralFlux "
                    << integralFlux_[zoneI][energyI] << " in group "
                    << energyI << "; with adjustDiscFactors true a zone with"
                    << " dfAdjust true needs a positive integralFlux in each"
                    << " group not listed in groupsWoDF (or dfAdjust false)"
                    << exit(FatalIOError);
            }
        }
    }

    // The factors written by the run that wrote the start time (adjusted)
    if (readFromFile_)
    {
        if (restartFactors_.found(name))
        {
            const scalarList written(restartFactors_.get<scalarList>(name));

            if (written.size() != energyGroups_)
            {
                FatalIOErrorInFunction(restartFactors_)
                    << "zone " << name << " has " << written.size()
                    << " discontinuity factors and nuclearData "
                    << energyGroups_ << " energy groups: correct or delete"
                    << " the file (the run then starts from the discFactor"
                    << " of nuclearData)"
                    << exit(FatalIOError);
            }

            factors_[zoneI] = written;
        }
        else
        {
            WarningInFunction
                << "zone " << name << " has no discontinuity factors in "
                << restartFactors_.objectRelPath().c_str()
                << ": its discFactor of nuclearData is used" << endl;
        }
    }

    if (writes_)
    {
        restartFactors_.set(name, scalarList(factors_[zoneI]));
    }

    startFactors_[zoneI] = factors_[zoneI];
    warned_[zoneI] = boolList(energyGroups_, false);
}


void Foam::discontinuityFactors::checkZones() const
{
    if (adjustDiscFactors_ && !dfAdjust_.contains(true))
    {
        FatalIOErrorInFunction(neutronicsProperties_)
            << "adjustDiscFactors true, but no zone of nuclearData has"
            << " dfAdjust true, so the adjustment would change no factor:"
            << " set dfAdjust true (the default) in the zones to adjust, or"
            << " adjustDiscFactors false"
            << exit(FatalIOError);
    }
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

                // A zone of nuclearData that is not in the mesh (withdrawn
                // control rod): XS warns once at construction
                if (zoneId == -1)
                {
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

                // A factor driven towards 0 or infinity, as by an
                // integralFlux ratio that the model cannot reach; once per
                // zone and group
                const scalar f = factors_[zoneI][energyI];
                const scalar f0 = startFactors_[zoneI][energyI];

                if
                (
                    dfAdjust_[zoneI]
                 && !warned_[zoneI][energyI]
                 && (f < 0.01 || f > 100 || f*f0 < 0)
                )
                {
                    warned_[zoneI][energyI] = true;

                    WarningInFunction
                        << "adjusted discontinuity factor of zone "
                        << zoneNames_[zoneI] << " in group " << energyI
                        << ": " << f << " ("
                        << (f*f0 < 0 ? "other sign than at the start" : "")
                        << (f*f0 >= 0 && f < 0.01 ? "below 0.01" : "")
                        << (f*f0 >= 0 && f > 100 ? "above 100" : "")
                        << "). The integralFlux ratio of the zone may be out"
                        << " of reach of this model, which drives the factor"
                        << " towards 0 or infinity while the flux solves stop"
                        << " iterating: check integralFlux and dfAdjust, and"
                        << " converge the flux solves (relTol 0, small"
                        << " tolerance). Printed once per zone and group"
                        << endl;
                }

                integrateYesNo *= 0.0;
            }
        }
    }

    // The factors written at the next write time
    forAll(zoneNames_, zoneI)
    {
        restartFactors_.set(zoneNames_[zoneI], scalarList(factors_[zoneI]));
    }
}


// ************************************************************************* //
