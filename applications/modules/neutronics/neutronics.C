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

#include "neutronics.H"
#include "zeroGradientFvPatchFields.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace solvers
{
    defineTypeNameAndDebug(neutronics, 0);
}
}


// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //

void Foam::solvers::neutronics::createLiquidFuelTransport
(
    const neutronicsModels::liquidFuelTransport::options& opts
)
{
    liquidFuelTransport_.reset
    (
        new neutronicsModels::liquidFuelTransport(mesh_, opts)
    );
}


Foam::word Foam::solvers::neutronics::readFluidRegionName
(
    const dictionary& nuclearData,
    const dictionary& neutronicsProperties
)
{
    const word inNuclearData
    (
        nuclearData.getOrDefault<word>("fluidRegionName", word::null)
    );
    const word inProperties
    (
        neutronicsProperties.getOrDefault<word>("fluidRegionName", word::null)
    );

    if
    (
        !inNuclearData.empty()
     && !inProperties.empty()
     && inNuclearData != inProperties
    )
    {
        WarningInFunction
            << "fluidRegionName is " << inNuclearData << " in nuclearData and "
            << inProperties << " in neutronicsProperties: the neutronics uses "
            << inNuclearData << " of nuclearData (liquid-fuel precursor flux;"
            << " in point kinetics also the GEM term of the flat keywords)."
            << " Delete one of the two entries" << endl;
    }

    if (!inNuclearData.empty())
    {
        return inNuclearData;
    }
    if (!inProperties.empty())
    {
        return inProperties;
    }
    return word("fluidRegion");
}


void Foam::solvers::neutronics::warnUnreadKeyword
(
    const dictionary& dict,
    const word& key,
    const string& instead
)
{
    if (dict.found(key, keyType::LITERAL))
    {
        WarningInFunction
            << key << " in " << dict.relativeName().c_str()
            << " is read by no solver: " << instead.c_str()
            << ". Delete the entry" << endl;
    }
}


void Foam::solvers::neutronics::checkMovedEntries() const
{
    // Entries of earlier versions: pTarget of reactorState (now power) and
    // liquidFuel of system/controlDict (now in neutronicsProperties). No
    // code reads them: without this test the spatial solvers would take
    // 1 W and the fuel type of neutronicsProperties, without a message
    if (reactorState_.found("pTarget", keyType::LITERAL))
    {
        FatalIOErrorInFunction(reactorState_)
            << "pTarget in " << reactorState_.objectRelPath().c_str()
            << " is read by no solver: the target power (eigenvalue"
            << " calculation) and the initial power (point kinetics) are the"
            << " entry power, in W, of the same file. ";

        if (reactorState_.found("power", keyType::LITERAL))
        {
            FatalIOError
                << "Delete pTarget (power is "
                << reactorState_.get<scalar>("power") << " W)";
        }
        else
        {
            FatalIOError
                << "Rename pTarget to power";
        }

        FatalIOError<< exit(FatalIOError);
    }

    const dictionary& controlDict = mesh_.time().controlDict();

    if (controlDict.found("liquidFuel", keyType::LITERAL))
    {
        FatalIOErrorInFunction(controlDict)
            << "liquidFuel in system/controlDict is read by no solver: a"
            << " liquid fuel is set by liquidFuel in"
            << " constant/" << mesh_.name() << "/neutronicsProperties (now "
            << Switch::name(liquidFuel_) << "). Move the entry there"
            << exit(FatalIOError);
    }
}


void Foam::solvers::neutronics::storeStepStartPower()
{
    const label timeIndex = mesh_.time().timeIndex();

    if (timeIndex != pTotOldTimeIndex_)
    {
        pTotOld_ = power();
        pTotOldTimeIndex_ = timeIndex;
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::solvers::neutronics::neutronics
(
    dynamicFvMesh& mesh,
    const bool albedoFields
)
:
    solver(mesh),
    IOdictionary
    (
        IOobject
        (
            "neutronicsProperties",
            mesh.time().constant(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::NO_WRITE
        )
    ),
    reactorState_
    (
        IOobject
        (
            "reactorState",
            mesh_.time().timeName(),
            "uniform",
            mesh_.time(),
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        )
    ),
    keff_(reactorState_.getOrDefault<scalar>("keff", 1.0)),
    pTarget_(reactorState_.getOrDefault<scalar>("power", 1.0)),
    pTotOld_(pTarget_),
    pTotOldTimeIndex_(-1),
    powerDensity_
    (
        IOobject
        (
            "powerDensity",
            mesh_.time().timeName(),
            mesh_,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        mesh_,
        dimensionedScalar("", dimPower/dimVol, 0.0),
        zeroGradientFvPatchScalarField::typeName
    ),
    secondaryPowerDensity_
    (
        IOobject
        (
            "secondaryPowerDensity",
            mesh_.time().timeName(),
            mesh_,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        mesh_,
        dimensionedScalar("", dimPower/dimVol, 0.0),
        zeroGradientFvPatchScalarField::typeName
    ),
    cellPowerDensity_
    (
        IOobject
        (
            "cellPowerDensity",
            mesh_.time().timeName(),
            mesh_,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        mesh_,
        dimensionedScalar("", dimPower/dimVol, 0.0),
        zeroGradientFvPatchScalarField::typeName
    ),
    secondaryCellPowerDensity_
    (
        IOobject
        (
            "secondaryCellPowerDensity",
            mesh_.time().timeName(),
            mesh_,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        mesh_,
        dimensionedScalar("", dimPower/dimVol, 0.0),
        zeroGradientFvPatchScalarField::typeName
    ),
    oneGroupFlux_
    (
        IOobject
        (
            "oneGroupFlux",
            mesh.time().timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar("", dimless/dimArea/dimTime, 1),
        zeroGradientFvPatchScalarField::typeName
    ),
    TFuel_
    (
        IOobject
        (
            "TFuel",
            mesh.time().timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar("", dimTemperature, 0.0),
        zeroGradientFvPatchScalarField::typeName
    ),
    TClad_
    (
        IOobject
        (
            "TClad",
            mesh.time().timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar("", dimTemperature, 0.0),
        zeroGradientFvPatchScalarField::typeName
    ),
    TCool_
    (
        IOobject
        (
            "TCool",
            mesh.time().timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar("", dimTemperature, 0.0),
        zeroGradientFvPatchScalarField::typeName
    ),
    rhoCool_
    (
        IOobject
        (
            "rhoCool",
            mesh.time().timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar("", dimDensity, SMALL),
        zeroGradientFvPatchScalarField::typeName
    ),
    TStruct_
    (
        IOobject
        (
            "TStruct",
            mesh.time().timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar("", dimTemperature, 0),
        zeroGradientFvPatchScalarField::typeName
    ),
    TStructMech_
    (
        IOobject
        (
            "TStructMech",
            mesh.time().timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar("", dimTemperature, 0.0),
        zeroGradientFvPatchScalarField::typeName
    ),
    DalbedoPtr_
    (
        albedoFields
      ? autoPtr<volScalarField>::New
        (
            IOobject
            (
                "Dalbedo",
                mesh.time().timeName(),
                mesh,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            mesh,
            dimensionedScalar("", dimLength, 1.0),
            zeroGradientFvPatchScalarField::typeName
        )
      : autoPtr<volScalarField>()
    ),
    fluxStarAlbedoPtr_
    (
        albedoFields
      ? autoPtr<volScalarField>::New
        (
            IOobject
            (
                "fluxStarAlbedo",
                mesh.time().timeName(),
                mesh,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            mesh,
            dimensionedScalar("", dimless/dimArea/dimTime, 0.0),
            zeroGradientFvPatchScalarField::typeName
        )
      : autoPtr<volScalarField>()
    ),
    liquidFuelTransport_(nullptr),
    residual_(0.0),
    eigenvalueNeutronics_
    (
        IOdictionary::getOrDefault<bool>("eigenvalueNeutronics", false)
    ),
    externalSourceNeutronics_
    (
        IOdictionary::getOrDefault<bool>("externalSourceNeutronics", false)
    ),
    liquidFuel_
    (
        IOdictionary::getOrDefault<bool>("liquidFuel", false)
    ),
    externalSource_
    (
        IOobject
        (
            "externalSource",
            mesh.time().constant(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::NO_WRITE
        )
    ),
    externalSourceModulationTimeProfile_
    (
        externalSource_,
        "externalSourceModulationTimeProfile",
        mesh.time()
    )
{
    // reactorState is registered on Time, not on the mesh: the dictionary
    // of a second neutronics region finds the name taken, is not
    // registered and would share the keff and power of the first one
    if (!reactorState_.registered())
    {
        FatalErrorInFunction
            << "Region " << mesh_.name() << " is a second neutronics region"
            << " of the case: " << reactorState_.objectRelPath().c_str()
            << " (keff, power and the point-kinetics state) belongs to the"
            << " case, so the two regions would share it. Only one"
            << " neutronics region per case is supported (regionSolvers of"
            << " system/regionsDict)" << nl
            << exit(FatalError);
    }

    checkMovedEntries();

    Info<< "Initial keff = " << keff_ << nl
        << "Is eigenvalue calc : " << eigenvalueNeutronics_ << nl
        << "Is external source calc : " << externalSourceNeutronics_
        << endl;

    // Keywords of the tutorials and of older documentation that no code
    // reads
    warnUnreadKeyword
    (
        *this,
        "model",
        "the solver of the region is selected in system/regionsDict"
        " (regionSolvers)"
    );
    warnUnreadKeyword
    (
        externalSource_,
        "isExternalSource",
        string
        (
            "the external source is switched on by externalSourceNeutronics"
            " in neutronicsProperties (now "
        )
      + Switch::name(externalSourceNeutronics_) + ")"
    );
    warnUnreadKeyword
    (
        externalSource_,
        "externalSourceModulationNameFromFMU",
        "a value from an FMU reaches the modulation of the source through"
        " externalSourceModulationTimeProfile { type fmi; nameFromFMU"
        " <name>; }"
    );

    // ROMAcceleration false, written by the Python API and many tutorials,
    // has the effect it names
    const dictionary* neutronTransportPtr =
        mesh_.solutionDict().findDict("neutronTransport");

    if
    (
        neutronTransportPtr
     && neutronTransportPtr->getOrDefault<bool>("ROMAcceleration", false)
    )
    {
        warnUnreadKeyword
        (
            *neutronTransportPtr,
            "ROMAcceleration",
            "no solver has a reduced-order acceleration"
        );
    }
}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

Foam::scalar Foam::solvers::neutronics::maxDeltaT()
{
    const Time& runTime = mesh_.time();
    const dictionary& controlDict = runTime.controlDict();

    const scalar newDeltaT =
        controlDict.getOrDefault<scalar>("maxDeltaT", GREAT);

    // No power-variation limit in eigenvalue mode, where every call
    // normalises the power to the target, and after the first time step of
    // a run (start or restart), whose start power pTotOld_ is that of the
    // initial state, before any solve or cross-section update
    if
    (
        eigenvalueNeutronics_
     || runTime.timeIndex() == runTime.startTimeIndex() + 1
    )
    {
        return newDeltaT;
    }

    const scalar maxPowerVariation =
        controlDict.getOrDefault<scalar>("maxPowerVariation", 0.025);

    const scalar pTot = power();

    const scalar powerVariation =
        mag((pTot - pTotOld_) / (pTotOld_ + SMALL));

    const scalar maxDeltaTNeutroFact =
        mag(maxPowerVariation/(powerVariation + SMALL));

    const scalar deltaTNeutroFact =
        min(min(maxDeltaTNeutroFact, 1.0 + 0.1*maxDeltaTNeutroFact), 1.2);

    return min(deltaTNeutroFact*mesh_.time().deltaTValue(), newDeltaT);
}


void Foam::solvers::neutronics::correctBaffleLessFields()
{
    if (mesh_.time().controlDict().found("removeBaffles"))
    {
        const dictionary& removeBafflesDict =
            mesh_.time().controlDict().subDict("removeBaffles");

        // A region without an entry has no baffle-less fields, as for the
        // mapping of meshHandler
        if (removeBafflesDict.getOrDefault<bool>(mesh_.name(), false))
        {
            const IOdictionary couplingDict
            (
                IOobject
                (
                    "regionsDict",
                    runTime().time().system(),
                    runTime().db(),
                    IOobject::MUST_READ,
                    IOobject::NO_WRITE
                )
            );

            // Lookup for the fields that need to be mapped FROM this mesh
            const dictionary& mappingDict = couplingDict.subDict("mappings");

            // Loop on every region that is not this one and look for the
            // fields in "sourceFields"
            const wordList regions(mappingDict.toc());

            forAll(regions, regioni)
            {
                // Look for other regions
                if (regions[regioni] != mesh_.name())
                {
                    const dictionary& regionFromDict =
                        mappingDict.subDict(regions[regioni]);
                    const wordList regionsFrom(regionFromDict.toc());
                    forAll(regionsFrom, regionFromi)
                    {
                        if (regionsFrom[regionFromi] == mesh_.name())
                        {
                            // list of fields to create
                            const wordList fieldsList
                            (
                                regionFromDict
                                    .subDict(regionsFrom[regionFromi])
                                    .get<wordList>("sourceFields")
                            );

                            fvMesh& baffleLessMesh = const_cast<fvMesh&>
                            (
                                mesh_.time().lookupObject<fvMesh>
                                (
                                    mesh_.name()+".baffleLess"
                                )
                            );
                            forAll(fieldsList, fieldi)
                            {
                                const word& fieldName = fieldsList[fieldi];

                                correctBaffleLessField<scalar>
                                (
                                    fieldName,
                                    baffleLessMesh
                                );
                                correctBaffleLessField<vector>
                                (
                                    fieldName,
                                    baffleLessMesh
                                );
                                correctBaffleLessField<tensor>
                                (
                                    fieldName,
                                    baffleLessMesh
                                );
                                correctBaffleLessField<symmTensor>
                                (
                                    fieldName,
                                    baffleLessMesh
                                );
                                correctBaffleLessField<sphericalTensor>
                                (
                                    fieldName,
                                    baffleLessMesh
                                );
                            }
                        }
                    }
                }
            }
        }
    }
}


template<class Type>
void Foam::solvers::neutronics::correctBaffleLessField
(
    const word& fieldName,
    fvMesh& baffleLessMesh
)
{
    typedef GeometricField<Type, fvPatchField, volMesh> VolFieldType;

    if (mesh_.foundObject<VolFieldType>(fieldName))
    {
        VolFieldType& field =
            baffleLessMesh.lookupObjectRef<VolFieldType>
            (
                fieldName+".baffleLess"
            );
        field.primitiveFieldRef() =
            mesh_.lookupObject<VolFieldType>(fieldName).primitiveField();
        field.correctBoundaryConditions();
    }
}


// ************************************************************************* //
