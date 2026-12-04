/*---------------------------------------------------------------------------*\
|       ______          _   __           ______                               |
|      / ____/  ___    / | / /          / ____/  ____   ____ _   ____ ___     |
|     / / __   / _ \  /  |/ /  ______  / /_     / __ \ / __ `/  / __ `__ \    |
|    / /_/ /  /  __/ / /|  /  /_____/ / __/    / /_/ // /_/ /  / / / / / /    |
|    \____/   \___/ /_/ |_/          /_/       \____/ \__,_/  /_/ /_/ /_/     |
|    Copyright (C) 2015 - 2022 EPFL                                           |
|                                                                             |
|    Built on OpenFOAM v2512                                                  |
|    Copyright 2011-2016 OpenFOAM Foundation, 2017-2025 OpenCFD Ltd.          |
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

    This particular snippet of code is developed according to the developer's
    knowledge and experience in OpenFOAM. The users should be aware that
    there is a chance of bugs in the code, though we've thoroughly test it.
    The source code may not be in the OpenFOAM coding style, and it might not
    be making use of inheritance of classes to full extent.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

#include "XS.H"
#include "fvc.H"
#include "zeroGradientFvPatchFields.H"
#include "IndirectList.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(XS, 0);
}


// * * * * * * * * * * * * * Static Member Functions * * * * * * * * * * * * //

Foam::wordList Foam::XS::zoneNames(const PtrList<entry>& zones)
{
    wordList names(zones.size());

    forAll(zones, zoneI)
    {
        names[zoneI] = zones[zoneI].keyword();
    }

    return names;
}


const Foam::dictionary& Foam::XS::lookupNeutronicsProperties
(
    const fvMesh& mesh
)
{
    // The neutronics solver registers neutronicsProperties, read if present;
    // the cross sections need the file
    IOobject io
    (
        "neutronicsProperties",
        mesh.time().constant(),
        mesh,
        IOobject::MUST_READ,
        IOobject::NO_WRITE,
        IOobject::NO_REGISTER
    );

    if (!io.typeHeaderOk<IOdictionary>(false))
    {
        FatalErrorInFunction
            << "cannot find file " << io.objectPath()
            << exit(FatalError);
    }

    return mesh.lookupObject<IOdictionary>("neutronicsProperties");
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

Foam::labelList Foam::XS::meshZoneIds() const
{
    labelList zoneIds(referenceZones_.size());

    forAll(referenceZones_, zoneI)
    {
        zoneIds[zoneI] =
            mesh_.cellZones().findZoneID(referenceZones_[zoneI].keyword());
    }

    return zoneIds;
}


void Foam::XS::readStates()
{
    Info<< nl << "Reading nuclear data" << nl << endl;

    // Log error if found previous GeN-Foam nuclearData file format
    if (nuclearData_.found("zones"))
    {
        FatalErrorInFunction()
            << "Found 'zones' dictionary in nuclearData file." << nl
            << "GeN-Foam now relies on the 'states' dictionary." << nl << nl
            << "states" << nl
            << "(" << nl
            << "    reference // Mandatory reference state" << nl
            << "    {" << nl
            << "        Tfuel    1000;" << nl << nl
            << "        zones" << nl
            << "        (" << nl
            << "            zone0" << nl
            << "            {" << nl
            << "                fuelFraction   ...;" << nl
            << "                ..." << nl
            << "            }" << nl
            << "            ..." << nl
            << "        );" << nl
            << "    }" << nl
            << "    perturbedState1" << nl
            << "    ..." << nl
            << ");" << nl << nl
            << "See examples in the GeN-Foam Tutorials" << nl
            << abort(FatalError);
    }

    // First XS state must be "reference"
    if (states_.first().keyword() != "reference")
    {
        FatalErrorInFunction()
            << "First XS state must be 'reference'. Found '"
            << states_.first().keyword() << "' as first state."
            << abort(FatalError);
    }

    Info<< nl << "Build XSs using "
        << energyGroups_ << " energy groups and "
        << precGroups_ << " precursor groups"
        << nl
        << endl;

    Info<< "XS variables: " << (nxsVariables_ == 0 ? "None" : "") << endl;
    scalarList variableRefValues(0);
    forAll(xsVariablesDict_.toc(), varI)
    {
        word variableName(xsVariablesDict_.toc()[varI]);

        word variableType(xsVariablesDict_.get<word>(variableName));

        xsVariableNames_[varI] = variableName;
        xsVariableTypes_[varI] = variableType;

        variableRefValues.append
        (
            referenceState_.get<scalar>(variableName)
        );

        Info<< tab
            << variableName
            << ", law: " << variableType
            << ", ref value: " << variableRefValues[varI]
            << endl;
    }

    Info<< nl
        << "Use polyharmonic spline function mode " << polyharmonicSplineMode_
        << nl
        << endl;

    // Look for reference state and extract reference values
    Info<< "Zones:" << endl;
    forAll(referenceZones_, zoneI)
    {
        dictionary& dict = referenceZones_[zoneI].dict();
        const word& nameZone = referenceZones_[zoneI].keyword();

        Info<< tab << "Found zone: " << nameZone << endl;

        // Extract constant factors
        fuelFractionList_.set
        (
            zoneI,
            new scalar(dict.getOrDefault("fuelFraction", 1.0))
        );
        secondaryPowerVolumeFractionList_.set
        (
            zoneI,
            new scalar(dict.getOrDefault("secondaryPowerVolumeFraction", 1.0))
        );
        fractionToSecondaryPowerList_.set
        (
            zoneI,
            new scalar(dict.getOrDefault("fractionToSecondaryPower", 0.0))
        );

        // Nuclear data (assumed to be) not affected by feedbacks
        IVList_.set(zoneI, new scalarField("IV", dict, energyGroups_));
        discontinuityFactors_.readZone(zoneI, dict);
        BetaList_.set(zoneI, new scalarField("Beta", dict, precGroups_));
        BetaTotList_.set(zoneI, new scalar(sum(BetaList_[zoneI])));
        lambdaList_.set(zoneI, new scalarField("lambda", dict, precGroups_));

        // Perturbed nuclear data
        DList_[zoneI].setSize(energyGroups_);
        nuSigmaEffList_[zoneI].setSize(energyGroups_);
        sigmaPowList_[zoneI].setSize(energyGroups_);
        sigmaRemovalList_[zoneI].setSize(energyGroups_);
        sigmaFromToList_[zoneI].setSize(legendreMoments_);
        chiPromptList_[zoneI].setSize(energyGroups_);
        chiDelayedList_[zoneI].setSize(energyGroups_);

        forAll(DList_[zoneI], energyI)
        {
            DList_[zoneI].set
            (
                energyI,
                new nuclearDataOneEnergy
                (
                    nameZone,
                    polyharmonicSplineMode_,
                    nxsVariables_
                )
            );
            nuSigmaEffList_[zoneI].set
            (
                energyI,
                new nuclearDataOneEnergy
                (
                    nameZone,
                    polyharmonicSplineMode_,
                    nxsVariables_
                )
            );
            sigmaPowList_[zoneI].set
            (
                energyI,
                new nuclearDataOneEnergy
                (
                    nameZone,
                    polyharmonicSplineMode_,
                    nxsVariables_
                )
            );
            sigmaRemovalList_[zoneI].set
            (
                energyI,
                new nuclearDataOneEnergy
                (
                    nameZone,
                    polyharmonicSplineMode_,
                    nxsVariables_
                )
            );
            chiPromptList_[zoneI].set
            (
                energyI,
                new nuclearDataOneEnergy
                (
                    nameZone,
                    polyharmonicSplineMode_,
                    nxsVariables_
                )
            );
            chiDelayedList_[zoneI].set
            (
                energyI,
                new nuclearDataOneEnergy
                (
                    nameZone,
                    polyharmonicSplineMode_,
                    nxsVariables_
                )
            );
        }

        forAll(sigmaFromToList_[zoneI], momentI)
        {
            sigmaFromToList_[zoneI][momentI].setSize(energyGroups_);

            forAll(sigmaFromToList_[zoneI][momentI], energyJ)
            {
                sigmaFromToList_[zoneI][momentI][energyJ].setSize
                (
                    energyGroups_
                );

                forAll(sigmaFromToList_[zoneI][momentI][energyJ], energyI)
                {
                    sigmaFromToList_[zoneI][momentI][energyJ].set
                    (
                        energyI,
                        new nuclearDataOneEnergy
                        (
                            nameZone,
                            polyharmonicSplineMode_,
                            nxsVariables_
                        )
                    );
                }
            }
        }
    }


    // Read data
    forAll(states_, stateI)
    {
        dictionary& dictState = states_[stateI].dict();
        const word& nameState = states_[stateI].keyword();

        // Extract perturbation input
        Info<< "State: " << nameState << " (";
        scalarList variableValues(0);
        forAll(xsVariableNames_, varI)
        {
            word variableName(xsVariableNames_[varI]);
            word variableType(xsVariableTypes_[varI]);

            scalar variableValue
            (
                dictState.getOrDefault(variableName, variableRefValues[varI])
            );

            // Print before transformation
            Info<< variableValue;
            if (varI < nxsVariables_-1)
            {
                Info<< ", ";
            }

            // Transformation
            if (variableType == "log")
            {
                variableValue = log(variableValue);
            }
            else if (variableType == "sqrt")
            {
                variableValue = sqrt(variableValue);
            }

            variableValues.append(variableValue);
        }
        Info<< ")" << endl;


        // Extract zones from perturbed state
        PtrList<entry> zones = dictState.lookup("zones");

        forAll(zones, zoneI)
        {
            dictionary& dict = zones[zoneI].dict();
            const word& nameZone = zones[zoneI].keyword();

            // Look for the zone index in the reference zone list
            // The perturbed state zones list may have different length
            // compared to the reference zones list
            label zoneRefI(-1);
            forAll(referenceZones_, zoneII)
            {
                if (referenceZones_[zoneII].keyword() == nameZone)
                {
                    zoneRefI = zoneII;
                    break;
                }
            }

            if (zoneRefI == -1)
            {
                Warning << nl
                    << "Zone name " << nameZone
                    << " not found in reference state." << nl
                    << "No perturbation will be applied for this zone." << nl
                    << "Include this zone name in the 'reference' state "
                    << "or remove it" << nl
                    << "from " << nameState
                    << " state to remove this message" << nl
                    << endl;
                continue;
            }

            Info<< tab << "zone name: " << nameZone << endl;

            const scalarField DList("D", dict, energyGroups_);
            const scalarField nuSigmaEffList("nuSigmaEff", dict, energyGroups_);
            const scalarField sigmaPowList("sigmaPow", dict, energyGroups_);
            const scalarField sigmaRemovalList
            (
                "sigmaRemoval",
                dict,
                energyGroups_
            );
            const scalarField chiPromptList("chiPrompt", dict, energyGroups_);
            const scalarField chiDelayedList("chiDelayed", dict, energyGroups_);


            // Fill interpolation objects per zones and per energy for all
            // states
            forAll(DList_[zoneRefI], energyI)
            {
                DList_[zoneRefI][energyI].addData
                (
                    DList[energyI],
                    variableValues
                );

                nuSigmaEffList_[zoneRefI][energyI].addData
                (
                    nuSigmaEffList[energyI],
                    variableValues
                );

                sigmaPowList_[zoneRefI][energyI].addData
                (
                    sigmaPowList[energyI],
                    variableValues
                );

                sigmaRemovalList_[zoneRefI][energyI].addData
                (
                    sigmaRemovalList[energyI],
                    variableValues
                );

                chiPromptList_[zoneRefI][energyI].addData
                (
                    chiPromptList[energyI],
                    variableValues
                );

                chiDelayedList_[zoneRefI][energyI].addData
                (
                    chiDelayedList[energyI],
                    variableValues
                );
            }

            forAll(sigmaFromToList_[zoneRefI], momentI)
            {
                const scalarSquareMatrix sigmaFromToList
                (
                    dict.lookup("scatteringMatrixP" + Foam::name(momentI))
                );

                forAll(DList_[zoneRefI], energyJ)
                {
                    forAll(DList_[zoneRefI], energyI)
                    {
                        sigmaFromToList_[zoneRefI][momentI][energyJ][energyI]
                       .addData
                        (
                            sigmaFromToList(energyJ, energyI),
                            variableValues
                        );
                    }
                }
            }
        }
    }
}


void Foam::XS::setTransferMask()
{
    if (isLowMemory_)
    {
        forAll(nuSigmaEff_, energyI)
        {
            forAll(nuSigmaEff_, energyJ)
            {
                label exchangeYesNo(0);
                forAll(referenceZones_, zoneI)
                {
                    if
                    (
                        sigmaFromToList_[zoneI][0][energyJ][energyI].getRef()
                      > 5.0e-6
                    )
                    {
                        exchangeYesNo = 1;
                        break;
                    }
                }
                sigmaFromToYesNo_[energyJ][energyI] = exchangeYesNo;
            }
        }
    }
}


void Foam::XS::createFields()
{
    // Nuclear data fields
    Info<< "Creating nuclear data fields\n" << endl;

    forAll(IV_, energyI)
    {
        IV_.set
        (
            energyI,
            new volScalarField
            (
                IOobject
                (
                    "IV"+Foam::name(energyI),
                    mesh_.time().timeName(),
                    mesh_,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                mesh_,
                dimensionedScalar("", dimensionSet(0,-1,1,0,0,0,0), 1.0),
                zeroGradientFvPatchScalarField::typeName
            )
        );
    }

    forAll(D_, energyI)
    {
        D_.set
        (
            energyI,
            new volScalarField
            (
                IOobject
                (
                    "D"+Foam::name(energyI),
                    mesh_.time().timeName(),
                    mesh_,
                    IOobject::READ_IF_PRESENT,
                    isWriteXS_ ? IOobject::AUTO_WRITE : IOobject::NO_WRITE
                ),
                mesh_,
                dimensionedScalar("", dimensionSet(0,1,0,0,0,0,0), 1.0),
                zeroGradientFvPatchScalarField::typeName
            )
        );
    }

    forAll(nuSigmaEff_, energyI)
    {
        nuSigmaEff_.set
        (
            energyI,
            new volScalarField
            (
                IOobject
                (
                    "nuSigmaEff"+Foam::name(energyI),
                    mesh_.time().timeName(),
                    mesh_,
                    IOobject::READ_IF_PRESENT,
                    isWriteXS_ ? IOobject::AUTO_WRITE : IOobject::NO_WRITE
                ),
                mesh_,
                dimensionedScalar("", dimensionSet(0,-1,0,0,0,0,0), 1.0),
                zeroGradientFvPatchScalarField::typeName
            )
        );
    }

    forAll(sigmaPow_, energyI)
    {
        sigmaPow_.set
        (
            energyI,
            new volScalarField
            (
                IOobject
                (
                    "sigmaPow"+Foam::name(energyI),
                    mesh_.time().timeName(),
                    mesh_,
                    IOobject::READ_IF_PRESENT,
                    isWriteXS_ ? IOobject::AUTO_WRITE : IOobject::NO_WRITE
                ),
                mesh_,
                dimensionedScalar("", dimensionSet(1,1,-2,0,0,0,0), 1.0),
                zeroGradientFvPatchScalarField::typeName
            )
        );
    }

    forAll(sigmaRemoval_, energyI)
    {
        sigmaRemoval_.set
        (
            energyI,
            new volScalarField
            (
                IOobject
                (
                    "sigmaRemoval"+Foam::name(energyI),
                    mesh_.time().timeName(),
                    mesh_,
                    IOobject::READ_IF_PRESENT,
                    isWriteXS_ ? IOobject::AUTO_WRITE : IOobject::NO_WRITE
                ),
                mesh_,
                dimensionedScalar("", dimensionSet(0,-1,0,0,0,0,0), 1.0),
                zeroGradientFvPatchScalarField::typeName
            )
        );
    }

    if (!isLowMemory_)
    {
        forAll(sigmaFromTo_, momentI)
        {
            sigmaFromTo_[momentI].resize(energyGroups_);
            forAll(sigmaFromTo_[momentI], energyJ)
            {
                sigmaFromTo_[momentI][energyJ].resize(energyGroups_);
                forAll(sigmaFromTo_[momentI][energyJ], energyI)
                {
                    sigmaFromTo_[momentI][energyJ].set
                    (
                        energyI,
                        new volScalarField
                        (
                            IOobject
                            (
                                "sigmaFromToP" + Foam::name(momentI)
                              + "_" + Foam::name(energyJ)
                              + "_" + Foam::name(energyI),
                                mesh_.time().timeName(),
                                mesh_,
                                IOobject::READ_IF_PRESENT,
                                isWriteXS_
                              ? IOobject::AUTO_WRITE
                              : IOobject::NO_WRITE
                            ),
                            mesh_,
                            dimensionedScalar
                            (
                                "",
                                dimensionSet(0,-1,0,0,0,0,0),
                                1.0
                            ),
                            zeroGradientFvPatchScalarField::typeName
                        )
                    );
                }
            }
        }
    }

    forAll(chiPrompt_, energyI)
    {
        chiPrompt_.set
        (
            energyI,
            new volScalarField
            (
                IOobject
                (
                    "chiPrompt"+Foam::name(energyI),
                    mesh_.time().timeName(),
                    mesh_,
                    IOobject::READ_IF_PRESENT,
                    isWriteXS_ ? IOobject::AUTO_WRITE : IOobject::NO_WRITE
                ),
                mesh_,
                dimensionedScalar("", dimensionSet(0,0,0,0,0,0,0), 1.0),
                zeroGradientFvPatchScalarField::typeName
            )
        );
    }

    forAll(chiDelayed_, energyI)
    {
        chiDelayed_.set
        (
            energyI,
            new volScalarField
            (
                IOobject
                (
                    "chiDelayed"+Foam::name(energyI),
                    mesh_.time().timeName(),
                    mesh_,
                    IOobject::READ_IF_PRESENT,
                    isWriteXS_ ? IOobject::AUTO_WRITE : IOobject::NO_WRITE
                ),
                mesh_,
                dimensionedScalar("", dimensionSet(0,0,0,0,0,0,0), 1.0),
                zeroGradientFvPatchScalarField::typeName
            )
        );
    }

    forAll(Beta_, precI)
    {
        Beta_.set
        (
            precI,
            new volScalarField
            (
                IOobject
                (
                    "Beta"+Foam::name(precI),
                    mesh_.time().timeName(),
                    mesh_,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                mesh_,
                dimensionedScalar("", dimensionSet(0,0,0,0,0,0,0), 1.0),
                zeroGradientFvPatchScalarField::typeName
            )
        );
    }

    forAll(lambda_, precI)
    {
        lambda_.set
        (
            precI,
            new volScalarField
            (
                IOobject
                (
                    "lambda"+Foam::name(precI),
                    mesh_.time().timeName(),
                    mesh_,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                mesh_,
                dimensionedScalar("", dimensionSet(0,0,-1,0,0,0,0), 1.0),
                zeroGradientFvPatchScalarField::typeName
            )
        );
    }

    forAll(discFactor_, energyI)
    {
        discFactor_.set
        (
            energyI,
            new volScalarField
            (
                IOobject
                (
                    "discFactor"+Foam::name(energyI),
                    mesh_.time().timeName(),
                    mesh_,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                mesh_,
                dimensionedScalar("", dimensionSet(0,0,0,0,0,0,0), 1.0),
                zeroGradientFvPatchScalarField::typeName
            )
        );
    }

    // Create variable fields (e.g TFuel, rhoCool, ...) or read if already set
    forAll(xsVariableNames_, varI)
    {
        word variableName(xsVariableNames_[varI]);

        if (mesh_.foundObject<volScalarField>(variableName))
        {
            volScalarField& varField =
                mesh_.lookupObjectRef<volScalarField>(variableName);

            xsVariableFields_.set(varI, &varField);
        }
        else
        {
            volScalarField* varFieldPtr = new volScalarField
            (
                IOobject
                (
                    variableName,
                    mesh_.time().timeName(),
                    mesh_,
                    IOobject::READ_IF_PRESENT,
                    (variableName == "axExp" or variableName == "radExp") ?
                        IOobject::NO_WRITE:
                        IOobject::AUTO_WRITE
                ),
                mesh_,
                dimensionedScalar("", dimensionSet(0,0,0,0,0,0,0), 0.0),
                zeroGradientFvPatchScalarField::typeName
            );

            // Owned by the mesh registry, which deletes it with the mesh
            varFieldPtr->store();

            xsVariableFields_.set(varI, varFieldPtr);
        }
    }
}


void Foam::XS::setConstantData()
{
    // This file sets constant values, that is, values that are not affected
    // by feedbacks or at least are assumed to not change with time during
    // the simulation.

    Info<< "Set constant nuclear data (1/V, chiPrompt, chiDelayed, betaTot)"
        << endl;

    const labelList zoneIds(meshZoneIds());

    // Log lines of the groups and zones, in the order of the loop over the
    // groups that set the data before
    forAll(nuSigmaEff_, energyI)
    {
        Info<< "  Energy group " << energyI << endl;

        forAll(referenceZones_, zoneI)
        {
            const word& name = referenceZones_[zoneI].keyword();

            Info<< "    Mesh zone: " << name << endl;

            if (zoneIds[zoneI] == -1)
            {
                Warning
                    << "mesh zone: " << name << " does not exists" << nl
                    << "Ignore this warning if it is a completely withdrawn "
                    << "control rod"
                    << endl;
            }
        }
    }

    forAll(referenceZones_, zoneI)
    {
        if (zoneIds[zoneI] == -1)
        {
            continue;
        }

        for (const label cellI : mesh_.cellZones()[zoneIds[zoneI]])
        {
            // Constant, the same in every group
            BetaTot_[cellI] = BetaTotList_[zoneI];
            fuelFraction_[cellI] = fuelFractionList_[zoneI];
            secondaryPowerVolumeFraction_[cellI] =
                secondaryPowerVolumeFractionList_[zoneI];
            fractionToSecondaryPower_[cellI] =
                fractionToSecondaryPowerList_[zoneI];

            forAll(nuSigmaEff_, energyI)
            {
                // Constant
                IV_[energyI][cellI] = IVList_[zoneI][energyI];

                // Variables
                D_[energyI][cellI] = DList_[zoneI][energyI].getRef();
                nuSigmaEff_[energyI][cellI] =
                    nuSigmaEffList_[zoneI][energyI].getRef();
                sigmaPow_[energyI][cellI] =
                    sigmaPowList_[zoneI][energyI].getRef();
                sigmaRemoval_[energyI][cellI] =
                    sigmaRemovalList_[zoneI][energyI].getRef();
                chiPrompt_[energyI][cellI] =
                    chiPromptList_[zoneI][energyI].getRef();
                chiDelayed_[energyI][cellI] =
                    chiDelayedList_[zoneI][energyI].getRef();

                forAll(sigmaFromTo_, momentI)
                {
                    forAll(sigmaFromTo_[momentI], energyJ)
                    {
                        sigmaFromTo_[momentI][energyJ][energyI][cellI] =
                            sigmaFromToList_[zoneI][momentI][energyJ]
                            [energyI].getRef();
                    }
                }
            }
        }
    }

    // Correct boundary conditions
    forAll(IV_, energyI)
    {
        IV_[energyI].correctBoundaryConditions();
    }
    BetaTot_.correctBoundaryConditions();
    fuelFraction_.correctBoundaryConditions();
    secondaryPowerVolumeFraction_.correctBoundaryConditions();
    fractionToSecondaryPower_.correctBoundaryConditions();

    // Check that XSs have been specified for all regions
    {
        forAll(mesh_.cellZones().names(), cellZoneI)
        {
            bool zoneInEntries(false);
            word zoneName(mesh_.cellZones().names()[cellZoneI]);
            forAll(referenceZones_, zoneI)
            {
                if (zoneName == referenceZones_[zoneI].keyword())
                {
                    zoneInEntries = true;
                    break;
                }
            }
            if (!zoneInEntries)
            {
                FatalErrorInFunction
                    << "Zone: " << zoneName
                    << " not found in neutronicProperties!"
                    << exit(FatalError);
            }
        }
    }
}


void Foam::XS::setPrecursorData()
{
    forAll(Beta_, precI)
    {
        forAll(referenceZones_, zoneI)
        {
            const word& name = referenceZones_[zoneI].keyword();

            label zoneId = mesh_.cellZones().findZoneID(name);

            if (zoneId != -1)
            {
                const UList<label>& addr = mesh_.cellZones()[zoneId];

                IndirectList<scalar>(Beta_[precI].internalField(), addr)
                    = scalar(BetaList_[zoneI][precI]);

                IndirectList<scalar>(lambda_[precI].internalField(), addr)
                    = scalar(lambdaList_[zoneI][precI]);
            }
        }

        Beta_[precI].correctBoundaryConditions();
        lambda_[precI].correctBoundaryConditions();
    }
}


void Foam::XS::init()
{
    // Build interpolation scheme
    forAll(referenceZones_, zoneI)
    {
        forAll(DList_[zoneI], energyI)
        {
            DList_[zoneI][energyI].build();
            nuSigmaEffList_[zoneI][energyI].build();
            sigmaPowList_[zoneI][energyI].build();
            sigmaRemovalList_[zoneI][energyI].build();
        }
        forAll(sigmaFromToList_[zoneI], momentI)
        {
            forAll(sigmaFromToList_[zoneI][momentI], energyJ)
            {
                forAll(sigmaFromToList_[zoneI][momentI][energyJ], energyI)
                {
                    sigmaFromToList_[zoneI][momentI][energyJ][energyI].build();
                }
            }
        }
    }

    setConstantData();
    setPrecursorData();
}


void Foam::XS::transformVariables()
{
    // Change variable law
    forAll(xsVariableNames_, varI)
    {
        word variableName(xsVariableNames_[varI]);
        word variableType(xsVariableTypes_[varI]);

        // Compute expansion
        if (variableName == "radExp")
        {
            tmp<volVectorField> tDNeutroRad(new volVectorField(disp_));
            volVectorField& DNeutroRad = tDNeutroRad.ref();

            DNeutroRad.replace
            (
                0,
                DNeutroRad.component(0)*(1.0 - axialOrientation_[0])
            );
            DNeutroRad.replace
            (
                1,
                DNeutroRad.component(1)*(1.0 - axialOrientation_[1])
            );
            DNeutroRad.replace
            (
                2,
                DNeutroRad.component(2)*(1.0 - axialOrientation_[2])
            );

            DNeutroRad.correctBoundaryConditions();

            // Compute radial expansion
            xsVariableFields_[varI] = fvc::div(DNeutroRad)/2.0;

            xsVariableFields_[varI].correctBoundaryConditions();

            tDNeutroRad.clear();
        }
        else if (variableName == "axExp")
        {
            tmp<volScalarField> tDNeutroAx
            (
                new volScalarField(disp_ & axialOrientation_)
            );
            volScalarField& DNeutroAx = tDNeutroAx.ref();

            DNeutroAx.correctBoundaryConditions();

            // Compute axial expansion
            xsVariableFields_[varI] = fvc::grad(DNeutroAx) & axialOrientation_;

            xsVariableFields_[varI].correctBoundaryConditions();

            tDNeutroAx.clear();
        }

        // Tranform with user-specified law
        if (variableType == "log")
        {
            xsVariableTransformedFields_.set
            (
                varI,
                log
                (
                    max
                    (
                        xsVariableFields_[varI]
                      / dimensionedScalar
                        (
                            "",
                            xsVariableFields_[varI].dimensions(),
                            1.0
                        ),
                        0.01
                    )
                )
            );
        }
        else if (variableType == "sqrt")
        {
            xsVariableTransformedFields_.set
            (
                varI,
                pow
                (
                    max
                    (
                        xsVariableFields_[varI],
                        dimensionedScalar
                        (
                            "",
                            xsVariableFields_[varI].dimensions(),
                            0.0
                        )
                    ),
                    0.5
                )
            );
        }
    }
}


void Foam::XS::updateFields()
{
    const labelList zoneIds(meshZoneIds());

    // Groups that take the reference values, and the log lines of the groups
    // and zones, in the order of the loop over the groups that set the
    // fields before
    boolList isParametrize(nuSigmaEff_.size(), true);

    forAll(nuSigmaEff_, energyI)
    {
        forAll(doNotParametrize_, groupI)
        {
            if (energyI == doNotParametrize_[groupI])
            {
                isParametrize[energyI] = false;
                Info<< "Not Parametrizing XS for group: "
                    << doNotParametrize_[groupI]
                    << endl;
                break;
            }
        }

        forAll(referenceZones_, zoneI)
        {
            if (zoneIds[zoneI] == -1)
            {
                Warning
                    << "Mesh zone " << referenceZones_[zoneI].keyword()
                    << " does not exists" << nl
                    << "Ignore this warning if it is a completely withdrawn "
                    << "control rod"
                    << endl;
            }
        }
    }

    // After the first call (with isReadXS false), only the zones of
    // varyingZones_ are set again: the cells of the other zones keep the
    // cross sections of the first call and take the discontinuity factors
    // only, and the boundary conditions of the cross-section fields are
    // corrected only if a zone is set. The first call sets every zone and
    // corrects every field, since init() sets the cell values only.
    // varyingZones_ is the same on every processor.
    const bool keepConstantZones = !firstUpdate_ && !isReadXS_;

    const boolList setZone
    (
        keepConstantZones
      ? varyingZones_
      : boolList(referenceZones_.size(), true)
    );

    const bool fieldsChange = setZone.contains(true);

    // The fields take the zone factors, or the zones the field values
    const bool useZoneFactors = discontinuityFactors_.useZoneFactors();

    scalarList variableValues(nxsVariables_);
    scalarList reducedValues;
    scalarList kernel;
    boolList apart;

    forAll(referenceZones_, zoneI)
    {
        if (zoneIds[zoneI] == -1)
        {
            continue;
        }

        for (const label cellI : mesh_.cellZones()[zoneIds[zoneI]])
        {
            // Zone whose data the cell takes: the other zone for the
            // follower and rod cells beyond the tip of a control rod
            const label zone = controlRods_->dataZone(zoneI, cellI);

            // Adjustment of D and XS for current reactor conditions of:
            // Tfuel, cladExp, Tcool, rhoCool, TStructMech, axialExp and
            // radialExp
            if (setZone[zoneI] && !isReadXS_)
            {
                // Variables of the cell, and the kernel values of the data
                // points of its data zone, which every quantity of that zone
                // shares
                forAll(variableValues, varI)
                {
                    if (xsVariableTypes_[varI] == "lin")
                    {
                        variableValues[varI] = xsVariableFields_[varI][cellI];
                    }
                    else
                    {
                        variableValues[varI] =
                            xsVariableTransformedFields_[varI][cellI];
                    }
                }

                DList_[zone].first().kernelValues
                (
                    variableValues,
                    reducedValues,
                    kernel,
                    apart
                );

                forAll(nuSigmaEff_, energyI)
                {
                    const bool parametrize = isParametrize[energyI];

                    D_[energyI][cellI] = DList_[zone][energyI].get
                    (
                        reducedValues,
                        kernel,
                        apart,
                        parametrize
                    );

                    nuSigmaEff_[energyI][cellI] =
                        nuSigmaEffList_[zone][energyI].get
                        (
                            reducedValues,
                            kernel,
                            apart,
                            parametrize
                        );

                    sigmaPow_[energyI][cellI] =
                        sigmaPowList_[zone][energyI].get
                        (
                            reducedValues,
                            kernel,
                            apart,
                            parametrize
                        );

                    sigmaRemoval_[energyI][cellI] =
                        sigmaRemovalList_[zone][energyI].get
                        (
                            reducedValues,
                            kernel,
                            apart,
                            parametrize
                        );

                    // Spectra: the reference values of the data zone (they
                    // are not interpolated)
                    chiPrompt_[energyI][cellI] =
                        chiPromptList_[zone][energyI].getRef();

                    chiDelayed_[energyI][cellI] =
                        chiDelayedList_[zone][energyI].getRef();

                    if (!isLowMemory_)
                    {
                        forAll(sigmaFromTo_, momentI)
                        {
                            forAll(sigmaFromTo_[momentI], energyJ)
                            {
                                sigmaFromTo_[momentI][energyJ][energyI][cellI] =
                                    sigmaFromToList_[zone][momentI][energyJ]
                                    [energyI].get
                                    (
                                        reducedValues,
                                        kernel,
                                        apart,
                                        parametrize
                                    );
                            }
                        }
                    }
                }
            }

            forAll(nuSigmaEff_, energyI)
            {
                if (useZoneFactors)
                {
                    discFactor_[energyI][cellI] =
                        discontinuityFactors_.factor(zone, energyI);
                }
                else
                {
                    discontinuityFactors_.setFactor
                    (
                        zone,
                        energyI,
                        discFactor_[energyI][cellI]
                    );
                }
            }
        }
    }

    // Correct boundary conditions, group by group
    forAll(nuSigmaEff_, energyI)
    {
        if (fieldsChange)
        {
            D_[energyI].correctBoundaryConditions();
            nuSigmaEff_[energyI].correctBoundaryConditions();
            sigmaPow_[energyI].correctBoundaryConditions();
            sigmaRemoval_[energyI].correctBoundaryConditions();
            chiPrompt_[energyI].correctBoundaryConditions();
            chiDelayed_[energyI].correctBoundaryConditions();
            forAll(sigmaFromTo_, momentI)
            {
                forAll(sigmaFromTo_[momentI], energyJ)
                {
                    sigmaFromTo_[momentI][energyJ][energyI]
                       .correctBoundaryConditions();
                }
            }
        }
        discFactor_[energyI].correctBoundaryConditions();
    }

    firstUpdate_ = false;
}


void Foam::XS::findVaryingZones()
{
    const labelList zoneIds(meshZoneIds());
    const label nZones = zoneIds.size();

    // Pairs of zones of nuclearData with a common cell on any processor:
    // shares[zoneI*nZones + zoneJ] = 1. Each cell marks the pairs of the
    // zones that contain it in consecutive order, which the closure below
    // makes transitive
    labelList shares(nZones*nZones, 0);
    {
        labelList lastZone(mesh_.nCells(), -1);

        forAll(zoneIds, zoneI)
        {
            if (zoneIds[zoneI] == -1)
            {
                continue;
            }

            for (const label cellI : mesh_.cellZones()[zoneIds[zoneI]])
            {
                const label zoneJ = lastZone[cellI];

                if (zoneJ != -1)
                {
                    shares[zoneI*nZones + zoneJ] = 1;
                    shares[zoneJ*nZones + zoneI] = 1;
                }

                lastZone[cellI] = zoneI;
            }
        }
    }

    Pstream::listReduce(shares, maxOp<label>());

    // Zones whose data can change: a variable is interpolated, or the zone is
    // the zone or the follower of a control rod
    varyingZones_.resize(nZones);

    forAll(zoneIds, zoneI)
    {
        varyingZones_[zoneI] =
            DList_[zoneI].first().interpolates()
         || controlRods_->isRodOrFollower(zoneI);
    }

    // A zone with a common cell with a varying zone is set again as well,
    // since the order of the zones decides the values of the common cells
    bool added = true;

    while (added)
    {
        added = false;

        forAll(zoneIds, zoneI)
        {
            if (varyingZones_[zoneI])
            {
                continue;
            }

            forAll(zoneIds, zoneJ)
            {
                if (varyingZones_[zoneJ] && shares[zoneI*nZones + zoneJ])
                {
                    varyingZones_[zoneI] = true;
                    added = true;
                    break;
                }
            }
        }
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::XS::XS
(
    const fvMesh& mesh
)
:
    mesh_(mesh),
    neutronicsProperties_(lookupNeutronicsProperties(mesh)),
    nuclearData_
    (
        IOobject
        (
            "nuclearData",
            mesh.time().constant(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    ),
    isReadXS_(neutronicsProperties_.getOrDefault("isReadXS", false)),
    isWriteXS_(neutronicsProperties_.getOrDefault("isWriteXS", false)),
    isLowMemory_(neutronicsProperties_.getOrDefault("isLowMemory", false)),
    energyGroups_(nuclearData_.getOrDefault("energyGroups", 1)),
    precGroups_(nuclearData_.getOrDefault("precGroups", 1)),
    legendreMoments_
    (
        1 + neutronicsProperties_.getOrDefault("legendreMoments", 0)
    ),
    axialOrientation_
    (
        neutronicsProperties_.getOrDefault
        (
            "axialOrientation",
            vector(0.0, 0.0, 1.0)
        )
    ),
    ScNo_(neutronicsProperties_.getOrDefault("ScNo", 1.0)),
    polyharmonicSplineMode_
    (
        neutronicsProperties_.getOrDefault("polyharmonicSplineMode", 1)
    ),
    xsVariablesDict_(nuclearData_.subDict("xsVariables")),
    nxsVariables_(xsVariablesDict_.toc().size()),
    xsVariableNames_(nxsVariables_),
    xsVariableTypes_(nxsVariables_),
    xsVariableFields_(nxsVariables_),
    xsVariableTransformedFields_(nxsVariables_),
    states_(nuclearData_.lookup("states")),
    referenceState_(states_.first().dict()),
    referenceZones_(referenceState_.lookup("zones")),
    zoneNumber_(referenceZones_.size()),
    IV_(energyGroups_),
    D_(energyGroups_),
    nuSigmaEff_(energyGroups_),
    sigmaPow_(energyGroups_),
    sigmaRemoval_(energyGroups_),
    sigmaFromTo_(legendreMoments_),
    chiPrompt_(energyGroups_),
    chiDelayed_(energyGroups_),
    Beta_(precGroups_),
    BetaTot_
    (
        IOobject
        (
            "BetaTot",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("", dimensionSet(0,0,0,0,0,0,0), 1.0),
        zeroGradientFvPatchScalarField::typeName
    ),
    lambda_(precGroups_),
    fuelFraction_
    (
        IOobject
        (
            "fuelFraction",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("", dimensionSet(0,0,0,0,0,0,0), 1.0),
        zeroGradientFvPatchScalarField::typeName
    ),
    secondaryPowerVolumeFraction_
    (
        IOobject
        (
            "secondaryPowerVolumeFraction",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("", dimensionSet(0,0,0,0,0,0,0), 1.0),
        zeroGradientFvPatchScalarField::typeName
    ),
    fractionToSecondaryPower_
    (
        IOobject
        (
            "fractionToSecondaryPower",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("", dimensionSet(0,0,0,0,0,0,0), 0.0),
        zeroGradientFvPatchScalarField::typeName
    ),
    discFactor_(energyGroups_),
    sigmaFromToYesNo_(energyGroups_),
    fuelFractionList_(zoneNumber_),
    secondaryPowerVolumeFractionList_(zoneNumber_),
    fractionToSecondaryPowerList_(zoneNumber_),
    discontinuityFactors_
    (
        mesh,
        neutronicsProperties_,
        zoneNames(referenceZones_),
        energyGroups_
    ),
    doNotParametrize_
    (
        neutronicsProperties_.getOrDefault<List<int>>
        (
            "doNotParametrize",
            List<int>()
        )
    ),
    disp_
    (
        IOobject
        (
            "disp",
            mesh.time().timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedVector("d_zero", dimLength, vector::zero),
        zeroGradientFvPatchScalarField::typeName
    ),
    IVList_(zoneNumber_),
    chiPromptList_(zoneNumber_),
    chiDelayedList_(zoneNumber_),
    BetaList_(zoneNumber_),
    BetaTotList_(zoneNumber_),
    lambdaList_(zoneNumber_),
    DList_(zoneNumber_),
    nuSigmaEffList_(zoneNumber_),
    sigmaPowList_(zoneNumber_),
    sigmaRemovalList_(zoneNumber_),
    sigmaFromToList_(zoneNumber_),
    controlRods_(),
    firstUpdate_(true),
    varyingZones_()
{
    readStates();
    controlRods_.reset(new controlRods(mesh_, zoneNames(referenceZones_)));
    setTransferMask();

    Info<< "Finished reading nuclear data " << endl;

    createFields();
    init();
    findVaryingZones();
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::XS::~XS()
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::XS::correct()
{
    controlRods_->correct();
    transformVariables();
    updateFields();
}


void Foam::XS::adjustDiscFactors(const PtrList<volScalarField>& fluxStar)
{
    discontinuityFactors_.adjust(fluxStar);
}


Foam::tmp<Foam::volScalarField> Foam::XS::sigmaFromTo
(
    label momentI,
    label energyJ,
    label energyI
)
{
    if (!isLowMemory_)
    {
        return(sigmaFromTo_[momentI][energyJ][energyI]);
    }

    tmp<volScalarField> tsigmaFromTo
    (
        new volScalarField
        (
            IOobject
            (
                "XSLowMem::sigmaFromTo",
                mesh_.time().timeName(),
                mesh_,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            mesh_,
            dimensionedScalar("", dimensionSet(0,-1,0,0,0,0,0), 0.0),
            zeroGradientFvPatchScalarField::typeName
        )
    );
    volScalarField& sigmaFromTo(tsigmaFromTo.ref());

    // Check if XS is parametrized for the current energy group
    bool isParametrize = true;
    forAll(doNotParametrize_, groupI)
    {
        if (energyI == doNotParametrize_[groupI])
        {
            isParametrize = false;
            break;
        }
    }

    // Update cells for all zones
    scalarList variableValues(nxsVariables_);
    forAll(referenceZones_, zoneI)
    {
        label zone = zoneI;

        const word& name = referenceZones_[zoneI].keyword();

        label zoneId = mesh_.cellZones().findZoneID(name);

        forAll(mesh_.cellZones()[zoneId], cellIlocal)
        {
            label cellIglobal = mesh_.cellZones()[zoneId][cellIlocal];
            zone = zoneI;

            forAll(variableValues, varI)
            {
                if (xsVariableTypes_[varI] == "lin")
                {
                    variableValues[varI] = xsVariableFields_[varI][cellIglobal];
                }
                else
                {
                    variableValues[varI] =
                        xsVariableTransformedFields_[varI][cellIglobal];
                }
            }

            sigmaFromTo[cellIglobal] =
                sigmaFromToList_[zone][momentI][energyJ][energyI].get
                (
                    variableValues,
                    isParametrize
                );
        }
    }

    return tsigmaFromTo;
}

// ************************************************************************* //
