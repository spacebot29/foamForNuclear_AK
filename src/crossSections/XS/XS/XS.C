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


// * * * * * * * * * * * * * * * Local Functions * * * * * * * * * * * * * * //

namespace
{

// Names separated by ", ", for the error messages (streamed with c_str(), so
// without the quotes of a string)
Foam::string commaList(const Foam::UList<Foam::word>& names)
{
    Foam::string list;

    forAll(names, i)
    {
        if (i)
        {
            list += ", ";
        }
        list += names[i];
    }

    return list;
}

} // End anonymous namespace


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


void Foam::XS::checkZoneNames
(
    const dictionary& nuclearData,
    const word& stateName,
    const PtrList<entry>& zones
)
{
    forAll(zones, zoneI)
    {
        for (label zoneJ = zoneI + 1; zoneJ < zones.size(); ++zoneJ)
        {
            if (zones[zoneJ].keyword() == zones[zoneI].keyword())
            {
                FatalIOErrorInFunction(nuclearData)
                    << "zone " << zones[zoneI].keyword() << " is listed twice"
                    << " in the state " << stateName << " of nuclearData:"
                    << " list each zone once per state"
                    << exit(FatalIOError);
            }
        }
    }
}


Foam::PtrList<Foam::entry> Foam::XS::lookupStates
(
    const dictionary& nuclearData
)
{
    PtrList<entry> states(nuclearData.lookup("states"));

    if (states.empty())
    {
        FatalIOErrorInFunction(nuclearData)
            << "states of nuclearData is empty: give at least the state"
            << " reference"
            << exit(FatalIOError);
    }

    return states;
}


Foam::label Foam::XS::readLegendreMoments
(
    const dictionary& neutronicsProperties
)
{
    const label order =
        neutronicsProperties.getOrDefault<label>("legendreMoments", 0);

    // Checked before the scattering lists are sized with it
    if (order < 0)
    {
        FatalIOErrorInFunction(neutronicsProperties)
            << "legendreMoments " << order << " is negative: give the highest"
            << " Legendre order of the scattering, 0 for isotropic scattering"
            << exit(FatalIOError);
    }

    return order + 1;
}


Foam::vector Foam::XS::readAxialOrientation
(
    const dictionary& neutronicsProperties
)
{
    const vector axis
    (
        neutronicsProperties.getOrDefault
        (
            "axialOrientation",
            vector(0.0, 0.0, 1.0)
        )
    );

    if (mag(axis) < VSMALL)
    {
        FatalIOErrorInFunction(neutronicsProperties)
            << "axialOrientation " << axis << " has no direction: give the"
            << " axial direction of the core, for example (0 0 1)"
            << exit(FatalIOError);
    }

    return axis/mag(axis);
}


Foam::label Foam::XS::readPolyharmonicSplineMode
(
    const dictionary& neutronicsProperties
)
{
    const label mode =
        neutronicsProperties.getOrDefault<label>("polyharmonicSplineMode", 1);

    // Mode 4 (r^4 ln r) needs a quadratic polynomial part to be solvable
    // for every set of distinct states; the interpolation has a linear one,
    // and its matrix is singular for some state spacings
    if (mode == 4)
    {
        FatalIOErrorInFunction(neutronicsProperties)
            << "polyharmonicSplineMode 4 (r^4 ln r) needs a quadratic"
            << " polynomial part, which the interpolation does not have, and"
            << " is singular for some spacings of the states: give 1, 2 or 3"
            << exit(FatalIOError);
    }

    if (mode < 1 || mode > 3)
    {
        FatalIOErrorInFunction(neutronicsProperties)
            << "polyharmonicSplineMode " << mode << " is not 1, 2 or 3"
            << exit(FatalIOError);
    }

    return mode;
}


Foam::List<int> Foam::XS::readDoNotParametrize
(
    const dictionary& neutronicsProperties,
    const label energyGroups
)
{
    const List<int> groups
    (
        neutronicsProperties.getOrDefault<List<int>>
        (
            "doNotParametrize",
            List<int>()
        )
    );

    // init() compares each group with the listed indices, which would
    // ignore an index outside the groups
    for (const int groupI : groups)
    {
        if (groupI < 0 || groupI >= energyGroups)
        {
            FatalIOErrorInFunction(neutronicsProperties)
                << "doNotParametrize lists the group " << groupI
                << ", outside the energy groups 0 to " << energyGroups - 1
                << " (energyGroups " << energyGroups << " in nuclearData):"
                << " groups are numbered from 0"
                << exit(FatalIOError);
        }
    }

    return groups;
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
            << "        TFuel    1000;" << nl << nl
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

    scalarList variableRefValues(0);
    forAll(xsVariablesDict_.toc(), varI)
    {
        word variableName(xsVariablesDict_.toc()[varI]);

        word variableType(xsVariablesDict_.get<word>(variableName));

        if
        (
            variableType != "lin"
         && variableType != "log"
         && variableType != "sqrt"
        )
        {
            FatalIOErrorInFunction(xsVariablesDict_)
                << "law " << variableType << " of the variable "
                << variableName << " of xsVariables is unknown: give lin, log"
                << " or sqrt"
                << exit(FatalIOError);
        }

        xsVariableNames_[varI] = variableName;
        xsVariableTypes_[varI] = variableType;

        variableRefValues.append
        (
            referenceState_.get<scalar>(variableName)
        );
    }

    // The variables on one line: name, law and reference value
    Info<< "XS variables:";
    if (nxsVariables_ == 0)
    {
        Info<< " None";
    }
    forAll(xsVariableNames_, varI)
    {
        Info<< (varI ? ", " : " ") << xsVariableNames_[varI] << " ("
            << xsVariableTypes_[varI] << ", reference "
            << variableRefValues[varI] << ")";
    }
    Info<< endl;

    Info<< nl
        << "Use polyharmonic spline function mode " << polyharmonicSplineMode_
        << nl
        << endl;

    checkZoneNames(nuclearData_, states_.first().keyword(), referenceZones_);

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


    discontinuityFactors_.checkZones();

    // States that give data for each zone, and their points (values of the
    // variables after the laws), for the check of the interpolation
    List<DynamicList<word>> zoneStates(referenceZones_.size());
    List<DynamicList<scalarList>> zonePoints(referenceZones_.size());

    // Read data
    forAll(states_, stateI)
    {
        dictionary& dictState = states_[stateI].dict();
        const word& nameState = states_[stateI].keyword();

        // A state gives only zones and values of the variables of
        // xsVariables; another key (a misspelled variable) would be ignored
        for (const word& key : dictState.toc())
        {
            if (key != "zones" && !xsVariableNames_.contains(key))
            {
                const string variables
                (
                    nxsVariables_ ? commaList(xsVariableNames_) : "none"
                );

                FatalIOErrorInFunction(dictState)
                    << "state " << nameState << " of nuclearData: " << key
                    << " is not a variable of xsVariables ("
                    << variables.c_str() << "); a state gives zones and"
                    << " values of these variables only"
                    << exit(FatalIOError);
            }
        }

        // A value of a variable with the log law must be positive, and with
        // the sqrt law not negative (the fields are limited to 0.01 and 0)
        forAll(xsVariableNames_, varI)
        {
            const word& variableName = xsVariableNames_[varI];
            const word& variableType = xsVariableTypes_[varI];

            const scalar variableValue
            (
                dictState.getOrDefault(variableName, variableRefValues[varI])
            );

            if
            (
                (variableType == "log" && variableValue <= 0)
             || (variableType == "sqrt" && variableValue < 0)
            )
            {
                FatalIOErrorInFunction(dictState)
                    << "state " << nameState << " of nuclearData: "
                    << variableName << " " << variableValue
                    << " cannot take the law " << variableType
                    << " of xsVariables: give a value above 0 for log, 0 or"
                    << " above for sqrt"
                    << exit(FatalIOError);
            }
        }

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

        checkZoneNames(nuclearData_, nameState, zones);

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

            zoneStates[zoneRefI].append(nameState);
            zonePoints[zoneRefI].append(variableValues);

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
                const word key("scatteringMatrixP" + Foam::name(momentI));

                const scalarSquareMatrix sigmaFromToList(dict.lookup(key));

                // The matrix is read without a size check and indexed up to
                // energyGroups - 1
                if (sigmaFromToList.m() != energyGroups_)
                {
                    FatalIOErrorInFunction(dict)
                        << "zone " << nameZone << " of the state "
                        << nameState << " of nuclearData: " << key << " is "
                        << sigmaFromToList.m() << " x " << sigmaFromToList.n()
                        << "; it must be " << energyGroups_ << " x "
                        << energyGroups_ << " (energyGroups)"
                        << exit(FatalIOError);
                }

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

    forAll(referenceZones_, zoneI)
    {
        checkInterpolationPoints
        (
            referenceZones_[zoneI].keyword(),
            zoneStates[zoneI],
            zonePoints[zoneI]
        );
    }
}


void Foam::XS::checkInterpolationPoints
(
    const word& zoneName,
    const UList<word>& stateNames,
    const UList<scalarList>& points
) const
{
    // Variables that vary between the points of the zone (as build() of
    // nuclearDataOneEnergy finds them)
    DynamicList<label> varied;
    forAll(xsVariableNames_, varI)
    {
        forAll(points, pointI)
        {
            if (points[pointI][varI] != points.first()[varI])
            {
                varied.append(varI);
                break;
            }
        }
    }

    wordList variedNames(varied.size());
    forAll(varied, i)
    {
        variedNames[i] = xsVariableNames_[varied[i]];
    }

    // Two states at the same point make the matrix of the interpolation
    // singular
    forAll(points, pointI)
    {
        for (label pointJ = pointI + 1; pointJ < points.size(); ++pointJ)
        {
            bool same = true;
            for (const label varI : varied)
            {
                if (points[pointI][varI] != points[pointJ][varI])
                {
                    same = false;
                    break;
                }
            }

            if (same)
            {
                FatalIOErrorInFunction(nuclearData_)
                    << "zone " << zoneName << " of nuclearData: the states "
                    << stateNames[pointI] << " and " << stateNames[pointJ]
                    << " give the same values of the variables of"
                    << " xsVariables (" << commaList(xsVariableNames_).c_str()
                    << "), so the interpolation of the zone is singular:"
                    << " remove one of the two states from the zone or"
                    << " change its values"
                    << exit(FatalIOError);
            }
        }
    }

    // The linear part of the interpolation needs the points to be affinely
    // independent in the varied variables: rank of [1, values] = number of
    // varied variables + 1. Each column is scaled to its range, and a pivot
    // below 1e-9 counts as 0
    const label nRows = points.size();
    const label nCols = varied.size() + 1;

    List<scalarList> a(nRows, scalarList(nCols, 1.0));
    forAll(varied, i)
    {
        scalar lowest = GREAT;
        scalar highest = -GREAT;
        forAll(points, pointI)
        {
            lowest = min(lowest, points[pointI][varied[i]]);
            highest = max(highest, points[pointI][varied[i]]);
        }

        forAll(points, pointI)
        {
            a[pointI][i + 1] =
                (points[pointI][varied[i]] - lowest)/(highest - lowest);
        }
    }

    label rank = 0;
    for (label col = 0; col < nCols && rank < nRows; ++col)
    {
        label pivot = rank;
        for (label row = rank + 1; row < nRows; ++row)
        {
            if (mag(a[row][col]) > mag(a[pivot][col]))
            {
                pivot = row;
            }
        }

        if (mag(a[pivot][col]) < 1e-9)
        {
            continue;
        }

        Swap(a[pivot], a[rank]);

        for (label row = rank + 1; row < nRows; ++row)
        {
            const scalar factor = a[row][col]/a[rank][col];

            for (label k = col; k < nCols; ++k)
            {
                a[row][k] -= factor*a[rank][k];
            }
        }

        ++rank;
    }

    if (rank < nCols)
    {
        FatalIOErrorInFunction(nuclearData_)
            << "zone " << zoneName << " of nuclearData: the states ("
            << commaList(stateNames).c_str() << ") do not vary the variables ("
            << commaList(variedNames).c_str()
            << ") of xsVariables independently"
            << " (rank " << rank << " of [1, values], " << nCols
            << " needed), so the interpolation of the zone is singular: add"
            << " states that vary these variables separately, or remove"
            << " variables from xsVariables"
            << exit(FatalIOError);
    }
}


void Foam::XS::setTransferMask()
{
    // 1 for a transfer from energyJ to energyI that is not 0 in a zone, a
    // state or a Legendre moment of nuclearData, and for every transfer with
    // isReadXS (the fields of the start time can hold transfers that
    // nuclearData does not have); built whatever isLowMemory, read by the
    // SN scattering source
    forAll(nuSigmaEff_, energyI)
    {
        forAll(nuSigmaEff_, energyJ)
        {
            label exchangeYesNo(isReadXS_ ? 1 : 0);
            forAll(referenceZones_, zoneI)
            {
                forAll(sigmaFromToList_[zoneI], momentI)
                {
                    if
                    (
                        sigmaFromToList_[zoneI][momentI][energyJ][energyI]
                       .nonZero()
                    )
                    {
                        exchangeYesNo = 1;
                        break;
                    }
                }

                if (exchangeYesNo)
                {
                    break;
                }
            }
            sigmaFromToYesNo_[energyJ][energyI] = exchangeYesNo;
        }
    }
}


void Foam::XS::checkReadXSFiles() const
{
    if (isLowMemory_)
    {
        FatalIOErrorInFunction(neutronicsProperties_)
            << "isReadXS true cannot be combined with isLowMemory true: the"
            << " scattering of isLowMemory is interpolated when it is used,"
            << " not read; set one of the two keywords to false"
            << exit(FatalIOError);
    }

    // Fields that the run uses as read
    DynamicList<word> names;
    forAll(D_, energyI)
    {
        for
        (
            const char* quantity
          : {"D", "nuSigmaEff", "sigmaPow", "sigmaRemoval", "chiPrompt",
             "chiDelayed"}
        )
        {
            names.append(word(quantity) + Foam::name(energyI));
        }
    }
    forAll(sigmaFromTo_, momentI)
    {
        forAll(D_, energyJ)
        {
            forAll(D_, energyI)
            {
                names.append
                (
                    "sigmaFromToP" + Foam::name(momentI)
                  + "_" + Foam::name(energyJ)
                  + "_" + Foam::name(energyI)
                );
            }
        }
    }

    DynamicList<word> missing;
    for (const word& name : names)
    {
        IOobject io
        (
            name,
            mesh_.time().timeName(),
            mesh_,
            IOobject::MUST_READ,
            IOobject::NO_WRITE,
            IOobject::NO_REGISTER
        );

        if (!io.typeHeaderOk<volScalarField>(true))
        {
            missing.append(name);
        }
    }

    if (missing.size())
    {
        // At most 20 names in the message
        const label nShown = min(missing.size(), label(20));

        FatalIOErrorInFunction(neutronicsProperties_)
            << "isReadXS true: the cross-section files ("
            << commaList(SubList<word>(missing, nShown)).c_str()
            << (missing.size() > nShown ? ", ..." : "") << ") are missing in "
            << (fileName(mesh_.time().timeName())/mesh_.dbDir()).c_str()
            << " ("
            << missing.size() << " of " << names.size() << " files); write"
            << " them with isWriteXS true in an earlier run, or set isReadXS"
            << " false"
            << exit(FatalIOError);
    }
}


void Foam::XS::createFields()
{
    if (isReadXS_)
    {
        checkReadXSFiles();
    }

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
                    discontinuityFactors_.writes()
                  ? IOobject::AUTO_WRITE
                  : IOobject::NO_WRITE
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
            Info<< "    Mesh zone: " << referenceZones_[zoneI].keyword()
                << endl;
        }
    }

    // Zones of nuclearData that are not in the mesh, once per run
    forAll(referenceZones_, zoneI)
    {
        if (zoneIds[zoneI] == -1)
        {
            Warning
                << "mesh zone: " << referenceZones_[zoneI].keyword()
                << " does not exists" << nl
                << "Ignore this warning if it is a completely withdrawn "
                << "control rod"
                << endl;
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

                // Variables; with isReadXS the values read from the start
                // time are kept
                if (isReadXS_)
                {
                    continue;
                }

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
                FatalIOErrorInFunction(nuclearData_)
                    << "Zone " << zoneName << " of the mesh has no entry in"
                    << " nuclearData: add it to the zones of the reference"
                    << " state"
                    << exit(FatalIOError);
            }
        }
    }

    // Every cell must be in a zone of nuclearData, otherwise it keeps the
    // initial values (1 in SI units) of every quantity
    {
        boolList inZone(mesh_.nCells(), false);
        forAll(referenceZones_, zoneI)
        {
            if (zoneIds[zoneI] != -1)
            {
                for (const label cellI : mesh_.cellZones()[zoneIds[zoneI]])
                {
                    inZone[cellI] = true;
                }
            }
        }

        label nOutside = 0;
        for (const bool in : inZone)
        {
            if (!in)
            {
                ++nOutside;
            }
        }
        reduce(nOutside, sumOp<label>());

        if (nOutside)
        {
            FatalIOErrorInFunction(nuclearData_)
                << nOutside << " cells of the mesh are in no cellZone of"
                << " nuclearData, so their cross sections would keep the"
                << " initial value 1 in SI units: put every cell in a"
                << " cellZone listed in the reference state"
                << exit(FatalIOError);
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
    // Groups that take the reference values (doNotParametrize), once
    isParametrize_.resize(energyGroups_, true);
    forAll(isParametrize_, energyI)
    {
        forAll(doNotParametrize_, groupI)
        {
            if (energyI == doNotParametrize_[groupI])
            {
                isParametrize_[energyI] = false;
                Info<< "Not Parametrizing XS for group: "
                    << doNotParametrize_[groupI]
                    << endl;
                break;
            }
        }
    }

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
            // Displacement without its axial component, d - (d & n) n with
            // n the unit axialOrientation: == sets the patch values too
            // (fixedValue patches ignore =), correctBoundaryConditions() the
            // zeroGradient ones. A prescribed value (uniformFixedValue, set in
            // updateCoeffs()) or gradient (fixedGradient, mixed, in evaluate())
            // keeps its axial component on the patch.
            tmp<volVectorField> tDNeutroRad(new volVectorField(disp_));
            volVectorField& DNeutroRad = tDNeutroRad.ref();

            DNeutroRad ==
                disp_ - (disp_ & axialOrientation_)*axialOrientation_;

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

    const boolList& isParametrize = isParametrize_;

    // Zones whose cross sections are set. With isReadXS none: the fields
    // keep the values read from the start time, with their boundary values.
    // Otherwise the first call sets every zone and corrects every field,
    // since init() sets the cell values only, and the later calls set only
    // the zones of varyingZones_: the cells of the other zones keep the cross
    // sections of the first call and take the discontinuity factors only,
    // and the boundary conditions of the cross-section fields are corrected
    // only if a zone is set. varyingZones_ is the same on every processor.
    const boolList setZone
    (
        isReadXS_
      ? boolList(referenceZones_.size(), false)
      : firstUpdate_
      ? boolList(referenceZones_.size(), true)
      : varyingZones_
    );

    const bool fieldsChange = setZone.contains(true);

    // With control rods, the data that no variable changes (IV, Beta,
    // lambda, BetaTot and the fractions) are set again where a cell can take
    // the data of another zone: in every zone at the first call, then in the
    // zones of varyingZones_ (the zones of the rods and their followers, and
    // the zones that share cells with them; the other zones there keep their
    // values), in the order of the zones
    const bool rods = controlRods_->size() > 0;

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

            // Adjustment of D and XS for the current values of the
            // variables of xsVariables (fields such as TFuel, TClad, TCool,
            // rhoCool, TStruct, TStructMech, axExp and radExp)
            if (setZone[zoneI])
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

                    // Scattering from energyJ: a reaction of the neutrons of
                    // energyJ, so doNotParametrize of energyJ applies (the
                    // row of the departure group)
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
                                        isParametrize[energyJ]
                                    );
                            }
                        }
                    }
                }
            }

            if (rods && (firstUpdate_ || varyingZones_[zoneI]))
            {
                BetaTot_[cellI] = BetaTotList_[zone];
                fuelFraction_[cellI] = fuelFractionList_[zone];
                secondaryPowerVolumeFraction_[cellI] =
                    secondaryPowerVolumeFractionList_[zone];
                fractionToSecondaryPower_[cellI] =
                    fractionToSecondaryPowerList_[zone];

                forAll(IV_, energyI)
                {
                    IV_[energyI][cellI] = IVList_[zone][energyI];
                }

                forAll(Beta_, precI)
                {
                    Beta_[precI][cellI] = BetaList_[zone][precI];
                    lambda_[precI][cellI] = lambdaList_[zone][precI];
                }
            }

            forAll(nuSigmaEff_, energyI)
            {
                discFactor_[energyI][cellI] =
                    discontinuityFactors_.factor(zone, energyI);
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

    if (rods)
    {
        forAll(IV_, energyI)
        {
            IV_[energyI].correctBoundaryConditions();
        }
        forAll(Beta_, precI)
        {
            Beta_[precI].correctBoundaryConditions();
            lambda_[precI].correctBoundaryConditions();
        }
        BetaTot_.correctBoundaryConditions();
        fuelFraction_.correctBoundaryConditions();
        secondaryPowerVolumeFraction_.correctBoundaryConditions();
        fractionToSecondaryPower_.correctBoundaryConditions();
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
    legendreMoments_(readLegendreMoments(neutronicsProperties_)),
    axialOrientation_(readAxialOrientation(neutronicsProperties_)),
    ScNo_(neutronicsProperties_.getOrDefault("ScNo", 1.0)),
    polyharmonicSplineMode_(readPolyharmonicSplineMode(neutronicsProperties_)),
    xsVariablesDict_(nuclearData_.subDict("xsVariables")),
    nxsVariables_(xsVariablesDict_.toc().size()),
    xsVariableNames_(nxsVariables_),
    xsVariableTypes_(nxsVariables_),
    xsVariableFields_(nxsVariables_),
    xsVariableTransformedFields_(nxsVariables_),
    states_(lookupStates(nuclearData_)),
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
        readDoNotParametrize(neutronicsProperties_, energyGroups_)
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
    isParametrize_(),
    firstUpdate_(true),
    varyingZones_()
{
    readStates();
    controlRods_.reset
    (
        new controlRods(mesh_, zoneNames(referenceZones_), axialOrientation_)
    );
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
                IOobject::NO_WRITE,
                IOobject::NO_REGISTER
            ),
            mesh_,
            dimensionedScalar("", dimensionSet(0,-1,0,0,0,0,0), 0.0),
            zeroGradientFvPatchScalarField::typeName
        )
    );
    volScalarField& sigmaFromTo(tsigmaFromTo.ref());

    // doNotParametrize of the departure group energyJ applies to the
    // scattering from it
    const bool isParametrize = isParametrize_[energyJ];

    // Update cells for all zones: a zone of nuclearData that is not in the
    // mesh (a withdrawn control rod) is skipped, as in correct(), and the
    // cells of a rod and its follower beyond the tip take the data of the
    // other zone
    scalarList variableValues(nxsVariables_);
    forAll(referenceZones_, zoneI)
    {
        const word& name = referenceZones_[zoneI].keyword();

        const label zoneId = mesh_.cellZones().findZoneID(name);

        if (zoneId == -1)
        {
            continue;
        }

        forAll(mesh_.cellZones()[zoneId], cellIlocal)
        {
            label cellIglobal = mesh_.cellZones()[zoneId][cellIlocal];

            const label zone = controlRods_->dataZone(zoneI, cellIglobal);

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
