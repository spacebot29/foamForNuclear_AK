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
    volScalarField& cellPowerDensity,
    volScalarField& secondaryCellPowerDensity,
    PtrList<volScalarField>& prec,
    const dictionary& nuclearData
)
:
    fluxes_(fluxes),
    oneGroupFlux_(oneGroupFlux),
    powerDensity_(powerDensity),
    secondaryPowerDensity_(secondaryPowerDensity),
    cellPowerDensity_(cellPowerDensity),
    secondaryCellPowerDensity_(secondaryCellPowerDensity),
    prec_(prec),
    fluxFactor_(1),
    precFactors_(),
    otherRegionFields_()
{
    if (nuclearData.found("updatePowerFields"))
    {
        const dictionary& subDict = nuclearData.subDict("updatePowerFields");

        // One field name, or a list of field names, per region, in the
        // order of the dictionary. A list starts with '(' or with its size;
        // anything else is read as one name, as before lists were accepted
        // (a quoted name is read as a word)
        for (const entry& e : subDict)
        {
            const token& tok = e.stream().peek();

            if (tok.isPunctuation(token::BEGIN_LIST) || tok.isLabel())
            {
                for
                (
                    const word& fieldName
                  : subDict.get<wordList>(e.keyword())
                )
                {
                    otherRegionFields_.append
                    (
                        Pair<word>(e.keyword(), fieldName)
                    );
                }
            }
            else
            {
                otherRegionFields_.append
                (
                    Pair<word>(e.keyword(), subDict.get<word>(e.keyword()))
                );
            }
        }
    }

    checkMappings();
}


// * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * * //

void Foam::neutronicsModels::powerFieldScaler::checkMappings() const
{
    const fvMesh& mesh(powerDensity_.mesh());
    const Time& runTime(mesh.time());
    const IOdictionary regionsDict
    (
        IOobject
        (
            "regionsDict",
            runTime.system(),
            runTime,
            IOobject::READ_IF_PRESENT,
            IOobject::NO_WRITE,
            IOobject::NO_REGISTER
        )
    );
    if (!regionsDict.found("mappings"))
    {
        return;
    }
    const dictionary& mappings(regionsDict.subDict("mappings"));

    // Fields of the target region that some mapping writes
    auto mappedInto = [&](const word& region, const word& field)
    {
        if (!mappings.isDict(region))
        {
            return false;
        }
        for (const entry& e : mappings.subDict(region))
        {
            if
            (
                e.isDict()
             && e.dict().getOrDefault<wordList>("targetFields", wordList())
                    .found(field)
            )
            {
                return true;
            }
        }
        return false;
    };

    // A field of updatePowerFields that a mapping also writes would be set
    // by the mapping and multiplied here: one or the other
    for (const Pair<word>& regionField : otherRegionFields_)
    {
        if (mappedInto(regionField.first(), regionField.second()))
        {
            FatalErrorInFunction
                << "Field " << regionField.second() << " of region "
                << regionField.first() << " is both in updatePowerFields of "
                << "nuclearData and a target of the mappings of regionsDict. "
                << "Keep one of the two."
                << exit(FatalError);
        }
    }

    // A power per unit cell volume that a mapping takes from this region
    // must be in the start time (written by the spatial solver of this
    // version) or mapped into it: point kinetics only rescales it
    for
    (
        const volScalarField* fPtr
      : {&cellPowerDensity_, &secondaryCellPowerDensity_}
    )
    {
        bool mappedFrom(false);
        for (const entry& target : mappings)
        {
            if
            (
                target.isDict()
             && target.dict().isDict(mesh.name())
             && target.dict().subDict(mesh.name())
                    .getOrDefault<wordList>("sourceFields", wordList())
                    .found(fPtr->name())
            )
            {
                mappedFrom = true;
            }
        }

        IOobject header
        (
            fPtr->name(),
            runTime.timeName(),
            mesh,
            IOobject::NO_READ
        );
        if
        (
            mappedFrom
         && !header.typeHeaderOk<volScalarField>(true)
         && !mappedInto(mesh.name(), fPtr->name())
        )
        {
            FatalErrorInFunction
                << fPtr->name() << " is mapped from region " << mesh.name()
                << " but is not in its start time " << runTime.timeName()
                << ", so that the power would be zero. Start from the "
                << "results of a spatial solver, which write it, or give it "
                << "(powerDensity times fuelFraction for cellPowerDensity, "
                << "secondaryPowerDensity times secondaryPowerVolumeFraction "
                << "for secondaryCellPowerDensity)."
                << exit(FatalError);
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
    // The fluxes are output only: the product of the ratios is applied in
    // the next time step that is written (scaleOutputFields())
    fluxFactor_ *= fluxFactor;

    powerDensity_ *= powerFactor;
    powerDensity_.correctBoundaryConditions();
    secondaryPowerDensity_ *= powerFactor;
    secondaryPowerDensity_.correctBoundaryConditions();
    cellPowerDensity_ *= powerFactor;
    cellPowerDensity_.correctBoundaryConditions();
    secondaryCellPowerDensity_ *= powerFactor;
    secondaryCellPowerDensity_.correctBoundaryConditions();
}


void Foam::neutronicsModels::powerFieldScaler::scalePrecursors
(
    const scalarList& C,
    const scalarList& Cfield
)
{
    // The number of prec<k> fields read need not equal the number of
    // delayed groups: the fields beyond the delayed groups have no
    // precursor power and are not rescaled
    const label n(min(prec_.size(), C.size()));

    // Factors of 1 at the first call (the number of fields and of groups
    // does not change during the run)
    precFactors_.resize(n, scalar(1));

    for (label i = 0; i < n; i++)
    {
        if (Cfield[i] != 0)
        {
            precFactors_[i] *= C[i]/Cfield[i];
        }
    }
}


void Foam::neutronicsModels::powerFieldScaler::scaleOutputFields()
{
    forAll(fluxes_, i)
    {
        fluxes_[i] *= fluxFactor_;
        fluxes_[i].correctBoundaryConditions();
    }
    oneGroupFlux_ *= fluxFactor_;
    oneGroupFlux_.correctBoundaryConditions();
    fluxFactor_ = 1;

    forAll(precFactors_, i)
    {
        prec_[i] *= precFactors_[i];
        precFactors_[i] = 1;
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
