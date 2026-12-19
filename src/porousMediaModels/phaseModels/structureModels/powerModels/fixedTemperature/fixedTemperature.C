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

#include "fixedTemperature.H"
#include "structure.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace powerModels
{
    defineTypeNameAndDebug(fixedTemperature, 0);
    addToRunTimeSelectionTable
    (
        powerModel,
        fixedTemperature,
        powerModels
    );
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::powerModels::fixedTemperature::fixedTemperature
(
    structure& structureRef,
    const dictionary& dicts
)
:
    powerModel
    (
        structureRef,
        dicts
    ),
    T_
    (
        IOobject
        (
            "T."+typeName,
            mesh_.time().timeName(),
            mesh_,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        mesh_,
        dimensionedScalar("", dimTemperature, 0.0),
        zeroGradientFvPatchScalarField::typeName
    ),
    timeProfile_(this->toc().size()),
    timeDependent_(this->toc().size()),
    constructionTimeIndex_(mesh_.time().timeIndex())
{
    this->setInterfacialArea();
    structure_.setRegionField(*this, T_, "T");

    // Old-time field created here, at the time index of the start: created
    // later, in the first time step, it would be stored once more at the
    // second call of that step, after the update
    T_.oldTime();

    forAll(this->toc(), regioni)
    {
        word region(this->toc()[regioni]);
        const dictionary& dict(this->subDict(region));

        // Preparing data to update temperature
        timeDependent_[regioni] = false;
        word timeProfileDictName("temperatureTimeProfile");
        if (dict.found(timeProfileDictName))
        {

            const dictionary& timeProfileDict(dict.subDict(timeProfileDictName));

            timeProfile_.set
            (
                regioni,
                new timeProfile(timeProfileDict, mesh_.time())
            );

            timeDependent_[regioni] = true;
        }
    }
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::powerModels::fixedTemperature::~fixedTemperature()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::powerModels::fixedTemperature::temperatureUpdate() const
{
    forAll(this->toc(), regioni)
    {
        word region(this->toc()[regioni]);

        // Setup cellToRegion_ mapping
        const labelList& regionCells
        (
            structure_.cellLists()[region]
        );

        // At construction the temperature is the one of the start time (read
        // or given): scaling it there by the ratio of the profile at t and
        // t - dt would apply that ratio twice at a restart during a ramp
        if
        (
            timeDependent_[regioni]
         && timeProfile_[regioni].valid()
         && mesh_.time().timeIndex() != constructionTimeIndex_
        )
        {
            scalar t(mesh_.time().timeOutputValue());
            scalar timeDependentTemperature(timeProfile_[regioni].value(t));

            // The following assumes that each coefficient in the timeProfile_
            // array represents a scaling factor relative to the initial
            // temperature value. For instance, a coefficient of 1 at position
            // 'i' implies that the temperature at time step 'i' is equal to the
            // initial value.

            // The T at each cell and at time t is calculated using:
            //        T(t - deltat) =
            //                 initialT * timeCoefficient(t - deltat)
            //
            //        T(t) = initialT * timeCoefficient(t)

            // Using the previous relations, we can eliminate the initial
            // temperature value and derive the updated temperature.

            const volScalarField& TemperatureOld = T_.oldTime();
            scalar tOld
            (
                mesh_.time().timeOutputValue() - mesh_.time().deltaT().value()
            );
            scalar timeDependentTemperatureOld(timeProfile_[regioni].value(tOld));

            // The ratio needs a profile above 0 at t - dt, and the
            // temperature cannot be scaled back from 0 once the profile is 0
            // at t (the times are not exact: t - dt can differ from a time of
            // the table by round-off)
            const scalar profileScale
            (
                max(mag(timeDependentTemperature), mag(timeDependentTemperatureOld))
            );
            if
            (
                timeDependentTemperature <= 1e-9*profileScale
             || timeDependentTemperatureOld <= 1e-9*profileScale
            )
            {
                FatalErrorInFunction
                    << "The temperatureTimeProfile of region " << region
                    << " is " << timeDependentTemperatureOld << " at t = "
                    << tOld << " and " << timeDependentTemperature << " at t = "
                    << mesh_.time().timeOutputValue() << ". The temperature is"
                    << " scaled by the ratio of the profile at t and t - dt,"
                    << " so the profile must stay above 0"
                    << exit(FatalError);
            }

            forAll(regionCells, i)
            {
                label celli(regionCells[i]);
                T_[celli] =  timeDependentTemperature * (
                    TemperatureOld[celli]/timeDependentTemperatureOld);
                // Different for FMI, see fixedTemperatureFMI
                // T_[celli] =  timeDependentTemperature;
            }
        }
    }
}

void Foam::powerModels::fixedTemperature::correct
(
    const volScalarField& HT,
    const volScalarField& H
)
{
    forAll(this->toc(), regioni)
    {
        if(powerOffCriterionModelPtr_.set(regioni))
        {
            if(powerOffCriterionModelPtr_[regioni].powerOffCriterion())
            {
                word region(this->toc()[regioni]);
                const labelList& regionCells
                (
                    structure_.cellLists()[region]
                );
                forAll(regionCells, j)
                {
                    label cellj(regionCells[j]);
                    structure_.powerDensityNeutronics()[cellj] = 0.0;
                }
            }
        }
    }
}

void Foam::powerModels::fixedTemperature::correctT(volScalarField& T) const
{
    this->temperatureUpdate();
    forAll(cellList_, i)
    {
        label celli(cellList_[i]);
        T[celli] = T_[celli];
    }
}


// ************************************************************************* //
