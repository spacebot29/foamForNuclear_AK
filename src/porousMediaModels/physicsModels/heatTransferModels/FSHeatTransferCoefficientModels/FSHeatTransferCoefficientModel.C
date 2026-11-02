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

#include "FSPair.H"
#include "FSHeatTransferCoefficientModel.H"
#include "myOps.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(FSHeatTransferCoefficientModel, 0);
    defineRunTimeSelectionTable
    (
        FSHeatTransferCoefficientModel,
        FSHeatTransferCoefficientModels
    );
}

const Foam::scalar Foam::FSHeatTransferCoefficientModel::deltaTwall_(1e-3);


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::FSHeatTransferCoefficientModel::FSHeatTransferCoefficientModel
(
    const FSPair& pair,
    const dictionary& dict,
    const objectRegistry& objReg
)
:
    IOdictionary
    (
        IOobject
        (
            "FSHeatTransferCoefficientModel."+typeName,
            pair.mesh().time().timeName(),
            objReg,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        dict
    ),
    pair_(pair),
    cellsPtr_(nullptr)
{}

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

const Foam::DynamicList<Foam::label>&
Foam::FSHeatTransferCoefficientModel::cells()
{
    if (cellsPtr_ == nullptr)
    {
        cellsPtr_ = new DynamicList<label>;
        DynamicList<label>& cells(*cellsPtr_);
        wordList regions(myOps::split(this->dictName(), ':'));
        forAll(regions, i)
        {
            const labelList& regionCells
            (
                pair_.structureRef().cellLists()[regions[i]]
            );
            forAll(regionCells, j)
            {
                cells.append(regionCells[j]);
            }
        }
    }
    return *cellsPtr_;
}


void Foam::FSHeatTransferCoefficientModel::correctField(volScalarField& htc)
{
    const DynamicList<label>& cells(this->cells());
    forAll(cells, i)
    {
        const label& celli(cells[i]);
        htc[celli] = this->value(celli);
    }
    htc.correctBoundaryConditions();
}


void Foam::FSHeatTransferCoefficientModel::correctFields
(
    volScalarField& htc,
    volScalarField& dhtcdTw
)
{
    //  The models read the wall temperature of the structure. It is raised
    //  here cell by cell and set back, as some models do themselves to
    //  evaluate the htc at another wall temperature (e.g. at the onset of
    //  nucleate boiling)
    volScalarField& Tw
    (
        const_cast<volScalarField&>(pair_.structureRef().Twall())
    );
    const DynamicList<label>& cells(this->cells());
    forAll(cells, i)
    {
        const label& celli(cells[i]);
        const scalar Twi(Tw[celli]);
        Tw[celli] = Twi + deltaTwall_;
        const scalar dTw(Tw[celli] - Twi);
        const scalar htcPlus(this->value(celli));
        Tw[celli] = Twi;
        htc[celli] = this->value(celli);
        dhtcdTw[celli] = (htcPlus - htc[celli])/dTw;
    }
    htc.correctBoundaryConditions();
    dhtcdTw.correctBoundaryConditions();
}

// ************************************************************************* //
