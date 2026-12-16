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

Class
    Foam::FSHeatTransferCoefficientModel

Description
    Class to manage the fluid-structure (i.e. fluid-wall) heat transfer
    coefficient

\mainauthor
    Stefan Radman (sradman@protonmail.com; stefan.radman@epfl.ch)

SourceFiles
    FSHeatTransferCoefficientModel.C
    newFSHeatTransferCoefficientModel.C

\*---------------------------------------------------------------------------*/

#ifndef FSHeatTransferCoefficientModel_H
#define FSHeatTransferCoefficientModel_H

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#include "fluid.H"
#include "structure.H"
#include "runTimeSelectionTables.H"

namespace Foam
{

class FSPair;

/*---------------------------------------------------------------------------*\
                           Class FSHeatTransferCoefficientModel Declaration
\*---------------------------------------------------------------------------*/

class FSHeatTransferCoefficientModel
:
    public IOdictionary
{
protected:

    //- Ref to pair
    const FSPair& pair_;

    //- Ptr to list of cells in which this model applies
    autoPtr<DynamicList<label>> cellsPtr_;

    //- Wall temperature increment of the derivative of the htc [K]
    static const scalar deltaTwall_;

    //- List of cells in which this model applies (set at the first call)
    const DynamicList<label>& cells();

public:

    TypeName("FSHeatTransferCoefficientModel");

    //- Declare runtime construction

        declareRunTimeSelectionTable
        (
            autoPtr,
            FSHeatTransferCoefficientModel,
            FSHeatTransferCoefficientModels,
            (
                const FSPair& pair,
                const dictionary& dict,
                const objectRegistry& objReg
            ),
            (pair, dict, objReg)
        );

    //- Constructors

        FSHeatTransferCoefficientModel
        (
            const FSPair& pair,
            const dictionary& dict,
            const objectRegistry& objReg
        );

        //- Destructor
        virtual ~FSHeatTransferCoefficientModel(){}

    //- Selectors

        static autoPtr<FSHeatTransferCoefficientModel> New
        (
            const FSPair& pair,
            const dictionary& dict,
            const objectRegistry& objReg
        );

    //- Member Functions

        virtual scalar value(const label& celli) const = 0;

        //- Nusselt number of the correlation Nu = A + B*Re^C*Pr^D*factor, or
        //  A + B*Pe^C*factor with usePeclet (Pe = Re*Pr); A if B is 0
        static scalar NusseltNumber
        (
            const scalar Re,
            const scalar Pr,
            const scalar A,
            const scalar B,
            const scalar C,
            const scalar D,
            const bool usePeclet,
            const scalar factor = 1.0
        )
        {
            if (B == 0)
            {
                return A;
            }
            return
                usePeclet
              ? A + B*pow(Re*Pr, C)*factor
              : A + B*pow(Re, C)*pow(Pr, D)*factor;
        }

        virtual void correctField(volScalarField& htc);

        //- Set the htc and its derivative with respect to the wall
        //  temperature of the structure (for the power models with
        //  implicitWallHeatFlux): a one-sided difference of value() over
        //  deltaTwall_. value() is called last at the actual wall
        //  temperature, so that the fields it sets are those of the actual
        //  state
        virtual void correctFields
        (
            volScalarField& htc,
            volScalarField& dhtcdTw
        );
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
