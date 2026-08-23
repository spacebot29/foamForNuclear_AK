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
    Foam::FFDragCoefficientModel

Description
    Class to manage the fluid-structure (i.e. fluid-wall) drag coefficient

\mainauthor:
    Stefan Radman (sradman@protonmail.com; stefan.radman@epfl.ch)

SourceFiles
    FFDragCoefficientModel.C
    newFFDragCoefficientModel.C

\*---------------------------------------------------------------------------*/

#ifndef FFDragCoefficientModel_H
#define FFDragCoefficientModel_H

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#include "fluid.H"
#include "runTimeSelectionTables.H"

namespace Foam
{

class FFPair;

/*---------------------------------------------------------------------------*\
                           Class FFDragCoefficientModel Declaration
\*---------------------------------------------------------------------------*/

class FFDragCoefficientModel
:
    public IOdictionary
{
protected:

    //- Ref to pair
    const FFPair& pair_;

    //- Ref to Reynlods number
    const volScalarField& Re_;

public:

    TypeName("FFDragCoefficientModel");

    //- Declare runtime construction

        declareRunTimeSelectionTable
        (
            autoPtr,
            FFDragCoefficientModel,
            FFDragCoefficientModels,
            (
                const FFPair& pair,
                const dictionary& dict,
                const objectRegistry& objReg
            ),
            (pair, dict, objReg)
        );

    //- Constructors

        FFDragCoefficientModel
        (
            const FFPair& pair,
            const dictionary& dict,
            const objectRegistry& objReg
        );

        //- Destructor
        virtual ~FFDragCoefficientModel(){}

    //- Selectors

        static autoPtr<FFDragCoefficientModel> New
        (
            const FFPair& pair,
            const dictionary& dict,
            const objectRegistry& objReg
        );

    //- Member Functions

        //- GeN-Foam fluid-fluid drag factor fd.
        //  Existing FF drag models use fd = 3/2 Cd.
        virtual scalar value(const label& celli) const = 0;

        //- True only for models that explicitly expose a conventional
        //  dimensionless drag coefficient Cd.
        virtual bool supportsStandardDispersedDrag() const
        {
            return false;
        }

        //- Conventional dimensionless drag coefficient Cd.
        //  Called only after supportsStandardDispersedDrag() is checked.
        virtual scalar physicalCd(const label& celli) const;

        //- Physical drag product Cd*Re used by interfacial closures.
        //  Derived from the GeN-Foam convention fd = 3/2 Cd.
        virtual scalar CdRe(const label& celli) const;
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
