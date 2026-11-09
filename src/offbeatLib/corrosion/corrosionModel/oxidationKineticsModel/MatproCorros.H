/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Copyright (C) 2025 OpenFOAM Foundation
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

Class
    Foam::MatproCorrosPwr, Foam::MatproCorrosBwr

Description
    MATPRO 11 low-temperature oxidation model based on CORROS subcode.

    MATPRO — VERSION 11
    A HANDBOOK OF MATERIALS PROPERTIES FOR USE IN THE ANALYSIS OF LIGHT
    WATER REACTOR FUEL ROD BEHAVIOR, NUREG/CR-0497, February 1979.

    \par Documentation
        See MatproCorrosPwr.yaml and MatproCorrosBwr.yaml for full options
        reference.

SourceFiles
    MatproCorros.C

\*---------------------------------------------------------------------------*/

#ifndef MatproCorros_H
#define MatproCorros_H

#include "lowTemperatureOxidationKineticsModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                       Class MatproCorrosPwr Declaration
\*---------------------------------------------------------------------------*/

class MatproCorrosPwr
:
    public lowTemperatureOxidationKineticsModel
{
public:

    //- Runtime type information
    TypeName("MatproCorrosPwr");

    // Constructors

        //- Construct from dictionary
        MatproCorrosPwr(const dictionary& dict);

    //- Destructor
    virtual ~MatproCorrosPwr()
    {}

    // Member Functions

        //- Correlation lower temperature limit
        scalar lowerLimit() const
        {
            return 523.15;
        }

        //- Correlation upper temperature limit
        virtual scalar upperLimit() const
        {
            return 673.15;
        }

        //- Correct the oxide layer thickness [m]
        virtual void correctOxideThickness
        (
            scalar& S,
            const scalar S0,
            const scalar Ti,
            const scalar Tb,
            const scalar q,
            const scalar phi,
            const scalar dt
        ) const;

        using lowTemperatureOxidationKineticsModel::correctOxideThickness;
};


/*---------------------------------------------------------------------------*\
                       Class MatproCorrosBwr Declaration
\*---------------------------------------------------------------------------*/

class MatproCorrosBwr
:
    public lowTemperatureOxidationKineticsModel
{
public:

    //- Runtime type information
    TypeName("MatproCorrosBwr");

    // Constructors

        //- Construct from dictionary
        MatproCorrosBwr(const dictionary& dict);

    //- Destructor
    virtual ~MatproCorrosBwr()
    {}

    // Member Functions

        //- Correlation lower temperature limit
        scalar lowerLimit() const
        {
            return 523.15;
        }

        //- Correlation upper temperature limit
        virtual scalar upperLimit() const
        {
            return 673.15;
        }

        //- Correct the oxide layer thickness [m]
        virtual void correctOxideThickness
        (
            scalar& S,
            const scalar S0,
            const scalar Ti,
            const scalar Tb,
            const scalar q,
            const scalar phi,
            const scalar dt
        ) const;

        using lowTemperatureOxidationKineticsModel::correctOxideThickness;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
