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
    Foam::EpriSli

Description
    EPRI/SLI model taken from EPRI PFCC Theory Manual.

    EPRI PWR Fuel Cladding Corrosion (PFCC) Model, Volume 1: Theory and
    User's Manual, EPRI TR-105387-V1, December 1995.

    \par Documentation
        See EpriSli.yaml for full options reference.

SourceFiles
    EpriSli.C

\*---------------------------------------------------------------------------*/

#ifndef EpriSli_H
#define EpriSli_H

#include "lowTemperatureOxidationKineticsModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                           Class EpriSli Declaration
\*---------------------------------------------------------------------------*/

class EpriSli
:
    public lowTemperatureOxidationKineticsModel
{
    // Private data

        //- Coolant lithium concentration (ppm)
        scalar Li_;

        //- Cladding tin content (%wt)
        scalar Sn_;

        //- Fraction of iron particles dissolved (%), given an initial
        //  particle size distribution
        scalar Fe_;

public:

    //- Runtime type information
    TypeName("EpriSli");

    // Constructors

        //- Construct from dictionary
        EpriSli(const dictionary& dict);

    //- Destructor
    virtual ~EpriSli()
    {}

    // Member Functions

        //- Correlation lower temperature limit
        scalar lowerLimit() const
        {
            return 500;
        }

        //- Correlation upper temperature limit
        virtual scalar upperLimit() const
        {
            return 673;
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
