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
    Foam::EpriKwuCe

Description
    EPRI/KWU/C-E low-temperature oxidation model, taken from EPRI NP-2789.

    Waterside Corrosion of Zircaloy Fuel Rods, EPRI NP-2789, December 1982.

    \par Documentation
        See EpriKwuCe.yaml for full options reference.

SourceFiles
    EpriKwuCe.C

\*---------------------------------------------------------------------------*/

#ifndef EpriKwuCe_H
#define EpriKwuCe_H

#include "lowTemperatureOxidationKineticsModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                          Class EpriKwuCe Declaration
\*---------------------------------------------------------------------------*/

class EpriKwuCe
:
    public lowTemperatureOxidationKineticsModel
{
public:

    //- Runtime type information
    TypeName("EpriKwuCe");

    // Constructors

        //- Construct from dictionary
        EpriKwuCe(const dictionary& dict);

    //- Destructor
    virtual ~EpriKwuCe()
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
