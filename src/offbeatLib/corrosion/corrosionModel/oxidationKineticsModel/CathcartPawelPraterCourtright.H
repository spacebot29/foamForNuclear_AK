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
    Foam::CathcartPawelPraterCourtright

Description
    High temperature oxidation of Zircaloy-4 combining the intermediate
    temperature model of Cathcart-Pawel with high temperature model of
    Prater and Courtright as recommended by Schanz.

    G. Schanz, Recommendations and Supporting Information on the Choice of
    Zirconium Oxidation Models in Severe Accident Codes, Technical report
    FZKA 6827, Forschungszentrum Karlsruhe, 2003.

    \par Documentation
        See CathcartPawelPraterCourtright.yaml for full options reference.

SourceFiles
    CathcartPawelPraterCourtright.C

\*---------------------------------------------------------------------------*/

#ifndef CathcartPawelPraterCourtright_H
#define CathcartPawelPraterCourtright_H

#include "oxidationKineticsModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                Class CathcartPawelPraterCourtright Declaration
\*---------------------------------------------------------------------------*/

class CathcartPawelPraterCourtright
:
    public oxidationKineticsModel
{
public:

    //- Runtime type information
    TypeName("CathcartPawelPraterCourtright");

    // Constructors

        //- Construct from dictionary
        CathcartPawelPraterCourtright(const dictionary& dict);

    //- Destructor
    virtual ~CathcartPawelPraterCourtright()
    {}

    // Member Functions

        //- Correlation lower temperature limit
        scalar lowerLimit() const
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

        using oxidationKineticsModel::correctOxideThickness;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
