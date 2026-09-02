/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2013 OpenFOAM Foundation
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
    Foam::thermalExpansionMatproUO2

Description
    Class modelling thermal expansion of UO2 fuel from Matprov11. Same
    correlation as the UO2 branch of thermalExpansionMatproUPuO2, extracted
    as a standalone model for pure UO2 fuel (no U/Pu number density fields
    required).

SourceFiles
    thermalExpansionMatproUO2.C

\mainauthor
    A. Scolaro - EPFL (ECOLE POLYTECHNIQUE FEDERALE DE LAUSANNE, Switzerland,
    Laboratory for Reactor Physics and Systems Behaviour)

\date
    August 2026

\*---------------------------------------------------------------------------*/

#ifndef thermalExpansionMatproUO2_H
#define thermalExpansionMatproUO2_H

#include "thermalExpansionModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                         Class thermalExpansionMatproUO2 Declaration
\*---------------------------------------------------------------------------*/

class thermalExpansionMatproUO2
:
    public thermalExpansionModel
{
    // Private data

        //- Parameters for the Matpro model
        scalar par1_;
        scalar par2_;
        scalar par3_;
        scalar par4_;

    // Private Member Functions

        //- Disallow default bitwise copy construct
        thermalExpansionMatproUO2(const thermalExpansionMatproUO2&);

        //- Disallow default bitwise assignment
        void operator=(const thermalExpansionMatproUO2&);

protected:

    // Protected data

public:

    //- Runtime type information
    TypeName("UO2Matpro");

    // Constructors

        //- Construct from dictionary
        thermalExpansionMatproUO2
        (
            const fvMesh& mesh,
            const dictionary& dict,
            const dictionary& baseDict,
            const word defaultModel
        );

    //- Destructor
    virtual ~thermalExpansionMatproUO2();


    // Member Functions

    //- Update thermalExpansion
    virtual void correct(symmTensorField& sf, const scalarField& T, const labelList& addr) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
