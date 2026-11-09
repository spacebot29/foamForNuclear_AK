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
    Foam::MATPROOxideConductivity

Description
    Oxide thermal conductivity from MATPRO, a linear fit of data mainly from
    black oxide layers (as in FALCON MOD01, Eq. 5-36).

    \par Documentation
        See MATPROOxideConductivity.yaml for full options reference.

SourceFiles
    MATPROOxideConductivity.C

\mainauthor
    A. Scolaro - PSI

\date
    October 2026

\*---------------------------------------------------------------------------*/

#ifndef MATPROOxideConductivity_H
#define MATPROOxideConductivity_H

#include "oxideConductivityModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                    Class MATPROOxideConductivity Declaration
\*---------------------------------------------------------------------------*/

class MATPROOxideConductivity
:
    public oxideConductivityModel
{
    // Private Member Functions

        //- Disallow default bitwise copy construct
        MATPROOxideConductivity(const MATPROOxideConductivity&);

        //- Disallow default bitwise assignment
        void operator=(const MATPROOxideConductivity&);

public:

    //- Runtime type information
    TypeName("MATPRO");

    // Constructors

        //- Construct from dictionary
        MATPROOxideConductivity(const dictionary& dict);

    //- Destructor
    virtual ~MATPROOxideConductivity();


    // Member Functions

        //- Oxide thermal conductivity [W/m/K] at temperature T [K]
        virtual scalar k(const scalar T) const;
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
