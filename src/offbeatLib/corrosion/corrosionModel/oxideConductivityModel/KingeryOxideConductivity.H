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
    Foam::KingeryOxideConductivity

Description
    Oxide thermal conductivity as a cubic fit of the Kingery data for
    calcia-stabilised zirconia (older MATPRO ZOTCON, Eq. B-2.4).

    \par Documentation
        See KingeryOxideConductivity.yaml for full options reference.

SourceFiles
    KingeryOxideConductivity.C

\mainauthor
    A. Scolaro - EPFL (ECOLE POLYTECHNIQUE FEDERALE DE LAUSANNE, Switzerland,
    Laboratory for Reactor Physics and Systems Behaviour)

\contribution
    E. Brunetto, C. Fiorina - EPFL\n
    I. Clifford - PSI (Paul Scherrer Institut, Switzerland)

\date
    November 2021

\*---------------------------------------------------------------------------*/

#ifndef KingeryOxideConductivity_H
#define KingeryOxideConductivity_H

#include "oxideConductivityModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                    Class KingeryOxideConductivity Declaration
\*---------------------------------------------------------------------------*/

class KingeryOxideConductivity
:
    public oxideConductivityModel
{
    // Private Member Functions

        //- Disallow default bitwise copy construct
        KingeryOxideConductivity(const KingeryOxideConductivity&);

        //- Disallow default bitwise assignment
        void operator=(const KingeryOxideConductivity&);

public:

    //- Runtime type information
    TypeName("Kingery");

    // Constructors

        //- Construct from dictionary
        KingeryOxideConductivity(const dictionary& dict);

    //- Destructor
    virtual ~KingeryOxideConductivity();


    // Member Functions

        //- Oxide thermal conductivity [W/m/K] at temperature T [K]
        virtual scalar k(const scalar T) const;
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
