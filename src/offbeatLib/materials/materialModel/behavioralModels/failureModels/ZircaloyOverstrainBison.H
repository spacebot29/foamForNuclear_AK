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
    Foam::ZircaloyOverstrainBison

Description
    Failure criterion based on an overstrain limit for Zircaloy cladding,
    inspired by the implementation used in BISON.

    Failure is triggered when the equivalent plastic strain exceeds a critical
    threshold.

    \par Documentation
        See ZircaloyOverstrainBison.yaml for full options reference.

SourceFiles
    ZircaloyOverstrainBison.C

\mainauthor
    E. Brunetto - EPFL (ECOLE POLYTECHNIQUE FEDERALE DE LAUSANNE, Switzerland, 
    Laboratory for Reactor Physics and Systems Behaviour)\n
    I. Clifford - PSI (Paul Scherrer Institut, Switzerland)

\contribution
    A. Scolaro, C. Fiorina - EPFL

\date 
    November 2021

\*---------------------------------------------------------------------------*/

#ifndef ZircaloyOverstrainBison_H
#define ZircaloyOverstrainBison_H

#include "failureModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                         Class ZircaloyOverstrainBison Declaration
\*---------------------------------------------------------------------------*/

class ZircaloyOverstrainBison
:
    public failureModel
{
    // Private data
        
        //- List of patch names where the criterion applies
        const wordList patchNames_;
        
        //- Threshold for hoop strain
        const scalar hoopStrainLimit_;


    // Private Member Functions

        //- Disallow default bitwise copy construct
        ZircaloyOverstrainBison(const ZircaloyOverstrainBison&);

        //- Disallow default bitwise assignment
        void operator=(const ZircaloyOverstrainBison&);

protected:
    
    // Protected data

public:

    //- Runtime type information
    TypeName("ZircaloyOverstrainBison");


    // Declare run-time constructor selection table


    // Constructors

        //- Construct from dictionary
        ZircaloyOverstrainBison
        (
            const fvMesh& mesh,
            const dictionary& dict,
            const dictionary& baseDict
        );


    // Selectors


    //- Destructor
    virtual ~ZircaloyOverstrainBison();


    // Member Functions
    
        //- Return true if material is failed
        virtual bool isFailed(const labelList& addr);

        //- Return name of failure criterion
        virtual word criterionName()
        {
            return typeName_();
        };
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
