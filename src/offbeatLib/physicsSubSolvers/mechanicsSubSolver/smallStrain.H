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
    Foam::smallStrain

Description
    Mechanics solver that solves for total displacement ``D`` in a total Lagrangian
    configuration (mesh NOT updated), using the small-strain approximation:

    \f[
        \epsilon = \frac{1}{2} (\nabla D + \nabla^T D)
    \f]

    Geometric non-linearity is neglected: the reference and updated configurations
    are treated as identical.

\par Documentation
    See smallStrain.yaml for full options reference.

SourceFiles
    smallStrain.C

\mainauthor
    A. Scolaro - EPFL (ECOLE POLYTECHNIQUE FEDERALE DE LAUSANNE, Switzerland, 
    Laboratory for Reactor Physics and Systems Behaviour)\n
    I. Clifford - PSI (Paul Scherrer Institut, Switzerland)

\contribution
    E. Brunetto, C. Fiorina - EPFL

\date 
    November 2021

\*---------------------------------------------------------------------------*/

#ifndef smallStrain_H
#define smallStrain_H

#include "mechanicsSubSolver.H"
#include "rigidModeRemoval.H"
#include "volFields.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{


/*---------------------------------------------------------------------------*\
                         Class smallStrain Declaration
\*---------------------------------------------------------------------------*/

class smallStrain
:
        public mechanicsSubSolver
{
    // Private data

    // Private Member Functions
        
        //- Disallow default bitwise copy construct
        smallStrain(const smallStrain&);

        //- Disallow default bitwise assignment
        void operator=(const smallStrain&);

protected:

        //- Has the prevIter been stored?
        bool storedPrevIter_;

        //- Gravitational acceleration, zero unless set in the mechanics options
        const dimensionedVector gravity_;

        //- Treatment of the free rigid-body modes (empty if not requested)
        autoPtr<rigidModeRemoval> rigidModes_;

public:

    //- Runtime type information
    TypeName("smallStrain");
        
    // Constructors

        //- Construct from mesh, materials, rheology and dictionary
        smallStrain
        (
            fvMesh& mesh,
            const materials& materials,
            rheology& rheo,
            const dictionary& mechanicsDict
        );    

    //- Destructor
     ~smallStrain();


    // Member Functions
                
        //- Correct/update the properties
        virtual void correct();      
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
