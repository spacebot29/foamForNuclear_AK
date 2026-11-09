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
    Foam::creepModel

Description
    varying yield stress as a function of plastic strain

    \par Documentation
        See HDiffusionCoefficientMallet.yaml for full options reference.

SourceFiles
    yieldStress.C

\mainauthor
    Matthieu Reymond - EPFL

\contribution

\date 
    Feb. 2023

\*---------------------------------------------------------------------------*/

#ifndef HDiffusionCoefficientMallet_H
#define HDiffusionCoefficientMallet_H

#include "HDiffusionCoefficientModel.H"
#include "fvMesh.H"
#include "Table.H"
#include "zeroGradientFvPatchField.H"
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                        Class "HDiffusionCoefficientMallet" Declaration
\*---------------------------------------------------------------------------*/

class HDiffusionCoefficientMallet
:
    public HDiffusionCoefficientModel
{
        //- Disallow default bitwise copy construct
        HDiffusionCoefficientMallet(const HDiffusionCoefficientMallet&);

        //- Disallow default bitwise assignment
        void operator=(const HDiffusionCoefficientMallet&);
        
protected:
        
        // Protected data

public:
 
    //- Runtime type information
    TypeName("Mallet");

    // Constructors

        //- Construct from dictionary
        HDiffusionCoefficientMallet
        (
            const fvMesh& mesh,
            const materials& mat,
            const dictionary& lawDict
        );

    //- Destructor
   virtual ~HDiffusionCoefficientMallet();

    // Member Functions    
    
    //- Update TSSd
    virtual void correctDH
    (
        const labelList& addr
    );
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
