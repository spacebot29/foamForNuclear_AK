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
    Foam::Molybdenum

Description
    Molybdenum structural material. Property correlations are primarily from
    the BISON manual.

\par Documentation
    See Molybdenum.yaml for full options reference.

SourceFiles
    Molybdenum.C

\mainauthor
    A. Scolaro - EPFL (ECOLE POLYTECHNIQUE FEDERALE DE LAUSANNE, Switzerland, 
    Laboratory for Reactor Physics and Systems Behaviour)

\contribution
    E. Brunetto, C. Fiorina - EPFL\n
    I. Clifford - PSI (Paul Scherrer Institut, Switzerland)

\date 
    November 2021

\*---------------------------------------------------------------------------*/

#ifndef Molybdenum_H
#define Molybdenum_H

#include "materialModel.H"
#include "volFields.H"

#include "swellingModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                         Class Molybdenum Declaration
\*---------------------------------------------------------------------------*/

class Molybdenum
:
    public materialModel
{
    // Private data
    
        //- Constant density [kg/m3]
        dimensionedScalar rho_;
        
        //- swelling model
        autoPtr<swellingModel> swelling_;


    // Private Member Functions

        //- Disallow default bitwise copy construct
        Molybdenum(const Molybdenum&);

        //- Disallow default bitwise assignment
        void operator=(const Molybdenum&);

public:

    //- Runtime type information
    TypeName("Molybdenum");


    // Constructors


    //- Construct from mesh, materials, and dictionary
    Molybdenum
    (
        const fvMesh& mesh, 
        const dictionary& materialModelDict,
        const labelList& addr
    );


    //- Destructor
    ~Molybdenum();


    // Member Functions
    
        //- Update the behavioral models
        virtual void correctBehavioralModels( const scalarField& T );

        //- Return the tensor of additional strains
        virtual void additionalStrains( symmTensorField& sf ) const;

        //- Return name of the material
        virtual word name() const
        {
            return "Molybdenum";
        }; 
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
