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
    Foam::corrosion

Description
    Base class for corrosion models, selected with the `corrosion` entry of
    the solverDict. When `constant` is selected the oxide layer does not
    evolve, but the field oxideThickness is created, read if present in the
    starting time folder and written.

    \par Documentation
        See corrosion.yaml for full options reference.

SourceFiles
    corrosion.C

\mainauthor
    A. Scolaro - EPFL (ECOLE POLYTECHNIQUE FEDERALE DE LAUSANNE, Switzerland, 
    Laboratory for Reactor Physics and Systems Behaviour)

\contribution
    E. Brunetto, C. Fiorina - EPFL\n
    I. Clifford - PSI (Paul Scherrer Institut, Switzerland)

\date 
    March 2022

\*---------------------------------------------------------------------------*/

#ifndef corrosion_H
#define corrosion_H

#include "primitiveFields.H"
#include "volFields.H"
#include "materials.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                         Class corrosion Declaration
\*---------------------------------------------------------------------------*/

class corrosion
{
    // Private data
    
    // Private Member Functions

        //- Disallow default bitwise copy construct
        corrosion(const corrosion&);

        //- Disallow default bitwise assignment
        void operator=(const corrosion&);

protected:

    // Protected data
        
        //- Reference to mesh
        fvMesh& mesh_;

        //- Reference to the materials class
        const materials& mat_;

        //- Corrosion options dictionary
        const dictionary corrosionDict_;

        //- Oxide layer thickness
        surfaceScalarField oxideThickness_;

        //- Change in base material (metal) thickness
        surfaceScalarField DMetalThickness_;

        //- Activate update of mesh with oxide thickness
        Switch updateMesh_;


public:

    //- Runtime type information
    TypeName("none");


    // Declare run-time constructor selection table

        declareRunTimeSelectionTable
        (
            autoPtr,
            corrosion,
            dictionary,
            (
                fvMesh& mesh,
                const materials& mat,
                const dictionary& corrosionDict
            ),
            (mesh, mat, corrosionDict)
        );


    // Constructors

        //- Construct from mesh, materials and dictionary
        corrosion
        (
            fvMesh& mesh,
            const materials& mat,
            const dictionary& corrosionDict
        );


    // Selectors

        //- Select from dictionary
        static autoPtr<corrosion> New
        (
            fvMesh& mesh,
            const materials& mat,
            const dictionary& solverDict
        );


    //- Destructor
    virtual ~corrosion();


    // Access Functions

        //- Return reference to mesh
        const fvMesh& mesh()
        {
            return mesh_;
        };

        //- Return oxideThickness
        const surfaceScalarField& oxideThickness()
        {
            return oxideThickness_;
        };


    // Member Functions
    
        //- Update the corrosion   
        virtual void correct(){};
    
        //- Move mesh according to oxide layer thickness
        virtual void updateMesh();
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
