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
    Corrosion of the patches listed in the `corrosion` dictionary of the
    solverDict, keyed by patch name, with one corrosion model per patch
    (selected with `type`). The field oxideThickness is always created, read
    if present in the starting time folder and written; without a
    `corrosion` dictionary it does not evolve.

    A polyTopoChanger with layerAdditionRemoval modifiers is created when
    patches are listed, to add or remove cell layers if a model requests a
    mesh update.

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
#include "surfaceFields.H"
#include "materials.H"
#include "corrosionModel.H"
#include "layerAdditionRemovalPolyTopoChanger.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                         Class corrosion Declaration
\*---------------------------------------------------------------------------*/

class corrosion
{
    // Private data

        //- Reference to mesh
        fvMesh& mesh_;

        //- Reference to the materials class
        const materials& mat_;

        //- Oxide layer thickness
        surfaceScalarField oxideThickness_;

        //- Change in base material (metal) thickness
        surfaceScalarField DMetalThickness_;

        //- Corrosion models, one per patch
        PtrList<corrosionModel> models_;

        //- Patch index of each corrosion model
        labelList patchIDs_;

        //- Mesh topology changer (only with corrosion models)
        autoPtr<layerAdditionRemovalPolyTopoChanger> polyTopoChanger_;

        //- Time index of the last mesh update
        label currentTimeIndex_;

    // Private Member Functions

        //- Patch dictionaries from the solverDict, converting the deprecated
        //  forms `corrosion <type>;` and `corrosion { type byPatch; ... }`
        static dictionary patchDicts(const dictionary& solverDict);

        //- Move the mesh according to the change in metal thickness
        void updateMesh();

        //- Disallow default bitwise copy construct
        corrosion(const corrosion&);

        //- Disallow default bitwise assignment
        void operator=(const corrosion&);

public:

    //- Runtime type information
    TypeName("corrosion");

    // Constructors

        //- Construct from mesh, materials and the patch dictionaries
        corrosion
        (
            fvMesh& mesh,
            const materials& mat,
            const dictionary& corrosionDict
        );

    // Selectors

        //- Select from the solverDict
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
        virtual void correct();
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
