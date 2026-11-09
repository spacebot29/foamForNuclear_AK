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
    Foam::ZircaloyOuterCorrosion

Description
    Water-side oxidation of Zircaloy cladding on one patch. The oxide layer
    heat transfer coefficient is passed to the resistiveLayer boundary
    condition of k (installed by the model if missing), and the oxide
    thickness is updated with the selected oxidation kinetics model using the
    metal/oxide interface temperature. The oxide conductivity is given by the
    selected oxide conductivity model.

    Reference:
        Dunbar et al, Fuel performance analysis of Cr-coated Zircaloy-4
        cladding during a prototypical LOCA event using BISON, Annals of
        Nuclear Energy 200 (2024), https://doi.org/10.1016/j.anucene.2024.110411.

    \par Documentation
        See ZircaloyOuterCorrosion.yaml for full options reference.

SourceFiles
    ZircaloyOuterCorrosion.C

\mainauthor
    A. Scolaro - EPFL (ECOLE POLYTECHNIQUE FEDERALE DE LAUSANNE, Switzerland,
    Laboratory for Reactor Physics and Systems Behaviour)

\contribution
    E. Brunetto, C. Fiorina - EPFL\n
    I. Clifford - PSI (Paul Scherrer Institut, Switzerland)

\date
    November 2021

\*---------------------------------------------------------------------------*/

#ifndef ZircaloyOuterCorrosion_H
#define ZircaloyOuterCorrosion_H

#include "corrosionModel.H"
#include "oxidationKineticsModel.H"
#include "oxideConductivityModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                         Class ZircaloyOuterCorrosion Declaration
\*---------------------------------------------------------------------------*/

class ZircaloyOuterCorrosion
:
    public corrosionModel
{
    // Private data

        autoPtr<oxidationKineticsModel> kineticsModel_;

        //- Oxide thermal conductivity model
        autoPtr<oxideConductivityModel> oxideConductivity_;

    // Private Member Functions

        //- Disallow default bitwise copy construct
        ZircaloyOuterCorrosion(const ZircaloyOuterCorrosion&);

        //- Disallow default bitwise assignment
        void operator=(const ZircaloyOuterCorrosion&);

protected:

    // Protected data

    // Protected Member Functions

public:

    //- Runtime type information
    TypeName("ZircaloyOuterCorrosion");


    // Constructors

        //- Construct from mesh, dictionary and patch index
        ZircaloyOuterCorrosion
        (
            const fvMesh& mesh,
            const dictionary& dict,
            const label patchID
        );


    // Destructors

        virtual ~ZircaloyOuterCorrosion();


    // Access functions


    // Member Functions

        //- Update oxide thickness
        virtual void correct
        (
            surfaceScalarField& oxideThickness,
            const label& patchID
        );

        //- Update change in metal thickness over the time step
        virtual void updateDMetalThickness
        (
            const surfaceScalarField& oxideThickness,
            surfaceScalarField& DMetalThickness,
            const label& patchID
        );
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
