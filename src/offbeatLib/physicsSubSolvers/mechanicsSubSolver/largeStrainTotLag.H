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
    Foam::largeStrainTotLag

Description
    Mechanics solver that solves for total displacement ``D`` in a total Lagrangian
    configuration (mesh NOT updated), using a finite-strain framework. Geometric
    non-linearity is accounted for by multiplying the Cauchy stress by
    \f$J \mathbf{F}^{-1}\f$, where \f$\mathbf{F}\f$ is the deformation gradient
    and \f$J\f$ its determinant.

    By default the Green–Lagrange strain tensor is used:

    \f[
        E = \frac{1}{2}(\nabla D + \nabla^T D + \nabla D \cdot \nabla^T D)
    \f]

    A linear strain tensor can be enforced with the ``strainTensor`` option.

\par Documentation
    See largeStrainTotLag.yaml for full options reference.

SourceFiles
    largeStrainTotLag.C

\mainauthor
    E. Brunetto, A. Scolaro - EPFL (ECOLE POLYTECHNIQUE FEDERALE DE LAUSANNE, Switzerland, 
    Laboratory for Reactor Physics and Systems Behaviour)\n
    I. Clifford - PSI (Paul Scherrer Institut, Switzerland)

\contribution
    C. Fiorina - EPFL\n
    H. Fuentes - PSI (Paul Scherrer Institut, Switzerland)

\date 
    November 2021

\*---------------------------------------------------------------------------*/

#ifndef largeStrainTotLag_H
#define largeStrainTotLag_H

#include "mechanicsSubSolver.H"
#include "volFields.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{


/*---------------------------------------------------------------------------*\
                         Class largeStrainTotLag Declaration
\*---------------------------------------------------------------------------*/

class largeStrainTotLag
:
        public mechanicsSubSolver
{
    // Private data    

    // Private Member Functions
        
        //- Disallow default bitwise copy construct
        largeStrainTotLag(const largeStrainTotLag&);

        //- Disallow default bitwise assignment
        void operator=(const largeStrainTotLag&);

protected:
 
        //- Word to select the strain tensor definition
        word strainTensorName_;


        //- Total deformation gradient
        volTensorField F_;

        //- Inverse of the total deformation gradient
        volTensorField Finv_;

        //- Relative deformation gradient
        //- Notice: added field here even if not used by the mechanical 
        //- subsolver because it is needed by some constitutive laws 
        //- (e.g. neoHookeanMisesPlasticity)
        volTensorField relF_;

        //- Jacobian of total deformation gradient
        volScalarField J_;

        //- Has the prevIter been stored?
        bool storedPrevIter_;

    // Private Member Functions
        
public:

    //- Runtime type information
    TypeName("largeStrainTotLag");
        
    // Constructors

        //- Construct from mesh, materials, rheology and dictionary
        largeStrainTotLag
        (
            fvMesh& mesh,
            const materials& materials,
            rheology& rheo,
            const dictionary& mechanicsDict
        );    

    //- Destructor
     ~largeStrainTotLag();


    // Member Functions
                
        //- Correct/update the properties
        virtual void correct();
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
