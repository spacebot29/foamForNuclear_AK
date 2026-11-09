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
    Foam::largeStrainUpdLag

Description
    Mechanics solver that solves for incremental displacement ``DD`` in an updated
    Lagrangian configuration (mesh updated at every time step), using a finite-strain
    framework. Geometric non-linearity is handled via the relative deformation gradient
    \f$\mathbf{F}_{\mathrm{rel}}\f$ and its Jacobian \f$J_{\mathrm{rel}}\f$.

    By default the Green–Lagrange strain tensor is used:

    \f[
        E = \frac{1}{2}(\nabla D + \nabla^T D + \nabla D \cdot \nabla^T D)
    \f]

    A linear strain tensor can be enforced with the ``strainTensor`` option.

\par Documentation
    See largeStrainUpdLag.yaml for full options reference.
    
SourceFiles
    largeStrainUpdLag.C

\mainauthor
    E. Brunetto, A. Scolaro - EPFL (ECOLE POLYTECHNIQUE FEDERALE DE LAUSANNE, Switzerland, 
    Laboratory for Reactor Physics and Systems Behaviour)\n
    I. Clifford - PSI (Paul Scherrer Institut, Switzerland)

\contribution
    C. Fiorina - EPFL\n

\date 
    November 2021

\*---------------------------------------------------------------------------*/

#ifndef largeStrainUpdLagUpdLag_H
#define largeStrainUpdLag_H

#include "mechanicsSubSolver.H"
#include "volFields.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{


/*---------------------------------------------------------------------------*\
                Class largeStrainUpdLag Declaration
\*---------------------------------------------------------------------------*/

class largeStrainUpdLag
:
        public mechanicsSubSolver
{
    // Private data

    // Private Member Functions
        
        //- Disallow default bitwise copy construct
        largeStrainUpdLag(const largeStrainUpdLag&);

        //- Disallow default bitwise assignment
        void operator=(const largeStrainUpdLag&);

protected:

        //- Word to select the strain tensor definition
        word strainTensorName_;

        //- Increment of displacement field DD = D - D.oldTime()
        volVectorField DD_;

        //- Gradient of the displacement increment
        volTensorField gradDD_;

        //- Total deformation gradient
        volTensorField F_;

        //- Inverse total deformation gradient
        volTensorField Finv_;

        //- Jacobian of total deformation gradient
        volScalarField J_;

        //- Relative deformation gradient
        volTensorField relF_;

        //- Relative Jacobian: Jacobian of the relative deformation gradient
        volTensorField relFinv_;

        //- Relative Jacobian: Jacobian of the relative deformation gradient
        volScalarField relJ_;

        //- Face force (Sf & traction) at the end of the step: the old part of
        //  the face traction in the incremental multi-material equation
        //  (written for restarts)
        surfaceVectorField faceForce_;

        //- Reference mesh read from the initial points. The remaining elements 
        //- of the mesh (i.e. the connectivity) can be derived from the main 
        //- mesh.
        fvMesh referenceMesh_;
        pointIOField initialPoints_;

        //- Has the prevIter been stored?
        bool storedPrevIter_;

        //- Time index of the last mesh update (-1: none yet)
        label meshUpdateTimeIndex_;

public:

    //- Runtime type information
    TypeName("largeStrainUpdLag");
        
    // Constructors

        //- Construct from mesh, materials, rheoloy and dictionary
        largeStrainUpdLag
        (
            fvMesh& mesh,
            const materials& materials,
            rheology& rheo,
            const dictionary& mechanicsDict
        );    

    //- Destructor
     ~largeStrainUpdLag();

     //- Access

        
    //- Return non-const displacement field
        inline volVectorField& DD() 
        {
            return DD_;
        }
        
        //- Return total or incremental displacement depending on
        //- which one should be used to move mesh points (useful when 
        //- not knowing if the instance is an updateMesh solver or not
        virtual inline volVectorField& DorDD() 
        {
            return DD_;
        }

        //- Return total or incremental displacement depending on
        //- which one should be used to move mesh points (useful when 
        //- not knowing if the instance is an updateMesh solver or not
        virtual inline const volVectorField& DorDD() const
        {
            return DD_;
        }

    // Member Functions
                
        //- Correct/update the properties
        virtual void correct();          

        //- Update mesh: once per time step, by the converged increment of
        //  the previous time step. A repeated call within the time step
        //  (e.g. a Picard sweep of a GeN-Foam region) leaves the mesh as it is
        //  and solves again from the same configuration.
        virtual void updateMesh()
        {
            if (mesh_.time().timeIndex() == meshUpdateTimeIndex_)
            {
                return;
            }
            meshUpdateTimeIndex_ = mesh_.time().timeIndex();

            //- Set to false so that mesh.oldPoints() gives the current points
            mesh_.moving(false);

            mechanicsSubSolver::updateMesh
            (
                mesh_, 
                DD_,
                !rheo_.modifiedPlaneStrain(),
                Df_.valid() ? Df_.get() : nullptr
            );
        }; 

        //- Return true if converged
        virtual bool converged()
        {
            return mechanicsSubSolver::converged(DD_);
        };
        
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
