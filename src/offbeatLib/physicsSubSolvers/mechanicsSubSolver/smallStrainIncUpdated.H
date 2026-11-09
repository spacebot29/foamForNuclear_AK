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
    Foam::smallStrainIncUpdated

Description
    Mechanics solver that solves for incremental displacement ``DD`` in an updated
    Lagrangian configuration (mesh updated at the start of each time step), using
    the small-strain approximation:

    \f[
        \epsilon = \frac{1}{2} (\nabla D + \nabla^T D)
    \f]

    Within each time step the reference and updated configurations are treated as
    identical; geometric non-linearity across time steps is captured by the mesh
    update.

\par Documentation
    See smallStrainIncUpdated.yaml for full options reference.

SourceFiles
    smallStrainIncUpdated.C

\mainauthor
    E. Brunetto - EPFL (ECOLE POLYTECHNIQUE FEDERALE DE LAUSANNE, Switzerland, 
    Laboratory for Reactor Physics and Systems Behaviour)

\contribution
    A. Scolaro, C. Fiorina - EPFL\n
    I. Clifford - PSI (Paul Scherrer Institut, Switzerland)

\date 
    November 2021

\*---------------------------------------------------------------------------*/

#ifndef smallStrainIncUpdated_H
#define smallStrainIncUpdated_H

#include "mechanicsSubSolver.H"
#include "volFields.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{


/*---------------------------------------------------------------------------*\
                Class smallStrainIncUpdated Declaration
\*---------------------------------------------------------------------------*/

class smallStrainIncUpdated
:
        public mechanicsSubSolver
{
    // Private data

    // Private Member Functions
        
        //- Disallow default bitwise copy construct
        smallStrainIncUpdated(const smallStrainIncUpdated&);

        //- Disallow default bitwise assignment
        void operator=(const smallStrainIncUpdated&);

protected:
        //- Increment of displacement field DD = D - D.oldTime()
        volVectorField DD_;

        //- Gradient of the displacement increment
        volTensorField gradDD_;

        //- Incremental stress tensor
        //- TODO: it should be moved to rheology
        volSymmTensorField DSigma_;

        //- Incremental explicit component of the stress tensor
        //- TODO: it should be moved to rheology
        volTensorField DSigmaExp_;

        //- Incremental divergence of the explicit component of the stress tensor
        //- TODO: it should be moved to rheology
        volVectorField divDSigmaExp_;

        //- Final residual of latest inner iteration
        vector residualDD_;

        //- Final residual of firs inner loop iteration
        vector initialResidualDD_;

        //- Update mesh or not
        const Switch updateMesh_;

        //- Reference mesh read from the initial points. The remaining elements 
        //- of the mesh (i.e. the connectivity) can be derived from the main 
        //- mesh.
        autoPtr<fvMesh> referenceMesh_;

        //- Has the prevIter been stored?
        bool storedPrevIter_;

        //- Time index of the last mesh update (-1: none yet)
        label meshUpdateTimeIndex_;

public:

    //- Runtime type information
    TypeName("smallStrainIncrementalUpdated");
        
    // Constructors

        //- Construct from mesh, materials, rheoloy and dictionary
        smallStrainIncUpdated
        (
            fvMesh& mesh,
            const materials& materials,
            rheology& rheo,
            const dictionary& mechanicsDict
        );    

    //- Destructor
     ~smallStrainIncUpdated();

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
            if(referenceMesh_.valid())
            {
                return DD_;
            }
            else
            {
                return D_;
            }
        }
    
        //- Return total or incremental displacement depending on
        //- which one should be used to move mesh points (useful when 
        //- not knowing if the instance is an updateMesh solver or not)
        virtual inline const volVectorField& DorDD() const
        {
            if(referenceMesh_.valid())
            {
                return DD_;
            }
            else
            {
                return D_;
            }
        }


    // Member Functions
        
        //- Update total fields at the end of time step
        virtual void updateIncrementalFields();
                
        //- Correct/update the properties
        virtual void correct();     

        //- Update mesh: once per time step, by the converged increment of
        //  the previous time step. A repeated call within the time step
        //  (e.g. a Picard sweep of a GeN-Foam region) leaves the mesh as it is
        //  and solves again from the same configuration.
        virtual void updateMesh()
        {
            if
            (
                referenceMesh_.valid()
             && mesh_.time().timeIndex() != meshUpdateTimeIndex_
            )
            {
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
            }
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
