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
    Foam::unilateralContactFvPatchVectorField

Description
    Enforces a unilateral (compression-only) contact constraint on a patch using
    an implicit penalty formulation. In the normal direction the patch cannot
    penetrate the contact plane; if it attempts to, the normal displacement is
    forced to zero. In the tangential directions sliding is unrestricted (zero
    shear traction). When the patch lifts off the plane, an optional background
    traction/pressure is applied.

    \par Documentation
        See unilateralContactFvPatchVectorField.yaml for full options reference.

SourceFiles
    unilateralContactFvPatchVectorField.C

\mainauthor
    Alessandro Scolaro, Milica Krstovic - EPFL


\*---------------------------------------------------------------------------*/

#ifndef unilateralContactFvPatchVectorField_H
#define unilateralContactFvPatchVectorField_H

#include "fvPatchFields.H"
#include "solidDirectionMixedFvPatchVectorField.H"
#include "Switch.H"
#include "Table.H"
#include "gapGasModel.H"

#ifdef OPENFOAMESI
    #include "Function1.H"
#endif   

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
        Class unilateralContactFvPatchVectorField Declaration
\*---------------------------------------------------------------------------*/

class unilateralContactFvPatchVectorField
:
    public solidDirectionMixedFvPatchVectorField
{
protected:
    
    // Protected data
  
        //- Surface traction vector
        vectorField traction_;
        
        //- Surface pressure
        scalarField pressure_;
  
        //- Total traction vector (pressure + traction)
        vectorField totalTraction_;
        
        //- Old total traction vector (pressure + traction)
        //  Only for incremental solvers
        autoPtr<vectorField> totalTraction0_;
        
        // relaxation factor for update
        scalar relax_;

        //- Spring modulus
        scalar fixedSpringModulus_; 

        // //- Patch weights for spring-dashpot system
        // scalarField w_;   

        //- Value of current time step (in s)
        scalar currentTime_;

        //- Provide the normal to the boundary plane (the direction along which
        // there is no allowed penetration through)
        vector planeNormal_;

        //- Provide the point through which the plane passes
        vector planePoint_;

        //- Relative (to cell size) width for linear ramp of contact stiffness
        scalar contactRelRampWidth_;

        //- Penetration relative (to cell size) tolerance for contact plane
        scalar contactRelOffset_;

        //- Penalty scale factor for contact stiffness
        scalar penaltyScaleFactor_;

        //- Absolute (m) activation offset, public keyword "tolerance"
        scalar tolerance_;

        //- Apply the gas pressure on closed faces too
        bool gasOnClosedFaces_;

        //- Take the pressure from the gapGas model instead of "pressure"
        bool gapPressure_;

        //- True if the gapPressure keyword was given
        bool gapPressureSet_;

        //- Freeze the state of a face after this many open/close switches
        //  within one time step (0: off)
        label maxFlips_;

        //- Never open every face of the patch in one update: if all faces
        //  that were closed would open, the one closest to contact stays
        //  closed
        bool keepOneClosed_;

        //- Open/close switches of each face in the current time step
        labelList nFlips_;

        //- Contact state of each face at the last update
        boolList closed_;

        //- Print contact statistics once per time step
        bool report_;

        //- Statistics of the last update: closed area fraction, maximum
        //  penetration (m) and normal contact force (N)
        scalar closedFraction_;
        scalar maxPenetration_;
        scalar normalForce_;

        //- Set pressure_ from the gapGas model if gapPressure_ is true
        void setGapPressure();

        //- Update closed area fraction, maximum penetration and normal
        //  contact force
        void updateStatistics
        (
            const vectorField& Cf,
            const scalarField& contactWeight
        );

public:

    //- Runtime type information
    TypeName("unilateralContact");


    // Constructors

        //- Construct from patch and internal field
        unilateralContactFvPatchVectorField
        (
            const fvPatch&,
            const DimensionedField<vector, volMesh>&
        );

        //- Construct from patch, internal field and dictionary
        unilateralContactFvPatchVectorField
        (
            const fvPatch&,
            const DimensionedField<vector, volMesh>&,
            const dictionary&,
            const bool valueRequired = true
        );

        //- Construct by mapping given
        // unilateralContactFvPatchVectorField
        //  onto a new patch
        unilateralContactFvPatchVectorField
        (
            const unilateralContactFvPatchVectorField&,
            const fvPatch&,
            const DimensionedField<vector, volMesh>&,
            const fvPatchFieldMapper&,
            const bool mappingRequired=true
        );

        //- Construct as copy setting internal field reference
        unilateralContactFvPatchVectorField
        (
            const unilateralContactFvPatchVectorField&,
            const DimensionedField<vector, volMesh>&
        );

        //- Construct and return a clone setting internal field reference
        virtual tmp<fvPatchField<vector> > clone
        (
            const DimensionedField<vector, volMesh>& iF
        ) const
        {
            return tmp<fvPatchField<vector> >
            (
                new unilateralContactFvPatchVectorField(*this, iF)
            );
        }

    // Destructor

        virtual ~unilateralContactFvPatchVectorField()
        {}


    // Member functions

        // Mapping functions

            //- Map (and resize as needed) from self given a mapping object
            virtual void autoMap
            (
                const fvPatchFieldMapper&
            );

            //- Reverse map the given fvPatchField onto this fvPatchField
            virtual void rmap
            (
                const fvPatchField<vector>&,
                const labelList&
            );


        // Evaluation functions

            //- Update the coefficients associated with the patch field
            virtual void updateCoeffs();


        //- Write
        virtual void write(Ostream&) const;


    // Member operators

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
