/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2011 OpenFOAM Foundation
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
    Foam::tractionDisplacementFvPatchVectorField

Description
    Applies a fixed or time-dependent traction (force per unit area) and/or
    pressure loading to the displacement field. The total boundary traction is:

    .. math::

       \boldsymbol{\tau} = \boldsymbol{\tau}_\text{user} - p\,\hat{n}

    where \boldsymbol{\tau}_\text{user} is the prescribed traction vector
    and p is the pressure (positive = compressive, acting against the
    outward normal \hat{n}).

    Optionally a plane-strain or flat-surface approximation can be
    activated, and a spring-dashpot system can be attached to the patch for
    convergence stability.

    \par Documentation
        See tractionDisplacementFvPatchVectorField.yaml for full options reference.

SourceFiles
    tractionDisplacementFvPatchVectorField.C

\mainauthor
    A. Scolaro - EPFL (ECOLE POLYTECHNIQUE FEDERALE DE LAUSANNE, 
    Switzerland, Laboratory for Reactor Physics and Systems Behaviour)\n
    I. Clifford - PSI (Paul Scherrer Institut, Switzerland)

\contribution
    E. Brunetto, C. Fiorina - EPFL

\date 
    November 2021

\*---------------------------------------------------------------------------*/

#ifndef tractionDisplacementFvPatchVectorField_H
#define tractionDisplacementFvPatchVectorField_H

#include "fvPatchFields.H"
#include "solidDirectionMixedFvPatchVectorField.H"
#include "Table.H"

#ifdef OPENFOAMESI
    #include "Function1.H"
#endif    


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                   Class tractionDisplacementFvPatch Declaration
\*---------------------------------------------------------------------------*/

class tractionDisplacementFvPatchVectorField
:
    public solidDirectionMixedFvPatchVectorField
{

    // Private Data
        
protected:

    // Protected Data
  
        //- Surface traction vector
        vectorField traction_;
        
        //- Surface pressure
        scalarField pressure_;
  
        //- Total traction vector (pressure + traction)
        vectorField totalTraction_;
        
        //- Old total traction vector (pressure + traction)
        //  Only for incremental solvers
        autoPtr<vectorField> totalTraction0_;
        
        //- relaxation factor for update
        scalar relax_;

        //- Name of stress field
        word stressName_;   

        //- Apply plane strain correction 
        //  (normal component of normal gradient kept uniform)
        Switch planeStrain_;

        //- Apply flat surface correction 
        //  (normal component of displacement kept uniform)
        Switch flatSurface_;

#ifdef OPENFOAMFOUNDATION
        //- Time varying list of pressure values
        autoPtr<Function1s::Table<scalar> > pressureList_;

        //- Time varying list of traction values
        autoPtr<Function1s::Table<vector> > tractionList_;

#elif OPENFOAMESI
        typedef Foam::Function1Types::Table<scalar> scalarTable;
        typedef Foam::Function1Types::Table<vector> vectorTable;

        //- Time varying list of pressure values
        autoPtr<scalarTable > pressureList_;

        //- Time varying list of traction values
        autoPtr<vectorTable >  tractionList_;
#endif        

        //- Apply fixed spring-dashpot system or not
        Switch fixedSpring_;

        //- Spring modulus
        scalar fixedSpringModulus_; 

        //- Dashpot modulus
        scalar dashpotModulus_;

        //- Update of the flat-surface normal displacement (legacy or secant)
        word flatSurfaceUpdate_;

        //- Secant stiffness of the flat surface (Pa/m, 0 = not yet measured)
        scalar secantStiffness_;

        //- Normal displacement and force residual (Pa) of the previous update
        scalar uPrev_;
        scalar resPrev_;
        bool havePrev_;

        //- Average normal explicit stress at the previous update
        scalar sigmaExpPrev_;

        //- Time index of the previous update
        label updateTimeIndex_;

        // //- Patch weights for spring-dashpot system
        // scalarField w_;

        //- Value of current time step (in s)
        mutable scalar currentTime_;
        
        //- Total force on patch
        vector Ftot_;
        
public:

    //- Runtime type information
    TypeName("tractionDisplacement");


    // Constructors

        //- Construct from patch and internal field
        tractionDisplacementFvPatchVectorField
        (
            const fvPatch&,
            const DimensionedField<vector, volMesh>&
        );

        //- Construct from patch, internal field and dictionary.
        //  The bool is used to decide whether to initialize the fields
        tractionDisplacementFvPatchVectorField
        (
            const fvPatch&,
            const DimensionedField<vector, volMesh>&,
            const dictionary&,
            const bool valueRequired = true
        );

        //- Construct by mapping given
        //  tractionDisplacementFvPatchVectorField onto a new patch
        tractionDisplacementFvPatchVectorField
        (
            const tractionDisplacementFvPatchVectorField&,
            const fvPatch&,
            const DimensionedField<vector, volMesh>&,
            const fvPatchFieldMapper&,
            const bool mappingRequired=true
        );

        //- Construct as copy setting internal field reference
        tractionDisplacementFvPatchVectorField
        (
            const tractionDisplacementFvPatchVectorField&,
            const DimensionedField<vector, volMesh>&
        );

        //- Construct and return a clone setting internal field reference
        virtual tmp<fvPatchVectorField> clone
        (
            const DimensionedField<vector, volMesh>& iF
        ) const
        {
            return tmp<fvPatchVectorField>
            (
                new tractionDisplacementFvPatchVectorField(*this, iF)
            );
        }


    // Member functions

        // Access

            virtual const vectorField& traction() const
            {
                return traction_;
            }

            virtual vectorField& traction()
            {
                return traction_;
            }

            virtual const scalarField& pressure() const
            {
                return pressure_;
            }

            virtual  scalarField& pressure()
            {
                return pressure_;
            }

            inline const vector& totalForce() const
            {
                return Ftot_;
            }

        // Mapping functions

            //- Map (and resize as needed) from self given a mapping object
            virtual void autoMap
            (
                const fvPatchFieldMapper&
            );

            //- Reverse map the given fvPatchField onto this fvPatchField
            virtual void rmap
            (
                const fvPatchVectorField&,
                const labelList&
            );


        // Evaluation functions

            // //- Return gradient at boundary
            // virtual tmp<Field<vector>> snGrad() const;

            //- Update the pressure and traction
            virtual void updateTraction();

            //- Update the coefficients associated with the patch field
            virtual void updateCoeffs();

            // //- Evaluate the patch
            // virtual void evaluate(const Pstream::commsTypes);
 
            // //- Return the matrix diagonal coefficients corresponding to the
            // //  evaluation of the gradient of this patchField
            // virtual tmp<Field<vector>> gradientInternalCoeffs() const;
 
            // //- Return the matrix source coefficients corresponding to the
            // //  evaluation of the gradient of this patchField
            // virtual tmp<Field<vector>> gradientBoundaryCoeffs() const; 
 
            // //- Return the matrix diagonal coefficients corresponding to the
            // //  evaluation of the value of this patchField with given weights
            // virtual tmp<Field<vector>> valueInternalCoeffs
            // (
            //     const tmp<scalarField>&
            // ) const;

            // //- Return the matrix source coefficients corresponding to the
            // //  evaluation of the value of this patchField with given weights
            // virtual tmp<Field<vector>> valueBoundaryCoeffs
            // (
            //     const tmp<scalarField>&
            // ) const;

        //- Write
        virtual void write(Ostream&) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
