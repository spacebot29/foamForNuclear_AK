/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2012-2016 OpenFOAM Foundation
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
    Foam::implicitGapContactFvPatchVectorField

Description
    Implicit penalty-based contact boundary condition for a pair of
    regionCoupledOFFBEAT patches coupled via AMI. Adds the contact
    contribution implicitly to the system matrix, which generally improves
    convergence compared to the explicit gapContact formulation. Optionally
    models Coulomb friction and treats the interface as glued.

    \par Documentation
        See implicitGapContactFvPatchVectorField.yaml for full options reference.

SourceFiles
    implicitGapContactFvPatchVectorField.C

\mainauthor
    A. Scolaro - EPFL (ECOLE POLYTECHNIQUE FEDERALE DE LAUSANNE, 
    Switzerland, Laboratory for Reactor Physics and Systems Behaviour)

\contribution
    E. Brunetto, C. Fiorina - EPFL\n
    I. Clifford - PSI (Paul Scherrer Institut, Switzerland)

\date 
    November 2021

\*---------------------------------------------------------------------------*/

#ifndef implicitGapContactFvPatchVectorField_H
#define implicitGapContactFvPatchVectorField_H

#include "regionCoupledBaseOFFBEATFvPatch.H"
#include "LduInterfaceField.H"
#include "fvPatchField.H"
#include "coupledFvPatchField.H"
#include "volFields.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
             Class implicitGapContactFvPatchVectorField Declaration
\*---------------------------------------------------------------------------*/

class implicitGapContactFvPatchVectorField
:
    public coupledFvPatchField<vector>
{

protected:

    // Private data

        //- Local reference to region couple patch
        const regionCoupledBaseOFFBEATFvPatch& regionCoupledPatch_;

        //- Coupled patch weights (due to contact spring, owner and nbr cells)
        mutable scalarField wC_;
        mutable scalarField wC_t_;

        //- Coupled patch weights (due to contact spring, owner and nbr cells)
        mutable scalarField penaltyFact_;
        mutable scalarField penaltyFact_t_;
        
        //- Explicit component of the boudary displacement
        mutable vectorField valueExp_;
        
        //- Explicit component of laplacian
        mutable vectorField laplacianExp_; 
        
        // Surface pressure
        scalarField pressure_;
        
        // Interfacial Pressure
        mutable scalarField interfaceP_;
        
        //- Gap widht
        mutable scalarField gapWidth_;
        
        //- Keep track if gapWidth has been updated in this or nbr patch
        //  in current iteration
        mutable bool gapCalculated_;

        //- Ratio between current friction and stick friction force.
        mutable scalarField frictionToStickRatio_;

        //- Current value of slip between contact patches
        mutable vectorField slip_;

        //- Old value of slip between contact patches
        mutable vectorField slip0_;
        
        //- Friction coefficient
        scalar frictionCoeff_; 

        //- Contact penalty scale factor
        scalar penaltyScaleFact_; 

        //- Contact penalty scale factor for friction
        scalar penaltyScaleFactFriction_; 

        //- Contact penalty scale factor for dashpot
        scalar penaltyScaleFactDashpot_; 

        //- Takes track of current time value
        scalar currentTime_;
        
        // Relaxation factor for normal traction
        scalar relax_; 

        //- Treat surfaces as attached when they are in contact.
        Switch glued_;  

        //- Calculate implicit component using an implicit penalty approach
        // or an augmentedLagrangian approach
        word method_;

        //- Relative penetration tolerance for augmentedLagrangian approach
        scalar relPenetrationTolerance_; 

        //- Absolute penetration tolerance for augmentedLagrangian approach
        scalar absPenetrationTolerance_; 

        //- Offset for gapWidth (a positive value increases the gap width)
        scalar offset_;

        //- Indicates whether patch field is coupled (during construction and solution)
        // or not coupled (after solve)
        mutable bool coupled_;

        //- Maximum number of open/closed switches of a face in one time step
        //  (0: no limit)
        label maxFlips_;

        //- Print the contact statistics once per time step
        bool report_;

        //- Last closed state of each face (for counting the switches)
        mutable boolList closed_;

        //- Number of switches of each face in the current time step
        mutable labelList nFlips_;

        //- Faces that keep their state in this update (switch limit reached)
        mutable boolList hold_;

        //- Closed state used by the weights: 1 closed, 0 open
        mutable scalarField closedFlag_;

        //- Closing ramp of the penalty used in the last update
        mutable scalarField alpha_;

        //- Number of faces that switched in each update of the current step
        mutable DynamicList<label> flipHistory_;

        //- Number of faces held by maxFlips in the last update
        mutable label nHeld_;

        //- Time index of the last contact state update
        mutable label stateTimeIndex_;

        //- Closed area fraction of the last update (-1 before the first)
        mutable scalar closedFraction_;

        //- Maximum penetration of the last update
        mutable scalar maxPenetration_;

        //- Normal contact force of the last update
        mutable scalar normalForce_;

    // Private functions

        //- Correct weights for this coupled field
        virtual void correctWeights();

        //- Count the face switches and set the faces held by maxFlips; print
        //  the statistics of the previous step at a new time step
        void updateContactState() const;

        //- Closed area, maximum penetration and normal force of this patch
        void updateStatistics() const;

        //- Return the gap width
        tmp<scalarField> gapWidth() const;

        //- Return the neighbour patchField
        inline const implicitGapContactFvPatchVectorField& neighbour() const
        {
            return refCast<const implicitGapContactFvPatchVectorField>
            (
                regionCoupledPatch_.neighbFvPatch().lookupPatchField
                <volVectorField, vector>
                (
                    internalField().name()
                )
            );
        }

        //- Minimum patch stiffness for interface pressure evaluation
        scalarField boundaryStiffness() const;

        //- Minimum patch shear stiffness for friction evaluation
        scalarField boundaryShearStiffness() const;


public:

    //- Runtime type information
    TypeName("implicitGapContact");


    // Constructors

        //- Construct from patch and internal field
        implicitGapContactFvPatchVectorField
        (
            const fvPatch&,
            const DimensionedField<vector, volMesh>&
        );

        //- Construct from patch, internal field and dictionary
        implicitGapContactFvPatchVectorField
        (
            const fvPatch&,
            const DimensionedField<vector, volMesh>&,
            const dictionary&
        );

        //- Construct by mapping given implicitGapContactFvPatchVectorField
        // onto a new patch
        implicitGapContactFvPatchVectorField
        (
            const implicitGapContactFvPatchVectorField&,
            const fvPatch&,
            const DimensionedField<vector, volMesh>&,
            const fvPatchFieldMapper&
        );

#ifdef OPENFOAMESI
         //- Construct and return a clone
        virtual tmp<fvPatchField<vector>> clone() const
        {
            return tmp<fvPatchField<vector>>
            (
                new implicitGapContactFvPatchVectorField(*this)
            );
        }
#endif  

        //- Construct as copy setting internal field reference
        implicitGapContactFvPatchVectorField
        (
            const implicitGapContactFvPatchVectorField&,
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
                new implicitGapContactFvPatchVectorField(*this, iF)
            );
        }


    //- Destructor
    virtual ~implicitGapContactFvPatchVectorField()
    {}


    // Member functions

        // Access
        
            //- Interface pressure
            inline const scalarField& interfaceP() const
            {
                return interfaceP_;
            } 

            //- Return true if this patch field is derived from
            //  coupledFvPatchField<Type>.
            virtual bool coupled() const
            {
                return coupled_;
            }

            //- Make field coupled or uncoupled
            virtual void coupleField(bool coupleOrUnCouple)
            {
                coupled_ = coupleOrUnCouple;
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

            //- Return neighbour coupled internal cell data
            virtual tmp<vectorField> patchNeighbourField() const;

            //- Retrieve neighbour coupled data
            virtual void patchNeighbourField(UList<vector>&) const;

            //- Update the coefficients associated with the patch field
            //  Sets Updated to true
            virtual void updateCoeffs();
            
            //- Evaluate the patch field
            virtual void evaluate
            (
                const Pstream::commsTypes commsType
            );

            //- Return patch-normal gradient
            virtual tmp<vectorField> snGrad() const;

            //- Return patch-normal gradient
            //  Note: the deltaCoeffs supplied are not used
            virtual tmp<vectorField> snGrad
            (
                const scalarField& deltaCoeffs
            ) const;
            
            //- Return the matrix diagonal coefficients corresponding to the
            //  evaluation of the value of this patchField with given weights
            virtual tmp<vectorField> valueInternalCoeffs
            (
                const tmp<scalarField>&
            ) const;

            //- Return the matrix source coefficients corresponding to the
            //  evaluation of the value of this patchField with given weights
            virtual tmp<vectorField> valueBoundaryCoeffs
            (
                const tmp<scalarField>&
            ) const;

            //- Return the matrix diagonal coefficients corresponding to the
            //  evaluation of the gradient of this patchField
            virtual tmp<vectorField> gradientInternalCoeffs
            (
                const scalarField& deltaCoeffs
            ) const;

            //- Return the matrix diagonal coefficients corresponding to the
            //  evaluation of the gradient of this patchField
            virtual tmp<vectorField> gradientInternalCoeffs() const;

            //- Return the matrix source coefficients corresponding to the
            //  evaluation of the gradient of this patchField
            virtual tmp<vectorField> gradientBoundaryCoeffs
            (
                const scalarField& deltaCoeffs
            ) const;

            //- Return the matrix source coefficients corresponding to the
            //  evaluation of the gradient of this patchField
            virtual tmp<vectorField> gradientBoundaryCoeffs() const;
            
        // Coupled interface functionality

#ifdef OPENFOAMFOUNDATION
            //- Update result field based on interface functionality
            virtual void updateInterfaceMatrix
            (
                Field<scalar>& result,
                const scalarField& psiInternal,
                const scalarField& coeffs,
                const direction cmpt,
                const Pstream::commsTypes commsType
            ) const;

            //- Update result field based on interface functionality
            virtual void updateInterfaceMatrix
            (
                Field<vector>&,
                const Field<vector>&,
                const scalarField&,
                const Pstream::commsTypes commsType
            ) const;
#elif OPENFOAMESI
             //- Update result field based on interface functionality
             virtual void updateInterfaceMatrix
             (
                 solveScalarField& result,
                 const bool add,
                 const lduAddressing& lduAddr,
                 const label patchId,
                 const solveScalarField& psiInternal,
                 const scalarField& coeffs,
                 const direction,
                 const Pstream::commsTypes commsType
             ) const;
  
             //- Update result field based on interface functionality
             virtual void updateInterfaceMatrix
             (
                 Field<vector>&,
                 const bool add,
                 const lduAddressing& lduAddr,
                 const label patchId,
                 const Field<vector>&,
                 const scalarField&,
                 const Pstream::commsTypes commsType
             ) const;            
#endif              

            virtual void manipulateMatrix(fvMatrix<vector>& matrix);      


            //- Return face-gradient transform diagonal
            virtual tmp<Field<vector>> snGradTransformDiag() const;

            //- Return face-gradient tangential transform diagonal
            virtual tmp<Field<vector>> tGradTransformDiag() const;


            //- Return the interface type
            virtual const word& interfaceFieldType() const
            {
                return regionCoupledPatch_.regionCoupleType();
            }


        //- Write
        virtual void write(Ostream&) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
