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
    Foam::contactFvPatchVectorField

Description
    Penalty-based contact boundary condition for a pair of
    regionCoupledOFFBEAT patches coupled via AMI (Arbitrary Mesh Interface).
    Enforces non-penetration in the normal direction and optional Coulomb
    friction in the tangential directions.

    When no penetration is detected the gap pressure is applied; when penetration
    occurs an additional contact pressure proportional to the penetration depth is
    added. Both normal and friction contributions can be under-relaxed
    independently.

    It is recommended to assign the owner role to the smaller of the two
    coupled surfaces (e.g. fuelOuter in a fuel-rod model).

    \par Documentation
        See contactFvPatchVectorField.yaml for full options reference.

SourceFiles
    contactFvPatchVectorField.C

\mainauthor
    A. Scolaro - EPFL (ECOLE POLYTECHNIQUE FEDERALE DE LAUSANNE, 
    Switzerland, Laboratory for Reactor Physics and Systems Behaviour)\n
    I. Clifford - PSI (Paul Scherrer Institut, Switzerland)

\contribution
    E. Brunetto, C. Fiorina - EPFL

\date 
    November 2021

\*---------------------------------------------------------------------------*/

#ifndef contactFvPatchVectorField_H
#define contactFvPatchVectorField_H

#include "tractionDisplacementFvPatchVectorField.H"
#include "regionCoupledBaseOFFBEATFvPatch.H"
#include "gapGasModel.H"
#include "volFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                   Class tractionDisplacementFvPatch Declaration
\*---------------------------------------------------------------------------*/

class contactFvPatchVectorField
:
    public tractionDisplacementFvPatchVectorField
{

    // Private Data

        //- Local reference to region couple patch
        const regionCoupledBaseOFFBEATFvPatch& regionCoupledPatch_;
        
        //- Penalty scale factor
        scalar penaltyScaleFact_;
        
        //- Penalty scale factor for friction
        scalar penaltyScaleFactFric_;   

        //- Relative penetration tolerance, as a fraction of the local cell
        //  depth. Combined with absPenetrationTolerance_ via max() to set
        //  the width of the band over which the penalty factor is ramped
        //  smoothly to its full value instead of switching on abruptly.
        scalar relPenetrationTolerance_;

        //- Absolute penetration tolerance (m). Combined with
        //  relPenetrationTolerance_ (relative) via max().
        scalar absPenetrationTolerance_;

        //- Coulomb friction coefficient
        scalar frictionCoeff_;
        
        //- Gap width [m]
        mutable scalarField gapWidth_;

        //- Interface pressure
        mutable scalarField interfaceP_;

        //- Slip between contact patches
        mutable vectorField slip_;

        //- Old value of slip between contact patches
        mutable vectorField slip0_;

        //- Friction component of contact traction
        mutable vectorField frictionTraction_;

        //- Relax InterfacePressure
        scalar relaxInterP_;

        //- Relax friction force
        scalar relaxFriction_;

        //- Takes track of current time value
        scalar currentTime_;

        //- Offset for gapWidth (a positive value increases the gap width)
        scalar offset_;

        //- If true, normal traction applies only on slave patch (typically cladding)
        Switch rigidMasterNormal_;

        //- If true, tangetial traction applies only on slave patch (typically cladding)
        Switch rigidMasterFriction_;


    // Private functions
        
protected:

    // Protected functions
    
            //- Return the neighbour patchField
            inline const contactFvPatchVectorField& neighbour() const
            {
                return refCast<const contactFvPatchVectorField>
                (
                    regionCoupledPatch_.neighbFvPatch().lookupPatchField
                    <volVectorField, vector>
                    (
                        internalField().name()
                    )
                );
            }

            //- Return the gap width
            tmp<scalarField> gapWidth() const;

            //- Minimum patch stiffness for interface pressure evaluation
            scalarField boundaryStiffness() const;

            //- Minimum patch shear stiffness for friction evaluation
            scalarField boundaryShearStiffness() const;
            
public:

    //- Runtime type information
    TypeName("contact");


    // Constructors

        //- Construct from patch and internal field
        contactFvPatchVectorField
        (
            const fvPatch&,
            const DimensionedField<vector, volMesh>&
        );

        //- Construct from patch, internal field and dictionary
        contactFvPatchVectorField
        (
            const fvPatch&,
            const DimensionedField<vector, volMesh>&,
            const dictionary&
        );

        //- Construct by mapping given
        //  contactFvPatchVectorField onto a new patch
        contactFvPatchVectorField
        (
            const contactFvPatchVectorField&,
            const fvPatch&,
            const DimensionedField<vector, volMesh>&,
            const fvPatchFieldMapper&
        );

        //- Construct as copy setting internal field reference
        contactFvPatchVectorField
        (
            const contactFvPatchVectorField&,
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
                new contactFvPatchVectorField(*this, iF)
            );
        }


    // Member functions

        // Access
        
            //- Interface pressure
            inline const scalarField& interfaceP() const
            {
                return interfaceP_;
            }      
        
            //- Interface pressure
            inline const vectorField& frictionTraction() const
            {
                return frictionTraction_;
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
            
        // Modify

            //- Update the pressure and traction
            virtual void updateTraction();

            //- Write
            virtual void write(Ostream&) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
