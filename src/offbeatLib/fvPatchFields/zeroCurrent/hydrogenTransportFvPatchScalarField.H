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
    Foam::hydrogenTransportFvPatchScalarField

Description
    Zero-current boundary condition for the dissolved hydrogen concentration
    field Css. By default imposes zero hydrogen flux. When hydrogen
    pick-up from waterside corrosion is activated (HPickUp true), adds an
    inward flux proportional to the corrosion rate. An optional volume-factor
    correction accounts for the reduced metal volume as the oxide layer grows.

    Apply to the outer cladding surface only; use zeroGradient for
    Ctot / Cpp fields.

    \par Documentation
        See hydrogenTransportFvPatchScalarField.yaml for full options reference.

SourceFiles
    hydrogenTransportFvPatchScalarField.C

\mainauthor
    M. Reymond - EPFL (ECOLE POLYTECHNIQUE FEDERALE DE LAUSANNE, 
    Switzerland, Laboratory for Reactor Physics and Systems Behaviour)

\contribution
    I. Clifford - PSI
    E. Brunnetto, A. Scolaro, C. Fiorina - EPFL

\date 
    April 2023

\*---------------------------------------------------------------------------*/

#ifndef hydrogenTransportFvPatchScalarField_H
#define hydrogenTransportFvPatchScalarField_H

#include "fvPatchFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
        Class hydrogenTransportFvPatchScalarField Declaration
\*---------------------------------------------------------------------------*/

class hydrogenTransportFvPatchScalarField
:
    public fvPatchScalarField
{
    // Private Data
            
protected:

    // Protected Data
    
        //- Constant hydrogen ingress rate
        scalarField ingressRate_;
        
        //- Soret and/or stress-driven diffusion fluxes
        scalarField phi_;
        
        //- DH*deltaCoeffs
        scalarField deltaCoeffsD_;

    // Protected Member Functions

        //- 1/(deltaCoeffsD + phi); 0 where no flux crosses the face (DH = 0)
        tmp<scalarField> rDenom() const;

public:

    //- Runtime type information
    TypeName("hydrogenTransport");


    // Constructors

        //- Construct from patch and internal field
        hydrogenTransportFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&
        );

        //- Construct from patch, internal field and dictionary
        hydrogenTransportFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const dictionary&
        );

        //- Construct by mapping given
        //  zeroCurrentHDiffusion onto a new patch
        hydrogenTransportFvPatchScalarField
        (
            const hydrogenTransportFvPatchScalarField&,
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const fvPatchFieldMapper&
        );

        //- Construct as copy setting internal field reference
        hydrogenTransportFvPatchScalarField
        (
            const hydrogenTransportFvPatchScalarField&,
            const DimensionedField<scalar, volMesh>&
        );

        //- Construct and return a clone setting internal field reference
        virtual tmp<fvPatchScalarField> clone
        (
            const DimensionedField<scalar, volMesh>& iF
        ) const
        {
            return tmp<fvPatchScalarField>
            (
                new hydrogenTransportFvPatchScalarField
                (
                    *this,
                    iF
                )
            );
        }

    // Member functions

        // Access
        
        //- Return true if this patch field fixes a value.
        //  Needed to check if a level has to be specified while solving
        //  Poissons equations.
        virtual bool fixesValue() const
        {
            return true;
        }

        // Mapping functions

            //- Map (and resize as needed) from self given a mapping object
            virtual void autoMap(const fvPatchFieldMapper&);

            //- Reverse map the given fvPatchField onto this fvPatchField
            virtual void rmap(const fvPatchScalarField&, const labelList&);


        //- Update
        virtual void updateCoeffs();

        //- Evaluate the patch field
        virtual void evaluate
        (
            const Pstream::commsTypes commsType=Pstream::commsTypes::blocking
        );

        //- Return the matrix diagonal coefficients corresponding to the evaluation of the value of this patchField
        virtual tmp<Field<scalar> > valueInternalCoeffs
        (
            const tmp<scalarField>&
        ) const;

        //- Return the matrix source coefficients corresponding to the evaluation of the value of this patchField,
        virtual tmp<Field<scalar> > valueBoundaryCoeffs
        (
            const tmp<scalarField>&
        ) const;

        //- Return the matrix diagonal coefficients corresponding to the evaluation of the gradient of this patchField
        virtual tmp<Field<scalar> > gradientInternalCoeffs() const;

        //- Return the matrix source coefficients corresponding to the evaluation of the gradient of this patchField
        virtual tmp<Field<scalar> > gradientBoundaryCoeffs() const;
        
        //- Write
        virtual void write(Ostream&) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
