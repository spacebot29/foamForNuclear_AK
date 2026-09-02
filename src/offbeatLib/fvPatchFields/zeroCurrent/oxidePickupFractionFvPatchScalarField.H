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
    Zero-current boundary condition for hydrogen transport, similar to
    hydrogenTransport but without the heat-of-transport term. Applies a
    hydrogen ingress flux from waterside corrosion using an explicit hydrogen
    pick-up fraction. An optional volume correction accounts for the growing
    oxide layer.

    Apply to the outer cladding surface; use zeroGradient for Ctot /
    Cpp fields.

    \par Documentation
        See oxidePickupFractionFvPatchScalarField.yaml for full options reference.

SourceFiles
    hydrogenTransportFvPatchScalarField.C

\mainauthor
    M. Reymond - EPFL (ECOLE POLYTECHNIQUE FEDERALE DE LAUSANNE,
    Switzerland, Laboratory for Reactor Physics and Systems Behaviour)

\contribution
    E. Brunnetto, A. Scolaro, C. Fiorina - EPFL

\date
    April 2023

\*---------------------------------------------------------------------------*/

#ifndef oxidePickupFractionFvPatchScalarField_H
#define oxidePickupFractionFvPatchScalarField_H

#include "hydrogenTransportFvPatchScalarField.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
        Class oxidePickupFractionFvPatchScalarField Declaration
\*---------------------------------------------------------------------------*/

class oxidePickupFractionFvPatchScalarField
:
    public hydrogenTransportFvPatchScalarField
{

    // Private Data

protected:

    // Protected Data

        //- Atomic mass of hydrogen
        const scalar MH_;

        //- Atomic mass of zirconium
        const scalar MZr_;

        //- Set true to apply a volumetric scaling
        bool volFactorFlag_;

        //- Cladding dimensions, used if volFactorFlag is true
        scalar rInner_;

        //- Cladding dimensions, used if volFactorFlag is true
        scalar rOuter_;

        //- Hydrogen pick up fraction
        scalar pickupFrac_;

public:

    //- Runtime type information
    TypeName("oxidePickupFraction");


    // Constructors

        //- Construct from patch and internal field
        oxidePickupFractionFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&
        );

        //- Construct from patch, internal field and dictionary
        oxidePickupFractionFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const dictionary&
        );

        //- Construct by mapping given
        //  zeroCurrentHDiffusion onto a new patch
        oxidePickupFractionFvPatchScalarField
        (
            const oxidePickupFractionFvPatchScalarField&,
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const fvPatchFieldMapper&
        );

        //- Construct as copy setting internal field reference
        oxidePickupFractionFvPatchScalarField
        (
            const oxidePickupFractionFvPatchScalarField&,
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
                new oxidePickupFractionFvPatchScalarField
                (
                    *this,
                    iF
                )
            );
        }

    // Member functions

        // Access

        // Mapping functions

            //- Map (and resize as needed) from self given a mapping object
            virtual void autoMap(const fvPatchFieldMapper&);

            //- Reverse map the given fvPatchField onto this fvPatchField
            virtual void rmap(const fvPatchScalarField&, const labelList&);


        //- Set the gradient
        virtual void updateCoeffs();

        //- Write
        virtual void write(Ostream&) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
