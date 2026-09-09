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
    Foam::fuelRodGapFalconFvPatchScalarField

Description
    Coupled temperature BC for a standard nuclear fuel-rod gap (pellet–cladding
    gap), using the FALCON gap-conductance formulation. The total gap
    conductance h is computed dynamically as:

    .. math::

       h = h_\text{gas} + h_\text{rad} + h_\text{contact}

    where h_gas uses FALCON-style open/closed effective gap-width limits,
    and h_contact uses a temperature-dependent Meyer hardness (Peggs &
    Godin / MATPROv11) with a FALCON-style contact-pressure exponent scheme,
    as an alternative to the FRAPCON-based fuelRodGap boundary condition.

    Must be applied symmetrically to a pair of regionCoupledOFFBEAT patches.

    \par Documentation
        See fuelRodGapFalconFvPatchScalarField.yaml for full options reference.

SourceFiles
    fuelRodGapFalconFvPatchScalarField.C

\mainauthor
    A. Scolaro - EPFL (ECOLE POLYTECHNIQUE FEDERALE DE LAUSANNE,
    Switzerland, Laboratory for Reactor Physics and Systems Behaviour)

\date
    August 2026

\*---------------------------------------------------------------------------*/

#ifndef fuelRodGapFalconFvPatchScalarField_H
#define fuelRodGapFalconFvPatchScalarField_H

#include "resistiveGapFvPatchScalarField.H"
#include "userParameters.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
             Class fuelRodGapFalconFvPatchScalarField Declaration
\*---------------------------------------------------------------------------*/

class fuelRodGapFalconFvPatchScalarField
:
    public resistiveGapFvPatchScalarField
{
    // Private data

        //- Gap width [m]
        mutable scalarField gapWidth_;

        //- Gap conductance
        mutable scalarField hGap_;

        //- Surface roughness [m]
        scalarField R_;

        //- Name of emissivity field
        word emissivityName_;

        //- Name of gap gas model
        word gapGasModelName_;

        //- Relaxation factor for hGap
        scalar relax_;

    // Private functions


    // Scaling parameters for UQ and SA

        //- Group name for parameter definition
        declareNameWithVirtual(fuelRodGapFalconFvPatchScalarField, group_, group);

        //- Densification strain scaling factor [-]
        declareParameterWithVirtual(fuelRodGapFalconFvPatchScalarField,
            F_hGas_, F_hGas);
        declareParameterWithVirtual(fuelRodGapFalconFvPatchScalarField,
            F_hRad_, F_hRad);
        declareParameterWithVirtual(fuelRodGapFalconFvPatchScalarField,
            F_hContact_, F_hContact);

        //- Densification strain offset [-]
        declareParameterWithVirtual(fuelRodGapFalconFvPatchScalarField,
            delta_hGas_, delta_hGas);
        declareParameterWithVirtual(fuelRodGapFalconFvPatchScalarField,
            delta_hRad_, delta_hRad);
        declareParameterWithVirtual(fuelRodGapFalconFvPatchScalarField,
            delta_hContact_, delta_hContact);

protected:

    // Protected functions

            //- Return the neighbour patchField
            inline const fuelRodGapFalconFvPatchScalarField& neighbour() const
            {
                return refCast<const fuelRodGapFalconFvPatchScalarField>
                (
                    regionCoupledPatch_.neighbFvPatch().lookupPatchField
                    <volScalarField, scalar>
                    (
                        internalField().name()
                    )
                );
            }

            //- Return the gap width
            tmp<scalarField> gapWidth() const;

            //- Return the interface conductance
            tmp<scalarField> hGap() const;

public:

    //- Runtime type information
    TypeName("fuelRodGapFalcon");


    // Constructors

        //- Construct from patch and internal field
        fuelRodGapFalconFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&
        );

        //- Construct from patch, internal field and dictionary
        fuelRodGapFalconFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const dictionary&
        );

        //- Construct by mapping given fuelRodGapFalconFvPatchScalarField
        // onto a new patch
        fuelRodGapFalconFvPatchScalarField
        (
            const fuelRodGapFalconFvPatchScalarField&,
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const fvPatchFieldMapper&
        );

        //- Construct as copy setting internal field reference
        fuelRodGapFalconFvPatchScalarField
        (
            const fuelRodGapFalconFvPatchScalarField&,
            const DimensionedField<scalar, volMesh>&
        );

        //- Construct and return a clone setting internal field reference
        virtual tmp<fvPatchField<scalar> > clone
        (
            const DimensionedField<scalar, volMesh>& iF
        ) const
        {
            return tmp<fvPatchField<scalar> >
            (
                new fuelRodGapFalconFvPatchScalarField(*this, iF)
            );
        }


    //- Destructor
    virtual ~fuelRodGapFalconFvPatchScalarField()
    {}


    // Member functions

        // Access

            //- Return the surface roughness
            inline const scalarField& R() const
            {
                return R_;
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
                const fvPatchScalarField&,
                const labelList&
            );

        // Evaluation functions

            //- Update the coefficients associated with the patch field
            //  Sets Updated to true
            virtual void updateCoeffs();

        //- Write
        virtual void write(Ostream&) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
