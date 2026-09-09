/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Copyright (C) 2011-2023 OpenFOAM Foundation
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
    Foam::regionCoupledTemperatureFvPatchScalarField

Description
    Mixed boundary condition for temperature coupling between two regions in a
    conjugate heat transfer (CHT) simulation. Enforces both continuity of
    temperature and conservation of heat flux across the interface by combining
    a reference value (neighbour temperature) and a gradient condition
    (derived from the neighbour conductivity):

    * refValue = neighbour temperature.
    * refGradient = q_s / \kappa.
    * valueFraction = \kappa_\text{nbr} \delta_\text{nbr}^{-1} / (\kappa_\text{nbr} \delta_\text{nbr}^{-1} + \kappa \delta^{-1}).

    Requires an underlying mappedWall or regionCoupledOFFBEAT fvPatch.

    \par Documentation
        See regionCoupledTemperatureFvPatchScalarField.yaml for full options reference.

SourceFiles
    regionCoupledTemperatureFvPatchScalarField.C

\*---------------------------------------------------------------------------*/

#ifndef regionCoupledTemperatureFvPatchScalarField_H
#define regionCoupledTemperatureFvPatchScalarField_H

#include "mixedFvPatchFields.H"
#include "scalarField.H"
#ifdef OPENFOAMFOUNDATION
#include "thermophysicalTransportModel.H"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
            Class regionCoupledTemperatureFvPatchScalarField Declaration
\*---------------------------------------------------------------------------*/

class regionCoupledTemperatureFvPatchScalarField
:
    public mixedFvPatchScalarField
{
    // Private Data

        //- Name of field on the neighbour region
        const word TnbrName_;

        //- Name of effective thermal conductivity field
        const word kappaName_;
        
        //- Flag to enable of disable the coupling
        bool enabled_;
        
    // Protected Functions
    
        //- Return the effective conductivity
        tmp<scalarField> kappa() const;
        
public:

    //- Runtime type information
    TypeName("regionCoupledTemperature");


    // Constructors

        //- Construct from patch and internal field
        regionCoupledTemperatureFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&
        );
        
        //- Construct from patch, internal field and dictionary
        regionCoupledTemperatureFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const dictionary&
        );

        //- Construct by mapping given
        //  regionCoupledTemperatureFvPatchScalarField onto a
        //  new patch
        regionCoupledTemperatureFvPatchScalarField
        (
            const regionCoupledTemperatureFvPatchScalarField&,
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const fvPatchFieldMapper&
        );

        //- Construct as copy setting internal field reference
        regionCoupledTemperatureFvPatchScalarField
        (
            const regionCoupledTemperatureFvPatchScalarField&,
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
                new regionCoupledTemperatureFvPatchScalarField
                (
                    *this,
                    iF
                )
            );
        }

    // Member Functions

        //- Return the thermophysical transport model
        const thermophysicalTransportModel& thermo() const;

        //- Is the coupling enabled
        inline bool enabled() const
        {
            return enabled_;
        }
        
        //- Enabled the coupled solution on this patchField
        inline void enable()
        {
            enabled_ = true;
        }
        
        //- Disable the coupled solution on this patchField
        inline void disable()
        {
            enabled_ = false;
        }
        
        //- Update the coefficients associated with the patch field
        virtual void updateCoeffs();

        //- Write
        virtual void write(Ostream&) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
