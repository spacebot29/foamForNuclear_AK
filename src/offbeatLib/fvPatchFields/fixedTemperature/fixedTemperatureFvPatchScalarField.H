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
    Foam::fixedTemperatureFvPatchScalarField

Description
    Fixes the temperature on a patch to a constant value. Similar to OpenFOAM's
    fixedValue; base class of the OFFBEAT temperature profile conditions.
    With a corrosion model the value is the outer oxide surface temperature:
    the oxide resistance enters through the resistiveLayer condition on k.

    \par Documentation
        See fixedTemperatureFvPatchScalarField.yaml for full options reference.

SourceFiles
     fixedTemperatureFvPatchScalarField.C

\mainauthor
    E. Brunetto, A. Scolaro - EPFL (ECOLE POLYTECHNIQUE FEDERALE DE LAUSANNE, 
    Switzerland, Laboratory for Reactor Physics and Systems Behaviour)

\contribution
    C. Fiorina - EPFL\n
    I. Clifford - PSI (Paul Scherrer Institut, Switzerland)

\date 
    November 2021
 
\*---------------------------------------------------------------------------*/
 
#ifndef fixedTemperatureFvPatchScalarField_H
#define fixedTemperatureFvPatchScalarField_H
 
#include "fixedValueFvPatchField.H"
#include "axialProfile.H"
#include "InterpolateTables.H"

#include "primitiveFields.H"
#include "objectRegistry.H"
#include "fvMesh.H"
#include "volFields.H"
 
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
 
namespace Foam
{
 
/*---------------------------------------------------------------------------*\
        Class fixedTemperatureFvPatchScalarField Declaration
\*---------------------------------------------------------------------------*/
 
class fixedTemperatureFvPatchScalarField
:
    public fixedValueFvPatchField<scalar>
{
    // Private Data

protected:

    // Protected Data

        //- Temperature field imposed at the boundary
        mutable scalarField T_;

    // Protected Member Functions

        //- Impose T_ on the patch
        virtual void updateSurfaceTemperature();
 
public:
 
    //- Runtime type information
    TypeName("fixedTemperature");
 
 
    // Constructors
 
        //- Construct from patch and internal field
        fixedTemperatureFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&
        );
 
        //- Construct from patch, internal field and dictionary
        fixedTemperatureFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const dictionary&,
            const bool valueRequired=true
        );
 
        //- Construct by mapping the given fixedTemperatureFvPatchScalarField
        //  onto a new patch
        fixedTemperatureFvPatchScalarField
        (
            const fixedTemperatureFvPatchScalarField&,
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const fvPatchFieldMapper&
        );
 
 
        //- Copy constructor setting internal field reference
        fixedTemperatureFvPatchScalarField
        (
            const fixedTemperatureFvPatchScalarField&,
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
                new fixedTemperatureFvPatchScalarField(*this, iF)
            );
        }
              
    // Member Functions

        // Mapping functions

            //- Map (and resize as needed) from self given a mapping object
            //  Used to update fields following mesh topology change
            virtual void autoMap(const fvPatchFieldMapper&);

            //- Reverse map the given fvPatchField onto this fvPatchField
            //  Used to reconstruct fields
            virtual void rmap(const fvPatchField<scalar>&, const labelList&);

        // I-O

            //- Write
            virtual void write(Ostream&) const;
    
        // Evaluation functions
     
            //- Return the matrix diagonal coefficients corresponding to the
            //  evaluation of the value of this patchField with given weights
            virtual void updateCoeffs();
 };
 
 
 // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
 
 } // End namespace Foam
 
 // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
 
 
 // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
 
 #endif
 
 // ************************************************************************* //