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

\*---------------------------------------------------------------------------*/

#include "fixedTemperatureFvPatchScalarField.H"
#include "scalarFieldFieldINew.H"
#include "addToRunTimeSelectionTable.H"
#include "volFields.H"

namespace Foam
{
 
//* * * * * * * * * * * * * Protected member functions  * * * * * * * * * * *//
 
void Foam::fixedTemperatureFvPatchScalarField::updateSurfaceTemperature()
{
    // The oxide layer resistance, if any, is accounted for by the
    // resistiveLayer condition that the corrosion model sets on k
    fvPatchField<scalar>::operator==(T_);
}


//  * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * //
 
fixedTemperatureFvPatchScalarField::fixedTemperatureFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fixedValueFvPatchField<scalar>(p, iF),
    T_(*this)
{}

fixedTemperatureFvPatchScalarField::fixedTemperatureFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const dictionary& dict,
    const bool valueRequired
)
:
    fixedValueFvPatchField<scalar>(p, iF, dict, false),
    T_(*this)
{
    if (dict.found("materialOxideInterfaceTemperature"))
    {
        WarningInFunction
            << "Keyword 'materialOxideInterfaceTemperature' on patch "
            << p.name() << " is deprecated and ignored: the oxide layer "
            << "resistance is accounted for by the resistiveLayer condition "
            << "on k set by the corrosion model." << endl;
    }

    if (valueRequired)
    {
        T_ = scalarField("value", dict, p.size());
        fvPatchField<scalar>::operator==(T_);
    }
}


fixedTemperatureFvPatchScalarField::fixedTemperatureFvPatchScalarField
(
    const fixedTemperatureFvPatchScalarField& ptf,
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    fixedValueFvPatchField<scalar>(ptf, p, iF, mapper),
    T_(mapper(ptf.T_))
{}
 
 
fixedTemperatureFvPatchScalarField::
fixedTemperatureFvPatchScalarField
(
    const fixedTemperatureFvPatchScalarField& ptf,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fixedValueFvPatchField<scalar>(ptf, iF),
    T_(ptf.T_)
{}
 

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //


void Foam::fixedTemperatureFvPatchScalarField::autoMap
(
    const fvPatchFieldMapper& m
)
{
    fixedValueFvPatchField<scalar>::autoMap(m);
    
#ifdef OPENFOAMFOUNDATION
    m(T_, T_);
#elif OPENFOAMESI
    T_.autoMap(m);
#endif
}


void Foam::fixedTemperatureFvPatchScalarField::rmap
(
    const fvPatchField<scalar>& ptf,
    const labelList& addr
)
{
    fixedValueFvPatchField<scalar>::rmap(ptf, addr);

    const fixedTemperatureFvPatchScalarField& mptf =
     refCast<const fixedTemperatureFvPatchScalarField>(ptf);

    T_.rmap(mptf.T_, addr);
}


void Foam::fixedTemperatureFvPatchScalarField::updateCoeffs()
{
    if (updated())
    {
        return;
    }

    updateSurfaceTemperature();

    fvPatchField<scalar>::updateCoeffs();
}


void Foam::fixedTemperatureFvPatchScalarField::write(Ostream& os) const
{
    fvPatchScalarField::write(os);
    #ifdef OPENFOAMFOUNDATION
    writeEntry(os, "value", T_);
    #elif OPENFOAMESI
    T_.writeEntry("value", os);
    #endif
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

makePatchTypeField
(
    fvPatchScalarField,
    fixedTemperatureFvPatchScalarField
);

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam