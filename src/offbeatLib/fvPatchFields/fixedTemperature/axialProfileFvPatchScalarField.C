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

#include "axialProfileFvPatchScalarField.H"
#include "scalarFieldFieldINew.H"
#include "addToRunTimeSelectionTable.H"
#include "volFields.H"

namespace Foam
{
 
//  * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //
 
axialProfileFvPatchScalarField::
axialProfileFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fixedTemperatureFvPatchScalarField(p, iF),
    zValues_(),
    profileData_(p.size(), 290),
    zMethod_(interpolateTableBase::interpolationMethodNames_["linear"]),
    table_(zValues_, profileData_, zMethod_),
    zRef_(),
    dict_()
{}

axialProfileFvPatchScalarField::
axialProfileFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const dictionary& dict,
    const bool valueRequired
)
:
    fixedTemperatureFvPatchScalarField(p, iF, dict, valueRequired),
    zValues_(dict.subDict("axialProfileDict").lookup("axialLocations")),
    profileData_(dict.subDict("axialProfileDict").lookup("data")),
    zMethod_(interpolateTableBase::interpolationMethodNames_[
        dict.subDict("axialProfileDict").lookupOrDefault<word>("axialInterpolationMethod", "linear")
    ]),
    table_(zValues_, profileData_, zMethod_),
    zRef_(),
    dict_(dict.subDict("axialProfileDict"))
{
    //- Face centers of the patch in the ref configuration
    const fvMesh& referenceMesh = 
    ( 
    patch().boundaryMesh().mesh().foundObject<fvMesh>("referenceMesh")
    ) ?
    patch().boundaryMesh().mesh().lookupObject<fvMesh>("referenceMesh")
    :
    patch().boundaryMesh().mesh();

    label patchID(patch().index());

//- Set main pin direction
    const globalOptions& globalOpt
    (
        patch().boundaryMesh().mesh().lookupObject<globalOptions>
        ("globalOptions")
    );

    vector pinDirection_ = (globalOpt.pinDirection());

    zRef_ = referenceMesh.boundaryMesh()[patchID].faceCentres() & pinDirection_;

    //- Loop over all the face centers of the boundary patch and update
    //  the imposed patch temperature field
    forAll(zRef_, i)
    {
        T_[i] = table_(zRef_[i]);
    }

    fixedTemperatureFvPatchScalarField::updateCoeffs();
 }
 
 
axialProfileFvPatchScalarField::
axialProfileFvPatchScalarField
(
    const axialProfileFvPatchScalarField& ptf,
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    fixedTemperatureFvPatchScalarField(ptf, p, iF, mapper),
    zValues_(ptf.zValues_),
    profileData_(ptf.profileData_),
    zMethod_(interpolateTableBase::interpolationMethodNames_["linear"]),
    table_(zValues_, profileData_, zMethod_),
    zRef_(ptf.zRef_),
    dict_()
{}
 
 
axialProfileFvPatchScalarField::
axialProfileFvPatchScalarField
(
    const axialProfileFvPatchScalarField& ptf,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fixedTemperatureFvPatchScalarField(ptf, iF),
    zValues_(ptf.zValues_),
    profileData_(ptf.profileData_),
    zMethod_(interpolateTableBase::interpolationMethodNames_["linear"]),
    table_(zValues_, profileData_, zMethod_),
    zRef_(ptf.zRef_),
    dict_()
{}
 
 
// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //
 

void Foam::axialProfileFvPatchScalarField::updateCoeffs()
{
    if (updated())
    {
        return;
    }

    fvPatchField<scalar>::updateCoeffs();
}
 
void Foam::axialProfileFvPatchScalarField::write(Ostream& os) const
{
    fixedTemperatureFvPatchScalarField::write(os);
#ifdef OPENFOAMFOUNDATION    
    writeEntry(os, "axialProfileDict", dict_);
#elif OPENFOAMESI
    os.writeEntry("axialProfileDict", dict_);
#endif    
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

makePatchTypeField
(
    fvPatchScalarField,
    axialProfileFvPatchScalarField
);

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam