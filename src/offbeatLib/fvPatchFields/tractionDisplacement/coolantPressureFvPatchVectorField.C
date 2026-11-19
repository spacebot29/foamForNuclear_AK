/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2011-2013 OpenFOAM Foundation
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

#include "coolantPressureFvPatchVectorField.H"
#include "addToRunTimeSelectionTable.H"
#include "volFields.H"
#include "mappedPatchBase.H"

#include "globalOptions.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

coolantPressureFvPatchVectorField::
coolantPressureFvPatchVectorField
(
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& iF
)
:
    tractionDisplacementFvPatchVectorField(p, iF),
    coolantPressure_(p.size(), 0.0),
    mappedPressure_(false),
    pName_("p")
{}


coolantPressureFvPatchVectorField::
coolantPressureFvPatchVectorField
(
    const coolantPressureFvPatchVectorField& tvtdpvf,
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    tractionDisplacementFvPatchVectorField(tvtdpvf, p, iF, mapper),
    coolantPressure_(tvtdpvf.coolantPressure_, mapper),
    mappedPressure_(tvtdpvf.mappedPressure_),
    pName_(tvtdpvf.pName_)
{
    // Deep copy of the table (autoPtr copy would take it from tvtdpvf)
    if (tvtdpvf.coolantPressureList_.valid())
    {
#ifdef OPENFOAMFOUNDATION
        coolantPressureList_.set
        (
            new Function1s::Table<scalar>(tvtdpvf.coolantPressureList_())
        );
#elif OPENFOAMESI
        coolantPressureList_.reset
        (
            new scalarTable(tvtdpvf.coolantPressureList_())
        );
#endif
    }
}


coolantPressureFvPatchVectorField::
coolantPressureFvPatchVectorField
(
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& iF,
    const dictionary& dict
)
:
    tractionDisplacementFvPatchVectorField(p, iF, dict, false),
    coolantPressure_(p.size(), 0),
    mappedPressure_(false),
    pName_("p")
{
    // Read fluid pressure (either list, fixed pressure, or mapped from neighbour)
    if(dict.found("coolantPressureList"))
    {

#ifdef OPENFOAMFOUNDATION            
            coolantPressureList_.set
            ( 
                new Function1s::Table<scalar>
                (
                    "coolantPressureList", dict.subDict("coolantPressureList")
                )
            );
#elif OPENFOAMESI
            word listCoeffsName = "coolantPressureList";
            if(dict.found("coolantPressureListCoeffs"))
            {
                listCoeffsName = "coolantPressureListCoeffs";
            }
            coolantPressureList_.reset
            ( 
                new scalarTable
                (
                    "coolantPressureList", dict.subDict(listCoeffsName)
                )
            );
#endif

        // Set pressure value
        coolantPressure_ = 
        coolantPressureList_->value
        (
            patch().boundaryMesh().mesh().time().timeToUserTime
            (
                this->db().time().value()
            )
        );
    }
    else if (dict.found("coolantPressure"))
    {
        coolantPressure_ = scalarField("coolantPressure", dict, p.size());
    }
    else if (dict.found("coolantPressureMap"))
    {
        mappedPressure_ = true;
        pName_ = dict.get<word>("coolantPressureMap");
    }
    else
    {
        FatalErrorInFunction() 
        << "coolantPressureFvPatchVectorField BC for " << patch().name() << " requires:" << nl
        << "- \"coolantPressureList\" or" << nl
        << "- \"coolantPressure\" or" << nl
        << "- \"coolantPressureMap\"" << abort(FatalError) << endl;
    }

    // Read initial pressure value if present (for accurate restart)
    if(dict.found("pressure"))
    {
        pressure_ = scalarField("pressure", dict, p.size());
    }
    else if (!mappedPressure_)
    {
        pressure_ = coolantPressure_;
    }
}


coolantPressureFvPatchVectorField::
coolantPressureFvPatchVectorField
(
    const coolantPressureFvPatchVectorField& tvtdpvf,
    const DimensionedField<vector, volMesh>& iF
)
:
    tractionDisplacementFvPatchVectorField(tvtdpvf, iF),
    coolantPressure_(tvtdpvf.coolantPressure_),
    mappedPressure_(tvtdpvf.mappedPressure_),
    pName_(tvtdpvf.pName_)
{
    // Deep copy of the table (autoPtr copy would take it from tvtdpvf)
    if (tvtdpvf.coolantPressureList_.valid())
    {
#ifdef OPENFOAMFOUNDATION
        coolantPressureList_.set
        (
            new Function1s::Table<scalar>(tvtdpvf.coolantPressureList_())
        );
#elif OPENFOAMESI
        coolantPressureList_.reset
        (
            new scalarTable(tvtdpvf.coolantPressureList_())
        );
#endif
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void coolantPressureFvPatchVectorField::autoMap
(
    const fvPatchFieldMapper& m
)
{
    tractionDisplacementFvPatchVectorField::autoMap(m);
#ifdef OPENFOAMFOUNDATION
    m(coolantPressure_, coolantPressure_);
#elif OPENFOAMESI
    coolantPressure_.autoMap(m);
#endif
}


void coolantPressureFvPatchVectorField::rmap
(
    const fvPatchVectorField& ptf,
    const labelList& addr
)
{
    tractionDisplacementFvPatchVectorField::rmap(ptf, addr);

    const coolantPressureFvPatchVectorField& cpptf =
        refCast<const coolantPressureFvPatchVectorField>(ptf);

    coolantPressure_.rmap(cpptf.coolantPressure_, addr);
}


void coolantPressureFvPatchVectorField::updateTraction()
{
    if (mappedPressure_)
    {
        // Get the mappedPatchBase from this patch
        const mappedPatchBase& mpp =
            refCast<const mappedPatchBase>(patch().patch());

        const polyMesh& nbrMesh = mpp.sampleMesh();
        const label nbrPatchID = mpp.samplePolyPatch().index();
        const fvPatch& nbrPatch =
            refCast<const fvMesh>(nbrMesh).boundary()[nbrPatchID];

        // Read p from the neighbour patch internal field
        scalarList pFluid =
            nbrPatch.lookupPatchField<volScalarField, scalar>(pName_)
            .patchInternalField();

        // Distribute values from fluid face ordering to solid face ordering
        mpp.distribute(pFluid);

        pressure_ = pFluid;
    }
    else
    {
        // Fluid pressure from table or fixed value
        if(coolantPressureList_.valid())
        {
            coolantPressure_ =
            coolantPressureList_->value
            (
                this->db().time().timeToUserTime
                (
                    this->db().time().value()
                )
            );
        }

        // Update total pressure
        pressure_ = coolantPressure_;
    }
}


void coolantPressureFvPatchVectorField::write(Ostream& os) const
{
    tractionDisplacementFvPatchVectorField::write(os);

    if (mappedPressure_)
    {
        os.writeKeyword("coolantPressureMap") << pName_ << token::END_STATEMENT << nl;
    }
    else if (coolantPressureList_.valid())
    {
        // os.writeKeyword("coolantPressureList") << nl;
        // os << token::BEGIN_BLOCK << nl;
#ifdef OPENFOAMFOUNDATION  
        coolantPressureList_->write(os);
#elif OPENFOAMESI
        coolantPressureList_->writeData(os);
#endif
        // os << token::END_BLOCK << nl;
    }
    else
    {
#ifdef OPENFOAMFOUNDATION  
        writeEntry<scalarField>(os, "coolantPressure", coolantPressure_);
#elif OPENFOAMESI
        coolantPressure_.writeEntry( "coolantPressure", os);
#endif 
    }
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

makePatchTypeField
(
    fvPatchVectorField,
    coolantPressureFvPatchVectorField
);

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
