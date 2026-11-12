/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright held by original author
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

Notes
    Split convective / radiative sink temperatures.

    Surface energy balance (heat leaving the surface):
        q = H*(Tw - T0conv) + eps*sig*(Tw^4 - T0rad^4)
    Linearise the radiative term about the RADIATIVE sink T0rad:
        eps*sig*(Tw^4 - T0rad^4) = hRad*(Tw - T0rad),
        hRad = eps*sig*(Tw^2 + T0rad^2)*(Tw + T0rad)
    Total loss = alphaN*(Tw - T0eff), with
        alphaN = H + hRad
        T0eff  = (H*T0conv + hRad*T0rad) / alphaN         (flux-weighted)
    Balancing with conduction alphaP*(Tint - Tw) gives the mixed value
        Tw = alpha_*Tint + (1 - alpha_)*T0eff,  alpha_ = alphaP/(alphaP+alphaN)
    which reduces to the classic single-sink form when T0conv == T0rad.

\*---------------------------------------------------------------------------*/

#include "timeDependentRadiativeConvectiveSinkFvPatchScalarField.H"
#include "addToRunTimeSelectionTable.H"
#include "fvPatchFieldMapper.H"
#include "volFields.H"
#include "surfaceFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * * * //

scalar timeDependentRadiativeConvectiveSinkFvPatchScalarField::userTime() const
{
    return patch().boundaryMesh().mesh().time().timeToUserTime
    (
        this->db().time().value()
    );
}


void timeDependentRadiativeConvectiveSinkFvPatchScalarField::updateSeries()
{
    const scalar t = userTime();

    if (alphaSeries_.valid())
    {
        H_ = alphaSeries_->value(t);
    }
    if (emissivitySeries_.valid())
    {
        emissivity_ = emissivitySeries_->value(t);
    }
    if (T0convSeries_.valid())
    {
        T0conv_ = T0convSeries_->value(t);
    }
    if (T0radSeries_.valid())
    {
        T0rad_ = T0radSeries_->value(t);
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

timeDependentRadiativeConvectiveSinkFvPatchScalarField::
timeDependentRadiativeConvectiveSinkFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fvPatchField<scalar>(p, iF),
    H_(p.size(), 0.0),
    emissivity_(p.size(), 0.0),
    T0conv_(p.size(), 0.0),
    T0rad_(p.size(), 0.0),
    T0eff_(p.size(), 0.0),
    kappaName_("k"),
    alpha_(p.size(), 0.0),
    alphaSeries_(),
    emissivitySeries_(),
    T0convSeries_(),
    T0radSeries_()
{}


timeDependentRadiativeConvectiveSinkFvPatchScalarField::
timeDependentRadiativeConvectiveSinkFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const dictionary& dict
)
:
    fvPatchField<scalar>(p, iF),
    H_(p.size(), 0.0),
    emissivity_(p.size(), 0.0),
    T0conv_(p.size(), 0.0),
    T0rad_(p.size(), 0.0),
    T0eff_(p.size(), 0.0),
    kappaName_(dict.lookupOrDefault<word>("kappa", "k")),
    alpha_(p.size(), 0.0),
    alphaSeries_(),
    emissivitySeries_(),
    T0convSeries_(),
    T0radSeries_()
{
    // ---- convective HTC: series or static field ----
    if (dict.found("alphaSeries"))
    {
#ifdef OPENFOAMFOUNDATION
        alphaSeries_.set(new Table("alphaSeries", dict.subDict("alphaSeries")));
#elif OPENFOAMESI
        alphaSeries_.reset(new Table("alphaSeries", dict.subDict("alphaSeries")));
#endif
    }
    else
    {
        H_ = scalarField("alpha", dict, p.size());
    }

    // ---- emissivity: series or static field ----
    if (dict.found("emissivitySeries"))
    {
#ifdef OPENFOAMFOUNDATION
        emissivitySeries_.set
        (
            new Table("emissivitySeries", dict.subDict("emissivitySeries"))
        );
#elif OPENFOAMESI
        emissivitySeries_.reset
        (
            new Table("emissivitySeries", dict.subDict("emissivitySeries"))
        );
#endif
    }
    else
    {
        emissivity_ = scalarField("emissivity", dict, p.size());
    }

    // ---- convective sink (gas): T0convection[Series], else shared T0[Series] ----
    if (dict.found("T0convectionSeries"))
    {
#ifdef OPENFOAMFOUNDATION
        T0convSeries_.set
        (
            new Table("T0convectionSeries", dict.subDict("T0convectionSeries"))
        );
#elif OPENFOAMESI
        T0convSeries_.reset
        (
            new Table("T0convectionSeries", dict.subDict("T0convectionSeries"))
        );
#endif
    }
    else if (dict.found("T0convection"))
    {
        T0conv_ = scalarField("T0convection", dict, p.size());
    }
    else if (dict.found("T0Series"))
    {
#ifdef OPENFOAMFOUNDATION
        T0convSeries_.set(new Table("T0Series", dict.subDict("T0Series")));
#elif OPENFOAMESI
        T0convSeries_.reset(new Table("T0Series", dict.subDict("T0Series")));
#endif
    }
    else
    {
        T0conv_ = scalarField("T0", dict, p.size());
    }

    // ---- radiative sink (wall): T0radiation[Series], else shared T0[Series] ----
    if (dict.found("T0radiationSeries"))
    {
#ifdef OPENFOAMFOUNDATION
        T0radSeries_.set
        (
            new Table("T0radiationSeries", dict.subDict("T0radiationSeries"))
        );
#elif OPENFOAMESI
        T0radSeries_.reset
        (
            new Table("T0radiationSeries", dict.subDict("T0radiationSeries"))
        );
#endif
    }
    else if (dict.found("T0radiation"))
    {
        T0rad_ = scalarField("T0radiation", dict, p.size());
    }
    else if (dict.found("T0Series"))
    {
#ifdef OPENFOAMFOUNDATION
        T0radSeries_.set(new Table("T0Series", dict.subDict("T0Series")));
#elif OPENFOAMESI
        T0radSeries_.reset(new Table("T0Series", dict.subDict("T0Series")));
#endif
    }
    else
    {
        T0rad_ = scalarField("T0", dict, p.size());
    }

    // Initialise series-driven fields at the current time
    updateSeries();

    if (dict.found("value"))
    {
        fvPatchField<scalar>::operator=
        (
            scalarField("value", dict, p.size())
        );
    }
}


timeDependentRadiativeConvectiveSinkFvPatchScalarField::
timeDependentRadiativeConvectiveSinkFvPatchScalarField
(
    const timeDependentRadiativeConvectiveSinkFvPatchScalarField& ptf,
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const fvPatchFieldMapper& mapper,
    const bool mappingRequired
)
:
    fvPatchField<scalar>(ptf, p, iF, mapper),
    H_(p.size()),
    emissivity_(p.size()),
    T0conv_(p.size()),
    T0rad_(p.size()),
    T0eff_(p.size()),
    kappaName_(ptf.kappaName_),
    alpha_(p.size()),
    alphaSeries_(),
    emissivitySeries_(),
    T0convSeries_(),
    T0radSeries_()
{
     if (mappingRequired)
     {
         if (mapper.hasUnmapped())
         {
             H_ = 0.0;
             emissivity_ = 0.0;
             T0conv_ = 0.0;
             T0rad_ = 0.0;
             T0eff_ = 0.0;
             alpha_ = 0.0;
         }

    #ifdef OPENFOAMFOUNDATION
        mapper(H_, H_);
        mapper(emissivity_, emissivity_);
        mapper(T0conv_, T0conv_);
        mapper(T0rad_, T0rad_);
        mapper(T0eff_, T0eff_);
        mapper(alpha_, alpha_);
    #elif OPENFOAMESI
        H_.autoMap(mapper);
        emissivity_.autoMap(mapper);
        T0conv_.autoMap(mapper);
        T0rad_.autoMap(mapper);
        T0eff_.autoMap(mapper);
        alpha_.autoMap(mapper);
    #endif
    }
}


timeDependentRadiativeConvectiveSinkFvPatchScalarField::
timeDependentRadiativeConvectiveSinkFvPatchScalarField
(
    const timeDependentRadiativeConvectiveSinkFvPatchScalarField& tppsf,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fvPatchField<scalar>(tppsf, iF),
    H_(tppsf.H_),
    emissivity_(tppsf.emissivity_),
    T0conv_(tppsf.T0conv_),
    T0rad_(tppsf.T0rad_),
    T0eff_(tppsf.T0eff_),
    kappaName_(tppsf.kappaName_),
    alpha_(tppsf.alpha_),
    alphaSeries_(),
    emissivitySeries_(),
    T0convSeries_(),
    T0radSeries_()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void timeDependentRadiativeConvectiveSinkFvPatchScalarField::autoMap
(
    const fvPatchFieldMapper& m
)
{
    fvPatchField<scalar>::autoMap(m);
#ifdef OPENFOAMFOUNDATION
    m(H_, H_);
    m(emissivity_, emissivity_);
    m(T0conv_, T0conv_);
    m(T0rad_, T0rad_);
    m(T0eff_, T0eff_);
    m(alpha_, alpha_);
#elif OPENFOAMESI
    H_.autoMap(m);
    emissivity_.autoMap(m);
    T0conv_.autoMap(m);
    T0rad_.autoMap(m);
    T0eff_.autoMap(m);
    alpha_.autoMap(m);
#endif
}


void timeDependentRadiativeConvectiveSinkFvPatchScalarField::rmap
(
    const fvPatchScalarField& ptf,
    const labelList& addr
)
{
    fvPatchField<scalar>::rmap(ptf, addr);

    const timeDependentRadiativeConvectiveSinkFvPatchScalarField& dmptf =
        refCast<const timeDependentRadiativeConvectiveSinkFvPatchScalarField>
        (
            ptf
        );

    H_.rmap(dmptf.H_, addr);
    emissivity_.rmap(dmptf.emissivity_, addr);
    T0conv_.rmap(dmptf.T0conv_, addr);
    T0rad_.rmap(dmptf.T0rad_, addr);
    T0eff_.rmap(dmptf.T0eff_, addr);
    alpha_.rmap(dmptf.alpha_, addr);
}


void timeDependentRadiativeConvectiveSinkFvPatchScalarField::updateCoeffs()
{
    if (this->updated())
    {
        return;
    }

    // Refresh the time-dependent parameters (if given as series)
    updateSeries();

    const fvMesh& mesh = patch().boundaryMesh().mesh();
    const scalarField& Tb = *this;
    const fvPatch& patch = this->patch();
    const scalarField& deltaCoeffs = patch.deltaCoeffs();

    // Linearised radiative HTC about the RADIATIVE sink (wall)
    scalarField hRad =
        5.67e-8*emissivity_*(Tb*Tb + T0rad_*T0rad_)*(Tb + T0rad_);

    // Total surface transfer coefficient and flux-weighted effective sink
    scalarField alphaN = H_ + hRad;
    T0eff_ = (H_*T0conv_ + hRad*T0rad_) / (alphaN + VSMALL);

    if (mesh.foundObject<volTensorField>(kappaName_))
    {
        const fvPatchField<tensor>& k =
            patch.lookupPatchField<volTensorField, tensor>
            (
                kappaName_
            );

        vectorField n = (patch.Sf() / patch.magSf());
        scalarField alphaP = ((n & k) & n)*deltaCoeffs;

        alpha_ = alphaP / (alphaP + alphaN);
    }
    else
    {
        const fvPatchField<scalar>& k =
            patch.lookupPatchField<volScalarField, scalar>
            (
                kappaName_
            );

        scalarField alphaP = k*deltaCoeffs;

        alpha_ = alphaP / (alphaP + alphaN);
    }

    fvPatchField<scalar>::updateCoeffs();
}


void timeDependentRadiativeConvectiveSinkFvPatchScalarField::evaluate
(
    const Pstream::commsTypes commsType
)
{
    if (!this->updated())
    {
        this->updateCoeffs();
    }

    fvPatchField<scalar>::operator=(
            alpha_*patchInternalField() + (1-alpha_)*T0eff_
    );

    fvPatchField<scalar>::evaluate();
}


tmp<Field<scalar> >
timeDependentRadiativeConvectiveSinkFvPatchScalarField::valueInternalCoeffs
(
    const tmp<scalarField>&
) const
{
    return tmp<scalarField>(new scalarField(alpha_));
}


tmp<Field<scalar> >
timeDependentRadiativeConvectiveSinkFvPatchScalarField::valueBoundaryCoeffs
(
    const tmp<scalarField>&
) const
{
    return (1-alpha_)*T0eff_;
}


tmp<Field<scalar> >
timeDependentRadiativeConvectiveSinkFvPatchScalarField::
gradientInternalCoeffs() const
{
    const scalarField& deltaCoeffs = patch().deltaCoeffs();

    return (alpha_-1)*deltaCoeffs;
}


tmp<Field<scalar> >
timeDependentRadiativeConvectiveSinkFvPatchScalarField::
gradientBoundaryCoeffs() const
{
    const scalarField& deltaCoeffs = patch().deltaCoeffs();

    return (1-alpha_)*deltaCoeffs*T0eff_;
}


void timeDependentRadiativeConvectiveSinkFvPatchScalarField::write
(
    Ostream& os
) const
{
    fvPatchScalarField::write(os);

#ifdef OPENFOAMFOUNDATION
    writeEntryIfDifferent<word>(os, "kappa", "k", kappaName_);
#elif OPENFOAMESI
    os.writeEntryIfDifferent<word>("kappa", "k", kappaName_);
#endif

    // ---- convective HTC ----
    if (alphaSeries_.valid())
    {
        os.writeKeyword("alphaSeries") << nl;
        os << token::BEGIN_BLOCK << nl;
#ifdef OPENFOAMFOUNDATION
        alphaSeries_->write(os);
#elif OPENFOAMESI
        alphaSeries_->writeData(os);
#endif
        os << token::END_BLOCK << nl;
    }
    else
    {
#ifdef OPENFOAMFOUNDATION
        writeEntry(os, "alpha", H_);
#elif OPENFOAMESI
        H_.writeEntry("alpha", os);
#endif
    }

    // ---- emissivity ----
    if (emissivitySeries_.valid())
    {
        os.writeKeyword("emissivitySeries") << nl;
        os << token::BEGIN_BLOCK << nl;
#ifdef OPENFOAMFOUNDATION
        emissivitySeries_->write(os);
#elif OPENFOAMESI
        emissivitySeries_->writeData(os);
#endif
        os << token::END_BLOCK << nl;
    }
    else
    {
#ifdef OPENFOAMFOUNDATION
        writeEntry(os, "emissivity", emissivity_);
#elif OPENFOAMESI
        emissivity_.writeEntry("emissivity", os);
#endif
    }

    // ---- convective sink (gas) ----
    if (T0convSeries_.valid())
    {
        os.writeKeyword("T0convectionSeries") << nl;
        os << token::BEGIN_BLOCK << nl;
#ifdef OPENFOAMFOUNDATION
        T0convSeries_->write(os);
#elif OPENFOAMESI
        T0convSeries_->writeData(os);
#endif
        os << token::END_BLOCK << nl;
    }
    else
    {
#ifdef OPENFOAMFOUNDATION
        writeEntry(os, "T0convection", T0conv_);
#elif OPENFOAMESI
        T0conv_.writeEntry("T0convection", os);
#endif
    }

    // ---- radiative sink (wall) ----
    if (T0radSeries_.valid())
    {
        os.writeKeyword("T0radiationSeries") << nl;
        os << token::BEGIN_BLOCK << nl;
#ifdef OPENFOAMFOUNDATION
        T0radSeries_->write(os);
#elif OPENFOAMESI
        T0radSeries_->writeData(os);
#endif
        os << token::END_BLOCK << nl;
    }
    else
    {
#ifdef OPENFOAMFOUNDATION
        writeEntry(os, "T0radiation", T0rad_);
#elif OPENFOAMESI
        T0rad_.writeEntry("T0radiation", os);
#endif
    }

#ifdef OPENFOAMFOUNDATION
    writeEntry(os, "value", *this);
#elif OPENFOAMESI
    this->writeEntry("value", os);
#endif
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

makePatchTypeField
(
    fvPatchScalarField,
    timeDependentRadiativeConvectiveSinkFvPatchScalarField
);

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
