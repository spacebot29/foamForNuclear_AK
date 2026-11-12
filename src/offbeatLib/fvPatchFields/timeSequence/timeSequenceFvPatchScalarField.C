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

\*---------------------------------------------------------------------------*/

#include "timeSequenceFvPatchScalarField.H"
#include "addToRunTimeSelectionTable.H"
#include "fvPatchFieldMapper.H"
#include "volFields.H"
#include "fvMatrix.H"

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

// stages ( name { until t; bc { ... } } ... ): read as a list of dictionary
// entries, in the order given (same construct as the 'regions' list of
// setFieldsDict).
void Foam::timeSequenceFvPatchScalarField::readStages
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const dictionary& dict
)
{
    const PtrList<entry> sl(dict.lookup("stages"));
    const label n = sl.size();
    if (n < 2)
    {
        FatalIOErrorInFunction(dict)
            << "timeSequence on patch " << p.name() << ": 'stages' must"
            << " declare at least two stages (got " << n << ")."
            << exit(FatalIOError);
    }
    names_.setSize(n);
    until_.setSize(n);
    stages_.setSize(n);
    forAll(sl, k)
    {
        if (!sl[k].isDict())
        {
            FatalIOErrorInFunction(dict)
                << "timeSequence on patch " << p.name() << ": stage " << k
                << " is not 'name { until t; bc { ... } }'." << exit(FatalIOError);
        }
        const dictionary& d = sl[k].dict();
        names_[k] = sl[k].keyword();
        const bool last = (k == n - 1);
        if (!last && !d.found("until"))
        {
            FatalIOErrorInFunction(d)
                << "timeSequence on patch " << p.name() << ": stage "
                << names_[k] << " needs 'until' (only the last stage has none)."
                << exit(FatalIOError);
        }
        if (last && d.found("until"))
        {
            FatalIOErrorInFunction(d)
                << "timeSequence on patch " << p.name() << ": the last stage ("
                << names_[k] << ") must not have 'until' (it runs to the end)."
                << exit(FatalIOError);
        }
        until_[k] = last ? GREAT : d.get<scalar>("until");
        if (k > 0 && !last && until_[k] <= until_[k - 1])
        {
            FatalIOErrorInFunction(d)
                << "timeSequence on patch " << p.name() << ": 'until' must"
                << " increase strictly from stage to stage (" << names_[k - 1]
                << " until " << until_[k - 1] << ", " << names_[k] << " until "
                << until_[k] << ")." << exit(FatalIOError);
        }
        if (!d.isDict("bc"))
        {
            FatalIOErrorInFunction(d)
                << "timeSequence on patch " << p.name() << ": stage "
                << names_[k] << " has no 'bc { type ...; }' sub-dictionary."
                << exit(FatalIOError);
        }
        stages_.set(k, fvPatchScalarField::New(p, iF, d.subDict("bc")).ptr());
    }
}


Foam::label Foam::timeSequenceFvPatchScalarField::activeIndex() const
{
    // t >= until_k -> next stage
    const scalar t = this->db().time().value();
    forAll(until_, k)
    {
        if (t < until_[k]) return k;
    }
    return until_.size() - 1;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * * //

Foam::timeSequenceFvPatchScalarField::timeSequenceFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fvPatchScalarField(p, iF),
    names_(),
    until_(),
    stages_(),
    lastActive_(-1)
{}


Foam::timeSequenceFvPatchScalarField::timeSequenceFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const dictionary& dict
)
:
    fvPatchScalarField(p, iF),
    names_(),
    until_(),
    stages_(),
    lastActive_(-1)
{
    readStages(p, iF, dict);
    fvPatchScalarField::operator=(active());
}


Foam::timeSequenceFvPatchScalarField::timeSequenceFvPatchScalarField
(
    const timeSequenceFvPatchScalarField& ptf,
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    fvPatchScalarField(ptf, p, iF, mapper),
    names_(ptf.names_),
    until_(ptf.until_),
    stages_(ptf.stages_.size()),
    lastActive_(ptf.lastActive_)
{
    forAll(ptf.stages_, k)
    {
        stages_.set(k, fvPatchScalarField::New(ptf.stages_[k], p, iF, mapper).ptr());
    }
}


Foam::timeSequenceFvPatchScalarField::timeSequenceFvPatchScalarField
(
    const timeSequenceFvPatchScalarField& ptf
)
:
    fvPatchScalarField(ptf),
    names_(ptf.names_),
    until_(ptf.until_),
    stages_(ptf.stages_.size()),
    lastActive_(ptf.lastActive_)
{
    forAll(ptf.stages_, k)
    {
        if (ptf.stages_.set(k)) stages_.set(k, ptf.stages_[k].clone().ptr());
    }
}


Foam::timeSequenceFvPatchScalarField::timeSequenceFvPatchScalarField
(
    const timeSequenceFvPatchScalarField& ptf,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fvPatchScalarField(ptf, iF),
    names_(ptf.names_),
    until_(ptf.until_),
    stages_(ptf.stages_.size()),
    lastActive_(ptf.lastActive_)
{
    forAll(ptf.stages_, k)
    {
        if (ptf.stages_.set(k)) stages_.set(k, ptf.stages_[k].clone(iF).ptr());
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::timeSequenceFvPatchScalarField::autoMap
(
    const fvPatchFieldMapper& m
)
{
    fvPatchScalarField::autoMap(m);
    forAll(stages_, k)
    {
        if (stages_.set(k)) stages_[k].autoMap(m);
    }
}


void Foam::timeSequenceFvPatchScalarField::rmap
(
    const fvPatchScalarField& ptf,
    const labelList& addr
)
{
    fvPatchScalarField::rmap(ptf, addr);

    const timeSequenceFvPatchScalarField& tiptf =
        refCast<const timeSequenceFvPatchScalarField>(ptf);

    forAll(stages_, k)
    {
        if (stages_.set(k)) stages_[k].rmap(tiptf.stages_[k], addr);
    }
}


void Foam::timeSequenceFvPatchScalarField::updateCoeffs()
{
    if (this->updated())
    {
        return;
    }

    // Log line when the active stage changes (one per patch)
    const label k = activeIndex();
    if (k != lastActive_)
    {
        Info<< "timeSequence: patch " << patch().name() << ", stage "
            << names_[k] << " (" << k + 1 << "/" << names_.size()
            << ") active from t = " << this->db().time().value() << " s"
            << endl;
        lastActive_ = k;
    }

    active().updateCoeffs();

    fvPatchScalarField::updateCoeffs();
}


void Foam::timeSequenceFvPatchScalarField::evaluate
(
    const Pstream::commsTypes commsType
)
{
    if (!this->updated())
    {
        this->updateCoeffs();
    }

    active().evaluate(commsType);

    fvPatchScalarField::operator=(active());

    fvPatchScalarField::evaluate(commsType);
}


Foam::tmp<Foam::scalarField>
Foam::timeSequenceFvPatchScalarField::valueInternalCoeffs
(
    const tmp<scalarField>& w
) const
{
    return active().valueInternalCoeffs(w);
}


Foam::tmp<Foam::scalarField>
Foam::timeSequenceFvPatchScalarField::valueBoundaryCoeffs
(
    const tmp<scalarField>& w
) const
{
    return active().valueBoundaryCoeffs(w);
}


Foam::tmp<Foam::scalarField>
Foam::timeSequenceFvPatchScalarField::gradientInternalCoeffs() const
{
    return active().gradientInternalCoeffs();
}


Foam::tmp<Foam::scalarField>
Foam::timeSequenceFvPatchScalarField::gradientBoundaryCoeffs() const
{
    return active().gradientBoundaryCoeffs();
}


Foam::tmp<Foam::scalarField>
Foam::timeSequenceFvPatchScalarField::snGrad() const
{
    return active().snGrad();
}


void Foam::timeSequenceFvPatchScalarField::manipulateMatrix
(
    fvMatrix<scalar>& matrix
)
{
    active().manipulateMatrix(matrix);
}


void Foam::timeSequenceFvPatchScalarField::write(Ostream& os) const
{
    fvPatchScalarField::write(os);

    os.writeKeyword("stages") << nl << indent << token::BEGIN_LIST
        << incrIndent << nl;
    forAll(stages_, k)
    {
        os.beginBlock(names_[k]);
        if (k < stages_.size() - 1)
        {
            os.writeEntry("until", until_[k]);
        }
        if (stages_.set(k))
        {
            os.beginBlock("bc");
            stages_[k].write(os);
            os.endBlock();
        }
        os.endBlock();
    }
    os << decrIndent << indent << token::END_LIST << token::END_STATEMENT << nl;

    this->writeEntry("value", os);
}


// * * * * * * * * * * * * * * * * * Selector  * * * * * * * * * * * * * * * * //

namespace Foam
{
    makePatchTypeField
    (
        fvPatchScalarField,
        timeSequenceFvPatchScalarField
    );
}

// ************************************************************************* //
