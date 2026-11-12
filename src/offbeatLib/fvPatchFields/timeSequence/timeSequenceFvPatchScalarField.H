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

Class
    Foam::timeSequenceFvPatchScalarField

Description
    A scalar boundary condition that chains N >= 2 arbitrary child scalar
    boundary conditions in time. Stage k is used while t < until_k (first
    such stage); the last stage has no 'until' and runs to the end.

    It contains no physics: every child is built from its 'bc' dictionary
    (any registered scalar BC) and updateCoeffs / evaluate / matrix
    coefficients / mapping / write are forwarded to the active child.
    Inactive children are not updated: their internal state (e.g. the lumped
    nodes of timeDependentLumpedFluidSink) stays at its initial value until
    their stage starts.

    Checks at construction: at least two stages, every stage but the last
    has 'until', the last has none, the 'until' values strictly increase.
    Log: one line per patch when the active stage changes.

    \par Documentation
        See timeSequenceFvPatchScalarField.yaml for full options reference.

Usage
    \verbatim
    "claddingOuterSurface|cladBottom_.*|cladTop_.*"
    {
        type            timeSequence;
        stages
        (
            water    { until <t1>; bc { type timeDependentLumpedFluidSink; fluid liquid; ... value $internalField; } }
            blowdown { until <t2>; bc { type timeDependentAxialProfileHTC; ... value $internalField; } }
            gas      {             bc { type timeDependentLumpedFluidSink; fluid gas;    ... value $internalField; } }
        );
        value           $internalField;
    }
    \endverbatim

SourceFiles
    timeSequenceFvPatchScalarField.C

\mainauthor
    H. Fuentes - PSI (Paul Scherrer Institut, Switzerland)

\date
    October 2026

\*---------------------------------------------------------------------------*/

#ifndef timeSequenceFvPatchScalarField_H
#define timeSequenceFvPatchScalarField_H

#include "fvPatchFields.H"
#include "PtrList.H"

namespace Foam
{

class timeSequenceFvPatchScalarField
:
    public fvPatchScalarField
{
    // Private data

        //- Stage names, in the order given
        wordList names_;

        //- End time of every stage [s]; the last one is GREAT
        scalarList until_;

        //- The child BC of every stage
        PtrList<fvPatchScalarField> stages_;

        //- Stage used at the last update (for the log line only)
        mutable label lastActive_;


    // Private members

        //- Read and check the stages from a dictionary (constructor)
        void readStages
        (
            const fvPatch& p,
            const DimensionedField<scalar, volMesh>& iF,
            const dictionary& dict
        );

        const fvPatchScalarField& active() const
        {
            return stages_[activeIndex()];
        }
        fvPatchScalarField& active()
        {
            return stages_[activeIndex()];
        }


public:

    //- Runtime type information
    TypeName("timeSequence");


    // Constructors

        timeSequenceFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&
        );

        timeSequenceFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const dictionary&
        );

        timeSequenceFvPatchScalarField
        (
            const timeSequenceFvPatchScalarField&,
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const fvPatchFieldMapper&
        );

        timeSequenceFvPatchScalarField
        (
            const timeSequenceFvPatchScalarField&
        );

        timeSequenceFvPatchScalarField
        (
            const timeSequenceFvPatchScalarField&,
            const DimensionedField<scalar, volMesh>&
        );

        virtual tmp<fvPatchScalarField> clone() const
        {
            return tmp<fvPatchScalarField>
            (
                new timeSequenceFvPatchScalarField(*this)
            );
        }

        virtual tmp<fvPatchScalarField> clone
        (
            const DimensionedField<scalar, volMesh>& iF
        ) const
        {
            return tmp<fvPatchScalarField>
            (
                new timeSequenceFvPatchScalarField(*this, iF)
            );
        }


    // Access

        //- Number of stages
        label nStages() const { return stages_.size(); }

        //- Index of the stage active at the current time: the first k with
        //  t < until_k (the last stage has until = GREAT)
        label activeIndex() const;

        //- Name and end time [s] of stage k (GREAT for the last stage)
        const word& stageName(const label k) const { return names_[k]; }
        scalar until(const label k) const { return until_[k]; }

        //- Pointer to the child of stage k (nullptr if unset)
        const fvPatchScalarField* stagePtr(const label k) const
        {
            return stages_.set(k) ? &stages_[k] : nullptr;
        }


    // Member functions

        virtual void autoMap(const fvPatchFieldMapper&);
        virtual void rmap(const fvPatchScalarField&, const labelList&);

        virtual void updateCoeffs();

        virtual void evaluate
        (
            const Pstream::commsTypes commsType =
                Pstream::commsTypes::buffered
        );

        virtual tmp<scalarField> valueInternalCoeffs
        (
            const tmp<scalarField>&
        ) const;

        virtual tmp<scalarField> valueBoundaryCoeffs
        (
            const tmp<scalarField>&
        ) const;

        virtual tmp<scalarField> gradientInternalCoeffs() const;
        virtual tmp<scalarField> gradientBoundaryCoeffs() const;
        virtual tmp<scalarField> snGrad() const;
        virtual void manipulateMatrix(fvMatrix<scalar>& matrix);

        virtual void write(Ostream&) const;
};

} // End namespace Foam

#endif
