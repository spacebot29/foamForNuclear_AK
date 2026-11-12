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
    Foam::timeDependentRadiativeConvectiveSinkFvPatchScalarField

Description
    Heat sink boundary for solid temperature defined by convective and
    radiative heat transfer, with the possibility of giving the sink
    temperatures, the convective heat transfer coefficient and the
    emissivity as time-dependent tables.

    The imposed surface heat flux is
    \f[
        q = h\,(T_w - T_{0,conv}) + \varepsilon\sigma\,(T_w^4 - T_{0,rad}^4)
    \f]
    where the CONVECTIVE sink \f$T_{0,conv}\f$ and the RADIATIVE sink
    \f$T_{0,rad}\f$ are, in general, DIFFERENT temperatures:

      - convection exchanges with the fluid touching the surface, so
        \f$T_{0,conv}\f$ is the surrounding GAS temperature;
      - radiation exchanges with the surfaces the body sees, so
        \f$T_{0,rad}\f$ is the surrounding WALL temperature.

    In an enclosure where the gas and the wall are not at the same
    temperature (e.g. a rod in a water-cooled capsule: hot gas, cold wall),
    using a single sink for both is only an approximation. This boundary
    condition lets the two be specified independently.

    A vacuum is the limiting case h = 0 (alpha = 0): convection vanishes and
    only the radiative term to \f$T_{0,rad}\f$ (the wall) remains.

    Backward compatibility: if a single `T0` (or `T0Series`) is given and the
    split keywords are absent, that value is used as BOTH sinks, reproducing
    the classic `radiativeConvectiveSink` behaviour.

    Derived from radiativeConvectiveSink, following the time-series pattern
    of timeDependentTemperature (E. Brunetto, A. Scolaro - EPFL).

    \par Documentation
        See timeDependentRadiativeConvectiveSinkFvPatchScalarField.yaml for full options reference.

________________________________________________________________________________

\par Options
    Parameters in the patch subdictionary:

    - <b>`kappa`</b> - Name of the conductivity field. **Default "k"** (the
    field name used by the OFFBEAT material class).
    - <b>`alpha`</b> / <b>`alphaSeries`</b> - Convective heat transfer
    coefficient h in W/m^2/K: static field or time series subdictionary.
    - <b>`emissivity`</b> / <b>`emissivitySeries`</b> - Radiative
    emissivity: static field or time series subdictionary.
    - <b>`T0convection`</b> / <b>`T0convectionSeries`</b> - Convective sink
    (surrounding gas temperature), K: static field or time series.
    - <b>`T0radiation`</b> / <b>`T0radiationSeries`</b> - Radiative sink
    (surrounding wall temperature), K: static field or time series.
    - <b>`T0`</b> / <b>`T0Series`</b> - Shared sink used for BOTH convection
    and radiation when the split keywords above are not provided
    (backward-compatible single-sink behaviour).
    - <b>`value`</b> - Initial value of the patch temperature field.

    Parameters inside each `...Series` subdictionary (same conventions as
    the `timeDependentTemperature` boundary condition):

    - <b>`values`</b> - List of (time, value) tuples, possibly included
    from an external file.
    - <b>`outOfBounds`</b> - Optional out-of-bounds handling
    (**`clamp` recommended**).
    - <b>`interpolationScheme`</b> - Optional interpolation method
    (**default `linear`**).

________________________________________________________________________________

Usage
    1) Separate sinks - convection to a (time-dependent) gas temperature,
       radiation to a cold wall at a fixed temperature:

    \verbatim
        claddingOuterSurface
        {
            type            timeDependentRadiativeConvectiveSink;

            alpha           uniform <value>;   // h [W/m2/K]
            emissivity      uniform <value>;

            // convective sink = surrounding gas (predicted, time table)
            T0convectionSeries
            {
                values #include "$FOAM_CASE/constant/lists/T0convectionList";
                outOfBounds         clamp;
                interpolationScheme linear;
            }

            // radiative sink = wall (constant) [K]
            T0radiation     uniform <value>;

            value           $internalField;
        }
    \endverbatim

    2) Backward-compatible single sink (both convection and radiation use
       the same T0, as in the classic radiativeConvectiveSink):

    \verbatim
        claddingOuterSurface
        {
            type            timeDependentRadiativeConvectiveSink;
            alpha           uniform <value>;
            emissivity      uniform <value>;
            T0              uniform <value>;
            value           $internalField;
        }
    \endverbatim

    3) Different radiation and convection temperature sinks

    \verbatim
        claddingOuterSurface
        {
            type            timeDependentRadiativeConvectiveSink;
            alpha           uniform 0;    // no medium -> no convection
            emissivity      uniform <value>;
            T0radiation     uniform <value>;  // wall the surface sees
            T0convection    uniform <value>;  // gas surrounding the surface
            value           $internalField;
        }
    \endverbatim

    Any of alpha, emissivity, T0convection, T0radiation may equally be given
    as a `...Series` time table; the table format (time value) pairs is:

    \verbatim
        (
            (<t1>   <value1>)
            (<t2>   <value2>)
            ...
        );
    \endverbatim

SourceFiles
    timeDependentRadiativeConvectiveSinkFvPatchScalarField.C

\mainauthor
    I. Clifford - PSI (Paul Scherrer Institut, Switzerland)\n
    H. Fuentes - PSI (Paul Scherrer Institut, Switzerland)

\date
    July 2026

\*---------------------------------------------------------------------------*/

#ifndef timeDependentRadiativeConvectiveSinkFvPatchScalarField_H
#define timeDependentRadiativeConvectiveSinkFvPatchScalarField_H

#include "fixedValueFvPatchFields.H"

#include "globalOptions.H"
#include "Table.H"

#ifdef OPENFOAMESI
    #include "Function1.H"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
      Class timeDependentRadiativeConvectiveSinkFvPatchScalarField Declaration
\*---------------------------------------------------------------------------*/

class timeDependentRadiativeConvectiveSinkFvPatchScalarField
:
    public fvPatchField<scalar>
{
    // Private data

#ifdef OPENFOAMFOUNDATION
        typedef Function1s::Table<scalar> Table;
#elif OPENFOAMESI
        typedef Foam::Function1Types::Table<scalar> Table;
#endif

        //- Convective heat transfer coefficient
        scalarField H_;

        //- Radiative emissivity
        scalarField emissivity_;

        //- Convective sink temperature (surrounding gas)
        scalarField T0conv_;

        //- Radiative sink temperature (surrounding wall)
        scalarField T0rad_;

        //- Effective sink (flux-weighted blend of the two) - working variable
        scalarField T0eff_;

        //- Name of thermal conductivity field
        word kappaName_;

        //- Boundary heat transfer factor - working variable
        scalarField alpha_;

        //- Optional time series for the convective HTC
        autoPtr<Table> alphaSeries_;

        //- Optional time series for the emissivity
        autoPtr<Table> emissivitySeries_;

        //- Optional time series for the convective sink (gas)
        autoPtr<Table> T0convSeries_;

        //- Optional time series for the radiative sink (wall)
        autoPtr<Table> T0radSeries_;


    // Private Member Functions

        //- Current user time
        scalar userTime() const;

        //- Update H_, emissivity_, T0conv_, T0rad_ from the series (if present)
        void updateSeries();

public:

    //- Runtime type information
    TypeName("timeDependentRadiativeConvectiveSink");


    // Constructors

        //- Construct from patch and internal field
        timeDependentRadiativeConvectiveSinkFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&
        );

        //- Construct from patch, internal field and dictionary
        timeDependentRadiativeConvectiveSinkFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const dictionary&
        );

        //- Construct by mapping given field onto a new patch
        timeDependentRadiativeConvectiveSinkFvPatchScalarField
        (
            const timeDependentRadiativeConvectiveSinkFvPatchScalarField&,
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const fvPatchFieldMapper&,
            const bool mappingRequired=true
        );

        //- Construct as copy setting internal field reference
        timeDependentRadiativeConvectiveSinkFvPatchScalarField
        (
            const timeDependentRadiativeConvectiveSinkFvPatchScalarField&,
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
                new timeDependentRadiativeConvectiveSinkFvPatchScalarField
                (
                    *this, iF
                )
            );
        }


    // Member functions

        //- Return true if this patch field fixes a value
        virtual bool fixesValue() const
        {
            return true;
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


        //- Update the coefficients associated with the patch field
        virtual void updateCoeffs();

        //- Evaluate the patch field
        virtual void evaluate
        (
            const Pstream::commsTypes commsType=Pstream::commsTypes::blocking
        );

        //- Matrix diagonal coefficients for the value of this patchField
        virtual tmp<Field<scalar> > valueInternalCoeffs
        (
            const tmp<scalarField>&
        ) const;

        //- Matrix source coefficients for the value of this patchField
        virtual tmp<Field<scalar> > valueBoundaryCoeffs
        (
            const tmp<scalarField>&
        ) const;

        //- Matrix diagonal coefficients for the gradient of this patchField
        virtual tmp<Field<scalar> > gradientInternalCoeffs() const;

        //- Matrix source coefficients for the gradient of this patchField
        virtual tmp<Field<scalar> > gradientBoundaryCoeffs() const;

        //- Write to an output stream
        virtual void write(Ostream&) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
