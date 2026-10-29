/*---------------------------------------------------------------------------*\
|       ______          _   __           ______                               |
|      / ____/  ___    / | / /          / ____/  ____   ____ _   ____ ___     |
|     / / __   / _ \  /  |/ /  ______  / /_     / __ \ / __ `/  / __ `__ \    |
|    / /_/ /  /  __/ / /|  /  /_____/ / __/    / /_/ // /_/ /  / / / / / /    |
|    \____/   \___/ /_/ |_/          /_/       \____/ \__,_/  /_/ /_/ /_/     |
|    Copyright (C) 2015 - 2026 EPFL                                           |
|                                                                             |
|    Built on OpenFOAM v2606                                                  |
|    Copyright 2011-2016 OpenFOAM Foundation, 2017-2026 OpenCFD Ltd.          |
-------------------------------------------------------------------------------
License
    This file is part of GeN-Foam.

    GeN-Foam is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 2 of the License, or (at your
    option) any later version.

    GeN-Foam is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    This offering is not approved or endorsed by the OpenFOAM Foundation nor
    OpenCFD Limited, producer and distributor of the OpenFOAM(R)software via
    www.openfoam.com, and owner of the OPENFOAM(R) and OpenCFD(R) trademarks.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

Class
    Foam::recombinationFvPatchScalarField

Description
    Surface where dissolved atoms recombine into molecules that leave into
    the gas, and gas molecules dissociate into the surface. Outward flux:

        J = Kr(T) C^2 - Kd(T) p

        Kr = Kr0 exp(-Er/(kB T))     recombination coefficient [m4/s]
        Kd = Kd0 exp(-Ed/(kB T))     dissociation coefficient [1/m2/s/Pa]

    The quadratic law is linearised around the current face value (Newton)
    and converges over the solver iterations.

    The gas pressure p is prescribed or computed from a closed gas volume
    (see tritiumGasSurfaceFvPatchScalarField).

Usage
    \verbatim
    outlet
    {
        type            recombination;
        Kr0             3.2e-15;        // [m4/s]
        Er              1.16;           // [eV], default 0
        Kd0             0;              // [1/m2/s/Pa], default 0
        Ed              0;              // [eV], default 0
        pressure        0;              // [Pa], default 0 (vacuum)
        value           uniform 0;
    }
    \endverbatim

SourceFiles
    recombinationFvPatchScalarField.C

\mainauthor
    Giovanni Nervi (giovanni.nervi@epfl.ch)

\*---------------------------------------------------------------------------*/

#ifndef recombinationFvPatchScalarField_H
#define recombinationFvPatchScalarField_H

#include "tritiumGasSurfaceFvPatchScalarField.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
              Class recombinationFvPatchScalarField Declaration
\*---------------------------------------------------------------------------*/

class recombinationFvPatchScalarField
:
    public tritiumGasSurfaceFvPatchScalarField
{
    // Private Data

        //- Recombination pre-exponential factor [m4/s]
        scalar Kr0_;

        //- Recombination activation energy [eV]
        scalar Er_;

        //- Dissociation pre-exponential factor [1/m2/s/Pa]
        scalar Kd0_;

        //- Dissociation activation energy [eV]
        scalar Ed_;


    // Private Member Functions

        //- Recombination coefficient on the patch faces [m4/s]
        tmp<scalarField> Kr() const;

        //- Dissociation coefficient on the patch faces [1/m2/s/Pa]
        tmp<scalarField> Kd() const;


protected:

    // Protected Member Functions

        //- Recombination minus dissociation, summed on the faces
        virtual void gasFlux(scalar& G0, scalar& G1, scalar& n) const;

        //- Newton-linearised flux condition for gas pressure p
        virtual void setCoefficients(const scalar p);


public:

    //- Runtime type information
    TypeName("recombination");


    // Constructors

        //- Construct from patch and internal field
        recombinationFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&
        );

        //- Construct from patch, internal field and dictionary
        recombinationFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const dictionary&
        );

        //- Construct by mapping onto a new patch
        recombinationFvPatchScalarField
        (
            const recombinationFvPatchScalarField&,
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const fvPatchFieldMapper&
        );

        //- No copy without an internal field
        recombinationFvPatchScalarField
        (
            const recombinationFvPatchScalarField&
        ) = delete;

        //- Copy construct setting internal field reference
        recombinationFvPatchScalarField
        (
            const recombinationFvPatchScalarField&,
            const DimensionedField<scalar, volMesh>&
        );

        //- Return a clone setting internal field reference
        virtual tmp<fvPatchScalarField> clone
        (
            const DimensionedField<scalar, volMesh>& iF
        ) const
        {
            return fvPatchScalarField::Clone(*this, iF);
        }


    // Member Functions

        //- Write
        virtual void write(Ostream&) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
