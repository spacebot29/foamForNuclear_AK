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
    Foam::sievertsFvPatchScalarField

Description
    Mobile tritium concentration in equilibrium with the gas at the surface:

        C = K(T) p^n

    where the solubility K and the exponent n (1/2 Sieverts, 1 Henry) come
    from the material dictionary of the region (see tritiumSolubility).
    Valid when surface reactions are fast compared with diffusion.

    The gas pressure p is prescribed or computed from a closed gas volume
    (see tritiumGasSurfaceFvPatchScalarField).

Usage
    \verbatim
    inlet
    {
        type            sieverts;
        pressure        1000;           // [Pa], any Function1 of time
        value           uniform 0;
    }
    \endverbatim

SourceFiles
    sievertsFvPatchScalarField.C

\mainauthor
    Giovanni Nervi (giovanni.nervi@epfl.ch)

\*---------------------------------------------------------------------------*/

#ifndef sievertsFvPatchScalarField_H
#define sievertsFvPatchScalarField_H

#include "tritiumGasSurfaceFvPatchScalarField.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                 Class sievertsFvPatchScalarField Declaration
\*---------------------------------------------------------------------------*/

class sievertsFvPatchScalarField
:
    public tritiumGasSurfaceFvPatchScalarField
{
protected:

    // Protected Member Functions

        //- Diffusive flux into the gas, D*(Ccell - K p^n)/d summed on faces
        virtual void gasFlux(scalar& G0, scalar& G1, scalar& n) const;

        //- Fix the face value to K p^n
        virtual void setCoefficients(const scalar p);


public:

    //- Runtime type information
    TypeName("sieverts");


    // Constructors

        //- Construct from patch and internal field
        sievertsFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&
        );

        //- Construct from patch, internal field and dictionary
        sievertsFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const dictionary&
        );

        //- Construct by mapping onto a new patch
        sievertsFvPatchScalarField
        (
            const sievertsFvPatchScalarField&,
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const fvPatchFieldMapper&
        );

        //- No copy without an internal field
        sievertsFvPatchScalarField(const sievertsFvPatchScalarField&) = delete;

        //- Copy construct setting internal field reference
        sievertsFvPatchScalarField
        (
            const sievertsFvPatchScalarField&,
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
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
