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
    Foam::tritiumInterfaceFvPatchScalarField

Description
    Interface between two materials solved in two tritium regions, e.g. a
    tungsten armour on a steel wall, or a steel wall wetted by PbLi.

    At equilibrium the gas pressure that each material would be in balance
    with is the same on both sides. With C = K p^n and the same law on both
    sides this means the activity a = C/K is continuous, so the
    concentration jumps by the ratio of the solubilities:

        C1/K1(T) = C2/K2(T)

    and the flux is continuous. The two conditions give a mixed condition
    on each side, the same as a conjugate heat transfer interface with the
    conductivity replaced by D*K:

        a_face = (G1 a1 + G2 a2)/(G1 + G2),    G = D K deltaCoeff

    Both solubilities are read from the material dictionaries of the two
    regions, so nothing needs to be set here.

    The two materials may follow different laws (Sieverts on one side,
    Henry on the other): the pressure at the face is then the common
    quantity, C1 = K1 p^1/2 and C2 = K2 p, and the face is a quadratic in
    p^1/2, solved exactly for the current cell values and linearised in
    the own cell value. It converges with the coupling iterations.

    The patch must be a mapped patch pointing to the neighbour region, and
    the neighbour patch must also use this condition.

Usage
    \verbatim
    toSteel
    {
        type            tritiumInterface;
        value           uniform 0;
    }
    \endverbatim

SourceFiles
    tritiumInterfaceFvPatchScalarField.C

\mainauthor
    Giovanni Nervi (giovanni.nervi@epfl.ch)

\*---------------------------------------------------------------------------*/

#ifndef tritiumInterfaceFvPatchScalarField_H
#define tritiumInterfaceFvPatchScalarField_H

#include "mixedFvPatchFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
             Class tritiumInterfaceFvPatchScalarField Declaration
\*---------------------------------------------------------------------------*/

class tritiumInterfaceFvPatchScalarField
:
    public mixedFvPatchScalarField
{
public:

    //- Runtime type information
    TypeName("tritiumInterface");


    // Constructors

        //- Construct from patch and internal field
        tritiumInterfaceFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&
        );

        //- Construct from patch, internal field and dictionary
        tritiumInterfaceFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const dictionary&
        );

        //- Construct by mapping onto a new patch
        tritiumInterfaceFvPatchScalarField
        (
            const tritiumInterfaceFvPatchScalarField&,
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const fvPatchFieldMapper&
        );

        //- No copy without an internal field
        tritiumInterfaceFvPatchScalarField
        (
            const tritiumInterfaceFvPatchScalarField&
        ) = delete;

        //- Copy construct setting internal field reference
        tritiumInterfaceFvPatchScalarField
        (
            const tritiumInterfaceFvPatchScalarField&,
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

        //- Update the coefficients from the neighbour region
        virtual void updateCoeffs();

        //- Write
        virtual void write(Ostream&) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
