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
    Foam::massTransferFvPatchScalarField

Description
    Linear transfer of tritium between the surface and a well-mixed medium
    (a flowing liquid or gas not resolved by the mesh). Outward flux:

        J = h (kappa C - cBulk)

    where h [m/s] is the mass transfer coefficient, cBulk [1/m3] the bulk
    concentration of the medium and kappa the partition coefficient, the
    ratio between the solubility of the medium and that of the material:

        kappa = Kbulk(T)/K(T)

    kappa is 1 unless bulkSolubility is given. With cBulk = 0 the condition
    reduces to first-order desorption, J = h C.

    The medium may follow the other solubility law (e.g. a Sieverts metal
    cooled by a Henry molten salt): the face is then in equilibrium with
    the medium at a common pressure, J = h (Kbulk p^nb - cBulk) with
    C = K p^n, solved exactly on each face for the current cell value and
    linearised in it.

Usage
    \verbatim
    toCoolant
    {
        type            massTransfer;
        h               1e-4;           // [m/s]
        cBulk           0;              // [1/m3], Function1, default 0
        bulkSolubility                  // optional
        {
            KS0             2e19;       // [1/m3/Pa^0.5]
            ES              0;          // [eV]
        }
        value           uniform 0;
    }
    \endverbatim

SourceFiles
    massTransferFvPatchScalarField.C

\mainauthor
    Giovanni Nervi (giovanni.nervi@epfl.ch)

\*---------------------------------------------------------------------------*/

#ifndef massTransferFvPatchScalarField_H
#define massTransferFvPatchScalarField_H

#include "mixedFvPatchFields.H"
#include "Function1.H"
#include "tritiumSolubility.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
               Class massTransferFvPatchScalarField Declaration
\*---------------------------------------------------------------------------*/

class massTransferFvPatchScalarField
:
    public mixedFvPatchScalarField
{
    // Private Data

        //- Mass transfer coefficient [m/s]
        scalar h_;

        //- Bulk concentration of the medium [1/m3]
        autoPtr<Function1<scalar>> cBulk_;

        //- Solubility of the medium (unset: kappa = 1)
        autoPtr<tritiumSolubility> bulkSolubility_;

        //- Dictionary of the bulk solubility, kept for writing
        dictionary bulkSolubilityDict_;


    // Private Member Functions

        //- Partition coefficient on the patch faces
        tmp<scalarField> kappa() const;


public:

    //- Runtime type information
    TypeName("massTransfer");


    // Constructors

        //- Construct from patch and internal field
        massTransferFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&
        );

        //- Construct from patch, internal field and dictionary
        massTransferFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const dictionary&
        );

        //- Construct by mapping onto a new patch
        massTransferFvPatchScalarField
        (
            const massTransferFvPatchScalarField&,
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const fvPatchFieldMapper&
        );

        //- No copy without an internal field
        massTransferFvPatchScalarField
        (
            const massTransferFvPatchScalarField&
        ) = delete;

        //- Copy construct setting internal field reference
        massTransferFvPatchScalarField
        (
            const massTransferFvPatchScalarField&,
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

        //- Update the coefficients associated with the patch field
        virtual void updateCoeffs();

        //- Write
        virtual void write(Ostream&) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
