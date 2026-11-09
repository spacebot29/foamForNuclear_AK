/*---------------------------------------------------------------------------*\
|       ______ ______ _   __    |                                            |
|      / ____// ____// | / /    | foamForNuclear                             |
|     / /_   / /_   /  |/ /     | Website: https://gitlab.com/foamForNuclear |
|    / __/  / __/  / /|  /      |                                            |
|   /_/    /_/    /_/ |_/       |                                            |
|                                                                            |
|  Built on OpenFOAM v2512                                                   |
|  Copyright 2011-2016 OpenFOAM Foundation, 2017-2025 OpenCFD Ltd.           |
-------------------------------------------------------------------------------
License
    This file is part of foamForNuclear.

    foamForNuclear is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 2 of the License, or (at your
    option) any later version.

    foamForNuclear is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    This offering is not approved or endorsed by the OpenFOAM Foundation nor
    OpenCFD Limited, producer and distributor of the OpenFOAM(R)software via
    www.openfoam.com, and owner of the OPENFOAM(R) and OpenCFD(R) trademarks.

    This particular snippet of code is developed according to the developer's
    knowledge and experience in OpenFOAM. The users should be aware that
    there is a chance of bugs in the code, though we've thoroughly test it.
    The source code may not be in the OpenFOAM coding style, and it might not
    be making use of inheritance of classes to full extent.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

Class
    Foam::concentrationCoupledFvPatchScalarField

Description
    Coupled concentration boundary condition for a pair of
    regionCoupledOFFBEAT patches mapped through AMI. The diffusive flux
    D dC/dn is the same on both sides. Without a transfer coefficient the
    concentration is continuous across the interface; with a transfer
    coefficient h the flux is h times the concentration jump.

    \par Documentation
        See concentrationCoupledFvPatchScalarField.yaml for full options
        reference.

SourceFiles
    concentrationCoupledFvPatchScalarField.C

\mainauthor
    A. Scolaro - PSI (Paul Scherrer Institut, Switzerland)

\date
    October 2026

\*---------------------------------------------------------------------------*/

#ifndef concentrationCoupledFvPatchScalarField_H
#define concentrationCoupledFvPatchScalarField_H

#include "regionCoupledFvPatchScalarField.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
            Class concentrationCoupledFvPatchScalarField Declaration
\*---------------------------------------------------------------------------*/

class concentrationCoupledFvPatchScalarField
:
    public regionCoupledFvPatchScalarField
{
protected:

    // Protected data

        //- Name of the diffusivity field
        word diffName_;

        //- Transfer coefficient across the interface (m/s), negative if none
        scalar h_;

    // Protected functions

        //- Local weight for this coupled field
        virtual tmp<scalarField> weights() const;

public:

    //- Runtime type information
    TypeName("concentrationCoupled");


    // Constructors

        //- Construct from patch and internal field
        concentrationCoupledFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&
        );

        //- Construct from patch, internal field and dictionary
        concentrationCoupledFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const dictionary&
        );

        //- Construct by mapping given concentrationCoupledFvPatchScalarField
        //  onto a new patch
        concentrationCoupledFvPatchScalarField
        (
            const concentrationCoupledFvPatchScalarField&,
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const fvPatchFieldMapper&
        );

        //- Construct as copy setting internal field reference
        concentrationCoupledFvPatchScalarField
        (
            const concentrationCoupledFvPatchScalarField&,
            const DimensionedField<scalar, volMesh>&
        );

#ifdef OPENFOAMESI
        //- Construct and return a clone
        virtual tmp<fvPatchField<scalar>> clone() const
        {
            return tmp<fvPatchField<scalar>>
            (
                new concentrationCoupledFvPatchScalarField(*this)
            );
        }
#endif

        //- Construct and return a clone setting internal field reference
        virtual tmp<fvPatchField<scalar>> clone
        (
            const DimensionedField<scalar, volMesh>& iF
        ) const
        {
            return tmp<fvPatchField<scalar>>
            (
                new concentrationCoupledFvPatchScalarField(*this, iF)
            );
        }


    //- Destructor
    virtual ~concentrationCoupledFvPatchScalarField()
    {}


    // Member functions

        // Access

            //- Return the diffusivity on patch p
            tmp<scalarField> patchDiffusivity(const fvPatch& p) const;

            //- Return the transfer coefficient (negative if none)
            scalar transferCoefficient() const
            {
                return h_;
            }

        //- Write
        virtual void write(Ostream&) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
