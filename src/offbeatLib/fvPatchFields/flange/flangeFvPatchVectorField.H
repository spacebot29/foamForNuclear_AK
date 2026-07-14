/*--------------------------------------------------------------------------*\
|       ______ ______ _   __    |                                            |
|      / ____// ____// | / /    | foamForNuclear                             |
|     / /_   / /_   /  |/ /     | Website: https://gitlab.com/foamForNuclear |
|    / __/  / __/  / /|  /      |                                            |
|   /_/    /_/    /_/ |_/       |                                            |
|                                                                            |
|  Built on OpenFOAM v2512                                                   |
|  Copyright 2011-2016 OpenFOAM Foundation, 2017-2025 OpenCFD Ltd.           |
------------------------------------------------------------------------------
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
    Foam::flangeFvPatchVectorField

Description
    Bolted-flange displacement BC: axial and circumferential displacement fixed,
    radial free with zero traction. Without `axis` / `centre` they are taken from
    the patch face normal and the area-weighted face centroid.

    \warning
    One pipe end per patch: with both ends in one patch the auto-computed axis
    and centre are wrong.

Usage
    \verbatim
        pipeEnd
        {
            type    flange;
            // centre  (0 0 0);
            // axis    (0 0 1);
            value   $internalField;
        }
    \endverbatim

SourceFiles
    flangeFvPatchVectorField.C

\*---------------------------------------------------------------------------*/

#ifndef flangeFvPatchVectorField_H
#define flangeFvPatchVectorField_H

#include "fvPatchFields.H"
#include "solidDirectionMixedFvPatchVectorField.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
               Class flangeFvPatchVectorField Declaration
\*---------------------------------------------------------------------------*/

class flangeFvPatchVectorField
:
    public solidDirectionMixedFvPatchVectorField
{
    // Private Data

        //- Point at the centre of the ring, used to compute radial direction
        vector centre_;

        //- Axial direction of the pipe (normal to the flange face)
        vector axis_;

        //- True when centre is auto-computed from patch geometry
        bool autoCenter_;

        //- True when axis is auto-computed from patch face normals
        bool autoAxis_;


    // Private Member Functions

        //- Calculate the pipe axis from the patch face normal
        void calculateAxis();

        //- Calculate the ring centre as the area-weighted average face centre
        void calculateCentre();


public:

    //- Runtime type information
    TypeName("flange");


    // Constructors

        //- Construct from patch and internal field
        flangeFvPatchVectorField
        (
            const fvPatch&,
            const DimensionedField<vector, volMesh>&
        );

        //- Construct from patch, internal field and dictionary
        flangeFvPatchVectorField
        (
            const fvPatch&,
            const DimensionedField<vector, volMesh>&,
            const dictionary&,
            const bool valueRequired = true
        );

        //- Construct by mapping given flangeFvPatchVectorField onto a new patch
        flangeFvPatchVectorField
        (
            const flangeFvPatchVectorField&,
            const fvPatch&,
            const DimensionedField<vector, volMesh>&,
            const fvPatchFieldMapper&,
            const bool mappingRequired = true
        );

        //- Construct as copy setting internal field reference
        flangeFvPatchVectorField
        (
            const flangeFvPatchVectorField&,
            const DimensionedField<vector, volMesh>&
        );

        //- Construct and return a clone setting internal field reference
        virtual tmp<fvPatchField<vector>> clone
        (
            const DimensionedField<vector, volMesh>& iF
        ) const
        {
            return tmp<fvPatchField<vector>>
            (
                new flangeFvPatchVectorField(*this, iF)
            );
        }

    // Destructor

        virtual ~flangeFvPatchVectorField()
        {}


    // Member Functions

        // Mapping functions

            //- Map (and resize as needed) from self given a mapping object
            virtual void autoMap
            (
                const fvPatchFieldMapper&
            );

            //- Reverse map the given fvPatchField onto this fvPatchField
            virtual void rmap
            (
                const fvPatchField<vector>&,
                const labelList&
            );


        // Evaluation functions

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
