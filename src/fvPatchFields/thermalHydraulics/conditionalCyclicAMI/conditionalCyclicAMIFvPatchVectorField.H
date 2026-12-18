/*---------------------------------------------------------------------------*\
|       ______          _   __           ______                               |
|      / ____/  ___    / | / /          / ____/  ____   ____ _   ____ ___     |
|     / / __   / _ \  /  |/ /  ______  / /_     / __ \ / __ `/  / __ `__ \    |
|    / /_/ /  /  __/ / /|  /  /_____/ / __/    / /_/ // /_/ /  / / / / / /    |
|    \____/   \___/ /_/ |_/          /_/       \____/ \__,_/  /_/ /_/ /_/     |
|    Copyright (C) 2015 - 2022 EPFL                                           |
|                                                                             |
|    Built on OpenFOAM v2506                                                  |
|    Copyright 2011-2016 OpenFOAM Foundation, 2017-2025 OpenCFD Ltd.          |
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

    This particular snippet of code is developed according to the developer's
    knowledge and experience in OpenFOAM. The users should be aware that
    there is a chance of bugs in the code, though we've thoroughly test it.
    The source code may not be in the OpenFOAM coding style, and it might not
    be making use of inheritance of classes to full extent.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

Class
    Foam::conditionalCyclicAMIFvPatchVectorField

Group
    grpCoupledBoundaryConditions

Author
    Giovanni Nervi (giovanni.nervi@epfl.ch)

Description
    This boundary condition provides a jump condition, across non-conformal
    cyclic path-pairs, employing an arbitraryMeshInterface (AMI). 
    It is intende to be used to enforce mass conservation in 1D TH simulations,
    by adjusting the velocity field across the AMI according to the porosity,
    density and area rations. The patch needs to be used with the custom
    discontinuousCyclicAMI patch type.


Usage
    \table
        Property        | Description             | Required    | Default value
        patchType       | underlying patch type should be \c discontinuousCyclicAMI| yes |
        underRelaxation | under-relaxation factor for the computed jump      | no         | 1
    \endtable

    Example of the boundary condition specification:
    \verbatim
    <patchName>
    {
        type                massConservationJumpAMI;
        patchType           discontinuousCyclicAMI;
        underRelaxation     0.5;
    }
    \endverbatim

Note
     The underlying \c patchType should be set to \c discontinuousCyclicAMI.

See also
    Foam::conditionalCyclicAMIFvPatchVectorField

SourceFiles
    conditionalCyclicAMIFvPatchVectorField.C


\*---------------------------------------------------------------------------*/

#ifndef conditionalCyclicAMIFvPatchVectorField_H
#define conditionalCyclicAMIFvPatchVectorField_H

#include "discontinuousCyclicAMIFvPatchField.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                  Class conditionalCyclicAMIFvPatchVectorField Declaration
\*---------------------------------------------------------------------------*/


class conditionalCyclicAMIFvPatchVectorField
:
    public discontinuousCyclicAMIFvPatchField<vector>
{

protected:

    // Protected data

    scalarField scalingFactors_;
    scalarField sigma_;
    scalarField fluxCorrectionFactors_;
    wordList connectedPatches_;
    bool correctFluxAndAreas_;
    scalar underRelaxation_;

public:

    //- Runtime type information
    TypeName("conditionalCyclicAMI");


    // Constructors

        //- Construct from patch and internal field
        conditionalCyclicAMIFvPatchVectorField
        (
            const fvPatch&,
            const DimensionedField<vector, volMesh>&
        );

        //- Construct from patch, internal field and dictionary
        conditionalCyclicAMIFvPatchVectorField
        (
            const fvPatch&,
            const DimensionedField<vector, volMesh>&,
            const dictionary&
        );

        //- Construct by mapping given conditionalCyclicAMIFvPatchVectorField onto a
        //  new patch
        conditionalCyclicAMIFvPatchVectorField
        (
            const conditionalCyclicAMIFvPatchVectorField&,
            const fvPatch&,
            const DimensionedField<vector, volMesh>&,
            const fvPatchFieldMapper&
        );

        //- Construct as copy
        conditionalCyclicAMIFvPatchVectorField
        (
            const conditionalCyclicAMIFvPatchVectorField&
        );

        //- Construct as copy setting internal field reference
        conditionalCyclicAMIFvPatchVectorField
        (
            const conditionalCyclicAMIFvPatchVectorField&,
            const DimensionedField<vector, volMesh>&
        );

        //- Return a clone
        virtual tmp<fvPatchField<vector>> clone() const
        {
            return fvPatchField<vector>::Clone(*this);
        }

        //- Clone with an internal field reference
        virtual tmp<fvPatchField<vector>> clone
        (
            const DimensionedField<vector, volMesh>& iF
        ) const
        {
            return fvPatchField<vector>::Clone(*this, iF);
        }

        virtual tmp<Field<vector>> getNeighbourField(const UList<vector>&) const;

        //- Neighbour values, always from getNeighbourField (interpolation
        //  with the scaling factors and sigma). With a distributed AMI the
        //  base class would return the plain interpolation it caches.
        virtual tmp<Field<vector>> patchNeighbourField() const
        {
            return getNeighbourField(this->primitiveField());
        }

        //- Neighbour values into a given list
        virtual void patchNeighbourField(UList<vector>& pnf) const
        {
            pnf.deepCopy(getNeighbourField(this->primitiveField())());
        }

        //- Update result field based on interface functionality
        // virtual void updateInterfaceMatrix
        // (
        //     Field<vector>&,
        //     const bool add,
        //     const lduAddressing& lduAddr,
        //     const label patchId,
        //     const Field<vector>&,
        //     const scalarField&,
        //     const Pstream::commsTypes commsType
        // ) const;



    // Member functions

        // Access
            scalarField fluxCorrectionFactors() const;  

            bool correctFluxAndAreas() const
            {
                return correctFluxAndAreas_;
            }

            virtual void updateCoeffs();

            wordList connectedPatches() const
            {
                return connectedPatches_;
            }

            scalarField massConservationCoeffs() const;

            //- Values of alphaRhoPhi on the patch with index patchi, mapped
            //  to the faces of this patch: the neighbour patch through the
            //  AMI of this patch, a connected patch through the AMI of its
            //  own neighbour, a duplicate of this patch
            tmp<scalarField> mappedFlux(const label patchi) const;

            //- Map (and resize as needed) from self given a mapping object
            virtual void autoMap(const fvPatchFieldMapper&);

            //- Reverse map the given fvPatchField onto this fvPatchField
            virtual void rmap(const fvPatchField<vector>&, const labelList&);


        //- Write
        virtual void write(Ostream&) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam
//  * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
