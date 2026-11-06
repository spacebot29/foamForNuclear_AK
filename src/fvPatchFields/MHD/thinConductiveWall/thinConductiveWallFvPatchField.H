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
    Foam::thinConductiveWallFvPatchField

Description
    Electric-potential boundary condition for a thin wall of finite
    electrical conductivity with an insulating exterior, without meshing the
    wall (thin-wall condition, Müller and Bühler 2001). The current that
    enters the wall flows along it:
    $$
        j_n = -\Sigma_w \nabla_t^2 \phi, \qquad \Sigma_w = \sigma_w t_w
    $$
    with j_n the current density from the fluid into the wall (normal n
    pointing out of the fluid), \nabla_t the gradient along the wall and
    \Sigma_w the wall conductance [S] (cwall). The condition imposes,
    explicitly, the wall-normal gradient of the potential
    $$
        \left.\frac{\partial\phi}{\partial n}\right|_f
      = r \left.\frac{\partial\phi}{\partial n}\right|_c
      + r\,\Delta n \left(\nabla^2\phi\right)_c
      + (1 - r)\left(\mathbf{U}\times\mathbf{B}_0\right)_f\cdot\hat{\mathbf{n}}
    $$
    with the wall conductance ratio c_l = \Sigma_w/(\sigma_f \Delta n),
    r = c_l/(1 + c_l), \Delta n the distance from the cell centre c to the
    wall face f, and \sigma_f the conductivity of the fluid on the face.
    cwall 0 gives an insulating wall.

    The condition reads the fields gradPot, surfLap, UxBf and sigma that
    onePhaseMHD registers.

    References:
    \verbatim
        I. Morozov, Magnetohydrodynamic solver development for liquid metal
        fusion blanket simulation in foamForNuclear, MSc thesis, ETH Zürich,
        2026.
        U. Müller, L. Bühler, Magnetofluiddynamics in Channels and
        Containers, Springer, Berlin, 2001.
    \endverbatim

Usage
    Can be used by specifying a wall conductivity [S/m] and thickness [m]:
    \verbatim
    <patchName>
    {
        type            thinConductiveWall;
        sigma_w         1e6;
        t               0.001;
        value           uniform 0;
    }
    \endverbatim

    Or by specifying their product, the wall conductance [S]:
    \verbatim
    <patchName>
    {
        type            thinConductiveWall;
        cwall           uniform 1000;
        value           uniform 0;
    }
    \endverbatim

Notes
    - Corners: where a cell has this condition (with c_w > 0) on two faces,
      or together with integralHartmann, the two wall currents are not
      connected, and onePhaseMHD stops (override: allowThinWallCorners).
      Model such walls as solid regions, or make one of them insulating over
      its whole length. Convex corners, and patches that end next to a fluid
      cell, are not detected
    - cwall is dimensional: for a wall conductance ratio c = sigma_w t_w
      /(sigma_f L), with L the half-width of the duct, cwall = c sigma_f L.
      Pay attention to the normalisation of the conductance ratio when using
      cases from the literature
    - The fluid conductivity is taken from the field sigma of the fluid
      region, so it is not a parameter of the condition

SourceFiles
    thinConductiveWallFvPatchField.C

\mainauthor
    Igor Morozov <igor.morozov@epfl.ch; igoryau@gmail.com>, EPFL (Switzerland);
    Giovanni Nervi <giovanni.nervi@epfl.ch>, EPFL (Switzerland)

\*---------------------------------------------------------------------------*/

#ifndef Foam_thinConductiveWallFvPatchField_H
#define Foam_thinConductiveWallFvPatchField_H

#include "fvPatchField.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
               Class thinConductiveWallFvPatchField Declaration
\*---------------------------------------------------------------------------*/

class thinConductiveWallFvPatchField
:
    public fvPatchField<scalar>
{
    // Private Data

        //- Value field
        Field<scalar> refValue_;

        //- Normal gradient field
        Field<scalar> refGrad_;

        //- Fraction (0-1) of value used for boundary condition
        scalarField valueFraction_;

        //- Wall conductance sigma_w t_w [S] of each face
        scalarField cwall_;

        //- Warned that gradPot is missing during a run
        bool warnedNoGradPot_ = false;

        //- Time index at construction: solvers advance it, utilities read
        //  the field without advancing it
        label timeIndex0_;

public:

    //- Runtime type information
    TypeName("thinConductiveWall");


    // Constructors

        //- Construct from patch and internal field
        thinConductiveWallFvPatchField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&
        );

        //- Construct from patch and internal field,
        //- initialise as zero-gradient
        thinConductiveWallFvPatchField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const Foam::zero
        );

        //- Construct from patch, internal field and dictionary
        thinConductiveWallFvPatchField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const dictionary&
        );

        //- Construct by mapping the given thinConductiveWallFvPatchField
        //- onto a new patch
        thinConductiveWallFvPatchField
        (
            const thinConductiveWallFvPatchField&,
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const fvPatchFieldMapper&
        );

        //- Construct as copy setting internal field reference
        thinConductiveWallFvPatchField
        (
            const thinConductiveWallFvPatchField&,
            const DimensionedField<scalar, volMesh>&
        );

        //- No copy without an internal field
        thinConductiveWallFvPatchField
        (
            const thinConductiveWallFvPatchField&
        ) = delete;

        //- Clone with an internal field reference
        virtual tmp<fvPatchField<scalar>> clone
        (
            const DimensionedField<scalar, volMesh>& iF
        ) const
        {
            return fvPatchField<scalar>::Clone(*this, iF);
        }


    // Member Functions

        //- False: this patch field does not fix a value.
        virtual bool fixesValue() const { return false; }

        //- False: this patch field is not altered by assignment.
        virtual bool assignable() const { return false; }


        // Return defining fields

            //- Reference value, zero
            virtual Field<scalar>& refValue()
            {
                return refValue_;
            }

            //- Reference value, zero (const access)
            virtual const Field<scalar>& refValue() const
            {
                return refValue_;
            }

            //- Imposed wall-normal gradient of the potential
            virtual Field<scalar>& refGrad()
            {
                return refGrad_;
            }

            //- Imposed wall-normal gradient of the potential (const access)
            virtual const Field<scalar>& refGrad() const
            {
                return refGrad_;
            }

            //- Value fraction, zero: the condition is of Neumann type
            virtual scalarField& valueFraction()
            {
                return valueFraction_;
            }

            //- Value fraction, zero (const access)
            virtual const scalarField& valueFraction() const
            {
                return valueFraction_;
            }

            //- Wall conductance [S]
            virtual scalarField& cwall()
            {
                return cwall_;
            }

            //- Wall conductance [S] (const access)
            virtual const scalarField& cwall() const
            {
                return cwall_;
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
                const fvPatchField<scalar>&,
                const labelList&
            );


        // Evaluation functions

            //- Return gradient at boundary
            virtual tmp<Field<scalar>> snGrad() const;

            //- Evaluate the patch field
            virtual void evaluate
            (
                const Pstream::commsTypes commsType =
                    Pstream::commsTypes::buffered
            );

            //- Update the imposed gradient from the fields of the fluid
            //  region (gradPot, surfLap, UxBf, sigma); keep it if gradPot
            //  is not registered
            virtual void updateCoeffs();

            //- Return the matrix diagonal coefficients corresponding to the
            //  evaluation of the value of this patchField with given weights
            virtual tmp<Field<scalar>> valueInternalCoeffs
            (
                const tmp<scalarField>&
            ) const;

            //- Return the matrix source coefficients corresponding to the
            //  evaluation of the value of this patchField with given weights
            virtual tmp<Field<scalar>> valueBoundaryCoeffs
            (
                const tmp<scalarField>&
            ) const;

            //- Return the matrix diagonal coefficients corresponding to the
            //  evaluation of the gradient of this patchField
            virtual tmp<Field<scalar>> gradientInternalCoeffs() const;

            //- Return the matrix source coefficients corresponding to the
            //  evaluation of the gradient of this patchField
            virtual tmp<Field<scalar>> gradientBoundaryCoeffs() const;


        //- Write
        virtual void write(Ostream&) const;


    // Member Operators

        // Assignments are ignored: the value is set by evaluate() only

        //- Ignored
        virtual void operator=(const UList<scalar>&) {}

        //- Ignored
        virtual void operator=(const fvPatchField<scalar>&) {}
        //- Ignored
        virtual void operator+=(const fvPatchField<scalar>&) {}
        //- Ignored
        virtual void operator-=(const fvPatchField<scalar>&) {}
        //- Ignored
        virtual void operator*=(const fvPatchField<scalar>&) {}
        //- Ignored
        virtual void operator/=(const fvPatchField<scalar>&) {}

        //- Ignored
        virtual void operator+=(const Field<scalar>&) {}
        //- Ignored
        virtual void operator-=(const Field<scalar>&) {}

        //- Ignored
        virtual void operator*=(const Field<scalar>&) {}
        //- Ignored
        virtual void operator/=(const Field<scalar>&) {}

        //- Ignored
        virtual void operator=(const scalar&) {}
        //- Ignored
        virtual void operator+=(const scalar&) {}
        //- Ignored
        virtual void operator-=(const scalar&) {}
        //- Ignored
        virtual void operator*=(const scalar) {}
        //- Ignored
        virtual void operator/=(const scalar) {}
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
