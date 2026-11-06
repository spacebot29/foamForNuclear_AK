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
    Foam::integralHartmannFvPatchField

Description
    Electric-potential boundary condition for a Hartmann wall (a wall normal,
    or nearly normal, to B0) whose Hartmann layer is not resolved by the
    mesh: the thin-wall condition of thinConductiveWall, with the
    conductance of the wall plus that of the Hartmann layer (integral
    treatment of the layer, Leboucher 1999, Bühler 1995). The cells next to
    the wall need not resolve the layer.
    $$
        j_n = -\Sigma_{eff} \nabla_t^2 \phi, \qquad
        \Sigma_{eff} = \sigma_w t_w + \sigma_f \delta_H
    $$
    with the Hartmann-layer thickness
    $$
        \delta_H = \frac{1}{|\mathbf{B}_0 \cdot \hat{\mathbf{n}}|}
                   \sqrt{\frac{\mu}{\sigma_f}}
    $$
    where \sigma_f and \mu are the conductivity and the dynamic viscosity of
    the fluid on the wall face, and \hat{n} the unit normal of the wall. The
    wall-normal gradient of the potential is imposed as in
    thinConductiveWall, with \Sigma_{eff} in place of \Sigma_w. cwall 0 gives
    an insulating wall, with the current of the Hartmann layer still
    modelled.

    The condition reads the fields gradPot, surfLap, UxBf, sigma and B0, and
    the thermophysical model, of a onePhaseMHD region.

    References:
    \verbatim
        I. Morozov, Magnetohydrodynamic solver development for liquid metal
        fusion blanket simulation in foamForNuclear, MSc thesis, ETH Zürich,
        2026.
        L. Leboucher, Monotone scheme and boundary conditions for finite
        volume simulation of magnetohydrodynamic internal flows at high
        Hartmann number, J. Comput. Phys. 150 (1999) 181-198.
        L. Bühler, Magnetohydrodynamic flows in arbitrary geometries in
        strong, nonuniform magnetic fields, Fusion Technol. 27 (1995) 3-24.
    \endverbatim

Usage
    Can be used by specifying a wall conductivity [S/m] and thickness [m]:
    \verbatim
    <patchName>
    {
        type            integralHartmann;
        sigma_w         1e6;
        t               0.001;
        value           uniform 0;
    }
    \endverbatim

    Or by specifying their product, the wall conductance [S]:
    \verbatim
    <patchName>
    {
        type            integralHartmann;
        cwall           uniform 1000;
        value           uniform 0;
    }
    \endverbatim

Notes
    - Use only on walls normal or nearly normal to the B field (Hartmann
      walls), not on walls parallel to it: the layer conductance
      sqrt(sigma_f mu)/|B.n| grows without bound as B.n tends to 0. Faces
      with |B.n| < 0.3|B| are reported once per patch
    - Corners: where a cell has this condition on two faces, or together with
      thinConductiveWall (c_w > 0), the two wall currents are not connected,
      and onePhaseMHD stops (override: allowThinWallCorners)
    - Use a slip velocity condition on the same patch
    - Mesh refinement in the Hartmann layer is not necessary with this
      condition. A Hartmann layer resolved by the first cell would be
      counted twice; such faces are reported once per patch

SourceFiles
    integralHartmannFvPatchField.C

\mainauthor
    Igor Morozov <igor.morozov@epfl.ch; igoryau@gmail.com>, EPFL (Switzerland);
    Giovanni Nervi <giovanni.nervi@epfl.ch>, EPFL (Switzerland)

\*---------------------------------------------------------------------------*/

#ifndef Foam_integralHartmannFvPatchField_H
#define Foam_integralHartmannFvPatchField_H

#include "fvPatchField.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                Class integralHartmannFvPatchField Declaration
\*---------------------------------------------------------------------------*/

class integralHartmannFvPatchField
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

        //- Wall conductance sigma_w t_w [S] of each face, without the
        //  Hartmann layer
        scalarField cwall_;

        //- Warned that gradPot is missing during a run
        bool warnedNoGradPot_ = false;

        //- Checked the field orientation and the Hartmann-layer resolution
        bool checkedLayer_ = false;

        //- Time index at construction: solvers advance it, utilities read
        //  the field without advancing it
        label timeIndex0_;

public:

    //- Runtime type information
    TypeName("integralHartmann");


    // Constructors

        //- Construct from patch and internal field
        integralHartmannFvPatchField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&
        );

        //- Construct from patch and internal field,
        //- initialise as zero-gradient
        integralHartmannFvPatchField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const Foam::zero
        );

        //- Construct from patch, internal field and dictionary
        integralHartmannFvPatchField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const dictionary&
        );

        //- Construct by mapping the given integralHartmannFvPatchField
        //- onto a new patch
        integralHartmannFvPatchField
        (
            const integralHartmannFvPatchField&,
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const fvPatchFieldMapper&
        );

        //- Construct as copy setting internal field reference
        integralHartmannFvPatchField
        (
            const integralHartmannFvPatchField&,
            const DimensionedField<scalar, volMesh>&
        );

        //- No copy without an internal field
        integralHartmannFvPatchField
        (
            const integralHartmannFvPatchField&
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

            //- Wall conductance [S], without the Hartmann layer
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
            //  region (gradPot, surfLap, UxBf, sigma, B0, and mu of the
            //  thermophysical model); keep it if gradPot is not registered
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
