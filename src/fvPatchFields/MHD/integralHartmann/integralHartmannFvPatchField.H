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
    condition derives from thinConductiveWall: the wall current is implicit
    in the potential equation, with \Sigma_{eff} in place of \Sigma_w
    (wallConductance()). cwall 0 gives an insulating wall, with the current
    of the Hartmann layer still modelled.

    The condition reads the fields UxBf, sigma and B0, and the
    thermophysical model, of a onePhaseMHD region.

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
      thinConductiveWall (cwall > 0), the two walls share the potential of
      the cell (not verified), and onePhaseMHD stops (override:
      allowThinWallCorners). The mesh requirements of thinConductiveWall
      apply
    - Use a slip velocity condition on the same patch
    - Mesh refinement in the Hartmann layer is not necessary with this
      condition. A Hartmann layer resolved by the first cell would be
      counted twice; such faces are reported once per patch

SourceFiles
    integralHartmannFvPatchField.C

\mainauthor
    Igor Morozov <igor.morozov@epfl.ch; igoryau@gmail.com>, EPFL (Switzerland);
    Giovanni Nervi <giovanni.nervi@epfl.ch>, EPFL (Switzerland)

\contribution
    Carlo Fiorina <carlo.fiorina@tamu.edu>, Texas A&M University (USA), 2026:
    the derivation from the implicit thinConductiveWall, the checks of the
    field direction and of resolved layers, and fixes

\*---------------------------------------------------------------------------*/

#ifndef Foam_integralHartmannFvPatchField_H
#define Foam_integralHartmannFvPatchField_H

#include "thinConductiveWallFvPatchField.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                Class integralHartmannFvPatchField Declaration
\*---------------------------------------------------------------------------*/

class integralHartmannFvPatchField
:
    public thinConductiveWallFvPatchField
{
    // Private Data

        //- Checked the field orientation and the Hartmann-layer resolution
        mutable bool checkedLayer_ = false;


protected:

    // Protected Member Functions

        //- Wall conductance [S] of each face: cwall plus the conductance of
        //  the Hartmann layer, sqrt(sigma_f mu)/|B0.n|
        virtual tmp<scalarField> wallConductance() const;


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

        //- Construct from patch and internal field, initialise as
        //- zero-gradient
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

        //- Construct by mapping the given integralHartmannFvPatchField onto
        //- a new patch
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
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
