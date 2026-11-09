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

\*---------------------------------------------------------------------------*/

#include "harmonicTensor.H"
#include "fvMesh.H"
#include "linear.H"

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

template<class Type>
Type Foam::harmonicTensor<Type>::normalHarmonic
(
    const Type& Kf,
    const Type& Ko,
    const Type& Kn,
    const vector& n,
    const scalar w
)
{
    const scalar KoN = n & Ko & n;
    const scalar KnN = n & Kn & n;

    // Series resistances of the two half-cells; w is the linear owner
    // weight, so the owner resistance scales with 1 - w. A zero coefficient
    // on either side blocks the face (no division by zero)
    scalar Gh = 0;

    if (KoN > VSMALL && KnN > VSMALL)
    {
        Gh = 1.0/((1.0 - w)/KoN + w/KnN);
    }

    return Kf + (Gh - (n & Kf & n))*Type(sqr(n));
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class Type>
Foam::tmp<Foam::GeometricField<Type, Foam::fvsPatchField, Foam::surfaceMesh>>
Foam::harmonicTensor<Type>::interpolate
(
    const GeometricField<Type, fvPatchField, volMesh>& vf
) const
{
    const fvMesh& mesh = this->mesh();

    tmp<GeometricField<Type, fvsPatchField, surfaceMesh>> tKf
    (
        linearInterpolate(vf)
    );
    GeometricField<Type, fvsPatchField, surfaceMesh>& Kf = tKf.ref();

    const surfaceScalarField& w = mesh.weights();
    const surfaceVectorField nf(mesh.Sf()/mesh.magSf());

    const labelUList& own = mesh.owner();
    const labelUList& nei = mesh.neighbour();

    forAll(own, facei)
    {
        Kf[facei] = normalHarmonic
        (
            Kf[facei],
            vf[own[facei]],
            vf[nei[facei]],
            nf[facei],
            w[facei]
        );
    }

    // Coupled patches (processor, cyclic) as internal faces; other patches
    // keep the boundary value
    forAll(Kf.boundaryField(), patchi)
    {
        const fvPatchField<Type>& vfp = vf.boundaryField()[patchi];

        if (vfp.coupled())
        {
            const Field<Type> Ko(vfp.patchInternalField());
            const Field<Type> Kn(vfp.patchNeighbourField());
            const vectorField& np = nf.boundaryField()[patchi];
            const scalarField& wp = w.boundaryField()[patchi];

            fvsPatchField<Type>& Kfp = Kf.boundaryFieldRef()[patchi];

            forAll(Kfp, facei)
            {
                Kfp[facei] = normalHarmonic
                (
                    Kfp[facei],
                    Ko[facei],
                    Kn[facei],
                    np[facei],
                    wp[facei]
                );
            }
        }
    }

    return tKf;
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
    makeSurfaceInterpolationTypeScheme(harmonicTensor, tensor)
    makeSurfaceInterpolationTypeScheme(harmonicTensor, symmTensor)
}

// ************************************************************************* //
