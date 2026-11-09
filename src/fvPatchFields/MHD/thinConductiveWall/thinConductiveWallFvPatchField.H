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
        j_n = -\nabla_t\cdot\left(\Sigma_w \nabla_t \phi\right), \qquad
        \Sigma_w = \sigma_w t_w
    $$
    with j_n the current density from the fluid into the wall (normal n
    pointing out of the fluid), \nabla_t the gradient along the wall and
    \Sigma_w the wall conductance [S] (cwall). cwall 0 gives an insulating
    wall.

    The wall current is implicit in the potential equation (formulation
    proposed by G. Nervi). The wall is discretised on the patch faces, and
    the potential of the wall at a face is that of its wall cell. Two
    neighbouring wall faces f and g, with wall cells P and Q, exchange the
    current G_fg (\phi_P - \phi_Q) along the wall, with
    $$
        G_{fg} = \frac{2\,\Sigma_{w,f}\Sigma_{w,g}}{\Sigma_{w,f} + \Sigma_{w,g}}
                 \frac{l_e}{d_{fg}}
    $$
    where l_e is the length of their common edge and d_fg the distance
    between the face centres. manipulateMatrix() adds G_fg to the potential
    matrix on the mesh face between P and Q (an internal, processor or
    cyclic face), and the matrix sees the wall-normal gradient
    (U x B0).n only. After the solve, correctWallCurrent() sets the gradient
    from the current balance of each wall face,
    $$
        \left.\frac{\partial\phi}{\partial n}\right|_f
      = \left(\mathbf{U}\times\mathbf{B}_0\right)_f\cdot\hat{\mathbf{n}}
      - \frac{I_f}{\sigma_f |\mathbf{S}_f|}
    $$
    with I_f the net current from face f to its neighbours along the wall
    and \sigma_f the conductivity of the fluid on the face, and
    correctCurrentFlux() moves the wall current from the faces between wall
    cells to the wall faces of the face current. Where the wall ends on a
    face of its wall cell whose potential condition fixes the value (e.g. a
    plane of antisymmetry), the last wall element is connected to the
    boundary value of that face. onePhaseMHD calls the three functions; the
    condition reads the fields UxBf and sigma.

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
    - Mesh: the wall cells of two neighbouring wall faces must share a face
      (hexahedral or prism layers along the wall). The wall may continue
      across processor and cyclic patches. The run stops at the first
      potential solve if the wall continues across another coupled patch
      (e.g. cyclicAMI), at a convex corner, onto another conducting
      thin-wall patch with other wall cells (use one patch: cwall can be
      nonuniform), or onto a face of fixed potential of another cell.
      maxUncoupledFraction (default 0) lets the run continue where a few
      neighbouring wall faces have wall cells without a common face (e.g.
      kinks of a snapped surface): no wall conductance across those edges,
      reported once; the run stops if their length exceeds that fraction of
      the length of all the edges between wall cells
    - Corners: where a cell has this condition (with cwall > 0) on two
      faces, or together with integralHartmann, the two walls share the
      potential of the cell, and the current from one wall to the other
      crosses the cell as fluid current. Not verified: onePhaseMHD stops
      (override: allowThinWallCorners). Model such walls as solid regions,
      or make one of them insulating over its whole length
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

\contribution
    Carlo Fiorina <carlo.fiorina@tamu.edu>, Texas A&M University (USA), 2026:
    the implicit wall current (conductances in the potential matrix, across
    processor and cyclic patches and to faces of fixed potential), the
    wall-current correction of the face current, the restart of the wall
    gradient, and fixes

\*---------------------------------------------------------------------------*/

#ifndef Foam_thinConductiveWallFvPatchField_H
#define Foam_thinConductiveWallFvPatchField_H

#include "fvPatchField.H"
#include "surfaceFieldsFwd.H"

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

        //- Largest length of the edges between wall faces whose wall cells
        //  share no face, as a fraction of the length of all the edges
        //  between different wall cells: such edges get no wall conductance.
        //  0 (default): the run stops at the first one
        scalar maxUncoupledFraction_;

        //- Wall-normal gradient of the EMF, (U x B0).n: the gradient that
        //  the potential matrix sees. The wall current enters the matrix
        //  through the conductances of manipulateMatrix()
        scalarField emfGrad_;

        //- Warned that UxBf is missing during a run
        bool warnedNoUxBf_ = false;

        //- Time index at construction: solvers advance it, utilities read
        //  the field without advancing it
        label timeIndex0_;

        // Pairs of neighbouring wall faces with different wall cells, built
        // on first use (buildCouplings())

            //- Pairs within the patch: the two faces, the mesh face between
            //  their wall cells, and the edge length over the distance
            //  between the face centres
            mutable labelList couplingFace0_;
            mutable labelList couplingFace1_;
            mutable labelList couplingMeshFace_;
            mutable scalarField couplingLbyD_;

            //- Pairs across coupled patches (processor, cyclic): the wall
            //  face, the coupled face of its wall cell through the edge
            //  (patch, and face of that patch), and the edge length over
            //  the distance between the face centres
            mutable labelList cplWallFace_;
            mutable labelList cplPatch_;
            mutable labelList cplFace_;
            mutable scalarField cplLbyD_;

            //- Wall faces whose edge lies on a fixed-value potential face of
            //  their wall cell, where the wall ends (e.g. a plane of
            //  antisymmetry): the wall face, the boundary face (patch, and
            //  face of that patch), and the edge length over the distance
            //  from the face centre to the edge
            mutable labelList bndWallFace_;
            mutable labelList bndPatch_;
            mutable labelList bndFace_;
            mutable scalarField bndLbyD_;

            //- Built
            mutable bool couplingsBuilt_ = false;

        //- Conductances [S] of the pairs and of the links to fixed-value
        //  faces, set by updateConductances()
        mutable scalarField couplingG_;
        mutable scalarField cplG_;
        mutable scalarField bndG_;


    // Private Member Functions

        //- Build the pairs of neighbouring wall faces. Exchanges data across
        //  coupled patches: call on all processors
        void buildCouplings() const;

        //- For each pair across a coupled patch, the value of the given
        //  wall-face field at the wall face on the other side (-1 if there
        //  is none). Exchanges data: call on all processors
        tmp<scalarField> swapToPairs(const scalarField& wallValues) const;

        //- Conductance [S] of each pair (couplingG_, cplG_): the wall
        //  conductance, the harmonic mean of the two faces', times l/d; and
        //  of each link to a fixed-value face (bndG_): the wall conductance
        //  of the face times l/d. Exchanges data: call on all processors
        void updateConductances() const;


protected:

    // Protected Member Functions

        //- Wall conductance [S] of each face: cwall
        virtual tmp<scalarField> wallConductance() const;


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

            //- Update the EMF gradient from the field UxBf of the fluid
            //  region; keep it if UxBf is not registered
            virtual void updateCoeffs();

            //- Add the wall conductances to the potential matrix, between
            //  the wall cells of neighbouring wall faces, on the mesh face
            //  that separates them
            virtual void manipulateMatrix(fvMatrix<scalar>& matrix);

            //- After a potential solve: set the wall-normal gradient from
            //  the wall balance, the current into each wall face being its
            //  net wall current to the neighbouring faces
            void correctWallCurrent();

            //- Correct the face current flux sigma_f (U x B0).S - flux of the
            //  potential equation: remove the wall path from the faces
            //  between wall cells, and set the current into the wall on the
            //  wall faces
            void correctCurrentFlux(surfaceScalarField& Jflux) const;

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
