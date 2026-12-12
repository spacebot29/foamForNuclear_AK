/*---------------------------------------------------------------------------*\
|       ______          _   __           ______                               |
|      / ____/  ___    / | / /          / ____/  ____   ____ _   ____ ___     |
|     / / __   / _ \  /  |/ /  ______  / /_     / __ \ / __ `/  / __ `__ \    |
|    / /_/ /  /  __/ / /|  /  /_____/ / __/    / /_/ // /_/ /  / / / / / /    |
|    \____/   \___/ /_/ |_/          /_/       \____/ \__,_/  /_/ /_/ /_/     |
|    Copyright (C) 2015 - 2022 EPFL                                           |
|                                                                             |
|    Built on OpenFOAM v2512                                                  |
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
    Foam::albedoSP3FvPatchField

Description
    Albedo boundary condition for SP3 or diffusion calculations. Please note that the
    boundary condition needs to be set both for first and second moments in SP3.

    The condition is the Marshak condition imposed with the value phi_P of
    the boundary cell: the normal gradient is snGrad = a phi_P + b, with
    \f[
        a = -\frac{\gamma}{D}, \qquad
        b = \frac{3}{4} \frac{\gamma}{D} \phi_{2,b}
    \f]
    on the zeroth moment and
    \f[
        a = -\frac{21}{20} \frac{\gamma}{(27/35) D}, \qquad
        b = \frac{3}{20} \frac{\gamma}{(27/35) D} \Phi_{0,b}
    \f]
    on the second moment (forSecondMoment true), where D is the field named
    by diffCoeffName and phi_{2,b}, Phi_{0,b} are the face values of the
    field named by fluxStarAlbedo (the other SP3 moment; 0 in diffusion).
    SP3Neutronics sets D to the diffusion coefficient of the group for the
    zeroth moment and to 1/(3 Sigma_t) for the second, so that (27/35) D is
    9/(35 Sigma_t), the second-moment diffusion coefficient of the P3
    Marshak condition.
    The matrix takes a and b as gradient coefficients. The face value follows
    from the same relation over the distance d = 1/deltaCoeffs between the
    cell centre and the face,
    \f[
        \phi_b = \phi_P + d\,(a \phi_P + b),
    \f]
    in evaluate() and in the value coefficients.
    With faceConsistent true the condition is imposed with the face value
    phi_b = phi_P + d snGrad instead of phi_P, so that the matrix takes
    \f[
        \mathrm{snGrad} = \frac{a \phi_P + b}{1 - a\,d}
    \f]
    (on the zeroth moment snGrad = -gamma (phi_P - (3/4) phi_{2,b})/(D + gamma d),
    with phi_{2,b} = 0 in diffusion); the face value follows from the same
    relation. With faceConsistent false (default) the
    boundary current is larger by the factor 1 - a d (1 + gamma d/D on the
    zeroth moment) and the difference decreases with the size of the
    boundary cells.
    snGrad(), which fvc::laplacian and fvc::snGrad use (the leakage of the
    integral and implicit predictors), returns the same normal gradient as
    the matrix.
    diffCoeffName defaults to Dalbedo and fluxStarAlbedo to fluxStarAlbedo,
    the fields that the diffusion, SP3, adjoint and point-kinetics solvers
    create and set; gamma defaults to 0.5 (vacuum).
    The value entry gives the face values when the field is read, so that a
    run started from a written time continues with the face values of the
    run that wrote it; the neutronics solvers evaluate the patches of the
    default fields (defaultFlux, defaultFlux2) after reading them.

Usage
    \verbatim
    <patchName>
    {
        type            albedoSP3;
        gamma           0.5; // optional (default 0.5); defined as (1-alpha)/(1+alpha)/2, alpha being the albedo coefficient
        diffCoeffName   Dalbedo;  //optional (default Dalbedo); not to be changed
        fluxStarAlbedo  fluxStarAlbedo; //optional (default fluxStarAlbedo); not to be changed
        forSecondMoment false;  //true in case it is a condition for a second moment flux (for SP3 calculations)
        faceConsistent  false;  //optional; true: condition imposed with the face value instead of the cell value
        value           uniform 1;
    }
    \endverbatim

SourceFiles
    albedoSP3FvPatchField.C

\mainauthor Author of this file (and associated .C or included .H files):
    Carlo Fiorina <carlo.fiorina@outlook.com; carlo.fiorina@epfl.ch;>, EPFL (Switzerland)

\*---------------------------------------------------------------------------*/

#ifndef albedoSP3FvPatchField_H
#define albedoSP3FvPatchField_H

#include "fvPatchField.H"
#include "dictionary.H"
#include "addToRunTimeSelectionTable.H"
#include "fvPatchFieldMapper.H"
#include "volFields.H"
#include "uniformDimensionedFields.H"
#include "surfaceFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                           Class albedoSP3FvPatch Declaration
\*---------------------------------------------------------------------------*/

template<class Type>
class albedoSP3FvPatchField
:
    public fvPatchField<Type>
{
    // Private data

    Field<Type> gradient_;

    //- Coeff gamma
    scalar gamma_;

    //- Name of the diffusion coefficient field
    word diffCoeffName_;

    //- Name of the other moment
    word fluxStarAlbedo_;

    //- Bool to change BC based on moment (0 or 2)
    bool forSecondMoment_;

    //- Impose the condition with the face value instead of the value of
    //  the boundary cell (keyword faceConsistent, default false)
    bool faceConsistent_;


    // Private Member Functions

        //- Coefficient a of the Marshak condition snGrad = a phi_P + b
        //  [1/m]
        tmp<scalarField> marshakInternalCoeff() const;

        //- Term b of the Marshak condition snGrad = a phi_P + b, from the
        //  face values of the other moment [unit of the field/m]
        tmp<scalarField> marshakBoundaryCoeff() const;

        //- Coefficient of phi_P in the normal gradient of the matrix and
        //  of evaluate(): a, or a/(1 - a d) with faceConsistent [1/m]
        tmp<scalarField> snGradInternalCoeff() const;

        //- Term of the normal gradient of the matrix and of evaluate()
        //  without phi_P: b, or b/(1 - a d) with faceConsistent
        //  [unit of the field/m]
        tmp<scalarField> snGradBoundaryCoeff() const;

public:

    //- Runtime type information
    TypeName("albedoSP3");


    // Constructors

    //- Construct from patch and internal field
    albedoSP3FvPatchField
    (
        const fvPatch&,
        const DimensionedField<Type, volMesh>&
    );

    //- Construct from patch, internal field and dictionary
    albedoSP3FvPatchField
    (
        const fvPatch&,
        const DimensionedField<Type, volMesh>&,
        const dictionary&
    );

    //- Construct by mapping the given albedoSP3FvPatchField
    //  onto a new patch
    albedoSP3FvPatchField
    (
        const albedoSP3FvPatchField<Type>&,
        const fvPatch&,
        const DimensionedField<Type, volMesh>&,
        const fvPatchFieldMapper&
    );

    //- Construct as copy
    albedoSP3FvPatchField
    (
        const albedoSP3FvPatchField<Type>&
    );

    //- Construct and return a clone
    virtual tmp<fvPatchField<Type> > clone() const
    {
        return tmp<fvPatchField<Type> >
        (
            new albedoSP3FvPatchField<Type>(*this)
        );
    }

    //- Construct as copy setting internal field reference
    albedoSP3FvPatchField
    (
        const albedoSP3FvPatchField<Type>&,
        const DimensionedField<Type, volMesh>&
    );

    //- Construct and return a clone setting internal field reference
    virtual tmp<fvPatchField<Type> > clone
    (
        const DimensionedField<Type, volMesh>& iF
    ) const
    {
        return tmp<fvPatchField<Type> >
        (
            new albedoSP3FvPatchField<Type>(*this, iF)
        );
    }


    // Member functions

    // Return defining fields

    //- Return gradient at boundary
    virtual Field<Type>& gradient()
    {
        return gradient_;
    }

    virtual const Field<Type>& gradient() const
    {
        return gradient_;
    }

    virtual scalar& gamma()
    {
        return gamma_;
    }

    virtual const scalar& gamma() const
    {
        return gamma_;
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
        const fvPatchField<Type>&,
        const labelList&
    );


    // Evaluation functions

    //- Return gradient at boundary
    virtual tmp<Field<Type> > snGrad() const;

    //- Evaluate the patch field
    virtual void evaluate
    (
        const Pstream::commsTypes commsType=Pstream::commsTypes::blocking
    );

    //- Return the matrix diagonal coefficients corresponding to the
    //  evaluation of the value of this patchField with given weights
    virtual tmp<Field<Type> > valueInternalCoeffs
    (
        const tmp<scalarField>&
    ) const;

    //- Return the matrix source coefficients corresponding to the
    //  evaluation of the value of this patchField with given weights
    virtual tmp<Field<Type> > valueBoundaryCoeffs
    (
        const tmp<scalarField>&
    ) const;

    //- Return the matrix diagonal coefficients corresponding to the
    //  evaluation of the gradient of this patchField
    virtual tmp<Field<Type> > gradientInternalCoeffs() const;

    //- Return the matrix source coefficients corresponding to the
    //  evaluation of the gradient of this patchField
    virtual tmp<Field<Type> > gradientBoundaryCoeffs() const;


    //- Write
    virtual void write(Ostream&) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
