/*--------------------------------------------------------------------------*\
|       ______ ______ _   __    |                                            |
|      / ____// ____// | / /    | foamForNuclear                             |
|     / /_   / /_   /  |/ /     | Website: https://gitlab.com/foamForNuclear |
|    / __/  / __/  / /|  /      |                                            |
|   /_/    /_/    /_/ |_/       |                                            |
|  Copyright (C) 2015 - 2022 EPFL                                            |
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
    Foam::neutronicsModels::delayedNeutronPrecursors

Description
    Delayed neutron precursors of the spatial neutronics solvers: the
    precursor fields and the solution of the forward and adjoint precursor
    equations.
    With solid fuel, for the precursors per total volume C_k:

    \f[
        (1 - e) \frac{\partial C_k}{\partial t} + \lambda_k C_k
      = \frac{\beta_k}{k_{eff}} F
    \f]

    and with liquid fuel, for the precursors per fuel volume C^*_k, with
    C_k = \alpha C^*_k:

    \f[
        (1 - e) \left[ \frac{\partial (\alpha C^*_k)}{\partial t}
      - C^*_k \frac{\partial \alpha}{\partial t} \right]
      + \lambda_k \alpha C^*_k
      + \nabla \cdot (\phi C^*_k) - C^*_k \nabla \cdot \phi
      - \nabla \cdot (\alpha D_{prec} \nabla C^*_k)
      = \frac{\beta_k}{k_{eff}} F
    \f]

    where e is 1 in eigenvalue mode (no time derivative) and 0 otherwise,
    F the fission source [1/m3/s] of the solver, \beta_k and \lambda_k the
    delayed neutron fraction and decay constant [1/s] of the cross
    sections, \alpha the fuel volume fraction, \phi the precursor face flux
    [m3/s] and D_{prec} the precursor diffusivity [m2/s] of
    liquidFuelTransport (its continuityCoeff() and faceDiffusivity(), shared
    with point kinetics). The terms with C^*_k times the time derivative of
    \alpha and the divergence of \phi are the continuity correction, zero
    for a conservative flux and a fixed fuel fraction. The liquid-fuel
    operator is assembled by precursorTransportEqn(); its convection term
    uses the fvSchemes entry div(phi_,precStar_).

    The adjoint precursors C^+_k of the adjoint diffusion solver follow,
    with solid fuel,

    \f[
        (1 - e) \frac{\partial C^+_k}{\partial t} + \lambda_k C^+_k
      = \lambda_k A_D
    \f]

    and with liquid fuel, for C^{+*}_k with C^+_k = \alpha C^{+*}_k,

    \f[
        (1 - e) \frac{\partial (\alpha C^{+*}_k)}{\partial t}
      + \lambda_k \alpha C^{+*}_k
      - \nabla \cdot (\phi C^{+*}_k)
      - \nabla \cdot (\alpha D_{prec} \nabla C^{+*}_k)
      = \lambda_k A_D
    \f]

    where A_D [1/m2/s] is the sum over the energy groups of the delayed
    neutron spectrum times the adjoint flux (adjointFlux_chiD of the
    solver). The adjoint convection term, with the face flux -\phi and no
    continuity correction, is the adjoint of the corrected forward
    convection; it uses the fvSchemes entry of the forward convection,
    div(phi_,precStar_), so that with Gauss upwind its matrix is the
    transpose of the forward one.
    The adjoint solver runs in eigenvalue mode only.

    Fields, registered on the mesh of the neutronics region, with the
    dimensions given by the solver (diffusion, SP3 and SN: 1/m3; adjoint:
    1/m2/s):
    \table
        Name        | Read       | Written
        defaultPrec | if present | yes
        precStar<k> | if present | yes
        prec<k>     | if present | yes
    \endtable

    precStar<k> and prec<k> are copies of defaultPrec unless their files
    exist. With the name prefix "adjoint" the fields are
    adjointDefaultPrec, adjointPrecStar<k> and adjointPrec<k>.

\mainauthor
    Carlo Fiorina <carlo.fiorina@outlook.com; carlo.fiorina@epfl.ch;>,
    EPFL (Switzerland); Thomas Guilbaud <thomas.guilbaud@epfl.ch>,
    EPFL/Transmutex SA (Switzerland): authors of the diffusion solver and
    of include/precEq.H, from which the code was moved;
    Jun Shi <junshi@berkeley.edu> (equations) and Carlo Fiorina (coding):
    authors of the adjoint diffusion solver and of
    adjointDiffusion/include/precEqAdjoint.H, from which correctAdjoint()
    was moved

\contribution
    Carlo Fiorina <carlo.fiorina@tamu.edu>, Texas A&M University (USA):
    one class for the precursor code of the spatial solvers

SourceFiles
    delayedNeutronPrecursors.C
    precursorTransportEqn.H

\par Documentation
    delayedNeutronPrecursors.yaml

\*---------------------------------------------------------------------------*/

#ifndef delayedNeutronPrecursors_H
#define delayedNeutronPrecursors_H

#include "volFields.H"
#include "autoPtr.H"
#include "XS.H"
#include "liquidFuelTransport.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace neutronicsModels
{

/*---------------------------------------------------------------------------*\
                   Class delayedNeutronPrecursors Declaration
\*---------------------------------------------------------------------------*/

class delayedNeutronPrecursors
{
    // Private Data

        //- Cross sections of the solver (Beta, lambda)
        const XS& xs_;

        //- Liquid-fuel fields of the solver: a reference to its autoPtr,
        //  which is filled after this object is constructed and stays
        //  empty for solid fuel
        const autoPtr<liquidFuelTransport>& transport_;

        //- Coefficient of the time derivative, 1 - eigenvalueNeutronics:
        //  1 in transient mode, 0 in eigenvalue mode, where the equations
        //  are assembled without the time derivative (no old-time level of
        //  the precursors is stored). Its value names the ddt scheme key,
        //  ddt(1,prec<k>)
        const scalar timeFactor_;

        //- Template of the precursor fields "defaultPrec"; read if
        //  present, written
        volScalarField defaultPrec_;

        //- Precursors per fuel volume "precStar<k>"; read if present,
        //  written
        PtrList<volScalarField> precStar_;

        //- Precursors per total volume "prec<k>"; read if present, written
        PtrList<volScalarField> prec_;


public:

    // Constructors

        //- Construct the fields defaultPrec, precStar<k> and prec<k>, in
        //  this order, on the mesh of the neutronics region, with the name
        //  prefix of the solver ("" or "adjoint"), the dimensions dims of
        //  the precursor fields and the eigenvalue flag of the solver
        delayedNeutronPrecursors
        (
            const fvMesh& mesh,
            const XS& xs,
            const autoPtr<liquidFuelTransport>& transport,
            const word& prefix,
            const dimensionSet& dims,
            const bool eigenvalue
        );

        //- No copy construct
        delayedNeutronPrecursors(const delayedNeutronPrecursors&) = delete;

        //- No copy assignment
        void operator=(const delayedNeutronPrecursors&) = delete;


    //- Destructor
    ~delayedNeutronPrecursors() = default;


    // Member Functions

        //- Solve the forward precursor equations, group after group, with
        //  the fission source fissionSource [1/m3/s] and the
        //  multiplication factor keff [-]; with liquid fuel solve for
        //  precStar and set prec = precStar*alpha
        void correct
        (
            const volScalarField& fissionSource,
            const scalar keff
        );

        //- Solve the adjoint precursor equations, group after group, with
        //  the source lambda*chiDelayedFlux, where chiDelayedFlux [1/m2/s]
        //  is the sum over the energy groups of chiDelayed times the
        //  adjoint flux; with liquid fuel solve for precStar, convected
        //  with -phi, and set prec = precStar*alpha
        void correctAdjoint(const volScalarField& chiDelayedFlux);

        //- Set result to the sum over the precursor groups of w[k]*prec[k],
        //  accumulated in ascending k after result *= 0 (delayed neutron
        //  source with w = lambda; delayed term of the adjoint group
        //  equations with w = Beta)
        void weightedSum
        (
            const PtrList<volScalarField>& w,
            volScalarField& result
        ) const;


    // Access

        //- Precursors per total volume
        const PtrList<volScalarField>& prec() const noexcept
        {
            return prec_;
        }

        //- Precursors per fuel volume
        const PtrList<volScalarField>& precStar() const noexcept
        {
            return precStar_;
        }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace neutronicsModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
