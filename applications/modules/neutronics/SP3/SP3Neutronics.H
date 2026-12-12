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
    Foam::solvers::SP3Neutronics

Description
    Multi-group simplified P3 (SP3) neutron transport solver on the solve
    sequence of spatialNeutronics. Reference publications [@FIORINA201524]
    [@FIORINA201515226] [@FIORINA2017419].

    Each energy group has two unknowns, the zeroth moment fluxStar<g> and
    the second moment fluxStar2<g>, each times the discontinuity factor f,
    solved one after the other in each inner iteration; the scalar flux is
    \f[
        \phi_g = \frac{\Phi^*_{0,g} - 2 \Phi^*_{2,g}}{f_g}
    \f]
    in the cells and on the boundary faces: the patches of flux<g> (those
    of defaultFlux) are not evaluated. The zeroth-moment equation is the
    diffusion equation of the group with the second moment in its removal
    and time-derivative sources. The second-moment equation has the
    diffusion coefficient \f$3/(7 \Sigma_{t,g} f_g)\f$ and the removal
    coefficient \f$(5 \Sigma_{t,g}/3 + 4 \Sigma_{r,g}/3)/f_g\f$: in both
    equations every term in the moments times f is divided by f. The total
    cross section \f$\Sigma_{t,g}\f$ (removal plus in-group scattering) must be
    positive in every cell: the solver stops with an error naming the group
    and the cell zones where it is 0 (SP3 is not valid in void), and warns
    once per group and run where it is negative (cross sections extrapolated
    outside the states of nuclearData), since the second-moment diffusion
    coefficient is negative there. The coupling of the two moments and the
    delayed and in-scatter sources are explicit. The fission source is that
    of the start of the call in eigenvalue mode; in transient mode it is
    updated after the solves of each group, and the prompt fission of the
    group itself is implicit in its zeroth moment. The albedoSP3
    patches of each moment read the other moment through the work field
    fluxStarAlbedo and a diffusion coefficient through Dalbedo: D of the
    group for the zeroth moment, \f$1/(3 \Sigma_{t,g})\f$ for the second,
    whose albedoSP3 condition multiplies it by 27/35 to
    \f$9/(35 \Sigma_{t,g})\f$, the diffusion coefficient of the
    second-moment equation in its standard form (the solved equation is
    that form times 5/3), so that both conditions are the P3 Marshak
    conditions.
    The second-moment operator is assembled before each solve, and so is the
    zeroth-moment operator in eigenvalue mode and, when the zeroth moments
    have albedoSP3 patches, in transient mode, so that their condition
    reads the second moment of the latest inner iteration; otherwise the
    transient zeroth-moment operators are assembled once per call.

    Fields, besides those of spatialNeutronics:
    \table
        Name         | Unit   | Read       | Written
        defaultFlux2 | 1/m2/s | must       | yes
        fluxStar2<g> | 1/m2/s | if present | yes
    \endtable

    With 21 or more energy groups the second moments are named
    fluxStar2nd<g> (fluxStar2nd0, fluxStar2nd1, ...), with a warning at
    construction: "fluxStar2" + g would be the name of fluxStar<g + 20>
    (fluxStar20 is both), so that the second moments of the first groups
    would not be registered and written, and would be read from the zeroth
    moments of groups 20 and up. A name ending in "_<digits>" would collide
    with OpenFOAM's old-time names (fluxStar2_0 is the old time of
    fluxStar2).

    With adjustDiscFactors true (eigenvalue mode) the discontinuity factors
    are adjusted with fluxStar - 2 fluxStar2, the factor times the scalar
    flux, as diffusion adjusts them with its fluxStar.

    fvSolution neutronTransport, read at every call: integralPredictor,
    implicitPredictor and aitkenAcceleration (default false each). The
    Aitken extrapolation of the inner iterations follows the series of the
    integrals of the zeroth moments and scales both moments of a group by
    the same factor.

\mainauthor
    Carlo Fiorina <carlo.fiorina@outlook.com; carlo.fiorina@epfl.ch;>,
    EPFL (Switzerland): author of this file, SP3Neutronics.C and the
    acceleration snippets that it includes (include/integralPredictorSP3.H,
    include/implicitPredictorSP3.H, include/aitkenAccelerationSP3.H)

SourceFiles
    SP3Neutronics.C

\par Documentation
    SP3Neutronics.yaml

\*---------------------------------------------------------------------------*/

#ifndef SP3Neutronics_H
#define SP3Neutronics_H

#include "spatialNeutronics.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace solvers
{

/*---------------------------------------------------------------------------*\
                          Class SP3Neutronics Declaration
\*---------------------------------------------------------------------------*/

class SP3Neutronics
:
    public spatialNeutronics
{
    // Private Data

        //- Template of fluxStar2_ "defaultFlux2" [1/m2/s]; must be read,
        //  written
        volScalarField defaultFlux2_;

        //- Second moment times discontinuity factor "fluxStar2<g>"
        //  ("fluxStar2nd<g>" with 21 or more groups) [1/m2/s], unknown of
        //  the second-moment equations; read if present, written
        PtrList<volScalarField> fluxStar2_;

        //- Per group: the warning of checkTotalCrossSection() about a
        //  negative total cross section was printed (once per run)
        boolList negativeSigmaTWarned_;

        //- Whether a zeroth moment has albedoSP3 patches, whose condition
        //  reads the second moment of the group (fluxStarAlbedo)
        bool zerothMomentAlbedo_;

        //- Aitken state of the current call
        aitkenState aitken_;


    // Private Member Functions

        //- Read the predictor flags and aitkenAcceleration of fvSolution
        //  neutronTransport; reset the Aitken state
        virtual void readControls
        (
            const dictionary& neutronTransport
        ) override;

        //- Scalar flux [1/m2/s] of group energyI from the two moments,
        //  (fluxStar - 2 fluxStar2)/discFactor
        tmp<volScalarField> scalarFlux(const label energyI) const;

        //- Scalar fluxes from the two moments: flux = scalarFlux
        virtual void updateFluxes() override;

        //- Check the total cross section sigmaTotal [1/m] of group
        //  energyI, which the second-moment equation divides by: stop with
        //  an error naming the group and the cell zones where it is 0
        //  (void), warn once per group and run where it is negative, so
        //  that the second-moment diffusion coefficient is negative there;
        //  nothing otherwise. Collective in parallel
        void checkTotalCrossSection
        (
            const label energyI,
            const volScalarField& sigmaTotal
        );

        //- Scale fluxStar_ and fluxStar2_ by pTarget_/pTot, for the total
        //  power pTot [W], and set flux_ to the scalar flux
        virtual void normalise(const scalar pTot) override;

        //- Albedo work fields of the zeroth moment of group energyI: Dalbedo
        //  = D of the group, fluxStarAlbedo = its second moment
        virtual void setAlbedoFields(const label energyI) override;

        //- Zeroth-moment operator of group energyI: leakage and removal,
        //  and in transient mode the time derivative and the prompt fission
        //  of the group itself, implicit in fluxStar<g>. Its albedoSP3
        //  patches read Dalbedo and fluxStarAlbedo, which the caller sets
        //  first (setAlbedoFields())
        virtual tmp<fvMatrix<scalar>> groupOperator
        (
            const label energyI
        ) const override;

        //- Whether each zeroth-moment operator is assembled just before its
        //  solve: in eigenvalue mode, and in transient mode when the zeroth
        //  moments have albedoSP3 patches, so that their condition reads
        //  the second moment of the latest inner iteration
        virtual bool assembleAtSolve() const override;

        //- One inner iteration: for each group, the zeroth-moment equation
        //  and then the second-moment equation, each solved once with the
        //  explicit sources; neutroResidual is set to the largest initial
        //  residual of the solves. In transient mode the fission source is
        //  updated group by group: the group's contribution is taken out
        //  before its solves (its fluxStar part is in the operator, its
        //  fluxStar2 part in the source of the zeroth moment; the second
        //  moment uses the scalar flux after the zeroth-moment solve) and
        //  added with the new scalar flux after them. The time derivatives
        //  are in transient mode only. The coefficient fields of the group
        //  (time coefficient of both moments, transient mode; Dalbedo,
        //  diffusion and removal coefficients of the second moment, from one
        //  total cross section) are built for the group and freed after it
        virtual void solveGroups(scalar& neutroResidual) override;

        //- Log line "neutroResidual (neutroIter: <n>): <r> after Aitken
        //  no: <m>", with the number of Aitken extrapolations of the call
        virtual void printIterationResidual
        (
            const label neutroIter,
            const scalar neutroResidual
        ) const override;

        //- Log line "Final neutroResidual at neutroIter no <n>: <r> -
        //  pow:<P>"
        virtual void printFinalResidual
        (
            const label neutroIter,
            const scalar neutroResidual,
            const scalar pTot
        ) const override;

        //- With adjustDiscFactors true, adjust the discontinuity factors
        //  (eigenvalue mode) with discFactor*flux = fluxStar - 2 fluxStar2,
        //  the counterpart of the fluxStar of diffusion, so that the zone
        //  integrals of the scalar flux reproduce the ratios of
        //  integralFlux; nothing otherwise
        virtual void adjustDiscFactors() override;

        //- Set the albedo work fields for the albedoSP3 patches of the
        //  second moment of group energyI: fluxStarAlbedo = the zeroth
        //  moment, Dalbedo = 1/(3 sigmaTotal), with the total cross
        //  section sigmaTotal [1/m] (the P3 Marshak condition: albedoSP3
        //  uses (27/35) Dalbedo = 9/(35 sigmaTotal))
        void setSecondMomentAlbedoFields
        (
            const label energyI,
            const volScalarField& sigmaTotal
        );

        //- Integral predictor of the fluxes, at every call in transient
        //  mode: both moments scaled to the integral that a neutron
        //  balance of the region predicts, the scalar flux rebuilt with
        //  the SP3 relation; checkTotalCrossSection() of each group
        //  before its second-moment boundary values
        //  (SP3/include/integralPredictorSP3.H)
        virtual void integralPredictor() override;

        //- Implicit predictor of the fluxes, at every call in transient
        //  mode (SP3/include/implicitPredictorSP3.H)
        virtual void implicitPredictor() override;

        //- Aitken extrapolation of the inner iterations, at the start of
        //  each inner iteration with aitkenAcceleration
        //  (SP3/include/aitkenAccelerationSP3.H)
        void aitkenAcceleration();


public:

    //- Runtime type information
    TypeName("SP3Neutronics");


    // Constructors

        //- Construct from the mesh of the neutronics region
        explicit SP3Neutronics(dynamicFvMesh& mesh);

        //- No copy construct
        SP3Neutronics(const SP3Neutronics&) = delete;

        //- No copy assignment
        void operator=(const SP3Neutronics&) = delete;


    //- Destructor
    virtual ~SP3Neutronics() = default;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace solvers
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
