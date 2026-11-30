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
    The zeroth-moment equation is the diffusion equation of the group with
    the second moment in its removal and time-derivative sources. The
    second-moment equation has the diffusion coefficient
    \f$3 f_g/(7 \Sigma_{t,g})\f$ and the removal coefficient
    \f$5 \Sigma_{t,g}/3 + 4 \Sigma_{r,g}/3\f$, with the total cross section
    \f$\Sigma_{t,g}\f$ (removal plus in-group scattering). The coupling of
    the two moments and the fission, delayed and in-scatter sources are
    explicit. The albedoSP3 patches of each moment read the other moment
    through the work field fluxStarAlbedo and the diffusion coefficient
    through Dalbedo.

    Fields, besides those of spatialNeutronics:
    \table
        Name         | Unit   | Read       | Written
        defaultFlux2 | 1/m2/s | must       | yes
        fluxStar2<g> | 1/m2/s | if present | yes
    \endtable

    fvSolution neutronTransport, read at every call: integralPredictor and
    implicitPredictor (default false each); aitkenAcceleration is ignored,
    with a warning at the first time step.

\mainauthor
    Carlo Fiorina <carlo.fiorina@outlook.com; carlo.fiorina@epfl.ch;>,
    EPFL (Switzerland): author of this file, SP3Neutronics.C and the
    acceleration snippets that it includes (include/integralPredictorSP3.H,
    include/implicitPredictorSP3.H)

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
        //  [1/m2/s], unknown of the second-moment equations; read if
        //  present, written
        PtrList<volScalarField> fluxStar2_;


    // Private Member Functions

        //- Read the predictor flags and aitkenAcceleration of fvSolution
        //  neutronTransport
        virtual void readControls
        (
            const dictionary& neutronTransport
        ) override;

        //- Scalar flux [1/m2/s] of group energyI from the two moments,
        //  (fluxStar - 2 fluxStar2)/discFactor
        tmp<volScalarField> scalarFlux(const label energyI) const;

        //- Scalar fluxes from the two moments: flux = scalarFlux
        virtual void updateFluxes() override;

        //- Scale fluxStar_ and fluxStar2_ by pTarget_/pTot, for the total
        //  power pTot [W], and set flux_ to the scalar flux
        virtual void normalise(const scalar pTot) override;

        //- Albedo work fields of the zeroth moment of group energyI: Dalbedo
        //  = D of the group, fluxStarAlbedo = its second moment
        virtual void setAlbedoFields(const label energyI) override;

        //- Zeroth-moment operator of group energyI: time derivative,
        //  leakage and removal. Its albedoSP3 patches read Dalbedo and
        //  fluxStarAlbedo, which the caller sets first (setAlbedoFields())
        virtual tmp<fvMatrix<scalar>> groupOperator
        (
            const label energyI
        ) const override;

        //- One inner iteration: for each group, the zeroth-moment equation
        //  and then the second-moment equation, each solved twice with the
        //  explicit sources; neutroResidual is set to the largest initial
        //  residual of the first solves. The coefficient fields of the
        //  group (time coefficient of both moments; Dalbedo, diffusion and
        //  removal coefficients of the second moment, from one total cross
        //  section) are built for the group and freed after it
        virtual void solveGroups(scalar& neutroResidual) override;

        //- Log line "neutroResidual (neutroIter: <n>): <r> after Aitken
        //  no: 0" (SP3 applies no Aitken extrapolation)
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

        //- Integral predictor of the fluxes, at every call in transient
        //  mode (SP3/include/integralPredictorSP3.H)
        virtual void integralPredictor() override;

        //- Implicit predictor of the fluxes, at every call in transient
        //  mode (SP3/include/implicitPredictorSP3.H)
        virtual void implicitPredictor() override;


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


    // Member Functions

        //- Solve the neutronics of one call: the sequence of
        //  spatialNeutronics, with the warning that aitkenAcceleration is
        //  ignored after the controls are read
        virtual void correctPhysics() override;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace solvers
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
