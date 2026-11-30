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
    Foam::solvers::SNNeutronics

Description
    Subclass for SN neutronics (Discrete Ordinate).
    Reference publications [@FIORINA201524] [@FIORINA201515226].

$$
\begin{align}
    \frac{1}{v_i} \frac{d \Omega_j \cdot \phi_{i,j}}{dt}
        + \nabla \cdot (\Omega_j \cdot \phi_{i,j})
        + \Sigma_{t,i} \phi_{i,j}
    & = S_{i,j}^I + S_{i,j}^A + S_i^D
        \quad \quad \forall i \wedge j \in [1; G] \times [1; M] \\
    \frac{\partial C_k}{\partial t} + \nabla \cdot (\mathbf{u} C_k) & =
        \frac{\beta_k}{k_{eff}} \sum_{i'=1}^G \nu \Sigma_{f,i'} \phi_{i'}
        - \lambda_k C_k
        \quad \forall k \in [1; N]
\end{align}
$$

with the external source:

$$
\begin{align}
    S_{i,j}^I & = \sum_{i'=1}^G \sum_{j'=1}^M \omega_{j'} \phi_{i',j'} \left(
        \frac{1}{k_{eff}} \nu \Sigma_{f,i'} \chi_{p,i} + \Sigma_{s,i' \rightarrow i}
    \right) \\
    S_{i,j}^A & = \sum_{i'=1}^G \sum_{j'=1}^M \omega_{j'} \phi_{i',j'} \Sigma_{s,i' \rightarrow i} \left(
        \sum_{l=1}^p s_{i' \rightarrow i}^l \frac{2l+1}{2} P_l (\Omega_j \cdot \Omega_{j'})
    \right) \\
    S_i^D & = \chi_{d,i} \sum_k \lambda_k C_k
\end{align}
$$

The anisotropic scattering terms are considered adopting a pth order Legendre
polynomial expansion of the scattering cosine \f$ (\Omega_j \cdot \Omega_{j'}) \f$

\vartable
    \phi_{i,j}              | Neutron flux if the energy group i and direction j
    C_k                     | Precursor k
    S_{i,j}^I               | Isotropic source term
    S_{i,j}^A               | Anisotropic source term
    S_i^D                   | Delayed neutron source term
    \Sigma_{t,i}            | Total cross-section of the energy group i
    \nu \Sigma_{f,i'}       | Fission neutron production cross-sections of the energy group i'
    \Sigma_{s,i' \rightarrow i} | Scattering cross-section from energy i' to energy i
    k_{eff}                 | Multiplication factor
    \chi_{p,i}              | Prompt emission neutrons emitted in the energy group i
    \chi_{d,i}              | Delayed emission neutrons emitted in the energy group i
    \lambda_k               | Decay constant of the precursor group k
    \beta_k        | Delayed neutron fraction for the kth delayed neutron precursor group
    \omega_{j'}             | Normalized quadrature weight associated to the direction \f$ \Omega_{j'} \f$
    s_{i \rightarrow i'}^l  | lth Legendre coefficient of the scattering cross-section \f$ \Sigma_{s,i \rightarrow i'} \f$
    P_l                     | lth Legendre polynomial
    \mathbf{u}          | Fuel velocity
    v_i                     | Average neutron velocity of the energy group i
    \Omega_j                | Unit vector of the angular direction j
\endvartable

    The cross sections, the scalar fluxes flux<g>, defaultFlux, the fission
    and delayed neutron sources (neutroSource and delayedNeutroSource, both
    written), the precursors, the power and keff come from
    spatialNeutronics. The solver keeps its own sequence in correctPhysics():
    the precursor equations are solved once per call, before the outer
    iterations, and at the first time step in eigenvalue mode the fluxes are
    normalised after that precursor solve.

\mainauthor of this file (and associated .C or included .H files):
    Derived by Carlo Fiorina <carlo.fiorina@outlook.com; carlo.fiorina@epfl.ch;> (EPFL, Switzerland)
    from the work of Manuele Aufiero, "DEVELOPMENT OF ADVANCED SIMULATION TOOLS FOR
    CIRCULATING - FUEL NUCLEAR REACTORS", PhD Dissertation, Politecnico Di Milano

SourceFiles
    SNNeutronics.C

\*---------------------------------------------------------------------------*/

#ifndef SNNeutronics_H
#define SNNeutronics_H

#include "spatialNeutronics.H"
#include "SNQuadrature.H"
#include "SNScatteringSource.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace solvers
{

/*---------------------------------------------------------------------------*\
                          Class SNNeutronics Declaration
\*---------------------------------------------------------------------------*/

class SNNeutronics
:
    public spatialNeutronics
{
    // Private Data

        //- Discrete directions, their weights and the Legendre matrices,
        //  from constant/<region>/quadratureSet
        neutronicsModels::SNQuadrature quadrature_;

        //- Face flux "facePhi" [m2] of the direction being solved,
        //  Omega_d . S_f; looked up by the inletOutlet conditions
        surfaceScalarField facePhi_;

        //- Omega_d . S_f [m2] of every direction; not registered
        PtrList<surfaceScalarField> facePhis_;

        //- Angular flux "angularFlux_<g>_<d>" [1/m2/s] per energy group and
        //  direction; read if present, written
        List<PtrList<volScalarField>> angularFlux_;

        //- Scattering and prompt fission sources of the group being
        //  solved, per direction
        neutronicsModels::SNScatteringSource scatteringSource_;

        //- First keff of the Aitken series
        scalar keff0_;

        //- Second keff of the Aitken series
        scalar keff1_;

        //- Third keff of the Aitken series
        scalar keff2_;

        //- Number of keff values in the Aitken series (0 to 2)
        label aitkenIterCounter_;

        //- Number of Aitken extrapolations applied
        label aitkenIterNo_;

        //- aitkenAccelerationEigenvalue of fvSolution neutronTransport
        //  (default false), read at every call
        bool aitkenAccelerationEigenvalue_ = false;

        //- innToOutTolerance of fvSolution neutronTransport (default 0.01),
        //  read at every call: the inner iterations of a group stop when
        //  their residual is below this fraction of the outer residual
        scalar innToOutTolerance_ = 0.01;

        //- maxInnerIter of fvSolution neutronTransport (default 3), read at
        //  every call: maximum number of inner iterations per group
        label maxInnerIter_ = 3;


    // Private Member Functions

        //- Fields of the SN solver: neutroSource and delayedNeutroSource
        //  written; no fluxStar<g>, scatteringSourceExtra, Dalbedo or
        //  fluxStarAlbedo
        static fieldOptions SNFields();

        //- Scalar flux flux_ [1/m2/s] of every group as the weighted sum
        //  of its angular fluxes, then the one-group flux oneGroupFlux_
        void updateScalarFluxes();

        //- Scalar flux flux_ [1/m2/s] of group energyI as the weighted sum
        //  of its angular fluxes
        void updateScalarFlux(const label energyI);

        //- Scale flux_ and angularFlux_ by pTarget_/pTot, for the total
        //  power pTot [W]
        virtual void normalise(const scalar pTot) override;

        //- One outer iteration: for each group, the scattering and fission
        //  sources and the inner iterations, each solving the transport
        //  equation of every direction with the in-group source of that
        //  direction; neutroResidual is set to the largest initial
        //  residual of the solves
        virtual void solveGroups(scalar& neutroResidual) override;

        //- Log line "neutroResidual (neutroIter: <n>): <r> after Aitken
        //  no: <m>", with the number of keff extrapolations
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

        //- Aitken extrapolation of keff_ from its values at three
        //  successive calls (SN/include/aitkenAccelerationEigenvalue.H)
        void aitkenAccelerationEigenvalue();


public:

    //- Runtime type information
    TypeName("SNNeutronics");


    // Constructors

        //- Construct from the mesh of the neutronics region
        explicit SNNeutronics(dynamicFvMesh& mesh);

        //- No copy construct
        SNNeutronics(const SNNeutronics&) = delete;

        //- No copy assignment
        void operator=(const SNNeutronics&) = delete;


    //- Destructor
    virtual ~SNNeutronics() = default;


    // Member Functions

        //- Solve the neutronics of one call: precursor equations, then
        //  outer iterations over the group and direction transport
        //  equations, then power densities and, in eigenvalue mode, keff
        virtual void correctPhysics() override;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace solvers
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
