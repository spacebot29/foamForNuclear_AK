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
    Foam::neutronicsModels::SNScatteringSource

Description
    Scattering and prompt fission sources of the SN transport equation of
    one energy group g and direction d.

    The extra-group source, from the groups g' other than g,
    \f[
        S^E_{g,d} = \sum_{g' \ne g} \phi_{g'} \left(
            \frac{(1 - \beta)}{k_{eff}} \nu\Sigma_{f,g'} \chi_{p,g}
          + \Sigma_{s,0,g' \to g} \right)
          + \sum_{g' \ne g} \sum_{d'} w_{d'} \psi_{g',d'}
            \sum_{l=1}^{L-1} (2l + 1) P_l(\Omega_{d'} \cdot \Omega_d)
            \Sigma_{s,l,g' \to g}
    \f]
    is built once per group by prepareGroup(); its anisotropic part for
    every group pair, or with isLowMemory only for the pairs that XS marks
    as scattering (sigmaFromToYesNo: moment-0 cross section above 5e-6 in
    a zone; XS fills this mask only in low-memory mode).
    The in-group source
    \f[
        S^I_{g,d} = \phi_g \left(
            \frac{(1 - \beta)}{k_{eff}} \nu\Sigma_{f,g} \chi_{p,g}
          + \Sigma_{s,0,g \to g} \right)
          + \sum_{d'} w_{d'} \psi_{g,d'}
            \sum_{l=1}^{L-1} (2l + 1) P_l(\Omega_{d'} \cdot \Omega_d)
            \Sigma_{s,l,g \to g}
    \f]
    is rebuilt by updateIntraSource() before the solve of each direction,
    with the latest angular fluxes, for the group and keff of the last
    prepareGroup(). Here \f$ \phi \f$ is the scalar flux,
    \f$ \psi \f$ the angular flux, \f$ w_{d'} \f$ the quadrature weights
    (sum 1), \f$ P_l \f$ the Legendre matrices of SNQuadrature,
    \f$ \Sigma_{s,l,g' \to g} \f$ the scattering cross section of moment l
    and L the number of Legendre moments of XS. The scattering cross
    sections into the group being solved, built by XS for every moment
    and source group, and the per-direction sources live from
    prepareGroup() to clear(). The sources are not registered and not
    written.

\mainauthor
    Carlo Fiorina <carlo.fiorina@outlook.com; carlo.fiorina@epfl.ch;>,
    EPFL (Switzerland): author of the SN solver, derived from the work of
    Manuele Aufiero (PhD dissertation, Politecnico di Milano), and of
    SN/include/calcSourceSN.H and calcThisIntraSource.H, from which the
    code was moved

\contribution
    Carlo Fiorina <carlo.fiorina@tamu.edu>, Texas A&M University (USA):
    one class for the scattering source

SourceFiles
    SNScatteringSource.C

\par Documentation
    SNScatteringSource.yaml

\*---------------------------------------------------------------------------*/

#ifndef SNScatteringSource_H
#define SNScatteringSource_H

#include "volFields.H"
#include "neutronicsXS.H"
#include "SNQuadrature.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace neutronicsModels
{

/*---------------------------------------------------------------------------*\
                     Class SNScatteringSource Declaration
\*---------------------------------------------------------------------------*/

class SNScatteringSource
{
    // Private Data

        //- Cross sections of the solver; not const, since the scattering
        //  cross section of one moment and group pair is built by a
        //  non-const function of XS
        neutronicsXS& xs_;

        //- Quadrature of the solver (directions, weights, Legendre
        //  matrices)
        const SNQuadrature& quadrature_;

        //- Scalar fluxes of the solver [1/m2/s]
        const PtrList<volScalarField>& flux_;

        //- Angular fluxes of the solver [1/m2/s], per group and direction
        const List<PtrList<volScalarField>>& angularFlux_;

        //- Group being solved, set by prepareGroup(); -1 before the first
        //  call
        label energyI_;

        //- Multiplication factor [-] of the sources of the group being
        //  solved, set by prepareGroup()
        scalar keff_;

        //- Scattering cross sections [1/m] into the group being solved,
        //  per Legendre moment and source group
        List<PtrList<volScalarField>> sigmaS_;

        //- In-group source [1/m3/s] of the group being solved, per
        //  direction
        PtrList<volScalarField> intraSources_;

        //- Extra-group source [1/m3/s] of the group being solved, per
        //  direction
        PtrList<volScalarField> extraSources_;


    // Private Member Functions

        //- IOobject of the per-direction copies of source: no name, not
        //  read, not written, not registered
        static IOobject sourceIO(const volScalarField& source);

        //- Isotropic in-group source [1/m3/s] of the group being solved:
        //  its flux times its prompt fission over keff and its in-group
        //  scattering cross section of moment 0, for the group and keff of
        //  prepareGroup()
        tmp<volScalarField> isotropicIntraSource() const;


public:

    // Constructors

        //- Construct from the cross sections, the quadrature and the
        //  scalar and angular fluxes of the solver
        SNScatteringSource
        (
            neutronicsXS& xs,
            const SNQuadrature& quadrature,
            const PtrList<volScalarField>& flux,
            const List<PtrList<volScalarField>>& angularFlux
        );

        //- No copy construct
        SNScatteringSource(const SNScatteringSource&) = delete;

        //- No copy assignment
        void operator=(const SNScatteringSource&) = delete;


    //- Destructor
    ~SNScatteringSource() = default;


    // Member Functions

        //- Build the scattering cross sections into group energyI and the
        //  extra-group source of every direction, with the multiplication
        //  factor keff [-]; the in-group sources are built by
        //  updateIntraSource()
        void prepareGroup(const label energyI, const scalar keff);

        //- Rebuild the in-group source of direction directionI from the
        //  current fluxes, for the group and keff of prepareGroup()
        void updateIntraSource(const label directionI);

        //- Free the cross sections and sources of the group, after its
        //  inner iterations
        void clear();


    // Access

        //- In-group source [1/m3/s] of direction directionI
        const volScalarField& intraSource(const label directionI) const
        {
            return intraSources_[directionI];
        }

        //- Extra-group source [1/m3/s] of direction directionI
        const volScalarField& extraSource(const label directionI) const
        {
            return extraSources_[directionI];
        }

        //- In-group scattering cross section [1/m] of moment 0 of the
        //  group being solved (removal term of the transport operator)
        const volScalarField& selfScattering() const
        {
            return sigmaS_[0][energyI_];
        }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace neutronicsModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
