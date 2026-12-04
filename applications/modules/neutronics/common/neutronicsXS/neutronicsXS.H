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
    Foam::neutronicsModels::neutronicsXS

Description
    Cross sections of a spatial neutronics solver: the XS class of
    src/crossSections, with accessors that return const references to the
    group fields instead of copies.

    The accessors of XS return the field lists by value, so that every call
    clones the fields: 8G + LG^2 + 2K + 4 field copies per call of the
    diffusion, SP3 and adjoint solve sequences and G^2 per call of power(),
    for G energy groups, K precursor groups and L Legendre moments. The
    accessors of this class return the members themselves. XS updates the
    fields in place in correct(), so a reference holds the values of the
    last correct(); the solvers bind the references again in each call and
    do not keep them across calls.

    The three-argument sigmaFromTo(momentI, energyI, energyJ) of XS, which
    builds one scattering field on the fly, stays visible. Reads what XS
    reads (constant/<region>/nuclearData, neutronicsProperties); writes
    nothing itself. To be removed when XS returns references.

\mainauthor
    Carlo Fiorina <carlo.fiorina@tamu.edu>, Texas A&M University (USA)

\contribution
    Thomas Guilbaud <thomas.guilbaud@epfl.ch>, EPFL/Transmutex SA
    (Switzerland): the interface of the XS class that this view wraps

SourceFiles
    neutronicsXS.H (header only)

\par Documentation
    neutronicsXS.yaml

\*---------------------------------------------------------------------------*/

#ifndef neutronicsXS_H
#define neutronicsXS_H

#include "XS.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace neutronicsModels
{

/*---------------------------------------------------------------------------*\
                        Class neutronicsXS Declaration
\*---------------------------------------------------------------------------*/

class neutronicsXS
:
    public XS
{
public:

    // Constructors

        //- Construct from the mesh of the neutronics region (constructor of
        //  XS)
        using XS::XS;


    // Member Functions

        //- Scattering cross section [1/m] of one Legendre moment from one
        //  group to another, built on the fly (XS)
        using XS::sigmaFromTo;


    // Access

        //- Inverse neutron velocity per energy group [s/m]
        const PtrList<volScalarField>& IV() const noexcept
        {
            return IV_;
        }

        //- Diffusion coefficient per energy group [m]
        const PtrList<volScalarField>& D() const noexcept
        {
            return D_;
        }

        //- Fission neutron production cross section per energy group [1/m]
        const PtrList<volScalarField>& nuSigmaEff() const noexcept
        {
            return nuSigmaEff_;
        }

        //- Fission energy release cross section per energy group [J/m]
        const PtrList<volScalarField>& sigmaPow() const noexcept
        {
            return sigmaPow_;
        }

        //- Removal cross section per energy group [1/m]
        const PtrList<volScalarField>& sigmaRemoval() const noexcept
        {
            return sigmaRemoval_;
        }

        //- Scattering cross sections [1/m] per Legendre moment, from group,
        //  to group; empty in low-memory mode (isLowMemory)
        const List<List<PtrList<volScalarField>>>& sigmaFromTo()
        const noexcept
        {
            return sigmaFromTo_;
        }

        //- Prompt fission spectrum per energy group [-]
        const PtrList<volScalarField>& chiPrompt() const noexcept
        {
            return chiPrompt_;
        }

        //- Delayed neutron spectrum per energy group [-]
        const PtrList<volScalarField>& chiDelayed() const noexcept
        {
            return chiDelayed_;
        }

        //- Delayed neutron fraction per precursor group [-]
        const PtrList<volScalarField>& Beta() const noexcept
        {
            return Beta_;
        }

        //- Total delayed neutron fraction [-]
        const volScalarField& BetaTot() const noexcept
        {
            return BetaTot_;
        }

        //- Decay constant per precursor group [1/s]
        const PtrList<volScalarField>& lambda() const noexcept
        {
            return lambda_;
        }

        //- Fuel volume per lattice volume [-]
        const volScalarField& fuelFraction() const noexcept
        {
            return fuelFraction_;
        }

        //- Volume fraction of the secondary power-producing structure [-]
        const volScalarField& secondaryPowerVolumeFraction() const noexcept
        {
            return secondaryPowerVolumeFraction_;
        }

        //- Fraction of the power deposited in the secondary structure [-]
        const volScalarField& fractionToSecondaryPower() const noexcept
        {
            return fractionToSecondaryPower_;
        }

        //- Discontinuity factor per energy group [-]
        const PtrList<volScalarField>& discFactor() const noexcept
        {
            return discFactor_;
        }

        //- True if the scattering fields are built on the fly instead of
        //  stored (isLowMemory)
        bool isLowMemory() const noexcept
        {
            return isLowMemory_;
        }

        //- True if adjustDiscFactors() changes the discontinuity factors
        //  (adjustDiscFactors of neutronicsProperties)
        bool adjustsDiscFactors() const noexcept
        {
            return adjustDiscFactors_;
        }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace neutronicsModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
