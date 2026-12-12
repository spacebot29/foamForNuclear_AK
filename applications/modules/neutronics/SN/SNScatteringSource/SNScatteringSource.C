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

\*---------------------------------------------------------------------------*/

#include "SNScatteringSource.H"

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

Foam::IOobject Foam::neutronicsModels::SNScatteringSource::sourceIO
(
    const volScalarField& source
)
{
    return IOobject
    (
        word::null,
        source.instance(),
        source.local(),
        source.db(),
        IOobject::NO_READ,
        IOobject::NO_WRITE,
        IOobject::NO_REGISTER
    );
}


Foam::tmp<Foam::volScalarField>
Foam::neutronicsModels::SNScatteringSource::isotropicIntraSource() const
{
    const PtrList<volScalarField>& nuSigmaEff = xs_.nuSigmaEff();
    const PtrList<volScalarField>& chiPrompt = xs_.chiPrompt();
    const volScalarField& BetaTot = xs_.BetaTot();

    return
        flux_[energyI_]
       *(
            nuSigmaEff[energyI_]*chiPrompt[energyI_]*(1 - BetaTot)/keff_
          + sigmaS_[0][energyI_]()
        );
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::neutronicsModels::SNScatteringSource::SNScatteringSource
(
    XS& xs,
    const SNQuadrature& quadrature,
    const PtrList<volScalarField>& flux,
    const List<PtrList<volScalarField>>& angularFlux
)
:
    xs_(xs),
    quadrature_(quadrature),
    flux_(flux),
    angularFlux_(angularFlux),
    energyI_(-1),
    keff_(1.0),
    anisotropicKernel_(max(xs.legendreMoments() - 1, 0)),
    sigmaS_(),
    intraSources_(),
    extraSources_()
{
    const scalarField& weights = quadrature_.weights();
    const label nDirections = quadrature_.size();

    forAll(anisotropicKernel_, kernelI)
    {
        const label momentL = kernelI + 1;
        const scalarSquareMatrix& legendreMatrix =
            quadrature_.legendreMatrix(momentL);

        scalarSquareMatrix& kernel = anisotropicKernel_[kernelI];
        kernel.resize(nDirections);

        for (label directionJ = 0; directionJ < nDirections; ++directionJ)
        {
            for (label directionI = 0; directionI < nDirections; ++directionI)
            {
                kernel[directionJ][directionI] =
                    weights[directionJ]*(2.0*momentL + 1.0)
                   *legendreMatrix[directionJ][directionI];
            }
        }
    }
}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::neutronicsModels::SNScatteringSource::prepareGroup
(
    const label energyI,
    const scalar keff
)
{
    const PtrList<volScalarField>& nuSigmaEff = xs_.nuSigmaEff();
    const PtrList<volScalarField>& chiPrompt = xs_.chiPrompt();
    const volScalarField& BetaTot = xs_.BetaTot();

    energyI_ = energyI;
    keff_ = keff;

    // Scattering cross sections into group energyI of the pairs of the
    // transfer mask, and moment 0 of the group itself (removal term):
    // references to the fields of XS, or fields built by XS with isLowMemory
    sigmaS_.clear();
    sigmaS_.resize(xs_.legendreMoments());
    forAll(sigmaS_, momentL)
    {
        sigmaS_[momentL].resize(xs_.energyGroups());
        forAll(sigmaS_[momentL], energyJ)
        {
            if
            (
                transferPresent(energyJ, energyI)
             || (momentL == 0 && energyJ == energyI)
            )
            {
                sigmaS_[momentL][energyJ] =
                    refPtr<volScalarField>
                    (
                        xs_.sigmaFromTo(momentL, energyJ, energyI)
                    );
            }
        }
    }

    // In-group source of every direction: built by updateIntraSource()
    // before the solve of the direction
    intraSources_.setSize(quadrature_.size());

    // Extra-group source. Its sum starts from the isotropic in-group term
    // times 0, which gives each cell a zero with the sign of that term
    extraSources_.setSize(quadrature_.size());

    volScalarField isotropicExtraSource(isotropicIntraSource() * 0.0);

    forAll(flux_, energyJ)
    {
        if (energyJ == energyI)
        {
            continue;
        }

        if (sigmaS_[0][energyJ])
        {
            isotropicExtraSource +=
                flux_[energyJ]
               *(
                    nuSigmaEff[energyJ]*chiPrompt[energyI]
                   *((1 - BetaTot)/keff)
                  + sigmaS_[0][energyJ]()
                );
        }
        else
        {
            isotropicExtraSource +=
                flux_[energyJ]
               *(
                    nuSigmaEff[energyJ]*chiPrompt[energyI]
                   *((1 - BetaTot)/keff)
                );
        }
    }

    forAll(angularFlux_[energyI], directionI)
    {
        extraSources_.emplace_set
        (
            directionI,
            sourceIO(isotropicExtraSource),
            isotropicExtraSource
        );
    }

    // Anisotropic part, from the other groups of the transfer mask
    const label nKernel = anisotropicKernel_.size();

    DynamicList<label> sourceGroups(flux_.size());
    if (nKernel)
    {
        forAll(flux_, energyJ)
        {
            if (energyJ != energyI && transferPresent(energyJ, energyI))
            {
                sourceGroups.push_back(energyJ);
            }
        }
    }

    if (sourceGroups.empty())
    {
        return;
    }

    // Moments l = 1 to L-1 of the angular fluxes of direction directionJ,
    // summed over the source groups with their scattering cross sections
    // into energyI [1/m3/s]; cell-major, moment l of cell cellI at
    // cellI*nKernel + l - 1
    const label nCells = flux_[energyI].size();
    scalarField groupMoments(nCells*nKernel);
    List<const scalar*> sigmaJ(nKernel);
    scalarList kernelWeights(nKernel);

    forAll(angularFlux_[energyI], directionJ)
    {
        groupMoments = Zero;

        for (const label energyJ : sourceGroups)
        {
            forAll(sigmaJ, kernelI)
            {
                sigmaJ[kernelI] =
                    sigmaS_[kernelI + 1][energyJ]().primitiveField().cdata();
            }

            const scalarField& psi =
                angularFlux_[energyJ][directionJ].primitiveField();

            forAll(psi, cellI)
            {
                scalar* moments = groupMoments.data() + cellI*nKernel;
                for (label kernelI = 0; kernelI < nKernel; ++kernelI)
                {
                    moments[kernelI] += sigmaJ[kernelI][cellI]*psi[cellI];
                }
            }
        }

        // Added to the source of every direction with the kernel weights
        forAll(extraSources_, directionI)
        {
            forAll(kernelWeights, kernelI)
            {
                kernelWeights[kernelI] =
                    anisotropicKernel_[kernelI][directionJ][directionI];
            }

            scalarField& source =
                extraSources_[directionI].primitiveFieldRef();

            forAll(source, cellI)
            {
                const scalar* moments = groupMoments.cdata() + cellI*nKernel;
                scalar sum = 0;
                for (label kernelI = 0; kernelI < nKernel; ++kernelI)
                {
                    sum += kernelWeights[kernelI]*moments[kernelI];
                }
                source[cellI] += sum;
            }
        }
    }
}


void Foam::neutronicsModels::SNScatteringSource::updateIntraSource
(
    const label directionI
)
{
    const label energyI = energyI_;

    tmp<volScalarField> tisotropicIntraSource(isotropicIntraSource());

    // The first sweep of the group creates the source of the direction
    // from the isotropic term, the later sweeps assign it
    if (intraSources_.set(directionI))
    {
        intraSources_[directionI] = tisotropicIntraSource;
    }
    else
    {
        intraSources_.emplace_set
        (
            directionI,
            sourceIO(tisotropicIntraSource()),
            tisotropicIntraSource
        );
    }

    // Anisotropic part, if the group scatters into itself: for each source
    // direction, the in-group cross sections of moments 1 to L-1 with the
    // kernel weights, times the angular flux
    const label nKernel = anisotropicKernel_.size();

    if (!nKernel || !transferPresent(energyI, energyI))
    {
        return;
    }

    List<const scalar*> sigmaI(nKernel);
    forAll(sigmaI, kernelI)
    {
        sigmaI[kernelI] =
            sigmaS_[kernelI + 1][energyI]().primitiveField().cdata();
    }
    scalarList kernelWeights(nKernel);

    scalarField& source = intraSources_[directionI].primitiveFieldRef();

    forAll(angularFlux_[energyI], directionJ)
    {
        forAll(kernelWeights, kernelI)
        {
            kernelWeights[kernelI] =
                anisotropicKernel_[kernelI][directionJ][directionI];
        }

        const scalarField& psi =
            angularFlux_[energyI][directionJ].primitiveField();

        forAll(source, cellI)
        {
            scalar sigma = 0;
            for (label kernelI = 0; kernelI < nKernel; ++kernelI)
            {
                sigma += kernelWeights[kernelI]*sigmaI[kernelI][cellI];
            }
            source[cellI] += sigma*psi[cellI];
        }
    }
}


void Foam::neutronicsModels::SNScatteringSource::clear()
{
    intraSources_.clear();
    extraSources_.clear();
    sigmaS_.clear();
}


// ************************************************************************* //
