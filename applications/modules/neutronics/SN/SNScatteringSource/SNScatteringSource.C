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


void Foam::neutronicsModels::SNScatteringSource::realHarmonics
(
    const vector& omega,
    const label lMax,
    scalarList& values
)
{
    const scalar mu = omega.z();
    const scalar sinTheta = Foam::sqrt(max(1 - sqr(mu), scalar(0)));
    const scalar phi = Foam::atan2(omega.y(), omega.x());

    // Associated Legendre functions P_l^m(mu), l and m up to lMax, without
    // the Condon-Shortley phase (it cancels in the products)
    scalarSquareMatrix legendre(lMax + 1, Zero);
    scalar pmm = 1;
    for (label m = 0; m <= lMax; ++m)
    {
        if (m > 0)
        {
            pmm *= (2*m - 1)*sinTheta;
        }
        legendre(m, m) = pmm;
        if (m < lMax)
        {
            legendre(m + 1, m) = (2*m + 1)*mu*pmm;
        }
        for (label l = m + 2; l <= lMax; ++l)
        {
            legendre(l, m) =
                (
                    (2*l - 1)*mu*legendre(l - 1, m)
                  - (l + m - 1)*legendre(l - 2, m)
                )/(l - m);
        }
    }

    values.resize((lMax + 1)*(lMax + 1) - 1);
    label k = 0;
    for (label l = 1; l <= lMax; ++l)
    {
        scalarList norm(l + 1);
        forAll(norm, m)
        {
            // sqrt((2 - delta_m0) (l - m)!/(l + m)!)
            scalar ratio = (m ? 2 : 1);
            for (label i = l - m + 1; i <= l + m; ++i)
            {
                ratio /= i;
            }
            norm[m] = Foam::sqrt(ratio);
        }
        for (label m = 0; m <= l; ++m)
        {
            values[k++] = norm[m]*legendre(l, m)*Foam::cos(m*phi);
        }
        for (label m = 1; m <= l; ++m)
        {
            values[k++] = norm[m]*legendre(l, m)*Foam::sin(m*phi);
        }
    }
}


bool Foam::neutronicsModels::SNScatteringSource::buildHarmonics()
{
    const label lMax = xs_.legendreMoments() - 1;
    const vectorField& directions = quadrature_.directions();
    const scalarField& weights = quadrature_.weights();
    const label nDirections = quadrature_.size();
    const List<direction>& folded = quadrature_.foldedComponents();
    const label nImages = 1 << folded.size();
    const label nAll = (lMax + 1)*(lMax + 1) - 1;

    labelList order(nAll);
    {
        label k = 0;
        for (label l = 1; l <= lMax; ++l)
        {
            for (label i = 0; i < 2*l + 1; ++i)
            {
                order[k++] = l;
            }
        }
    }

    // R_lm of each direction, and R_lm averaged over its mirror images
    scalarRectangularMatrix values(nDirections, nAll);
    scalarRectangularMatrix averaged(nDirections, nAll, Zero);
    scalarList harmonics(nAll);

    forAll(directions, directionI)
    {
        realHarmonics(directions[directionI], lMax, harmonics);
        forAll(harmonics, k)
        {
            values(directionI, k) = harmonics[k];
        }

        for (label imageI = 0; imageI < nImages; ++imageI)
        {
            vector omega = directions[directionI];
            forAll(folded, i)
            {
                if (imageI & (1 << i))
                {
                    omega[folded[i]] = -omega[folded[i]];
                }
            }
            realHarmonics(omega, lMax, harmonics);
            forAll(harmonics, k)
            {
                averaged(directionI, k) += harmonics[k]/nImages;
            }
        }
    }

    // Check: sum over m of R_lm(Omega_d') times the averaged R_lm(Omega_d)
    // against the Legendre matrix P_l[d'][d] (averaged over the mirror
    // images of d)
    scalar maxError = 0;
    for (label l = 1; l <= lMax; ++l)
    {
        const scalarSquareMatrix& legendreMatrix =
            quadrature_.legendreMatrix(l);

        for (label directionJ = 0; directionJ < nDirections; ++directionJ)
        {
            for (label directionI = 0; directionI < nDirections; ++directionI)
            {
                scalar sum = 0;
                forAll(order, k)
                {
                    if (order[k] == l)
                    {
                        sum +=
                            values(directionJ, k)*averaged(directionI, k);
                    }
                }
                maxError =
                    max
                    (
                        maxError,
                        mag(sum - legendreMatrix[directionJ][directionI])
                    );
            }
        }
    }

    if (maxError > 1e-10)
    {
        Info<< "SN anisotropic scattering: the spherical harmonics differ"
            << " from the Legendre matrices by up to " << maxError
            << ", so the sources use the matrix of direction pairs" << endl;

        return false;
    }

    // Harmonics that average to zero on every direction (odd about a folded
    // component) add nothing and are left out
    DynamicList<label> kept(nAll);
    forAll(order, k)
    {
        scalar maxValue = 0;
        for (label directionI = 0; directionI < nDirections; ++directionI)
        {
            maxValue = max(maxValue, mag(averaged(directionI, k)));
        }
        if (maxValue > 1e-12)
        {
            kept.push_back(k);
        }
    }

    nHarmonics_ = kept.size();
    harmonicOrder_.resize(nHarmonics_);
    sourceHarmonics_.resize(nDirections, nHarmonics_);
    targetHarmonics_.resize(nDirections, nHarmonics_);

    forAll(kept, i)
    {
        const label k = kept[i];
        harmonicOrder_[i] = order[k];
        for (label directionI = 0; directionI < nDirections; ++directionI)
        {
            sourceHarmonics_(directionI, i) =
                weights[directionI]*(2.0*order[k] + 1.0)
               *values(directionI, k);
            targetHarmonics_(directionI, i) = averaged(directionI, k);
        }
    }

    Info<< "SN anisotropic scattering: " << nHarmonics_ << " spherical"
        << " harmonics of orders 1 to " << lMax << " (largest difference"
        << " from the Legendre matrices " << maxError << ")" << endl;

    return true;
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
    anisotropicKernel_(),
    nHarmonics_(0),
    harmonicOrder_(),
    sourceHarmonics_(),
    targetHarmonics_(),
    intraMoments_(),
    lastDirection_(-1),
    lastPsi_(),
    sigmaS_(),
    intraSources_(),
    extraSources_()
{
    if (xs.legendreMoments() < 2 || buildHarmonics())
    {
        return;
    }

    // Matrix of direction pairs, if the harmonics do not reproduce the
    // Legendre matrices
    anisotropicKernel_.resize(xs.legendreMoments() - 1);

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

    // The in-group moments are summed again at the first
    // updateIntraSource() of the group
    lastDirection_ = -1;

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
    if (nKernel || nHarmonics_)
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

    if (nHarmonics_)
    {
        // Harmonic moments of each source group, sum_d' w_d' (2l + 1)
        // R_lm(Omega_d') psi_g',d', times its scattering cross section of
        // order l into energyI, summed over the source groups; cell by cell,
        // harmonic k of cell c at c nHarmonics_ + k
        const label nK = nHarmonics_;
        const label nCells = flux_[energyI].size();
        scalarField sourceMoments(nCells*nK, Zero);
        scalarField groupMoments(nCells*nK);
        List<const scalar*> sigmaK(nK);

        for (const label energyJ : sourceGroups)
        {
            groupMoments = Zero;

            forAll(angularFlux_[energyJ], directionJ)
            {
                const scalar* a = sourceHarmonics_[directionJ];
                const scalarField& psi =
                    angularFlux_[energyJ][directionJ].primitiveField();

                forAll(psi, cellI)
                {
                    scalar* moments = groupMoments.data() + cellI*nK;
                    const scalar psiC = psi[cellI];
                    for (label k = 0; k < nK; ++k)
                    {
                        moments[k] += a[k]*psiC;
                    }
                }
            }

            forAll(sigmaK, k)
            {
                sigmaK[k] =
                    sigmaS_[harmonicOrder_[k]][energyJ]()
                   .primitiveField().cdata();
            }

            for (label cellI = 0; cellI < nCells; ++cellI)
            {
                const scalar* moments = groupMoments.cdata() + cellI*nK;
                scalar* sum = sourceMoments.data() + cellI*nK;
                for (label k = 0; k < nK; ++k)
                {
                    sum[k] += sigmaK[k][cellI]*moments[k];
                }
            }
        }

        // Added to the source of every direction with its harmonics
        forAll(extraSources_, directionI)
        {
            const scalar* b = targetHarmonics_[directionI];
            scalarField& source =
                extraSources_[directionI].primitiveFieldRef();

            forAll(source, cellI)
            {
                const scalar* moments = sourceMoments.cdata() + cellI*nK;
                scalar sum = 0;
                for (label k = 0; k < nK; ++k)
                {
                    sum += b[k]*moments[k];
                }
                source[cellI] += sum;
            }
        }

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

    if (nHarmonics_)
    {
        if (!transferPresent(energyI, energyI))
        {
            return;
        }

        // In-group moments, sum_d' w_d' (2l + 1) R_lm(Omega_d') psi_g,d':
        // summed over the directions at the first call of the group, then
        // updated with the change of the angular flux of the direction
        // solved since the last call
        const label nK = nHarmonics_;
        const PtrList<volScalarField>& groupPsi = angularFlux_[energyI];
        const label nCells = flux_[energyI].size();

        if (lastDirection_ < 0)
        {
            intraMoments_.resize_nocopy(nCells*nK);
            intraMoments_ = Zero;

            forAll(groupPsi, directionJ)
            {
                const scalar* a = sourceHarmonics_[directionJ];
                const scalarField& psi = groupPsi[directionJ].primitiveField();

                forAll(psi, cellI)
                {
                    scalar* moments = intraMoments_.data() + cellI*nK;
                    const scalar psiC = psi[cellI];
                    for (label k = 0; k < nK; ++k)
                    {
                        moments[k] += a[k]*psiC;
                    }
                }
            }
        }
        else
        {
            const scalar* a = sourceHarmonics_[lastDirection_];
            const scalarField& psi = groupPsi[lastDirection_].primitiveField();

            forAll(psi, cellI)
            {
                scalar* moments = intraMoments_.data() + cellI*nK;
                const scalar change = psi[cellI] - lastPsi_[cellI];
                for (label k = 0; k < nK; ++k)
                {
                    moments[k] += a[k]*change;
                }
            }
        }

        lastPsi_ = groupPsi[directionI].primitiveField();
        lastDirection_ = directionI;

        // Source of the direction: its harmonics times the in-group cross
        // sections of their order times the moments
        List<const scalar*> sigmaK(nK);
        forAll(sigmaK, k)
        {
            sigmaK[k] =
                sigmaS_[harmonicOrder_[k]][energyI]().primitiveField().cdata();
        }

        const scalar* b = targetHarmonics_[directionI];
        scalarField& source = intraSources_[directionI].primitiveFieldRef();

        forAll(source, cellI)
        {
            const scalar* moments = intraMoments_.cdata() + cellI*nK;
            scalar sum = 0;
            for (label k = 0; k < nK; ++k)
            {
                sum += b[k]*sigmaK[k][cellI]*moments[k];
            }
            source[cellI] += sum;
        }

        return;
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
    intraMoments_.clear();
    lastPsi_.clear();
    lastDirection_ = -1;
}


// ************************************************************************* //
