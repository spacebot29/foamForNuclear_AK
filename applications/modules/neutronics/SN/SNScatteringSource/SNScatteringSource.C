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
          + sigmaS_[0][energyI_]
        );
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::neutronicsModels::SNScatteringSource::SNScatteringSource
(
    neutronicsXS& xs,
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
    sigmaS_(),
    intraSources_(),
    extraSources_()
{}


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
    const scalarField& weights = quadrature_.weights();

    energyI_ = energyI;
    keff_ = keff;

    // Scattering cross sections into group energyI
    sigmaS_.setSize(xs_.legendreMoments());
    forAll(sigmaS_, momentL)
    {
        sigmaS_[momentL].setSize(xs_.energyGroups());
        forAll(sigmaS_[momentL], energyJ)
        {
            sigmaS_[momentL].set
            (
                energyJ,
                new volScalarField
                (
                    xs_.sigmaFromTo(momentL, energyJ, energyI)
                )
            );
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
        if (energyJ != energyI)
        {
            isotropicExtraSource +=
                flux_[energyJ]
               *(
                    nuSigmaEff[energyJ]*chiPrompt[energyI]
                   *((1 - BetaTot)/keff)
                  + sigmaS_[0][energyJ]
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

    if (xs_.legendreMoments() > 1)
    {
        // XS fills its transfer mask sigmaFromToYesNo only in low-memory
        // mode (transfers with a moment-0 cross section above 5e-6 in a
        // zone); otherwise the mask is not initialised and every transfer
        // is taken
        const bool useMask = xs_.isLowMemory();

        volScalarField extraSourceScatteringCoeff(nuSigmaEff[energyI] * 0.0);
        forAll(flux_, energyJ)
        {
            if
            (
                energyJ != energyI
             && (!useMask || xs_.sigmaFromToYesNo()[energyJ][energyI])
            )
            {
                forAll(angularFlux_[energyI], directionI)
                {
                    forAll(angularFlux_[energyJ], directionJ)
                    {
                        extraSourceScatteringCoeff *= 0.0;
                        for
                        (
                            label momentL = 1;
                            momentL < xs_.legendreMoments();
                            momentL++
                        )
                        {
                            scalar scatteringCoeff =
                                quadrature_.legendreMatrix(momentL)
                                [directionJ][directionI]
                              * (2.0 * momentL + 1.0);
                            extraSourceScatteringCoeff +=
                                scatteringCoeff * sigmaS_[momentL][energyJ];
                        }
                        extraSources_[directionI] +=
                            angularFlux_[energyJ][directionJ]
                          * extraSourceScatteringCoeff
                          * weights[directionJ];
                    }
                }
            }
        }
    }
}


void Foam::neutronicsModels::SNScatteringSource::updateIntraSource
(
    const label directionI
)
{
    const PtrList<volScalarField>& nuSigmaEff = xs_.nuSigmaEff();
    const scalarField& weights = quadrature_.weights();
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

    if (xs_.legendreMoments() > 1)
    {
        forAll(angularFlux_[energyI], directionJ)
        {
            volScalarField intraSourceScatteringCoeff
            (
                nuSigmaEff[energyI] * 0.0
            );

            for (label momentL = 1; momentL < xs_.legendreMoments(); momentL++)
            {
                scalar scatteringCoeff =
                    quadrature_.legendreMatrix(momentL)
                    [directionJ][directionI]
                  * (2.0 * momentL + 1.0);
                intraSourceScatteringCoeff +=
                    scatteringCoeff * sigmaS_[momentL][energyI];
            }

            intraSources_[directionI] +=
                angularFlux_[energyI][directionJ]
              * weights[directionJ]
              * intraSourceScatteringCoeff;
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
