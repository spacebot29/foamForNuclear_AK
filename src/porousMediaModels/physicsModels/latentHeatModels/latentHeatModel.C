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

\*---------------------------------------------------------------------------*/

#include "FFPair.H"
#include "latentHeatModel.H"
#include "phaseChangeModel.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(latentHeatModel, 0);
    defineRunTimeSelectionTable(latentHeatModel, latentHeatModels);
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::latentHeatModel::latentHeatModel
(
    const phaseChangeModel& pcm,
    const dictionary& dict,
    const objectRegistry& objReg
)
:
    IOdictionary
    (
        IOobject
        (
            "latentHeatModel",
            pcm.mesh().time().constant(),
            pcm.mesh()
        ),
        dict
    ),
    mesh_(pcm.mesh()),
    liquid_(pcm.liquid()),
    vapour_(pcm.vapour()),
    p_(mesh_.lookupObject<volScalarField>("p")),
    dmdt_(pcm.dmdt()),
    iT_(pcm.pair().iT()),
    adjust_(this->lookupOrDefault<bool>("adjust", false)),
    LSign_((pcm.pair().fluid1().isLiquid()) ? 1.0 : -1.0)
{}

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

//  Default
Foam::scalar Foam::latentHeatModel::value(const label& celli) const
{
    return 1.0;
}

void Foam::latentHeatModel::correctLatentHeat(volScalarField& L) const
{
    forAll(mesh_.cells(), i)
    {
        L[i] = LSign_*this->value(i);
    }
    L.correctBoundaryConditions();
}

void Foam::latentHeatModel::correctField(volScalarField& L) const
{
    this->correctLatentHeat(L);
    this->adjust(L);
}

void Foam::latentHeatModel::adjust(volScalarField& L) const
{
    if (adjust_)
    {
        if (LSign_ > 0)
        {
            L +=
                neg(dmdt_)*
                (
                    vapour_.thermo().he()
                -   vapour_.thermo().he(p_, iT_)
                )
            -   pos(dmdt_)*
                (
                    liquid_.thermo().he()
                -   liquid_.thermo().he(p_, iT_)
                );
        }
        else
        {
            L -=
                pos(dmdt_)*
                (
                    vapour_.thermo().he()
                -   vapour_.thermo().he(p_, iT_)
                )
            -   neg(dmdt_)*
                (
                    liquid_.thermo().he()
                -   liquid_.thermo().he(p_, iT_)
                );
        }

        Info<< "L (avg min max) ="
        << " " << L.weightedAverage(mesh_.V()).value()
        << " " << min(L).value()
        << " " << max(L).value()
        << " J/kg" << endl;
    }
}

// ************************************************************************* //
