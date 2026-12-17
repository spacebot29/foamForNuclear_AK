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
    Foam::twoPhaseDragMultiplierModel

Description

\mainauthor
    Stefan Radman (sradman@protonmail.com / stefan.radman@epfl.ch)

SourceFiles
    twoPhaseDragMultiplierModel.C
    newTwoPhaseDragMultiplierModel.C

\*---------------------------------------------------------------------------*/

#ifndef twoPhaseDragMultiplierModel_H
#define twoPhaseDragMultiplierModel_H

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#include "volFields.H"
#include "dictionary.H"
#include "runTimeSelectionTables.H"
#include "fluid.H"
#include "FSPair.H"

namespace Foam
{

/*---------------------------------------------------------------------------*\
            Class twoPhaseDragMultiplierModel Declaration
\*---------------------------------------------------------------------------*/

class twoPhaseDragMultiplierModel
:
    public IOdictionary
{
protected:

    //- Ref to mesh
    const fvMesh& mesh_;

    //- Ptr to fluid whose properties are used as basis for the calculation of
    //  the two phase pressure drop
    const fluid* mFluidPtr_;

    //- Ptr to other fluid in the system
    const fluid* oFluidPtr_;

    //- Ptr to multiplier fluid (single-phase) friction factor tensor
    const volTensorField* mKd_;

    //- Maximum allowable value of phi2
    scalar maxPhi2_;

    //- Ptr to the drag tensor of the other fluid, from its own drag model
    //  (used for its friction where the wall is dry)
    const volTensorField* oKd_;

    //- Hydraulic diameter of the structure (for the film breakdown)
    const volScalarField* DhPtr_;

    //- Wall friction at dryout: film breakdown of the TRACE theory manual
    //  (true) or a floor at the friction of the other fluid flowing alone
    //  (false); dictionary entry dryoutModel (filmBreakdown, vapourFloor)
    bool filmBreakdown_;

    //- Film thickness below which the film breaks into rivulets [m]
    //  (filmBreakdown; TRACE: 25e-6 m)
    scalar criticalFilmThickness_;

public:

    //- Runtime type information
    TypeName("twoPhaseDragMultiplierModel");

    //- Declare runtime construction

        declareRunTimeSelectionTable
        (
            autoPtr,
            twoPhaseDragMultiplierModel,
            twoPhaseDragMultiplierModels,
            (
                const fvMesh& mesh,
                const dictionary& dict,
                const objectRegistry& objReg
            ),
            (mesh, dict, objReg)
        );

    //- Constructors

        twoPhaseDragMultiplierModel
        (
            const fvMesh& mesh,
            const dictionary& dict,
            const objectRegistry& objReg
        );

        //- Destructor
        virtual ~twoPhaseDragMultiplierModel(){}

    //- Selectors

        static autoPtr<twoPhaseDragMultiplierModel> New
        (
            const fvMesh& mesh,
            const dictionary& dict,
            const objectRegistry& objReg
        );

    //- Member Functions

        //- True if flow is essentially single phase in celli
        bool onePhase(const label& celli) const;

        //- Return multiplier
        virtual scalar phi2(const label& celli) const;

        //- Return total drag factor tensor divided by
        //  multiplier fluid velocity.
        virtual tensor value
        (
            const label& celli
        ) const;

        //- The other fluid (not the multiplier fluid)
        const fluid& otherFluid() const
        {
            return *oFluidPtr_;
        }

        //- Fraction of the wall wetted by the multiplier fluid: 1 with
        //  vapourFloor; min(1, alpha_m Dh/(4 delta_c)) with filmBreakdown
        scalar wettedFraction(const label& celli) const;

        //- Set the two-phase wall friction force (shared by the two fluids
        //  according to their contact partitions) and the friction force
        //  of the other fluid alone where the wall is dry
        void correctField
        (
            volTensorField& KdTotU,
            volTensorField& KdOtherU
        ) const;
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
