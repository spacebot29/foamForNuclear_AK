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
    Foam::FSDragCoefficientModel

Description
    Class to manage the fluid-structure (i.e. fluid-wall) drag coefficient

\mainauthor
    Stefan Radman (sradman@protonmail.com; stefan.radman@epfl.ch)

SourceFiles
    FSDragCoefficientModel.C
    newFSDragCoefficientModel.C

\*---------------------------------------------------------------------------*/

#ifndef FSDragCoefficientModel_H
#define FSDragCoefficientModel_H

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#include "fluid.H"
#include "structure.H"
#include "runTimeSelectionTables.H"

namespace Foam
{

class FSPair;

/*---------------------------------------------------------------------------*\
                           Class FSDragCoefficientModel Declaration
\*---------------------------------------------------------------------------*/

class FSDragCoefficientModel
:
    public IOdictionary
{
protected:

    //- Ref to pair
    const FSPair& pair_;

    //-
    label cmpt_;

    //-
    const volScalarField& Re_;

    //-
    const volVectorField& lRe_;

public:

    TypeName("FSDragCoefficientModel");

    //- Declare runtime construction

        declareRunTimeSelectionTable
        (
            autoPtr,
            FSDragCoefficientModel,
            FSDragCoefficientModels,
            (
                const FSPair& pair,
                const dictionary& dict,
                const objectRegistry& objReg
            ),
            (pair, dict, objReg)
        );

    //- Constructors

        FSDragCoefficientModel
        (
            const FSPair& pair,
            const dictionary& dict,
            const objectRegistry& objReg
        );

        //- Destructor
        virtual ~FSDragCoefficientModel(){}

    //- Selectors

        static autoPtr<FSDragCoefficientModel> New
        (
            const FSPair& pair,
            const dictionary& dict,
            const objectRegistry& objReg
        );

    //- Member Functions

        virtual scalar value(const label& celli) const = 0;

        //- Blend of a laminar and a turbulent friction factor over the
        //  transition range: fLam for Re <= ReLam, fTurb for Re >= ReTurb,
        //  sqrt(1 - psi)*fLam + sqrt(psi)*fTurb in between, with
        //  psi = (Re - ReLam)/(ReTurb - ReLam)
        static scalar blendLaminarTurbulent
        (
            const scalar Re,
            const scalar fLam,
            const scalar fTurb,
            const scalar ReLam,
            const scalar ReTurb
        )
        {
            if (Re <= ReLam)
            {
                return fLam;
            }
            if (Re >= ReTurb)
            {
                return fTurb;
            }
            const scalar psi((Re - ReLam)/(ReTurb - ReLam));
            return sqrt(psi)*fTurb + sqrt(1.0 - psi)*fLam;
        }

    //- Access

        const scalar& Re(const label& celli) const
        {
            return (cmpt_ == -1) ? Re_[celli] : lRe_[celli][cmpt_];
        }

        label cmpt() const
        {
            return cmpt_;
        }

        //- Set the component of the directional Reynolds number lRe used by
        //  Re() (-1: the isotropic Re). Virtual so that a model made of
        //  sub-models (byRegime) passes it on to them
        virtual void setCmpt(const label cmpt)
        {
            cmpt_ = cmpt;
        }
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
