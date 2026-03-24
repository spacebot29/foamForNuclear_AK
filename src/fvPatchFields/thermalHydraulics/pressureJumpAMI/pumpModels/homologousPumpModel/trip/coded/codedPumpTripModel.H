/*---------------------------------------------------------------------------*\
|       ______          _   __           ______                               |
|      / ____/  ___    / | / /          / ____/  ____   ____ _   ____ ___     |
|     / / __   / _ \  /  |/ /  ______  / /_     / __ \ / __ `/  / __ `__ \    |
|    / /_/ /  /  __/ / /|  /  /_____/ / __/    / /_/ // /_/ /  / / / / / /    |
|    \____/   \___/ /_/ |_/          /_/       \____/ \__,_/  /_/ /_/ /_/     |
|    Copyright (C) 2015 - 2022 EPFL                                           |
|                                                                             |
|    Built on OpenFOAM v2506                                                  |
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

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

Class
    Foam::codedPumpTripModel

Description
    Pump trip model whose condition is defined by a user-supplied C++ code
    snippet compiled at run time via OpenFOAM's dynamicCode infrastructure.

    The snippet has access to:
      - mesh_  (const fvMesh&) : the simulation mesh — use for field lookups
      - t_     (scalar)        : current simulation time [s]
      - tripped (bool&)        : set to true to trigger the trip

Usage
    \table
        Property     | Description                           | Required
        type         | coded                                 | yes
        name         | unique name for the compiled library  | yes
        codeInclude  | additional \#include statements       | no
        codeOptions  | extra flags added to Make/options EXE_INC | no
        codeLibs     | extra flags added to Make/options LIB_LIBS | no
        code         | C++ trip condition code               | yes
    \endtable

    Example:
    \verbatim
    trip
    {
        type    coded;
        name    temperatureTrip;

        code
        #{
            const volScalarField& T =
                mesh_.lookupObject<volScalarField>("T");
            tripped = (max(T).value() > 900.0);
        #};

        inertia { ... }
    }
    \endverbatim

SourceFiles
    codedPumpTripModel.C

\*---------------------------------------------------------------------------*/

#ifndef codedPumpTripModel_H
#define codedPumpTripModel_H

#include "pumpTripModel.H"
#include "codedBase.H"
#include "Time.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                     Class codedPumpTripModel Declaration
\*---------------------------------------------------------------------------*/

class codedPumpTripModel
:
    public pumpTripModel,
    public codedBase
{
    // Private data

        //- Full input dictionary (needed by codedBase::codeDict())
        dictionary dict_;

        //- User-supplied name (becomes the compiled type name)
        word name_;

        //- Compiled redirect object (nullptr until first call)
        mutable autoPtr<pumpTripModel> redirectPtr_;

        //- Absolute path to the source directory of this file (set at
        //  compile time via __FILE__ — used to locate template files and
        //  pumpTripModel.H without any installation step)
        //- $WM_PROJECT_USER_DIR/etc/codeTemplates/dynamicCode —
        //  Allwmake installs templates and pumpTripModel.H here.
        static const fileName templateDir_;


    // Private Member Functions

        //- Return (and compile on first call) the redirect object
        pumpTripModel& redirect() const;

        // codedBase interface

            virtual dlLibraryTable& libs() const override;
            virtual string description() const override;
            virtual void clearRedirect() const override;
            virtual const dictionary& codeDict() const override;
            virtual void prepare
            (
                dynamicCode&,
                const dynamicCodeContext&
            ) const override;

        //- Names of the template files (resolved via findEtcFile)
        static constexpr const char* const codeTemplateC =
            "codedPumpTripModelTemplate.C";
        static constexpr const char* const codeTemplateH =
            "codedPumpTripModelTemplate.H";

        //- No copy construct (codedBase is non-copyable)
        codedPumpTripModel(const codedPumpTripModel&) = delete;
        void operator=(const codedPumpTripModel&) = delete;


public:

    TypeName("coded");


    // Constructors

        codedPumpTripModel
        (
            const fvMesh& mesh,
            const dictionary& dict
        );

        virtual ~codedPumpTripModel() = default;


    // Member Functions

        virtual bool isTripped(scalar t) const override;

        //- Reconstruct from stored dictionary (codedBase is non-copyable)
        virtual autoPtr<pumpTripModel> clone() const override;

        virtual void write(Ostream& os) const override;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
