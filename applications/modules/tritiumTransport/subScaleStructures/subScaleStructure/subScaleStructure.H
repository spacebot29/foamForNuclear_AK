/*---------------------------------------------------------------------------*\
|       ______          _   __           ______                               |
|      / ____/  ___    / | / /          / ____/  ____   ____ _   ____ ___     |
|     / / __   / _ \  /  |/ /  ______  / /_     / __ \ / __ `/  / __ `__ \    |
|    / /_/ /  /  __/ / /|  /  /_____/ / __/    / /_/ // /_/ /  / / / / / /    |
|    \____/   \___/ /_/ |_/          /_/       \____/ \__,_/  /_/ /_/ /_/     |
|    Copyright (C) 2015 - 2026 EPFL                                           |
|                                                                             |
|    Built on OpenFOAM v2606                                                  |
|    Copyright 2011-2016 OpenFOAM Foundation, 2017-2026 OpenCFD Ltd.          |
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

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

Class
    Foam::subScaleStructure

Description
    A structure too small to be meshed that exchanges tritium with the
    medium of a cell zone: the walls of pipes in a coarse flow mesh, the
    tubes of a permeator, a heat exchanger, the pebbles of a pebble bed
    (see lumpedWall, radialWall, pebbleBed). The exchange is an uptake q
    per unit volume of the region [1/m3/s], positive into the structure,
    linearised in the local mobile concentration C at every iteration of
    the solver:

        q = q0 + q1 C

    The solver adds it to the mobile equation as an implicit sink, so the
    structure converges together with the region. The structure keeps its
    own state (e.g. the concentration across a wall), and reports its
    inventory and the flux it releases to the outside; the uptake enters
    the balance of the region as an outflow.

    The structures are listed in the dictionary subScaleStructures of
    tritiumTransportProperties, one entry per cell zone; the keyword type
    selects the model.

Usage
    \verbatim
    subScaleStructures
    {
        hotLeg                          // cell zone of the region
        {
            type            radialWall;
            ...
        }
    }
    \endverbatim

SourceFiles
    subScaleStructure.C

\mainauthor
    Giovanni Nervi (giovanni.nervi@epfl.ch)

\*---------------------------------------------------------------------------*/

#ifndef subScaleStructure_H
#define subScaleStructure_H

#include "volFields.H"
#include "dictionary.H"
#include "runTimeSelectionTables.H"
#include "autoPtr.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                      Class subScaleStructure Declaration
\*---------------------------------------------------------------------------*/

class subScaleStructure
{
protected:

    // Protected Data

        //- Name of the structure and of its cell zone
        const word name_;

        //- Mesh of the region
        const fvMesh& mesh_;

        //- Cells of the zone
        labelList cells_;

        //- Linearised uptake on the cells of the zone, q = q0 + q1 C
        //  [1/m3/s] and [1/s]
        scalarField q0_;
        scalarField q1_;

        //- Uptake for the last solved concentration [1/m3/s]
        scalarField q_;

        //- Volume fraction of the medium on the cells of the zone
        scalarField alpha_;


public:

    //- Runtime type information
    TypeName("subScaleStructure");


    // Declare run-time constructor selection table

        declareRunTimeSelectionTable
        (
            autoPtr,
            subScaleStructure,
            dictionary,
            (
                const word& name,
                const dictionary& dict,
                const fvMesh& mesh
            ),
            (name, dict, mesh)
        );


    // Constructors

        //- Construct from the name of the cell zone, the dictionary of the
        //  structure and the mesh of the region
        subScaleStructure
        (
            const word& name,
            const dictionary& dict,
            const fvMesh& mesh
        );

        //- No copy construct
        subScaleStructure(const subScaleStructure&) = delete;

        //- No copy assignment
        void operator=(const subScaleStructure&) = delete;


    // Selectors

        //- Select the model named by the keyword type of the dictionary
        static autoPtr<subScaleStructure> New
        (
            const word& name,
            const dictionary& dict,
            const fvMesh& mesh
        );


    //- Destructor
    virtual ~subScaleStructure() = default;


    // Member Functions

        //- Name of the structure and of its cell zone
        const word& name() const
        {
            return name_;
        }

        //- Linearise the uptake around the mobile concentration C, given
        //  the temperature T, the speed of the medium magU [m/s] and the
        //  molecular diffusivity D of the region (fields on all cells),
        //  the inverse time step (zero in steady state) and the decay
        //  constant
        virtual void linearise
        (
            const scalarField& C,
            const scalarField& T,
            const scalarField& magU,
            const scalarField& D,
            const scalar rDeltaT,
            const scalar lambda
        ) = 0;

        //- Add the uptake to the coefficients of the mobile equation,
        //  implicit Sp [1/s] and explicit Su [1/m3/s]
        void addSink(scalarField& Sp, scalarField& Su) const;

        //- Take the volume fraction of the medium (field on all cells)
        void setAlpha(const scalarField& alpha);

        //- Add the volumeFraction of the structure on the cells of the
        //  zone; the medium fills the rest
        virtual void addVolumeFraction(scalarField& fraction) const
        {}

        //- Update the state of the structure for the solved concentration
        virtual void update(const scalarField& C) = 0;

        //- Relative change of the state at the last update
        virtual scalar change() const
        {
            return 0;
        }

        //- Atoms taken up from the region per unit time, all processors
        //  [1/s]
        scalar uptake() const;

        //- Atoms held by the structure, all processors
        virtual scalar inventory() const
        {
            return 0;
        }

        //- Atoms released to the outside per unit time, all processors
        //  [1/s]
        virtual scalar release() const = 0;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
