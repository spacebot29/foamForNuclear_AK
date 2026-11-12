/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright held by original author
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

Class
    Foam::functionObjects::lumpedFluidSinkState

Description
    Function object that writes, every time step, the lumped state of the
    cladding sink boundary condition timeDependentLumpedFluidSink: fluid
    temperature, crucible temperature, for a liquid the pressure and
    saturation temperature, the two convective coefficients h_r and h_c and
    the emissivity used at that step. The BC is found applied directly on a
    patch or inside a timeSequence wrapper; activeBranch is then the index of
    the active stage, BEFORE / AFTER the first / last stage that is a sink BC,
    ACTIVE nan when the active stage is not a sink BC (e.g. a prescribed
    h(t, z) table).

    \par Documentation
        See lumpedFluidSinkState.yaml for full options reference.

Usage
    system/controlDict, inside "functions { }":
    \verbatim
        lumpedFluidSinkState
        {
            type            lumpedFluidSinkState;
            writeControl    timeStep;
            writeInterval   1;
            field           T;          // optional, default T
        }
    \endverbatim

    Output: postProcessing/<name>/<startTime>/lumpedFluidSinkState.dat
    Columns (one line per time step):
        1      Time [s]
        2      activeBranch: index of the active stage (timeSequence),
               2 = no wrapper
        3-6    ACTIVE child  : Tfluid [K], Tcrucible [K], p [Pa], Tsat [K]
        7-10   BEFORE child  : Tfluid [K], Tcrucible [K], p [Pa], Tsat [K]
        11-14  AFTER child   : Tfluid [K], Tcrucible [K], p [Pa], Tsat [K]
        15-16  ACTIVE child  : h_r [W/m2/K], h_c [W/m2/K]
        17-18  BEFORE child  : h_r [W/m2/K], h_c [W/m2/K]
        19-20  AFTER child   : h_r [W/m2/K], h_c [W/m2/K]
        21-23  emissivity [-] of the ACTIVE, BEFORE, AFTER child
    p and Tsat are written only in liquid mode (Tsat = IAPWS-IF97 Eq. 31 at
    p); otherwise nan. Without a wrapper, the single BC is reported as active,
    before and after.
    h_r and h_c are the values used at the LAST lumped step of the child;
    for an inactive child they are its values at the construction time (or
    at the last step it was active).

SourceFiles
    lumpedFluidSinkState.C

\mainauthor
    H. Fuentes - PSI (Paul Scherrer Institut, Switzerland)

\date
    October 2026

\*---------------------------------------------------------------------------*/

#ifndef lumpedFluidSinkState_H
#define lumpedFluidSinkState_H

#include "fvMeshFunctionObject.H"   // base class: a function object attached to a mesh
#include "writeFile.H"              // helper class: manages the output .dat file

namespace Foam
{
namespace functionObjects
{

class lumpedFluidSinkState
:
    public fvMeshFunctionObject,
    public writeFile
{
    // Private data

        //- Name of the temperature field whose boundary conditions are read
        word fieldName_;

        //- True once the column header has been written to the file
        bool headerWritten_;


protected:

        //- Write the comment lines and column names at the top of the file
        void writeFileHeader(Ostream&);


public:

    //- Runtime type information
    TypeName("lumpedFluidSinkState");


    // Constructors

        lumpedFluidSinkState
        (
            const word& name,
            const Time& runTime,
            const dictionary& dict
        );


    //- Destructor
    virtual ~lumpedFluidSinkState() = default;


    // Member functions

        //- Read the dictionary (field name, write options)
        virtual bool read(const dictionary&);

        //- Called every time step before write(); nothing to do here
        virtual bool execute();

        //- Called every time step: writes one line to the output file
        virtual bool write();
};


} // End namespace functionObjects
} // End namespace Foam

#endif

// ************************************************************************* //
