/*---------------------------------------------------------------------------*\
|       ______ ______ _   __    |                                            |
|      / ____// ____// | / /    | foamForNuclear                             |
|     / /_   / /_   /  |/ /     | Website: https://gitlab.com/foamForNuclear |
|    / __/  / __/  / /|  /      |                                            |
|   /_/    /_/    /_/ |_/       |                                            |
|                                                                            |
|  Built on OpenFOAM v2512                                                   |
|  Copyright 2011-2016 OpenFOAM Foundation, 2017-2025 OpenCFD Ltd.           |
-------------------------------------------------------------------------------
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
    Foam::weibullFailure

Description
    FunctionObject that writes the Weibull failure probability of coating
    layers (cellZones) vs time. Only tensile principal stresses count. The
    probability is computed from the volume integral of the principal
    stresses (principle of independent action) or from the maximum principal
    stress of the layer; optionally the tangential stress of a sphere
    replaces the principal stresses. For a sector or wedge the volume is scaled to the
    whole body with the angular fraction of globalOptions. Optionally writes the
    largest radial stress on the faces between two cellZones (IPyC/SiC
    debonding check).

    \par Documentation
        See weibullFailure.yaml for full options reference.

SourceFiles
    weibullFailure.C

\mainauthor
    A. Scolaro - PSI (Paul Scherrer Institut, Switzerland)

\date
    October 2026

\*---------------------------------------------------------------------------*/

#ifndef weibullFailure_H
#define weibullFailure_H

#include "stateFunctionObject.H"
#include "dictionary.H"
#include "fvMesh.H"
#include "OFstream.H"
#include "wordList.H"
#include "scalarList.H"
#include "labelList.H"
#include "boolList.H"
#include "Pair.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                        Class weibullFailure Declaration
\*---------------------------------------------------------------------------*/

class weibullFailure
:
    public functionObjects::stateFunctionObject
{
    // Private data

        word meshName_;

        //- Name of the Cauchy stress field
        word stressName_;

        //- Particle centre (radial direction for the tangential stress)
        vector centre_;

        //- Layer (cellZone) names
        wordList layers_;

        //- Weibull modulus of each layer
        scalarList m_;

        //- Weibull scale of each layer: characteristic strength in
        //  Pa m^(3/m) (volume) or strength in Pa (maxStress)
        scalarList scale_;

        //- Factor on the risk: ln2 for a median strength, else 1
        scalarList factor_;

        //- True: volume integral; false: maximum principal stress
        boolList volume_;

        //- True: tangential stress of a sphere; false: principal stresses
        boolList tangential_;

        //- Largest probability reached so far (failed particles stay failed),
        //  kept in the function object properties for restarts
        scalarList PfMax_;

        //- Pairs of cellZones whose common faces give the interface stress
        List<Pair<word>> interfaces_;

        autoPtr<OFstream> filePtr_;

        //- True once the missing stress field has been reported
        bool stressWarned_;


    // Private Member Functions

        //- Compute the probabilities and write one line to file
        bool writeData();

        weibullFailure(const weibullFailure&);
        void operator=(const weibullFailure&);


public:

    TypeName("weibullFailure");


    // Constructors

        weibullFailure
        (
            const word& name,
            const Time&,
            const dictionary&
        );


    // Member Functions

        virtual bool start();
        virtual bool execute();
        virtual bool read(const dictionary&);
        virtual bool write();
        virtual void updateMesh(const mapPolyMesh&) {}
        virtual void movePoints(const pointField&) {}
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

#endif

// ************************************************************************* //
