/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2013 OpenFOAM Foundation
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
    Foam::readTemperature

Description
    Thermal solver that reads the temperature ``T`` field from time-step folders
    located in ``constant/timeDependentInput/``. If the ``T`` file for the current
    time step is present, the temperature field is updated accordingly; otherwise
    it remains unchanged.

    \warning
    This class may be redundant: the same functionality can be achieved using
    standard OpenFOAM functionObjects.

\par Documentation
    See readTemperature.yaml for full options reference.

SourceFiles
    readTemperature.C

\mainauthor
    A. Scolaro - EPFL (ECOLE POLYTECHNIQUE FEDERALE DE LAUSANNE, Switzerland, 
    Laboratory for Reactor Physics and Systems Behaviour)\n
    I. Clifford - PSI (Paul Scherrer Institut, Switzerland)

\contribution
    E. Brunetto, C. Fiorina - EPFL

\date 
    November 2021

\*---------------------------------------------------------------------------*/

#ifndef readTemperature_H
#define readTemperature_H

#include "thermalSubSolver.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                     Class readTemperature Declaration
\*---------------------------------------------------------------------------*/

class readTemperature
:
public thermalSubSolver
{
    // Private data    

    
    // Private Member Functions

        //- Disallow default bitwise copy construct
        readTemperature(const readTemperature&);

        //- Disallow default bitwise assignment
        void operator=(const readTemperature&);
     

public:

    //- Runtime type information
    TypeName("readTemperature");

    // Constructors

        //- Construct from mesh, materials and dictionary
        readTemperature
        (
            const fvMesh& mesh,
            materials& mat,
            const dictionary& thermalDict
        );
    
    //- Destructor
    ~readTemperature()
    {}

    // Member Functions
        
        //- Update temperature by solving the solid heat conduction equation
        virtual void correct();  
    
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
