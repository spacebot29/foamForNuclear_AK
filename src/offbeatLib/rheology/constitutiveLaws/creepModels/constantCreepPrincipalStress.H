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
    Foam::constantCreepPrincipalStress

Description
    Linear irradiation creep model with a constant user-supplied creep
    coefficient creepCoefficient (K) in 1/(MPa 1e25 n/m2), and creep Poisson's
    ratio poissonRationForCreep (see linearIrradiationCreepModel).

    \par Documentation
        See constantCreepPrincipalStress.yaml for full options reference.

SourceFiles
    constantCreepPrincipalStress.C

\mainauthor
    F. Xiang - EPFL (ECOLE POLYTECHNIQUE FEDERALE DE LAUSANNE, Switzerland,
    Laboratory for Reactor Physics and Systems Behaviour) & XJTU (Xi'an JiaoTong
    University, China, Nuclear Thermal-hydraulic Laboratory)

\contribution
    A. Scolaro - EPFL
    E. Brunetto - EPFL

\date
    January 2023

\*---------------------------------------------------------------------------*/

#ifndef constantCreepPrincipalStress_H
#define constantCreepPrincipalStress_H

#include "linearIrradiationCreepModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                 Class constantCreepPrincipalStress Declaration
\*---------------------------------------------------------------------------*/

class constantCreepPrincipalStress
:
    public linearIrradiationCreepModel
{
    // Private data

        //- Creep coefficient [1/(MPa 1e25 n/m2)]
        const scalar K_;


    // Private Member Functions

        //- Disallow default bitwise copy construct
        constantCreepPrincipalStress(const constantCreepPrincipalStress&);

        //- Disallow default bitwise assignment
        void operator=(const constantCreepPrincipalStress&);


public:

    //- Runtime type information
    TypeName("constantPrincipalStress");


    // Constructors

        //- Construct from mesh and law dictionary
        constantCreepPrincipalStress
        (
            const fvMesh& mesh,
            const dictionary& lawDict
        );


    //- Destructor
    virtual ~constantCreepPrincipalStress();


    // Member Functions

        //- Creep coefficient [1/(Pa n/m2)] at T [K] and rho [kg/m3]
        virtual scalar creepCoefficient
        (
            const scalar T,
            const scalar rho
        ) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
