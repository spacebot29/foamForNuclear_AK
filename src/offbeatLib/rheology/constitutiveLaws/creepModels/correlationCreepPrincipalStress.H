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
    Foam::correlationCreepPrincipalStress

Description
    Linear irradiation creep model with a creep coefficient given by a
    user-supplied quadratic correlation in temperature (C), coefficientList,
    in 1/(MPa 1e25 n/m2), and creep Poisson's ratio poissonRationForCreep
    (see linearIrradiationCreepModel).

    \par Documentation
        See correlationCreepPrincipalStress.yaml for full options reference.

SourceFiles
    correlationCreepPrincipalStress.C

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

#ifndef correlationCreepPrincipalStress_H
#define correlationCreepPrincipalStress_H

#include "linearIrradiationCreepModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
               Class correlationCreepPrincipalStress Declaration
\*---------------------------------------------------------------------------*/

class correlationCreepPrincipalStress
:
    public linearIrradiationCreepModel
{
    // Private data

        //- Correlation coefficients, K = A0 + A1*T + A2*T^2 (T in C)
        //  [1/(MPa 1e25 n/m2)]
        const scalarField A_;


    // Private Member Functions

        //- Disallow default bitwise copy construct
        correlationCreepPrincipalStress(const correlationCreepPrincipalStress&);

        //- Disallow default bitwise assignment
        void operator=(const correlationCreepPrincipalStress&);


public:

    //- Runtime type information
    TypeName("correlationPrincipalStress");


    // Constructors

        //- Construct from mesh and law dictionary
        correlationCreepPrincipalStress
        (
            const fvMesh& mesh,
            const dictionary& lawDict
        );


    //- Destructor
    virtual ~correlationCreepPrincipalStress();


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
