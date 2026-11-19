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
    Foam::SalvoCreepModel

Description
    Hyperbolic-sine viscoplastic law for UO2 at high temperature and high
    strain rate (Salvo et al., J. Nucl. Mater. 456 (2015) 54-67), without
    pore compressibility: equivalent creep rate
    K exp(-Q/RT) sinh(sigmaEff/sigma0), Q = max(Q0, Q1 - Q2 T). The creep
    increment of each cell is solved implicitly for the end-of-step von
    Mises stress (Newton with bisection), as the law is very stiff.

    \par Documentation
        See SalvoCreepModel.yaml for full options reference.

SourceFiles
    SalvoCreepModel.C

\mainauthor
    Alessandro Scolaro (PSI)

\contribution

\date
    November 2026

\*---------------------------------------------------------------------------*/

#ifndef SalvoCreepModel_H
#define SalvoCreepModel_H

#include "creepModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                       Class SalvoCreepModel Declaration
\*---------------------------------------------------------------------------*/

class SalvoCreepModel
:
    public creepModel
{
    // Private data

        //- Time index of the last reset of the creep increments
        label timeIndex_;

        //- Under-relaxation of the creep increment
        scalar relax_;

        //- Pre-exponential factor [1/s]
        scalar K_;

        //- Reference stress [Pa]
        scalar sigma0_;

        //- Activation energy at high temperature [J/mol]
        scalar Q0_;

        //- Activation energy at low temperature: Q1 - Q2 T [J/mol]
        scalar Q1_;
        scalar Q2_;


    // Private Member Functions

        //- Equivalent creep increment for a trial von Mises stress
        scalar creepIncrement
        (
            const scalar sigmaTrEff,
            const scalar mu,
            const scalar T,
            const scalar deltaT
        ) const;

        //- Disallow default bitwise copy construct
        SalvoCreepModel(const SalvoCreepModel&);

        //- Disallow default bitwise assignment
        void operator=(const SalvoCreepModel&);


public:

    //- Runtime type information
    TypeName("UO2Salvo");

    // Constructors

        //- Construct from mesh and law dictionary
        SalvoCreepModel
        (
            const fvMesh& mesh,
            const dictionary& lawDict
        );


    //- Destructor
    ~SalvoCreepModel();


    // Member Functions

        //- Update the creep strain and remove it from the elastic strain
        virtual void correctCreep
        (
            volSymmTensorField& epsilonEl,
            const labelList& addr
        );
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
