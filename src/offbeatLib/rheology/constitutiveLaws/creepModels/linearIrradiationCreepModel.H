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
    Foam::linearIrradiationCreepModel

Description
    Abstract base class for irradiation creep laws that are linear in stress,
    with a creep Poisson's ratio nu_c:

        d(epsilon_cr)/dt = K*phi*[(1 + nu_c)*sigma - nu_c*tr(sigma)*I]

    i.e. a deviatoric part (1 + nu_c)*K*phi*dev(sigma) and a volumetric part
    (1 - 2*nu_c)*K*phi*p*I (zero for nu_c = 0.5). The implicit (backward
    Euler) increment is computed in closed form from the trial stress.
    Derived classes provide only the creep coefficient K(T, rho).

    \par Documentation
        Options are documented in the YAML file of each derived model.

SourceFiles
    linearIrradiationCreepModel.C

\mainauthor
    A. Scolaro - EPFL

\date
    October 2026

\*---------------------------------------------------------------------------*/

#ifndef linearIrradiationCreepModel_H
#define linearIrradiationCreepModel_H

#include "creepModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                  Class linearIrradiationCreepModel Declaration
\*---------------------------------------------------------------------------*/

class linearIrradiationCreepModel
:
    public creepModel
{
    // Private data

        //- Relaxation factor for the creep increment
        const scalar relax_;

        //- Name of the fast flux field [n/cm2/s]
        const word fastFluxName_;

        //- Name of the density field [kg/m3]
        const word densityName_;

        //- Poisson's ratio in creep
        const scalar nuC_;

        //- Fast flux conversion factor
        const scalar fcf_;


    // Private Member Functions

        //- Creep strain increment and equivalent increment for one point,
        //  given the trial elastic strain and a = K*fluence increment [1/Pa]
        void creepIncrement
        (
            const symmTensor& epsilonEl,
            const scalar mu,
            const scalar lambda,
            const scalar a,
            symmTensor& DepsilonCreep,
            scalar& DepsilonCreepEq
        ) const;

        //- Disallow default bitwise copy construct
        linearIrradiationCreepModel(const linearIrradiationCreepModel&);

        //- Disallow default bitwise assignment
        void operator=(const linearIrradiationCreepModel&);


public:

    //- Runtime type information
    TypeName("linearIrradiationCreepModel");


    // Constructors

        //- Construct from mesh and law dictionary
        linearIrradiationCreepModel
        (
            const fvMesh& mesh,
            const dictionary& lawDict
        );


    //- Destructor
    virtual ~linearIrradiationCreepModel();


    // Member Functions

        //- Creep coefficient [1/(Pa n/m2)] at temperature T [K] and
        //  density rho [kg/m3]
        virtual scalar creepCoefficient
        (
            const scalar T,
            const scalar rho
        ) const = 0;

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
