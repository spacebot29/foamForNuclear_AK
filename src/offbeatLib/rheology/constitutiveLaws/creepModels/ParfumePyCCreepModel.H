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
    Foam::ParfumePyCCreepModel

Description
    Irradiation creep model for dense inner PyC (IPyC/OPyC) layers
    (PARFUME approach).

    Computes the creep strain rate for the inner/outer pyrocarbon (PyC)
    layers in TRISO fuel particles using the PARFUME code approach. The
    model structure is identical to ParfumeBufferCreepModel but targets
    the denser PyC layer with potentially different coefficient values.

    The creep law and its options are those of linearIrradiationCreepModel.

    \par Documentation
        See ParfumePyCCreepModel.yaml for full options reference.

SourceFiles
    ParfumePyCCreepModel.C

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

#ifndef ParfumePyCCreepModel_H
#define ParfumePyCCreepModel_H

#include "linearIrradiationCreepModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                     Class ParfumePyCCreepModel Declaration
\*---------------------------------------------------------------------------*/

class ParfumePyCCreepModel
:
    public linearIrradiationCreepModel
{
    // Private data

        //- Creep amplification coefficient (2 in PARFUME)
        const scalar C_amp;

        //- Model parameters
        const scalar par1;
        const scalar par2;
        const scalar par3;
        const scalar par4;
        const scalar par5;


    // Private Member Functions

        //- Disallow default bitwise copy construct
        ParfumePyCCreepModel(const ParfumePyCCreepModel&);

        //- Disallow default bitwise assignment
        void operator=(const ParfumePyCCreepModel&);


public:

    //- Runtime type information
    TypeName("PyCParfume");


    // Constructors

        //- Construct from mesh and law dictionary
        ParfumePyCCreepModel
        (
            const fvMesh& mesh,
            const dictionary& lawDict
        );


    //- Destructor
    virtual ~ParfumePyCCreepModel();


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
