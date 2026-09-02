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
    Foam::Steel1515TiAim1Tobbe

Description
    Creep model for 15-15 Ti austenitic stainless steel (AIM1 specification).

    Based on the Tobbe (1975) correlation for the AIM1 variant of 15-15 Ti
    steel cladding. Accounts for both thermal and irradiation creep
    contributions as a function of temperature and fast neutron flux.

    \par Documentation
        See Steel1515TiAim1Tobbe.yaml for full options reference.

SourceFiles
    Steel1515TiAim1Tobbe.C

\*---------------------------------------------------------------------------*/

#ifndef Steel1515TiAim1Tobbe_H
#define Steel1515TiAim1Tobbe_H

#include "creepModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                         Class thermoMechanicsSolver Declaration
\*---------------------------------------------------------------------------*/

class Steel1515TiAim1Tobbe
:
    public creepModel
{
    // Private Member Functions

        //- Name used for the fast flux field
        const word fastFluxName_;
        
        //- Pointer to fast flux field
        const volScalarField* fastFlux_;

        //- Irradiation creep Strain 
        volSymmTensorField& epsilonCreepIrr_;

        //- Thermal creep Strain 
        volSymmTensorField& epsilonCreepTh_;
        
        //- equivalent Irradiation Creep Strain 
        volScalarField& epsilonCreepIrrEq_;
        
        //- Increment of equivalent Irradiation Creep Strain 
        volScalarField& DepsilonCreepIrrEq_;
        
        //- Equivalent Secondary Thermal Creep Strain 
        volScalarField& epsilonCreepThEq_;
        
        //- Increment of equivalent Secondary Thermal Creep Strain 
        volScalarField& DepsilonCreepThEq_;
        
        scalar timeIndex_;

        scalar relax_;

        //- Parameters correlation
        const scalar par1;
        const scalar par2;
        const scalar par3;
        const scalar par4;
        const scalar par5;
        
        //- Disallow default bitwise copy construct
        Steel1515TiAim1Tobbe(const Steel1515TiAim1Tobbe&);

        //- Disallow default bitwise assignment
        void operator=(const Steel1515TiAim1Tobbe&);

public:
 
    //- Runtime type information
    TypeName("Steel1515TiAim1Tobbe");

    // Constructors

        //- Construct from mesh and thermo-mechanical properties
        Steel1515TiAim1Tobbe
        (
            const fvMesh& mesh,
            const dictionary& lawDict
        );

    //- Destructor
    ~Steel1515TiAim1Tobbe();


    // Member Functions

    
        //- Update mechanical properties according to rheology model        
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
