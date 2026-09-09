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
    Foam::densificationFrapcon

Description
    Densification model derived from FRAPCON correlations for UO2 fuel.

    \par Documentation
        See densificationFrapcon.yaml for full options reference.

SourceFiles
    densificationFrapcon.C

\mainauthor
    A. Scolaro - EPFL (ECOLE POLYTECHNIQUE FEDERALE DE LAUSANNE, Switzerland, 
    Laboratory for Reactor Physics and Systems Behaviour)\n
    I. Clifford - PSI (Paul Scherrer Institut, Switzerland)

\contribution
    E. Brunetto, C. Fiorina - EPFL

\date 
    November 2021

\*---------------------------------------------------------------------------*/

#ifndef densificationFrapcon_H
#define densificationFrapcon_H

#include "densificationModel.H"
#include "physicoChemicalConstants.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                         Class densificationFrapcon Declaration
\*---------------------------------------------------------------------------*/

class densificationFrapcon
:
    public densificationModel
{
    // Private data

        //- Name used for the burnup field
        const word burnupName_;
        
        //- Reference to Burnup field
        const volScalarField* Bu_;
        
        //- Fuel density as fraction of TD
        scalar densityFrac_;        
        
        //- Resintereing density change (fraction of %TD)
        scalar resintDensChange_;

        //- Sintering temperature
        scalar Tsinter_;

        //- Parameters for the Frapcon model
        scalar par1;
        scalar par2;
        scalar par3;
        scalar par4;
        scalar par5;
        scalar par6;

    // Private Member Functions

        //- Disallow default bitwise copy construct
        densificationFrapcon(const densificationFrapcon&);

        //- Disallow default bitwise assignment
        void operator=(const densificationFrapcon&);

    // Scaling parameters for UQ and SA
        
        //- Group name for parameter definition
        declareNameWithVirtual(densificationFrapcon, group_, group);
    
        //- Densification strain scaling factor [-]
        declareParameterWithVirtual(densificationFrapcon, 
            F_epsilonDensification_, F_epsilonDensification);
        
        //- Densification strain offset [-]
        declareParameterWithVirtual(densificationFrapcon, 
            delta_epsilonDensification_, delta_epsilonDensification);

protected:
    
    // Protected data

public:

    //- Runtime type information
    TypeName("UO2Frapcon");

    
    // Declare run-time constructor selection table

    
    // Constructors

        //- Construct from dictionary
        densificationFrapcon
        (
            const fvMesh& mesh,
            const dictionary& dict,
            const dictionary& baseDict
        );

    // Selectors

        //- Destructor
        virtual ~densificationFrapcon();


    // Member Functions
    
        //- Update heatCapacity  
        virtual void correct(const scalarField& T, const labelList& addr);
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
