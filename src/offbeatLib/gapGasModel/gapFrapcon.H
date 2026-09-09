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
    Foam::gapFrapcon

Description
    Gap gas model that computes gap gas composition, pressure, temperature,
    and volume using correlations derived from the FRAPCON 4.0 manual.

    The gap gas state at the initial time (pressure and composition) must
    be separately provided via the gapGas file.

    The model assumes ideal gas behavior, multiple free-volume regions
    (gap, plena, central hole, cracks), and instantaneous pressure
    equalization over the entire free volume.

    \warning
        Gap patches must use the regionCoupledOFFBEAT boundary condition.

    \par Documentation
        See gapFrapcon.yaml for full options reference.

SourceFiles
    gapFrapcon.C

\mainauthor
    A. Scolaro - EPFL (ECOLE POLYTECHNIQUE FEDERALE DE LAUSANNE, Switzerland, 
    Laboratory for Reactor Physics and Systems Behaviour)\n
    I. Clifford - PSI (Paul Scherrer Institut, Switzerland)

\contribution
    E. Brunetto, C. Fiorina - EPFL

\date 
    November 2021

\*---------------------------------------------------------------------------*/

#ifndef gapFrapcon_H
#define gapFrapcon_H

#include "gapGasModel.H"
#include "Function1.H"
#include "globalOptions.H"
#include <set>
#include "Table.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                         Class gapFrapcon Declaration
\*---------------------------------------------------------------------------*/

class gapFrapcon
:
    public gapGasModel
{
    // Private data
        

    // Private Member Functions

        //- Calculate the initial gas mass
        virtual void calcInitialMass();

        //- Return the mixture density calculated with ideal gas law
        virtual scalar rhoMixture(const scalar&, const scalar&) const;

        //- Find patch IDs for patches grouped under given name
        virtual void findPatchIDs(const word groupName);

        //- Correct scaling factors
        virtual void correctScalingFactors();

        //- Helper function to calculate the area spanned by a list of points
        scalar calcPtsFieldArea(const List<point>& facePts, const labelList& faceLabels);

        //- Calculate average axial location from a list of patches
        virtual scalar patchListAvgAxialLocation(const std::set<label>&);

        //- Estimate the current gap quantities (volume, temperature, VoverT)
        virtual void correctGap();  

        //- Estimate the current hole quantities (volume, temperature, VoverT)
        virtual void correctHole();  

        //- Calculate the plena V, T and V/T
        virtual void correctPlena();
        
        //- Calculate the T, V, and the sum of V/T for gas between dishes
        virtual void correctDish();
        
        //- Calculate the crack T, V, and the sum of V/T for gas in cracks in fuel
        virtual void correctCrack();
        
        //- Disallow default bitwise copy construct
        gapFrapcon(const gapFrapcon&);

        //- Disallow default bitwise assignment
        void operator=(const gapFrapcon&);
        
protected:  

    // Protected data 

        //- Dish volume [m3]
        scalar dishV_;    

        //- Hole volume [m3]
        scalar holeV_;    

        //- Top plenum volume [m3]
        scalar topPlenumV_;   

        //- Bottom plenum volume [m3]
        scalar bottomPlenumV_;   

        //- Cracks volume [m3]
        scalar crackV_;   

        //- Gap volume offset [m3]   
        scalar gapOffsetV_;  

        //- Additional gas reserve volume [m3]
        scalar reserveV_;

        //- Dish average temperature [K]
        scalar dishT_;

        //- Hole average temperature [K]
        scalar holeT_;

        //- Top plenum average temperature [K]
        scalar topPlenumT_;

        //- Bottom plenum average temperature [K]
        scalar bottomPlenumT_;

        //- Crack gas average temperature [K]
        scalar crackT_;

        //- Additional gas reserve temperature [K]   
        scalar reserveT_; 

#ifdef OPENFOAMFOUNDATION
        //- Additional gas reserve temperature (time list) [K]
        autoPtr<Function1s::Table<scalar>> reserveTlist_;  
#elif OPENFOAMESI        
        //- Additional gas reserve temperature (time list) [K]
        autoPtr<Function1<scalar>> reserveTlist_;   
#endif 

        //- Gap sum(Vi/Ti) for each face of the gap [m3/K]
        scalar gapVoverT_;

        //- Sum(Vi/Ti) for the dish volume [m3/K]
        scalar dishVoverT_;

        //- Hole sum(Vi/Ti) for each face of the hole [m3/K]
        scalar holeVoverT_;

        //- Crack sum(Vi/Ti) for each fuel cell [m3/K]
        scalar crackVoverT_;

        //- Highest axial coordinate of fuel region
        scalar zMax_;
        
        //- Lowest axial coordinate of fuel region
        scalar zMin_;
        
        //- List of scaling factors for the gap (one list per patch)
        List<scalarField> scalingFactors_;
        
        //- List of scaling factors for top plenum (one list per patch)
        List<scalarField> scalingFactorsTopPlenum_;
        
        //- List of scaling factors for bottom plenum (one list per patch)
        List<scalarField> scalingFactorsBottomPlenum_;

        //- Include fuel central hole volume or not
        Switch includeCentralHole_;

        //- Hash table of patch groups bounding the gap (gap, fuelTop, fuel bottom)
        //  TODO: separate fuelGap and claddingGap
        autoPtr<Foam::HashTable<std::set<label>, Foam::word>> patchIDsPtr_;

        //- Name of relocation strain field
        word relocationName_;
        
        //- Read As parameters for Frapcon conductivity model
        scalarList conductivityAs_; 
        
        //- Read Bs parameters for Frapcon conductivity model
        scalarList conductivityBs_;  

        //- Type of pressureModel: calculated or read from a list?
        word gasPType_;

#ifdef OPENFOAMFOUNDATION
        //- Time dependent list of gas pressure values
        autoPtr<Function1s::Table<scalar>> gasPressureList_;   
#elif OPENFOAMESI        
        //- Time dependent list of gas pressure values
        autoPtr<Function1<scalar>> gasPressureList_;   
#endif        

        //- Axial pin direction
        vector pinDirection_;

public:           

    //- Runtime type information
    TypeName("Frapcon");
    

    // Constructors

        //- Construct from mesh, materials and dict
        gapFrapcon
        (   
            const fvMesh& mesh,
            const materials& mat,
            const volScalarField& T,
            const volVectorField& DorDD,
            const fissionGasRelease& fgr,
            const dictionary& gapGasDict
        );
        

    //- Destructor
    ~gapFrapcon();


    // Member Functions
            
        //- Gap gas thermal conductivity (from Frapcon manual)
        virtual scalar kappa(const scalar T) const;
        
        //- Return the accommodation coefficient (from Frapcon manual)
        virtual scalar a(const scalar T) const;

        //- Correct the gas thermodynamic properties
        virtual void correct(); 

            
    // IO
        
        //- Read data from time directory
        virtual bool readData(Istream& is);
                
        //- Write data to time directory
        virtual bool writeData(Ostream& os) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
