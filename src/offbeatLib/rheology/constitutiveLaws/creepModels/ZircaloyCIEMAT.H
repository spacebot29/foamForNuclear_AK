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
    Foam::ZircaloyCIEMAT

Description
    CIEMAT creep model

    \htmlinclude creepModel_ZircaloyCIEMAT.html
    
SourceFiles
    ZircaloyCIEMAT.C

\mainauthor
    G. Ronchi - EPFL (ECOLE POLYTECHNIQUE FEDERALE DE LAUSANNE, Switzerland, 
    Laboratory for Reactor Physics and Systems Behaviour)

\date 
    July 2026

\*---------------------------------------------------------------------------*/

#ifndef ZircaloyCIEMAT_H
#define ZircaloyCIEMAT_H

#include "globalOptions.H"
#include "creepModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                         Class ZicrcaloyCIEMAT Declaration
\*---------------------------------------------------------------------------*/

class ZircaloyCIEMAT
:
    public creepModel
{
    // Private Data

        //- Global options for dry storage:
        //- Global option dictionary
        const globalOptions& globalOpt_;
        //- Stat time for dry storage (s)
        const scalar timeStartDryStorage_;
        //- Geometric parameters and outer pressure (Pa) necessary 
        // for the thin-wall correction of the stresses
        const scalar innerRadius_;
        const scalar outerRadius_;

        //- Cut-off parameters to verify the applicability of the model 
        const scalar shearTolerance_;
        const scalar hoopTolerance_;

        //- Name used for the fastFluence field
        const word fastFluenceName_;
        
        //- Pointer to fastFluence field
        const volScalarField* fastFluence_;


        //- Increment of hoop creep strain
        volScalarField& DepsilonCreepTheta_;

        //- Creep Strain Increment
        volSymmTensorField& DepsilonCreep_;

        //- Creep Strain 
        volSymmTensorField& epsilonCreep_;

        scalar timeIndex_;

        //- Relaxation factor for creep strain (obsolete)
        scalar relax_;

        //- Irradiation settings of cladding material for creep correlations. Default is "Irradiated"
        word cladIrradiation_;
        
        //- Constant for the CIEMAT correlation (Dimensions?)
        scalar A;
        
        //- Constant for the CIEMAT correlation (Dimensions?)
        scalar B;
        
        //- Constant for the CIEMAT correlation (Dimensions?)
        scalar C;
        
        //- Constant for the CIEMAT correlation (Dimensions?)
        scalar D;

    // Private Member functions
        
        //- Disallow default bitwise copy construct
        ZircaloyCIEMAT(const ZircaloyCIEMAT&);

        //- Disallow default bitwise assignment
        void operator=(const ZircaloyCIEMAT&);

        // Acquire an entry name and returns the patch name
        // from the dryStorage subdictionary
        word thinWallPatchName(const word& entrySubDict, const word& entryName) const;

        // Acquire the patch name and return the radius of the patch
        // Used to find the dimensions for the thinWall correction
        scalar patchRadius(const word& patchName) const;

        // Acquire the current outer pressure used for the thinWall correction
        scalar outerPressure() const;

        // Correct the stress according to thinWall correction
        scalar thinWallCorrection(const scalar stress, const scalar pExternal) const;

public:
 
    //- Runtime type information
    TypeName("ZircaloyCIEMAT");

    // Constructors

        //- Construct from mesh and thermo-mechanical properties
        ZircaloyCIEMAT
        (
            const fvMesh& mesh,
            const dictionary& lawDict
        );

    //- Destructor
    ~ZircaloyCIEMAT();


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
