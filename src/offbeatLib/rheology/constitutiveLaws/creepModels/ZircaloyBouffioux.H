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
    Foam::ZircaloyBouffioux

Description
    Bouffioux creep model

    \htmlinclude creepModel_ZircaloyBouffioux.html
    
SourceFiles
    ZircaloyBouffioux.C

\mainauthor
    G. Ronchi - EPFL (ECOLE POLYTECHNIQUE FEDERALE DE LAUSANNE, Switzerland, 
    Laboratory for Reactor Physics and Systems Behaviour)

\date 
    July 2026

\*---------------------------------------------------------------------------*/

#ifndef ZircaloyBouffioux_H
#define ZircaloyBouffioux_H

#include "globalOptions.H"
#include "creepModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                         Class ZicrcaloyBouffioux Declaration
\*---------------------------------------------------------------------------*/

class ZircaloyBouffioux
:
    public creepModel
{
    // Private Member Functions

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
        
        //- Type of cladding material for creep correlations. Default is SRA
        word cladType_;

        //- Irradiation settings of cladding material for creep correlations. Default is "Irradiated"
        word cladIrradiation_;
        
        //- Constants for the Bouffioux correlation
        scalar nu;
        scalar A1;
        scalar n1;
        scalar Q1;
        scalar A2;
        scalar n2;
        scalar Q2;
        scalar a0;
        scalar P1;
        scalar P2;
        scalar ap;
        scalar S1;
        scalar S2;
        scalar bs;

    // Private Member functions
        
        //- Disallow default bitwise copy construct
        ZircaloyBouffioux(const ZircaloyBouffioux&);

        //- Disallow default bitwise assignment
        void operator=(const ZircaloyBouffioux&);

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
    TypeName("ZircaloyBouffioux");

    // Constructors

        //- Construct from mesh and thermo-mechanical properties
        ZircaloyBouffioux
        (
            const fvMesh& mesh,
            const dictionary& lawDict
        );

    //- Destructor
    ~ZircaloyBouffioux();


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
