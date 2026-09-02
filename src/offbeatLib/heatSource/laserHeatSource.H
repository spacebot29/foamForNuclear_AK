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
    Foam::laserHeatSource

Description
    Heat source model for the heating due to energy deposition from an impinging
    laser beam.

    Solves a radiation attenuation equation to compute the spatial distribution
    of laser intensity `I`, then derives the volumetric power density as
    Q = I * alpha (with optional effective-alpha correction for porosity).

    \par Documentation
        See laserHeatSource.yaml for full options reference.

SourceFiles
    laserHeatSource.C

\mainauthor
    E. Brunetto - EPFL (ECOLE POLYTECHNIQUE FEDERALE DE LAUSANNE, Switzerland
    Laboratory for Reactor Physics and Systems Behaviour)

\contribution
    M. Reymond, A. Scolaro - EPFL

\date 
    November 2021

\*---------------------------------------------------------------------------*/

#ifndef laserHeatSource_H
#define laserHeatSource_H

#include "constantHeatSource.H"
#include "axialProfile.H"
#include "radialProfile.H"
#include "azimuthalProfile.H"
#include "volFields.H"
#include "InterpolateTables.H"
#include "globalOptions.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                         Class laserHeatSource Declaration
\*---------------------------------------------------------------------------*/

class laserHeatSource
:
    public constantHeatSource
{
 
    // Private data
    
    // Private Member Functions

        //- Disallow default bitwise copy construct
        laserHeatSource(const laserHeatSource&);

        //- Disallow default bitwise assignment
        void operator=(const laserHeatSource&);
        
protected:   

    // Protected data
        
        //- Laser Intensity (1/m2 s)
        volScalarField I_;

        //- Effective photon abs. cross section (1/m)
        scalar alphaAbs_;

        //- Effective photon abs. cross section Field(1/m)
        volScalarField alphaAbsField_;

        //- Switch to modify alpha with porosity
        Switch useEffectiveAlpha_;

        //- Beam direction (-)
        vector beamDirection_;

        //- Beam direction field (-)
        volVectorField beamDirectionField_;

        //- Addressing for power-producing cells
        labelList addr_;

public:

    //- Runtime type information
    TypeName("laserHeatSource");

    // Constructors

        //- Construct from mesh, materials and dict
        laserHeatSource
        (
            const fvMesh& mesh,
            const materials& materials,
            const dictionary& heatSourceDict,
            const bool timeDependent=false
        );


    //- Destructor
    ~laserHeatSource();


    // Member Functions

        //- Get addressing for power-producing cells
        void calcAddressing(const dictionary& dict);
        
        //- Calculate the fuel height
        void calcReferenceDimensions(const dictionary& dict);
    
        //- update the power distribution in the supplied list of cells
        virtual void correct();
        
        //- Return the next average power density (assuming the deltaT stays the
        // same)
        virtual scalar predictNextPowerDensity() const;    

        //- Return the average power density 
        virtual scalar averagePowerDensity() const;

        //- Correct effective absorption XS according to porosity
        virtual void correctEffectiveAbsorption();

        //- Reshape Q profile according to porosity
        virtual void reshapePowerPorosity();
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
