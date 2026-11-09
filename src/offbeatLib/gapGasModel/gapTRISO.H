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
    Foam::gapTRISO

Description
    Gap gas model that computes gas composition, volume, temperature,
    and pressure for TRISO fuel configurations.

    The gap gas state at the initial time (pressure and composition) must
    be separately provided via the gapGas file.

    Uses the same free volume decomposition and bounding surface integration
    as the Frapcon model, with an ideal gas or Redlich-Kwong equation of
    state. Additionally computes CO production with the GA or Proksch model
    (or none).

    \par Documentation
        See gapTRISO.yaml for full options reference.

SourceFiles
    gapTRISO.C

\mainauthor
    F. Xiang - EPFL (ECOLE POLYTECHNIQUE FEDERALE DE LAUSANNE, Switzerland,
    Laboratory for Reactor Physics and Systems Behaviour) & XJTU (Xi'an JiaoTong
    University, China, Nuclear Thermal-hydraulic Laboratory)

\contribution
    A. Scolaro - EPFL
    E. Brunetto - EPFL

\date
    Feburary 2023

\*---------------------------------------------------------------------------*/

#ifndef gapTRISO_H
#define gapTRISO_H

#include "gapGasModel.H"
#include "Function1.H"
#include "globalOptions.H"
#include <set>
#include "Table.H"
#include "polyTopoChanger.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                         Class gapTRISO Declaration
\*---------------------------------------------------------------------------*/

class gapTRISO
:
    public gapGasModel
{
    // Private data

    // Private Member Functions

        //- Calculate the initial gas mass
        virtual void calcInitialMass();

        //- Molar fractions from the current mass fractions
        scalarField molFractionsFromY() const;

        //- Redlich-Kwong compressibility factor of the mixture at p and T
        scalar compressibility
        (
            const scalarField& x,
            const scalar p,
            const scalar T
        ) const;

        //- Moles of gas in all the free volumes at pressure p
        scalar moles(const scalar p) const;

        //- Pressure of molN moles of gas in all the free volumes
        scalar pressure(const scalar molN) const;

        //- Find patch IDs for patches grouped under given name
        virtual void findPatchIDs(const word groupName);

        //- Deformed points: points displaced by D (DD on the updated mesh),
        //  as the mesh motion moves them (mechanicsSubSolver::displacedPoints)
        tmp<pointField> deformedPoints() const;

        //- Face centre dot face area vector of a face for the given points
        scalar xDotS(const label faceI, const pointField& points) const;

        //- Estimate the current gap quantities (volume, temperature, VoverT)
        //  from the current mesh points
        void correctGap(const pointField& points);

        //- Estimate the volume of gas inside the Buffer
        //  from the current mesh points
        void correctBuffer(const pointField& points);

        //- With gapOverlap: warn and keep a small positive free volume while
        //  the iterations of a time step run, abort if the volume is still
        //  gone in a later time step
        void checkFreeVolume();

        //- Override the same functions in gapGasModel.
        virtual void correctMassFractions();
        virtual void correctMolFractions();
        virtual void correctMass();

        // //- Update variables at the end of time step
        // virtual void updateVariables();

        //- To calculate the production of CO in current time step (moles)
        virtual void productionCO();

        //- production rate of CO, GA model (atoms/fission)
        virtual scalar GAmodel();

        //- production rate of CO, Proksch model (atoms/fission)
        virtual scalar ProkschModel();


        //- Disallow default bitwise copy construct
        gapTRISO(const gapTRISO&);

        //- Disallow default bitwise assignment
        void operator=(const gapTRISO&);

protected:

    // Protected data
        const word heatSourceName_;

        const word CO_method_;

        //- Equation of state: idealGas or RedlichKwong
        const word EOS_;

        //- Fission fractions of U-235 and Pu-239/241 (Proksch O/F cap)
        const scalar fU_;
        const scalar fPu_;

        //- Internal faces between the kernel and buffer zones
        labelList kernelSurfaceFaces_;

        //- Faces on coupled (processor, cyclic) boundaries between the kernel
        //  and buffer zones, owner side only: (patch, face in patch)
        List<labelPair> kernelPatchFaces_;

        //- Time index at which the free volume first vanished (-1: none)
        label overlapTimeIndex_;

        //- Free volume at the start [m3] (gapOverlap; -1: not known yet),
        //  sets the floor of the free volume; kept on restart
        scalar freeV0_;

        //- Fission fragment range in the kernel [m] (0: no recoil)
        const scalar recoilRange_;

        //- Fraction of the produced fission gas recoiled into the buffer
        scalar recoilFraction_;

        //- Keep a negative gap volume (buffer surface beyond the IPyC surface,
        //  buffer without contact): free volume = cavity - kernel - buffer solid
        const Switch gapOverlap_;

        //- Cracks volume [m3]
        scalar crackV_;

        //- Gap volume offset [m3]
        scalar gapOffsetV_;

        //- Additional gas reserve volume [m3]
        scalar reserveV_;

        //- Buffer porosity: constant if given, else from the buffer mass
        const bool porosityGiven_;
        scalar porosity_;

        //- Theoretical (solid) density of the buffer [kg/m3]
        scalar bufferRhoTD_;

        //- Cell zone of the buffer (bufferZones)
        label bufferID_;

        //- Volume of gas inside the Buffer [m3]
        scalar bufferV_;

        //- Crack gas average temperature [K]
        scalar crackT_;

        //- Additional gas reserve temperature [K]
        scalar reserveT_;

        //- Temperature of gas inside the Buffer [m3]
        scalar bufferT_;

#ifdef OPENFOAMFOUNDATION
        //- Additional gas reserve temperature (time list) [K]
        autoPtr<Function1s::Table<scalar>> reserveTlist_;  
#elif OPENFOAMESI        
        //- Additional gas reserve temperature (time list) [K]
        autoPtr<Function1<scalar>> reserveTlist_;   
#endif 

        //- Gap sum(Vi/Ti) for each face of the gap [m3/K]
        scalar gapVoverT_;

        //- Crack sum(Vi/Ti) for each fuel cell [m3/K]
        scalar crackVoverT_;

        //- Buffer total_V/average_T [m3/K]
        scalar bufferVoverT_;

        //- Value of current time
        scalar currentTime1_;

        //- Value of current time
        scalar currentTime2_;

        //- Start time of the irradiation [s] (Proksch CO model)
        scalar startTime_;

        //- Value of total fission (fission)
        scalar total_fission_;

        //- read the total fission (fission) of previous simulation (for restart)
        scalar total_fission0_;

        scalar Tint_;

        //- read the time integrated temperature of previous simulation (for restart)
        scalar Tint0_;

        //- Increment of CO [moles]
        scalar Mco_;

        //- List of scaling factors (one list per patch)
        List<scalarField> scalingFactors_;

        //- Hash table of patch groups bounding the gap (gap, fuelTop, fuel bottom)
        //  TODO: separate fuelGap and claddingGap
        autoPtr<Foam::HashTable<std::set<label>, Foam::word>> patchIDsPtr_;

        //- Read As parameters for Frapcon conductivity model
        scalarList conductivityAs_;

        //- Read Bs parameters for Frapcon conductivity model
        scalarList conductivityBs_;

        //- Critical temperature [K] and pressure [Pa] per species
        scalarList criticalT_;
        scalarList criticalP_;

        //- Type of pressureModel: calculated or read from a list?
        word gasPType_;

#ifdef OPENFOAMFOUNDATION
        //- Time dependent list of gas pressure values
        autoPtr<Function1s::Table<scalar>> gasPressureList_;   
#elif OPENFOAMESI        
        //- Time dependent list of gas pressure values
        autoPtr<Function1<scalar>> gasPressureList_;   
#endif  

public:

    //- Runtime type information
    TypeName("TRISO");


    // Constructors

        //- Construct from mesh, materials and dict
        gapTRISO
        (
            const fvMesh& mesh,
            const materials& mat,
            const volScalarField& T,
            const volVectorField& DorDD,
            const fissionGasRelease& fgr,
            const dictionary& gapGasDict
        );


    //- Destructor
    ~gapTRISO();


    // Member Functions

        //- Gap gas thermal conductivity
        //- (CO, Ne from Matpro, other gas from Frapcon manual)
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
