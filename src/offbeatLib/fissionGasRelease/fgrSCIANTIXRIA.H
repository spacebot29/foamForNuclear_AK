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
    Foam::fgrSCIANTIXRIA

Description
    Fission gas release model for RIA simulations, intended for use after a
    restart from a base-irradiation run that used ``fgrSCIANTIX``. SCIANTIX
    itself is not called; instead the grain and grain-boundary gas inventories
    computed during base irradiation are read from the restart time folder.

    At each iteration the model checks per-cell release triggers:
    - HBS trigger: burnup or temperature exceeds the HBS thresholds. All grain
      and grain-boundary gas is vented and the corresponding swelling fields
      reset to zero.
    - Damage trigger: the ``damage`` field (typically from a ``damageModel``)
      exceeds the damage threshold. Only inter-granular gas is released and its
      swelling reset to zero.

\par Documentation
    See fgrSCIANTIXRIA.yaml for full options reference.

SourceFiles
    fgrSCIANTIXRIA.C

\todo
    - use cutting plane or fixed 1D geometry to solve SCIANTIX only at few
    axial locations?  

\mainauthor
    M. Reymond - EPFL/CEA
    A. Scolaro - EPFL (ECOLE POLYTECHNIQUE FEDERALE DE LAUSANNE, Switzerland, 
    Laboratory for Reactor Physics and Systems Behaviour)

\contribution
    A. Vanyi - EPFL

\date 
    November 2021

\*---------------------------------------------------------------------------*/

#ifndef fgrSCIANTIXRIA_H
#define fgrSCIANTIXRIA_H

#include "fissionGasRelease.H"
#include "volFields.H"
#include "List.H"
#include "globalOptions.H"

#include "MainSCIANTIX.h"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                         Class fgrSCIANTIXRIA Declaration
\*---------------------------------------------------------------------------*/

class fgrSCIANTIXRIA
:
    public fissionGasRelease,
    public regIOobject
{
    // Private data
        
        //- List of zone names where to apply the model
        List<word> zoneNames_;

        //- regIOObject for reading/writing SCIANTIX fields
        dictionary sciantixFieldsDict_;

        //- Add sciantix fields to registry (write to disc)
        bool addToRegistry_;
        
        //- Additional dependencies needed by the SCIANTIX code
        scalarField& Gas_produced_;
        scalarField& Gas_grain_;
        scalarField& Gas_grain_solution_;
        scalarField& Gas_grain_bubbles_;
        scalarField& Gas_boundary_;
        scalarField& Gas_released_;
        scalarField& Gas_released_t0_;
        scalarField& Effective_burn_up_;
        scalarField& Helium_produced_;
        scalarField& Helium_grain_;
        scalarField& Helium_grain_solution_;
        scalarField& Helium_grain_bubbles_;
        scalarField& Helium_boundary_;
        scalarField& Helium_released_;

        //- Relaxation factor
        scalar relax_;

        //- True if input has been read
        bool inputRead_;

        //- Activate release due to HBS formation
        Switch releaseHBS_;

        //- In case releaseHBS_ is active, then select temperature threshold
        // for release
        scalar buReleaseThresholdHBS_;

        //- In case releaseHBS_ is active, then select burnup threshold
        // for release
        scalar temperatureReleaseThresholdHBS_;

        //- Damage threshold for overfragmention release
        scalar damageReleaseThreshold_;

    // Private Member Functions

        //- Disallow default bitwise copy construct
        fgrSCIANTIXRIA(const fgrSCIANTIXRIA&);

        //- Disallow default bitwise assignment
        void operator=(const fgrSCIANTIXRIA&);

public:

    //- Runtime type information
    TypeName("SCIANTIXRIA");


    // Constructors

        //- Construct from mesh, materials and dict
        fgrSCIANTIXRIA
        (
          const fvMesh& mesh,
          const materials& mat,
          const dictionary& fissionGasReleaseDict
        );


    //- Destructor
    ~fgrSCIANTIXRIA();


    // Member Functions
        
       //- Update fission gas distribution in fuel grains
       virtual void correct();
        
       //- Update variables at the end of time step
       virtual void updateVariables();
       
       //- Return ordered list of released gas mixture component names. 
       //- Necessary for supplying the mass source to the gap gas model
       virtual const wordList gasComponents() const;
       
       //- Return ordered list of released gas mixture component mols.
       //  The mols are the total released mols since the start of the simulation.
       //  Necessary for supplying the mass source to the gap gas model
       virtual const scalarList gasMols() const;            
           

    // IO
        //- Write data to time directory
        virtual bool writeData(Ostream& os) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif