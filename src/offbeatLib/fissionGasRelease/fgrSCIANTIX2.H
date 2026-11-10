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
    Foam::fgrSCIANTIX2

Description
    Fission gas release model that couples OFFBEAT with SCIANTIX 2.5
    (pre-release), next to the SCIANTIX 1.4 coupling in fgrSCIANTIX.

    Each cell keeps its own SCIANTIX state in OFFBEAT fields. At each call the
    state of the cell is copied in the SCIANTIX arrays, SCIANTIX advances it by
    one time step, and the result is stored only at the end of the time step.

    Inputs are read only from the SCIANTIX sub-dictionary, by name. Unknown
    entries and missing options stop the simulation. Models not yet verified in
    this coupling (HBS, chromium, densification, stoichiometry deviation,
    radioactive gases, thermochemistry, MOX) must be off.

\par Documentation
    See fgrSCIANTIX2.yaml for the options.

SourceFiles
    fgrSCIANTIX2.C

Author
    Giovanni Zullo, Politecnico di Milano

\*---------------------------------------------------------------------------*/

#ifndef fgrSCIANTIX2_H
#define fgrSCIANTIX2_H

#include "fissionGasRelease.H"
#include "volFields.H"
#include "List.H"
#include "globalOptions.H"

#include <vector>

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                         Class fgrSCIANTIX2 Declaration
\*---------------------------------------------------------------------------*/

class fgrSCIANTIX2
:
    public fissionGasRelease,
    public regIOobject
{
    // Private data

        //- regIOObject for reading/writing SCIANTIX fields
        dictionary sciantixFieldsDict_;

        //- Add sciantix fields to registry (write to disc)
        bool addToRegistry_;

        //- Rod is refabricated, so fgr is a % of start of transient inventory
        bool refabricatedRod_;

        //- Dictionary for SCIANTIX input
        dictionary inputSCIANTIX_;

        //- SCIANTIX state of each cell, one field per entry of the state table
        List<scalarField*> stateFields_;

        //- Xe + Kr, for post-processing and for the fgr calculation
        List<scalarField*> gasFields_;

        //- Spectral diffusion modes of the blocks used by the chosen solver
        List<scalarField*> modeFields_;

        //- Indices of the mode blocks stored in modeFields_
        labelList modeBlocks_;

        //- Released gas at the start of the transient (refabricated rods)
        scalarField* gasReleasedT0_;

        //- Time steps completed by each cell (0 = cell not yet initialised)
        scalarField* timeStepNumber_;

        //- SCIANTIX arrays, reused for every cell
        std::vector<int> options_;
        std::vector<double> history_;
        std::vector<double> variables_;
        std::vector<double> scalingFactors_;
        std::vector<double> modes_;
        std::vector<double> thermochemistry_;

        //- Initial U234, U235, U236, U237, U238 content (wt%)
        scalarList initialCompositionU_;

        //- Value of current time
        scalar time_;

        //- Value of current outerIteration
        int outerIteration_;

        //- How many outerIterations should be completed for SCIANTIX to run
        int nFrequency_;

        //- Relaxation factor
        scalar relax_;

        //- Pointer to fields often used by the class
        const volScalarField* Q_;
        const volScalarField* Bu_;
        const volScalarField* T_;
        const volScalarField* rho_;
        const volSymmTensorField* sigma_;

        //- True if the cells have been initialised
        bool cellsInitialised_;

        //- Released Xe (mol)
        scalar molXe_;

        //- % FGR (used for functionObject)
        scalar fgrPercent_;

        //- FGR (m3) in the 360 deg rod @ T= 293 K and P=101325 Pa
        scalar fgrM3_;

        //- FG produced (m3) in the 360 deg rod @ T= 293 K and P=101325 Pa
        scalar fgpM3_;


    // Private Member Functions

        //- Read the SCIANTIX sub-dictionary
        void readSCIANTIXinput();

        //- Look up the OFFBEAT fields and initialise the new cells
        void prepare();

        //- Copy the state of a cell in the SCIANTIX arrays
        void loadCell(const label cellI);

        //- Store the SCIANTIX arrays in the state of a cell
        void storeCell(const label cellI);

        //- Advance a cell by one time step, without storing the result
        void advanceCell
        (
            const label cellI,
            const scalarField& sigmaHOld,
            const scalarField& sigmaH
        );

        //- Disallow default bitwise copy construct
        fgrSCIANTIX2(const fgrSCIANTIX2&);

        //- Disallow default bitwise assignment
        void operator=(const fgrSCIANTIX2&);

public:

    //- Runtime type information
    TypeName("SCIANTIX2");


    // Constructors

        //- Construct from mesh, materials and dict
        fgrSCIANTIX2
        (
          const fvMesh& mesh,
          const materials& mat,
          const dictionary& fissionGasReleaseDict
        );


    //- Destructor
    ~fgrSCIANTIX2();


    // Acess Functions

        //- Returns %fgr (for functionObject)
        virtual const scalar fgrPercent() const
        {
            return fgrPercent_;
        }

        //- Returns fgr (m3) (for functionObject) @ T= 293 K and P=101325 Pa
        virtual const scalar fgrM3() const
        {
            return fgrM3_;
        }

        //- Returns fg produced (m3) (for functionObject) @ T= 293 K and P=101325 Pa
        virtual const scalar fgpM3() const
        {
            return fgpM3_;
        }

    // Member Functions

       //- Update fission gas distribution in fuel grains
       virtual void correct();

       //- Update variables at the end of time step
       virtual void updateVariables();

       //- Return ordered list of released gas mixture component names.
       //- Necessary for supplying the mass source to the gap gas model
       virtual const wordList gasComponents() const;

       //- Return ordered list of released gas mixture component mols.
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

// ************************************************************************* //
