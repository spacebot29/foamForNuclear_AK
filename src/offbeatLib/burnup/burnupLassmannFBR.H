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
    Foam::burnupLassmannFBR

Description
    Burnup model that extends the `Lassmann` depletion approach to fast-spectrum
    reactor applications.

    Compared to the standard `Lassmann` model, this extension adds depletion of
    an extended nuclide set (including actinides up to Cm-245), explicit helium
    production (alpha decay, ternary fission, O-16(n,alpha)), and parametrized
    microscopic cross sections from lookup tables in `constant/XSdata`.

    \par Documentation
        See burnupLassmannFBR.yaml for full options reference.

SourceFiles
    burnupLassmannFBR.C

\mainauthor
    Y. Robert - INSA, Lyon\n
    A. Scolaro, E. Brunetto - EPFL (ECOLE POLYTECHNIQUE FEDERALE DE LAUSANNE,
    Switzerland, Laboratory for Reactor Physics and Systems Behaviour)

\contribution
    C. Fiorina - EPFL\n
    I. Clifford - PSI (Paul Scherrer Institut, Switzerland)

\date 
    November 2021

\*---------------------------------------------------------------------------*/

#ifndef burnupLassmannFBR_H
#define burnupLassmannFBR_H

#include "volFields.H"
#include "objectRegistry.H"
#include "IOdictionary.H"

#include "fuelMaterial.H"
#include "UO2.H"
#include "UPuO2.H"
#include "sliceMapper.H"

#include "primitiveFields.H"
#include "fvMesh.H"
#include "surfaceFields.H"

#include "burnupFromPower.H"
#include "globalOptions.H"

#include "InterpolateTables.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                         Class burnupLassmannFBR Declaration
\*---------------------------------------------------------------------------*/

class burnupLassmannFBR
:
    public burnupFromPower
{
    // Private data

        //- Const ref to global options
        const globalOptions& globOpt_;

        //- Dictionary for XS 
        IOdictionary XSdict_;

        //- Power density form factor
        volScalarField formFactor_;

        //- Burnup in MWd/kgU
        volScalarField BukgU_;

        //- HashTable with unique label for each nuclide
        HashTable<label> ID_;

        //- HashTable for nuclides decay coefficient
        HashTable<scalar> nuclLambdas_;

        //- Nuclide concentration fields [1/cm3] (owned by createOrLookup)
        UPtrList<volScalarField> nuclPtrList_;

        //- Element concentration fields (tot. U, Pu) [1/cm3] (owned by createOrLookup)
        UPtrList<volScalarField> elemPtrList_;

        //- Microscopic fission cross section
        scalarField sf_;

        //- Microscopic capture cross section
        scalarField sc_;

        //- Microscopic absorption cross section
        scalarField sa_;

        //- Thermal absorption microscopic cross section
        scalarField sa_th_;

        //- XS for U238(n,2n) reaction
        scalar sn2nU238_;

        //- XS for U238(n,3n) reaction
        scalar sn3nU238_;

        //- XS for O16 (n,alpha) reaction
        scalar snAlphaO16_;

        //- Branching ratio beta decay Am242
        scalar BR_beta_Am242_;

        //- Branching ratio for Am-241(n,g)Am-242
        scalar BR_ng_Am242_;

        //- Isomeric Branching Ratio Am241 (g)
        scalar BR_Am241_;

        //- Isomeric Branching Ratio Am243 (g)
        scalar BR_Am243_;

        //- Ratio of Heavy Metals over fuel (assumed 0.8815)
        const scalar HMoverFuelRatio_;

        //- Mean energy per fission event in (MWd)
        scalar Efiss_;

        //- Pellet inner radius (for each cell)
        scalarField rIn_;

        //- Pellet outer radius (for each cell) 
        scalarField rOut_;

        //- Convergence criterion
        scalar precision_;

        //- Mapper for averaging quantities in axial slices
        const sliceMapper* mapper_;

        //- neutronFlux0 as used by the last actual correct() call, to
        //  detect whether the diffusion solver has since moved it (see
        //  needsCorrect())
        scalarField fluxLastCorrect_;

    // Private Member Functions

        //- Set hash table of nuclides IDs
        virtual HashTable<label> setNuclidesIDs(); 

        //- Set hash table of nuclides decay constants
        virtual HashTable<scalar> setNuclidesLambdas(); 

        // Fill pointer list with nuclides volScalarFields
        virtual void createNuclidesFields();

        //- Set cross sections of each nuclides for each material
        virtual void setXS(); 

        //- Disallow default bitwise copy construct
        burnupLassmannFBR(const burnupLassmannFBR&);

        //- Disallow default bitwise assignment
        void operator=(const burnupLassmannFBR&);

public:

    //- Runtime type information
    TypeName("LassmannFBR");

    // Constructors

    //- Construct from mesh, global Options, materials and dict
    burnupLassmannFBR
    (
        const fvMesh& mesh,
        const materials& mat,
        const dictionary& burnupDict
    );

    //- Destructor
    ~burnupLassmannFBR();

    // Access Functions

    // Member Functions
    
    //- Update the burnup
    virtual void correct();

    //- Also skip when Q/rho are unchanged (burnupFromPower::needsCorrect())
    //  but neutronFlux0 has: the fixed-point re-derives formFactor from
    //  the flux shape, so a diffusion-solver update this pass must still
    //  trigger a rerun even if the power/density inputs did not move
    virtual bool needsCorrect() const;

    //- Return a const reference to SigmaA_
    virtual const scalarField SigmaA() const;

    //- Return a const reference to the diffusion coeff field 
    virtual const scalarField neutronD() const;

    //- Calculate inner and outer radii
    virtual void calcRinRout(const labelList& addr);

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
