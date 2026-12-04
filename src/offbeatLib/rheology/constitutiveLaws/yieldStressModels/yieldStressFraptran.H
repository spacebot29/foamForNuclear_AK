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
    Foam::yieldStressFraptran

Description
    Yield stress model from the FRAPTRAN fuel code / MATPRO database.

    Developed for the OECD-NEA RIA fuel-codes benchmark Phase II
    (WGFS specifications). The yield stress depends on temperature,
    fast neutron fluence, cold-work fraction, and strain rate according
    to the FRAPTRAN/MATPRO correlation.

    \par Documentation
        See yieldStressFraptran.yaml for full options reference.

SourceFiles
    yieldStressFraptran.C

\mainauthor
    Matthieu Reymond

\contribution

\date 
    Feb. 2023


\*---------------------------------------------------------------------------*/

#ifndef yieldStressFraptran_H
#define yieldStressFraptran_H

#include "yieldStressModel.H"
#include "fvMesh.H"
#include "volFields.H"
#include "surfaceFields.H"
#include "zeroGradientFvPatchField.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                        Class "yieldStressConstant" Declaration
\*---------------------------------------------------------------------------*/

class yieldStressFraptran
:
    public yieldStressModel 
{    

        // Private data    
        // Private Member Functions
        //- Disallow default bitwise copy construct
        yieldStressFraptran(const yieldStressFraptran&);

        //- Disallow default bitwise assignment
        void operator=(const yieldStressFraptran&);

        //- Name of the fast fluence field (n/cm2)
        const word fastFluenceName_;

        //- Fast fluence field, looked up at the first correction
        const volScalarField* fastFluence_;

        scalar CWValue_;

        //- MATPRO flow stress and plastic slope from the plastic strain at
        //  the start of the step and the strain rate of the last step
        void flowStress
        (
            const scalar K,
            const scalar n,
            const scalar m,
            const scalar E,
            const scalar epsilonPEqOld,
            const scalar ddtEpsilonEq,
            scalar& sigmaY,
            scalar& Hp
        ) const;
        
protected:
        
        // Protected data
        volScalarField& Kcoeff_;

        volScalarField& m_;

        volScalarField& n_;

//        volSymmTensorField EpsDot_;
    
public:
 
    //- Runtime type information
    TypeName("Fraptran");

    // Constructors

        //- Construct from dictionary
        yieldStressFraptran
        (
            const fvMesh& mesh,
            const dictionary& lawDdict
        );

    //- Destructor
   virtual ~yieldStressFraptran();

    // Member Functions
    
        //- Update yield stress
        virtual void correctYieldStress
        (
            const labelList& addr
        );

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
