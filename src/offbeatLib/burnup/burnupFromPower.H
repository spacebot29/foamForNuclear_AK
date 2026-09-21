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
    Foam::burnupFromPower

Description
    Burnup model that tracks the evolution of the local burnup by integrating
    the volumetric power density field (divided by local density field) over
    time.

    The burnup is expressed in MWd/MT_oxide and is updated at each time step.

    \par Documentation
        See burnupFromPower.yaml for full options reference.

SourceFiles
    burnupFromPower.C 

\mainauthor
    A. Scolaro - EPFL (ECOLE POLYTECHNIQUE FEDERALE DE LAUSANNE, Switzerland, 
    Laboratory for Reactor Physics and Systems Behaviour)

\contribution
    E. Brunetto, C. Fiorina - EPFL\n
    I. Clifford - PSI (Paul Scherrer Institut, Switzerland)

\date 
    November 2021

\*---------------------------------------------------------------------------*/

#ifndef burnupFromPower_H
#define burnupFromPower_H

#include "constantBurnup.H"
#include "volFields.H"
#include "Table.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                         Class burnupFromPower Declaration
\*---------------------------------------------------------------------------*/

class burnupFromPower
:
    public constantBurnup
{
    // Private data

protected:

    //- Name used for the heatSource field
    word heatSourceName_;

    //- Time index at which correct() was last actually invoked (-1 = never)
    label lastCorrectTimeIndex_;

    //- Number of times correct() has actually run within the current time
    //  step, reset to 0 whenever a new time step is detected. Compared
    //  against maxOuterCorrectors_ to enforce a hard user-set cap.
    label correctCallCount_;

    //- Q and rho as used by the last actual correct() call, kept to detect
    //  whether a repeated call on a later outer iteration of the same time
    //  step would be idempotent (see needsCorrect())
    scalarField QLastCorrect_;
    scalarField rhoLastCorrect_;

    //- Hard cap on correct() calls per time step, from stressAnalysis/
    //  maxOuterCorrectors/Bu (unset = unlimited). Unlike nCorrectors,
    //  which caps sub-iterations within one correct() call, this caps
    //  correct() itself across outer iterations.
    label maxOuterCorrectors_;

    // Private Member Functions

        //- Disallow default bitwise copy construct
        burnupFromPower(const burnupFromPower&);

        //- Disallow default bitwise assignment
        void operator=(const burnupFromPower&);

public:

    //- Runtime type information
    TypeName("fromPower");

    // Constructors

        //- Construct from mesh, materials and dict
        burnupFromPower
        (
            const fvMesh& mesh,
            const materials& mat,
            const dictionary& burnupDict
        );

        //- Destructor
        ~burnupFromPower();


    // Member Functions
    
        //- Update the burnup
        virtual void correct();

        //- Skip correct() when Q and rho haven't meaningfully moved since
        //  the last actual correct() call this time step: both are
        //  idempotent-from-oldTime and burnupFromPower has no other input,
        //  so an unchanged (Q, rho) reproduces the same Bu.
        virtual bool needsCorrect() const;

        //- Return error for this class
        virtual const scalarField SigmaA() const
        {
            FatalErrorIn("burnupFromPower::SigmaA()")
            << "The field SigmaA does not exist if a burnup depletion model is not "
            << "enabled. Either use the 'burnupLassman' burnup model or switch "
            << "the neutronics subsolver to 'fromLatestTime'."
            << exit(FatalError);

            return volScalarField::null(); // Dummy return field (avoid warning)
        };

        //- Return error for this class
        virtual const scalarField neutronD() const
        {
            FatalErrorIn("burnupFromPower::neutronD()")
            << "The field neutronD does not exist if a burnup depletion model is not "
            << "enabled. Either use the 'burnupLassman' burnup model or switch "
            << "the neutronics subsolver to 'fromLatestTime'."
            << exit(FatalError);

            return volScalarField::null(); // Dummy return field (avoid warning)
        };
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
