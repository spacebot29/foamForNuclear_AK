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

Class
    Foam::yieldStressUO2Scanair

Description
    Temperature-dependent yield stress of UO2 used by SCANAIR-3.2 for an
    elastic-perfectly plastic fuel: sigmaY = 133.4 + T/460 MPa (T in Celsius)
    below the softening temperature (1730 C by default) and a small residual
    value above it, reached by a linear ramp over transitionWidth below the
    softening temperature. No hardening (Hp = 0).

    \par Documentation
        See yieldStressUO2Scanair.yaml for full options reference.

SourceFiles
    yieldStressUO2Scanair.C

\mainauthor
    A. Scolaro - PSI (Paul Scherrer Institut, Switzerland)

\date
    November 2026

\*---------------------------------------------------------------------------*/

#ifndef yieldStressUO2Scanair_H
#define yieldStressUO2Scanair_H

#include "yieldStressModel.H"
#include "fvMesh.H"
#include "volFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                    Class yieldStressUO2Scanair Declaration
\*---------------------------------------------------------------------------*/

class yieldStressUO2Scanair
:
    public yieldStressModel
{
    // Private data

        //- Softening temperature [K]
        scalar softeningTemperature_;

        //- Yield stress above the softening temperature [Pa]
        scalar residualYieldStress_;

        //- Width of the linear ramp below the softening temperature [K]
        scalar transitionWidth_;


    // Private Member Functions

        //- Yield stress at temperature T [K]
        scalar sigmaY(const scalar T) const;

        //- Disallow default bitwise copy construct
        yieldStressUO2Scanair(const yieldStressUO2Scanair&);

        //- Disallow default bitwise assignment
        void operator=(const yieldStressUO2Scanair&);


public:

    //- Runtime type information
    TypeName("UO2Scanair");


    // Constructors

        //- Construct from dictionary
        yieldStressUO2Scanair
        (
            const fvMesh& mesh,
            const dictionary& lawDict
        );


    //- Destructor
    virtual ~yieldStressUO2Scanair();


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
