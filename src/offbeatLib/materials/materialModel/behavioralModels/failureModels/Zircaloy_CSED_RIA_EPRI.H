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
    Foam::Zircaloy_CSED_RIA_EPRI

Description
    Clad failure criterion during the PCMI phase of a RIA transient, based on
    the critical strain energy density (CSED) from the EPRI methodology
    (see https://www.epri.com/research/products/1021036).

    Failure is declared when the average SED on an axial slice exceeds the
    critical value (i.e. CFP = SED / SED_critical > 1).

    \par Documentation
        See Zircaloy_CSED_RIA_EPRI.yaml for full options reference.

SourceFiles
    Zircaloy_CSED_RIA_EPRI.C

\mainauthor
    M. Reymond - EPFL

\contribution
    A. Scolaro - EPFL

\date 
    February 2023

\*---------------------------------------------------------------------------*/

#ifndef Zircaloy_CSED_RIA_EPRI_H
#define Zircaloy_CSED_RIA_EPRI_H

#include "failureModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                         Class Zircaloy_CSED_ROA_EPRI Declaration
\*---------------------------------------------------------------------------*/

class Zircaloy_CSED_RIA_EPRI
:
    public failureModel
{
    // Private data
    volScalarField  SED_;

    volScalarField CFP_;

    volScalarField K1_;

    // Private Member Functions

        //- Disallow default bitwise copy construct
        Zircaloy_CSED_RIA_EPRI(const Zircaloy_CSED_RIA_EPRI&);

        //- Disallow default bitwise assignment
        void operator=(const Zircaloy_CSED_RIA_EPRI&);

protected:
    
    // Protected data

public:

    //- Runtime type information
    TypeName("ZircaloySed");

    //Concentration Hydrogen (ppm)
    scalar CH_Value_;

    //Crack length (m) for stress intensity facotr (K1) field
    scalar crackLengthValue_;

    // Declare run-time constructor selection table
    // Constructors

        //- Construct from dictionary
        Zircaloy_CSED_RIA_EPRI
        (
            const fvMesh& mesh,
            const dictionary& dict,
            const dictionary& baseDict
        );


    // Selectors


    //- Destructor
    virtual ~Zircaloy_CSED_RIA_EPRI();


    // Member Functions
    
        //- Return true if material is failed
        virtual bool isFailed(const labelList& addr);

        //- Return name of failure criterion
        virtual word criterionName()
        {
            return typeName_();
        };
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
