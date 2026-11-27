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
    Foam::ZircaloyRIAJernkvistModified

Description
    Modified Jernkvist failure criterion for Zircaloy cladding during RIA
    transients.

    Evaluates the PCMI failure threshold in terms of hoop plastic strain as a
    function of temperature, hydrogen content, fast neutron fluence, and (optionally)
    hydride rim thickness.

    \par Documentation
        See ZircaloyRIAJernkvistModified.yaml for full options reference.

SourceFiles
    ZircaloyRIAJernkvistModified.C
    
\mainauthor
    Matthieu Reymond - CEA/EPFL

\contribution
    J. Sercombe - CEA
    A. Scolaro  - EPFL

\date 
    November 2021

\*---------------------------------------------------------------------------*/

#ifndef ZircaloyRIAJernkvistModified_H
#define ZircaloyRIAJernkvistModified_H

#include "failureModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                         Class ZircaloyRIAJernkvistModified Declaration
\*---------------------------------------------------------------------------*/

class ZircaloyRIAJernkvistModified
:
    public failureModel
{
    //- Mean cladding hydrogen concentration (wt.ppm)
    scalar CH_;
    //Fast neutron fluence
    scalar phiValue_;


    //- Use SRecovery ductility recovery factor?
    bool useRimThicknessReductionFactor_;
    //- SReocvery factor parameters
    //- rimThickness (um)
    scalar rimThickness_;
    //- clad outer radius (m)
    scalar RCO_;
    //- rim hydrogen concentration
    scalar CHRim_;

    //- Temperature (K) and width (K) of the hydride ductility transition in gamma
    scalar transitionTemperature_;
    scalar transitionWidth_;


    //- calculated hoopStrainLimit
    volScalarField hoopStrainLimit_;

    //- Cladding Failure Prediction 
    volScalarField CFP_;

    // Private Member Functions

        //- Disallow default bitwise copy construct
        ZircaloyRIAJernkvistModified(const ZircaloyRIAJernkvistModified&);

        //- Disallow default bitwise assignment
        void operator=(const ZircaloyRIAJernkvistModified&);

protected:
    // protected Member Functions
        virtual scalar computeS0(const scalar&);

public:

    //- Runtime type information
    TypeName("ZircaloyRiaJernkvistModified");


    // Declare run-time constructor selection table
    // Constructors

        //- Construct from dictionary
        ZircaloyRIAJernkvistModified
        (
            const fvMesh& mesh,
            const dictionary& dict,
            const dictionary& baseDict
        );


    // Selectors


    //- Destructor
    virtual ~ZircaloyRIAJernkvistModified();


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
