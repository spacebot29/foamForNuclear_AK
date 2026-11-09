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
    Foam::swellingCorrelationPyC

Description
    Swelling model for PyC using a correlation for both radial and tangential
    irradiation-induced dimensional change.

    \par Documentation
        See swellingCorrelationPyC.yaml for full options reference.

SourceFiles
    swellingCorrelationPyC.C

\mainauthor
    F. Xiang - EPFL (ECOLE POLYTECHNIQUE FEDERALE DE LAUSANNE, Switzerland,
    Laboratory for Reactor Physics and Systems Behaviour) & XJTU (Xi'an JiaoTong
    University, China, Nuclear Thermal-hydraulic Laboratory)

\contribution
    A. Scolaro - EPFL
    E. Brunetto - EPFL

\date
    January 2023

\*---------------------------------------------------------------------------*/

#ifndef swellingCorrelationPyC_H
#define swellingCorrelationPyC_H

#include "swellingModel.H"
#include "InterpolateTables.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                         Class swellingCorrelationPyC Declaration
\*---------------------------------------------------------------------------*/

class swellingCorrelationPyC
:
    public swellingModel
{
    // Private data
        //- Name used for the burnup field
        const word fastFluenceName_;

        //- Reference to fast neutron fluence field
        const volScalarField* fastFluence_;

        //- Whether to use spherical coordinate
        bool sp_;
        //- Flux conversion factor. Normally the fast neutron is defined as the neutron
        //- with energy(E) more than 0.1 MeV. However in this model, the neutron (E > 0.18 MeV)
        //- flux is used. So the conversion between flux(>0.1 MeV) to flux(>0.18 MeV) is needed.
        scalar fcf_;

        //- //- Radial and tangential coefficients
        scalarField Ar_;
        scalarField At_;

        //- Fluence (1e25 n/m2) above which the high-fluence coefficients apply
        scalar phiT_;

        //- Radial and tangential coefficients above phiT_
        scalarField ArHigh_;
        scalarField AtHigh_;

    // Private Member Functions

        //- Strain sum_i A_i phi^(i+1)/(i+1) (integral of the strain rate)
        scalar integral(const scalarField& A, const scalar phi) const;

        //- Disallow default bitwise copy construct
        swellingCorrelationPyC(const swellingCorrelationPyC&);

        //- Disallow default bitwise assignment
        void operator=(const swellingCorrelationPyC&);
    
    // Scaling parameters for UQ and SA
        
        //- Group name for parameter definition
        declareNameWithVirtual(swellingCorrelationPyC, group_, group);
    
                //- Swelling strain scaling factor [-]
        declareParameterWithVirtual(swellingCorrelationPyC, 
            F_epsilonSwelling_, F_epsilonSwelling);
        
        //- Swelling strain offset [-]
        declareParameterWithVirtual(swellingCorrelationPyC, 
            delta_epsilonSwelling_, delta_epsilonSwelling);

protected:

    // Protected data

public:

    //- Runtime type information
    TypeName("PyCCorrelation");

    // Declare run-time constructor selection table


    // Constructors

        //- Construct from dictionary
        swellingCorrelationPyC
        (
            const fvMesh& mesh,
            const dictionary& dict,
            const dictionary& baseDict
        );




    // Selectors


    //- Destructor
    virtual ~swellingCorrelationPyC();


    // Member Functions

        //- Update
        virtual void correct(const scalarField& T, const labelList& addr) ;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
