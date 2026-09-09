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
    Foam::densificationEscore

Description
    Densification model derived from the ESCORE correlation for UO2 fuel,
    as documented in the FALCON theory manual (eq. 5-22 to 5-24).

    Applied incrementally by re-anchoring the isotherm curve at the previous
    step's volumetric change and stepping forward by the current step's burnup
    increment, so that the model stays consistent even when the
    temperature-dependent isotherm parameter C changes step to step.

    \par Documentation
        See densificationEscore.yaml for full options reference.

SourceFiles
    densificationEscore.C

\mainauthor
    A. Scolaro - EPFL (ECOLE POLYTECHNIQUE FEDERALE DE LAUSANNE, Switzerland,
    Laboratory for Reactor Physics and Systems Behaviour)

\date
    August 2026

\*---------------------------------------------------------------------------*/

#ifndef densificationEscore_H
#define densificationEscore_H

#include "densificationModel.H"
#include "Switch.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                         Class densificationEscore Declaration
\*---------------------------------------------------------------------------*/

class densificationEscore
:
    public densificationModel
{
    // Private data

        //- Name used for the burnup field
        const word burnupName_;

        //- Reference to Burnup field
        const volScalarField* Bu_;

        //- Maximum densification, deltaRhoD [%TD]
        scalar maxDensityChange_;

        //- Burnup at which densification is complete, BuD [MWd/MTU]
        scalar densificationBurnup_;

        //- Use the temperature-dependent C (eq. 5-24) below 750 degC,
        //  instead of the temperature-independent C=1.0 (eq. 5-23)
        Switch temperatureDependent_;

    // Private Member Functions

        //- Disallow default bitwise copy construct
        densificationEscore(const densificationEscore&);

        //- Disallow default bitwise assignment
        void operator=(const densificationEscore&);

    // Scaling parameters for UQ and SA

        //- Group name for parameter definition
        declareNameWithVirtual(densificationEscore, group_, group);

        //- Densification strain scaling factor [-]
        declareParameterWithVirtual(densificationEscore,
            F_epsilonDensification_, F_epsilonDensification);

        //- Densification strain offset [-]
        declareParameterWithVirtual(densificationEscore,
            delta_epsilonDensification_, delta_epsilonDensification);

protected:

    // Protected data

public:

    //- Runtime type information
    TypeName("UO2Escore");


    // Constructors

        //- Construct from dictionary
        densificationEscore
        (
            const fvMesh& mesh,
            const dictionary& dict,
            const dictionary& baseDict
        );

    // Selectors

        //- Destructor
        virtual ~densificationEscore();


    // Member Functions

        //- Update densification
        virtual void correct(const scalarField& T, const labelList& addr);
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
