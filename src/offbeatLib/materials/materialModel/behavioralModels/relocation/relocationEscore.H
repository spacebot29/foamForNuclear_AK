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
    Foam::relocationEscore

Description
    Fuel relocation model based on the ESCORE correlation, as documented in the
    BISON theory manual (Sec. 8.4, eq. 8.24).

    The relocation strain is applied incrementally: at each correction the
    correlation is evaluated at both the current and the previous (old-time)
    burnup, holding power and geometry fixed, and only the marginal
    (non-negative) difference is added to the running total.

    \par Documentation
        See relocationEscore.yaml for full options reference.

SourceFiles
    relocationEscore.C

\*---------------------------------------------------------------------------*/

#ifndef relocationEscore_H
#define relocationEscore_H

#include "relocationModel.H"
#include "physicoChemicalConstants.H"
#include "sliceMapper.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                         Class relocationEscore Declaration
\*---------------------------------------------------------------------------*/

class relocationEscore
:
    public relocationModel
{
    // Private data

        //- Name used for the burnup field
        const word burnupName_;

        //- Name used for the heat Source field
        const word heatSourceName_;

        //- Name used for the gapWidth field
        const word gapWidthName_;

        //- Fuel outersurface patchID to estimate average gapwidth
        label outerPatchID_;

        //- Reference to gapWidth field
        const volScalarField* gapWidth_;

        //- Reference to slice mapper
        const sliceMapper* mapper_;

        //- Cold Gap Reference Thickness [m]
        scalar GapCold_;

        //- Cold Pellet Diameter [m]
        scalar DiamCold_;

        //- Maximum fraction of relocation recovered
        scalar recFrac_;

        //- Relaxation factor for relocation recovery
        scalar relaxRecovery_;

        //- No new relocation while the gap is closed (FALCON)
        Switch stopAtGapClosure_;

    // Private Member Functions

        //- Disallow default bitwise copy construct
        relocationEscore(const relocationEscore&);

        //- Disallow default bitwise assignment
        void operator=(const relocationEscore&);

    // Scaling parameters for UQ and SA

        //- Group name for parameter definition
        declareNameWithVirtual(relocationEscore, group_, group);

        //- Relocation strain scaling factor [-]
        declareParameterWithVirtual(relocationEscore,
            F_epsilonRelocation_, F_epsilonRelocation);

        //- Relocation strain offset [-]
        declareParameterWithVirtual(relocationEscore,
            delta_epsilonRelocation_, delta_epsilonRelocation);

protected:

    // Protected data

public:

    //- Runtime type information
    TypeName("UO2Escore");


    // Declare run-time constructor selection table


    // Constructors

        //- Construct from dictionary
        relocationEscore
        (
            const fvMesh& mesh,
            const dictionary& dict,
            const dictionary& baseDict
        );

    // Selectors


    //- Destructor
    virtual ~relocationEscore();


    // Member Functions

        //- Update relocation strain
        virtual void correct(const scalarField& T, const labelList& addr);

        //- Evaluate the ESCORE (dD/Do)_REL correlation at a given burnup.
        //  Q is the volumetric heat source [W/m^3], Gap/D the cold gap and
        //  cold pellet diameter [m], Bu the burnup in the field's native
        //  units [MWd/MTUoxide].
        Foam::scalar escoreStrain(double Q, double Gap, double D, double Bu) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
