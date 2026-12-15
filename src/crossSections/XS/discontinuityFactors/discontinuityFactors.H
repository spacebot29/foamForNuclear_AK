/*--------------------------------------------------------------------------*\
|       ______ ______ _   __    |                                            |
|      / ____// ____// | / /    | foamForNuclear                             |
|     / /_   / /_   /  |/ /     | Website: https://gitlab.com/foamForNuclear |
|    / __/  / __/  / /|  /      |                                            |
|   /_/    /_/    /_/ |_/       |                                            |
|  Copyright (C) 2015 - 2022 EPFL                                            |
|                                                                            |
|  Built on OpenFOAM v2512                                                   |
|  Copyright 2011-2016 OpenFOAM Foundation, 2017-2025 OpenCFD Ltd.           |
------------------------------------------------------------------------------
License
    This file is part of foamForNuclear.

    foamForNuclear is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 2 of the License, or (at your
    option) any later version.

    foamForNuclear is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    This offering is not approved or endorsed by the OpenFOAM Foundation nor
    OpenCFD Limited, producer and distributor of the OpenFOAM(R)software via
    www.openfoam.com, and owner of the OPENFOAM(R) and OpenCFD(R) trademarks.

    This particular snippet of code is developed according to the developer's
    knowledge and experience in OpenFOAM. The users should be aware that
    there is a chance of bugs in the code, though we've thoroughly test it.
    The source code may not be in the OpenFOAM coding style, and it might not
    be making use of inheritance of classes to full extent.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

Class
    Foam::discontinuityFactors

Description
    Discontinuity factors of the zones of nuclearData, per energy group: the
    entries discFactor, integralFlux and dfAdjust of each zone of the
    reference state, and the keywords adjustDiscFactors, useGivenDiscFactors
    and groupsWoDF of neutronicsProperties. With adjustDiscFactors true,
    adjust() sets the factor f of each zone z with dfAdjust true and of each
    group g not listed in groupsWoDF so that the zone integrals of the given
    flux reproduce the ratios of integralFlux:

    \f[
        f_{z,g} = \frac{\int_z \phi^*_g \, dV
                      / \sum_{z' \in A} \int_{z'} \phi^*_g \, dV}
                       {I_{z,g} / \sum_{z' \in A} I_{z',g}}
    \f]

    where A is the set of zones with dfAdjust true and I_{z,g} is
    integralFlux. The cross sections (XS) set the fields discFactor<g> from
    these factors.

    With adjustDiscFactors true the factors of the zones are written at each
    write time to <time>/uniform/discontinuityFactors (one list per zone).
    A run that starts from a time with this file takes the factors from it
    when useGivenDiscFactors is false (default), so that a restart continues
    with the adjusted factors, and writes them again at each write time; with
    useGivenDiscFactors true it takes the discFactor of nuclearData.

\mainauthor
    Carlo Fiorina <carlo.fiorina@outlook.com; carlo.fiorina@epfl.ch;>,
    EPFL (Switzerland); Thomas Guilbaud <thomas.guilbaud@epfl.ch>,
    EPFL/Transmutex SA (Switzerland): authors of the XS class, from which
    the code was moved;

\contribution
    Carlo Fiorina <carlo.fiorina@tamu.edu>, Texas A&M University (USA):
    one class for the discontinuity factors

SourceFiles
    discontinuityFactors.C

\par Documentation
    discontinuityFactors.yaml

\*---------------------------------------------------------------------------*/

#ifndef discontinuityFactors_H
#define discontinuityFactors_H

#include "volFields.H"
#include "IOdictionary.H"
#include "wordList.H"
#include "boolList.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                    Class discontinuityFactors Declaration
\*---------------------------------------------------------------------------*/

class discontinuityFactors
{
    // Private Data

        //- Mesh of the neutronics region
        const fvMesh& mesh_;

        //- neutronicsProperties of the neutronics solver
        const dictionary& neutronicsProperties_;

        //- Names of the zones of nuclearData
        const wordList zoneNames_;

        //- Number of energy groups
        const label energyGroups_;

        //- True if adjust() changes the factors (adjustDiscFactors)
        const bool adjustDiscFactors_;

        //- useGivenDiscFactors of neutronicsProperties
        const bool useGivenDiscFactors_;

        //- Energy groups whose factors adjust() leaves unchanged
        //  (groupsWoDF)
        const List<int> groupsWoDF_;

        //- True if the factors are read from
        //  <startTime>/uniform/discontinuityFactors: the file exists and
        //  useGivenDiscFactors is false
        const bool readFromFile_;

        //- True if the factors are written at each write time:
        //  adjustDiscFactors true, or factors read from the file
        const bool writes_;

        //- Factors of the zones, read at the start (readFromFile_) and
        //  written at each write time (writes_)
        IOdictionary restartFactors_;

        //- True for the zones whose factors adjust() sets (dfAdjust)
        boolList dfAdjust_;

        //- Discontinuity factor of each zone, per energy group (discFactor)
        //  [-]
        List<scalarField> factors_;

        //- Reference integral flux of each zone, per energy group
        //  (integralFlux) [any unit, the same in every zone]
        List<scalarField> integralFlux_;

        //- Factors of each zone at the start of the run (nuclearData or the
        //  restart file), per energy group [-]
        List<scalarField> startFactors_;

        //- True for the zones and groups whose adjusted factor left
        //  [0.01, 100] or changed sign (warned once)
        List<boolList> warned_;


    // Private Member Functions

        //- Energy groups of groupsWoDF of neutronicsProperties (default
        //  none); stops with an error for an index outside 0 to
        //  energyGroups - 1
        static List<int> readGroupsWoDF
        (
            const dictionary& neutronicsProperties,
            const label energyGroups
        );


public:

    // Constructors

        //- Construct from the mesh, neutronicsProperties, the zone names of
        //  nuclearData and the number of energy groups; read
        //  <startTime>/uniform/discontinuityFactors if it exists and
        //  useGivenDiscFactors is false; the zone data are read by readZone()
        discontinuityFactors
        (
            const fvMesh& mesh,
            const dictionary& neutronicsProperties,
            const wordList& zoneNames,
            const label energyGroups
        );

        //- No copy construct
        discontinuityFactors(const discontinuityFactors&) = delete;

        //- No copy assignment
        void operator=(const discontinuityFactors&) = delete;


    //- Destructor
    ~discontinuityFactors() = default;


    // Member Functions

        //- Read dfAdjust, discFactor and integralFlux of zone zoneI from its
        //  dictionary in the reference state; the factors of the zone come
        //  from <startTime>/uniform/discontinuityFactors instead if the file
        //  is read and has the zone
        void readZone(const label zoneI, const dictionary& zoneDict);

        //- Stop with an error if adjustDiscFactors is true and no zone has
        //  dfAdjust true (after readZone() of every zone)
        void checkZones() const;

        //- With adjustDiscFactors true, set the factors from the zone
        //  integrals of fluxStar (f phi per group [1/m2/s]); warn once per
        //  zone and group when a factor falls below 0.01, rises above 100 or
        //  takes the other sign than at the start
        void adjust(const PtrList<volScalarField>& fluxStar);


    // Access

        //- True if adjust() changes the factors (adjustDiscFactors)
        bool adjusts() const noexcept
        {
            return adjustDiscFactors_;
        }

        //- Factor of zone zoneI in group energyI [-]
        scalar factor(const label zoneI, const label energyI) const
        {
            return factors_[zoneI][energyI];
        }

        //- True if the factors are written at each write time
        //  (adjustDiscFactors true, or factors read at the start)
        bool writes() const noexcept
        {
            return writes_;
        }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
