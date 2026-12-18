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
    Foam::neutronicsModels::powerFieldScaler

Description
    Fields that the pointKinetics solver rescales with the computed powers,
    since point kinetics has no spatial solution of its own: the group
    fluxes flux<g> and oneGroupFlux by the ratio of the new fission power
    to the one they represent, \f$P_f/P_f^*\f$; powerDensity and
    secondaryPowerDensity by that of the total power, \f$P/P^*\f$; with
    solid fuel the precursors prec<k> read at the start by that of their
    precursor power, \f$C_k/C_k^*\f$ (when \f$C_k^* \neq 0\f$; prec<k>
    of k at or beyond the number of delayed groups are not rescaled); and
    the power fields of other regions listed in the updatePowerFields
    dictionary of nuclearData (one field name or a list of field names per
    region), read once, by \f$P/P^*\f$. The starred powers are those of
    the previous solve, of the same time step or of the previous one; the
    solver passes the ratios at each solve.

    The power densities and the fields of other regions, which other
    regions read, are rescaled at each solve. flux<g>, oneGroupFlux and
    prec<k> are output only (the feedback weights are computed once from
    the shape of oneGroupFlux): the ratios are multiplied into one factor
    per field set, which scaleOutputFields() applies in the time steps that
    are written, so that the written fields and a restart from them carry
    the powers of reactorState. Between write times these fields keep the
    amplitude of the last write time or of the start.

\mainauthor
    Stefan Radman <stefanradman92@gmail.com; stefan.radman@epfl.ch;>;
    Carlo Fiorina <carlo.fiorina@outlook.com; carlo.fiorina@epfl.ch;>,
    EPFL (Switzerland); Thomas Guilbaud <thomas.guilbaud@epfl.ch>,
    EPFL/Transmutex SA (Switzerland): authors of the point-kinetics
    solver, from which the code was moved

\contribution
    Giovanni Nervi <giovanni.nervi@epfl.ch>, EPFL (Switzerland): rescaling
    of the fields of other regions (updatePowerFields);
    Carlo Fiorina <carlo.fiorina@tamu.edu>, Texas A&M University (USA):
    class for the rescaled fields

SourceFiles
    powerFieldScaler.C

\par Documentation
    powerFieldScaler.yaml

\*---------------------------------------------------------------------------*/

#ifndef powerFieldScaler_H
#define powerFieldScaler_H

#include "volFields.H"
#include "PtrList.H"
#include "Pair.H"
#include "DynamicList.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace neutronicsModels
{

/*---------------------------------------------------------------------------*\
                      Class powerFieldScaler Declaration
\*---------------------------------------------------------------------------*/

class powerFieldScaler
{
    // Private Data

        //- Group fluxes flux<g> of the solver [1/m2/s]
        PtrList<volScalarField>& fluxes_;

        //- One-group flux [1/m2/s]
        volScalarField& oneGroupFlux_;

        //- Power density [W/m3]
        volScalarField& powerDensity_;

        //- Secondary power density [W/m3]
        volScalarField& secondaryPowerDensity_;

        //- Fuel and secondary power per unit cell volume [W/m3]
        volScalarField& cellPowerDensity_;
        volScalarField& secondaryCellPowerDensity_;

        //- Precursors prec<k> read at the start [1/m3]
        PtrList<volScalarField>& prec_;

        //- Product of the flux ratios passed since the fluxes were last
        //  rescaled [-]
        scalar fluxFactor_;

        //- Product, per delayed group, of the precursor ratios passed since
        //  the precursors were last rescaled [-]; sized at the first call
        //  of scalePrecursors()
        scalarList precFactors_;

        //- (region, field) pairs of the updatePowerFields dictionary of
        //  nuclearData, in the order of the dictionary and of the lists
        DynamicList<Pair<word>> otherRegionFields_;


    // Private Member Functions

        //- Stop if a field of updatePowerFields is also a target of the
        //  mappings of regionsDict, or if a power per unit cell volume of
        //  this region is mapped to another region without being in the
        //  start time or mapped into this region
        void checkMappings() const;


public:

    // Constructors

        //- Construct from the fields of the solver and nuclearData
        powerFieldScaler
        (
            PtrList<volScalarField>& fluxes,
            volScalarField& oneGroupFlux,
            volScalarField& powerDensity,
            volScalarField& secondaryPowerDensity,
            volScalarField& cellPowerDensity,
            volScalarField& secondaryCellPowerDensity,
            PtrList<volScalarField>& prec,
            const dictionary& nuclearData
        );

        //- No copy construct
        powerFieldScaler(const powerFieldScaler&) = delete;

        //- No copy assignment
        void operator=(const powerFieldScaler&) = delete;


    //- Destructor
    ~powerFieldScaler() = default;


    // Member Functions

        //- Multiply the power densities (per unit volume of material and
        //  per unit cell volume) by powerFactor [-], and the factor
        //  of the group fluxes and oneGroupFlux by fluxFactor [-]
        void scale(const scalar fluxFactor, const scalar powerFactor);

        //- Multiply the factor of the precursor field k by C[k]/Cfield[k],
        //  the ratio of its new precursor power to the one of the previous
        //  solve, where Cfield[k] is not 0, for k below the number of
        //  delayed groups (size of C); the fields of higher k are left
        //  unchanged
        void scalePrecursors
        (
            const scalarList& C,
            const scalarList& Cfield
        );

        //- Multiply the group fluxes, oneGroupFlux and the precursors by
        //  their factors and reset the factors to 1. Called by the solver
        //  after each solve of a time step that is written
        void scaleOutputFields();

        //- Multiply the power fields of other regions (updatePowerFields)
        //  by powerFactor [-]
        void scaleOtherRegions
        (
            const Time& runTime,
            const scalar powerFactor
        ) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace neutronicsModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
