/*---------------------------------------------------------------------------*\
|       ______          _   __           ______                               |
|      / ____/  ___    / | / /          / ____/  ____   ____ _   ____ ___     |
|     / / __   / _ \  /  |/ /  ______  / /_     / __ \ / __ `/  / __ `__ \    |
|    / /_/ /  /  __/ / /|  /  /_____/ / __/    / /_/ // /_/ /  / / / / / /    |
|    \____/   \___/ /_/ |_/          /_/       \____/ \__,_/  /_/ /_/ /_/     |
|    Copyright (C) 2015 - 2022 EPFL                                           |
|                                                                             |
|    Built on OpenFOAM v2512                                                  |
|    Copyright 2011-2016 OpenFOAM Foundation, 2017-2025 OpenCFD Ltd.          |
-------------------------------------------------------------------------------
License
    This file is part of GeN-Foam.

    GeN-Foam is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 2 of the License, or (at your
    option) any later version.

    GeN-Foam is distributed in the hope that it will be useful, but WITHOUT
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
    Foam::XS

Description
    Main object for XS parametrization and other nuclear data. Nuclear data are
    always provided in SI units and not in cm. This object generate a collection
    of ``nuclearDataOneEnergy``, one per nuclear data type (``D``,
    ``nuSigmaEff``, ...) and per energy group.

    See 2D_MSFR or 3D_SmallESFR of Godiva_SN for exhaustive examples.

    The control rods of constant/<region>/CRmove are read and moved by the
    class controlRods, and the discontinuity factors (discFactor,
    integralFlux, dfAdjust; adjustDiscFactors, useGivenDiscFactors,
    groupsWoDF) are held and adjusted by the class discontinuityFactors.

    Files read: constant/<region>/nuclearData; constant/<region>/CRmove
    (controlRods, optional); <start time>/uniform/discontinuityFactors
    (discontinuityFactors, optional); with isReadXS true, the cross-section
    fields of the start time. The keywords of neutronicsProperties are taken
    from the dictionary that the neutronics solver registers on the mesh: XS
    checks that constant/<region>/neutronicsProperties exists and then looks
    that dictionary up, so that a code that builds XS without a neutronics
    solver stops with a failed lookup.

    Fields written at write times: with isWriteXS true, D<g>,
    nuSigmaEff<g>, sigmaPow<g>, sigmaRemoval<g>, chiPrompt<g>,
    chiDelayed<g> and, without isLowMemory, sigmaFromToP<l>_<g'>_<g>;
    discFactor<g> when the discontinuity factors are written
    (adjustDiscFactors true, or factors read from the start time); the
    fields of xsVariables that no other solver has registered, which XS
    creates (read if present; axExp and radExp are not written); disp (read
    if present). IV<g>, Beta<k> and lambda<k> are not written.

\mainauthor of this file (and associated .C or included .H files)
    Carlo Fiorina <carlo.fiorina@outlook.com; carlo.fiorina@epfl.ch;>, EPFL (Switzerland);
    Thomas Guilbaud <thomas.guilbaud@epfl.ch>, EPFL/Transmutex SA (Switzerland)

SourceFiles
    XS.C

\par Documentation
    XS.yaml

\*---------------------------------------------------------------------------*/

#ifndef XS_H
#define XS_H

#include "volFields.H"
#include "IOdictionary.H"
#include "SquareMatrix.H"
#include "autoPtr.H"
#include "nuclearDataOneEnergy.H"
#include "controlRods.H"
#include "discontinuityFactors.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                             Class XS Declaration
\*---------------------------------------------------------------------------*/

class XS
{
    // Private data

        //- Reference to mesh
            const fvMesh& mesh_;

        // Data

            //- Dictionary neutronicsProperties of the neutronics solver
            //  (registered by it)
            const dictionary& neutronicsProperties_;

            //- Nuclear data dictionary
            IOdictionary nuclearData_;

            //- Flag to read variable XS fields. Be careful, can be intensive
            bool isReadXS_;

            //- Flag to write variable XS fields. Be careful, can be intensive
            bool isWriteXS_;

            //- Flag for low memory consumption when creating XS field
            bool isLowMemory_;

            //- Number of energy groups
            label energyGroups_;

            //- Number of precursor groups
            label precGroups_;

            //- Number of Legendre moments
            label legendreMoments_;

            //- Unit vector of the axial direction: axialOrientation of
            //  neutronicsProperties (default (0 0 1)) divided by its
            //  magnitude; axExp, radExp and the control rods [-]
            vector axialOrientation_;

            //- Schmidt number for diffusion of precursors
            scalar ScNo_;

            //- Polyharmonic spline function mode
            label polyharmonicSplineMode_;

            //- XS variables for parametrization
            dictionary& xsVariablesDict_;

            //- Nb of XS variables
            label nxsVariables_;

            //- List variable names
            List<word> xsVariableNames_;

            //- List variable type
            List<word> xsVariableTypes_;

            //- XS variable fields, use UPtrList to avoid double free
            UPtrList<volScalarField> xsVariableFields_;

            //- XS variable fields transformed by the law provided in
            //  xsVariablesDict_
            PtrList<volScalarField> xsVariableTransformedFields_;

            //- List of perturbed reactor states
            PtrList<entry> states_;

            //- Reference to the reference reactor state
            dictionary& referenceState_;

            //- List of all cellzone in the reference reactor state
            PtrList<entry> referenceZones_;

            //- Total number of cellzone
            label zoneNumber_;

        // Data fields

            //- Energy group-wise list of inverse velocity field
            PtrList<volScalarField> IV_;

            //- Energy group-wise list of diffusion coefficient field
            PtrList<volScalarField> D_;

            //- Energy group-wise list of fission neutrons cross-section field
            PtrList<volScalarField> nuSigmaEff_;

            //- Energy group-wise list of fission energy released
            //  cross-section field
            PtrList<volScalarField> sigmaPow_;

            //- Energy group-wise list of disapearance cross-section field
            PtrList<volScalarField> sigmaRemoval_;

            //- Moments/EnergyJ/EnergyI array of scattering matrices
            //  cross-section field
            List<List<PtrList<volScalarField>>> sigmaFromTo_;

            //- Energy group-wise list of prompt fission emission spectrum field
            PtrList<volScalarField> chiPrompt_;

            //- Energy group-wise list of delayed fission spectrum field
            PtrList<volScalarField> chiDelayed_;

            //- Precursor group-wise list of delayed neutron fraction field
            PtrList<volScalarField> Beta_;

            //- Total delayed neutron fraction field
            volScalarField BetaTot_;

            //- Precursor group-wise list of delayed neutron precursor decay
            //  constant field
            PtrList<volScalarField> lambda_;

            //- Fuel fraction field
            volScalarField fuelFraction_;

            //- Volume fraction of secondary power-producing structure e.g.,
            //  graphite in MSRs
            volScalarField secondaryPowerVolumeFraction_;

            //- Fraction of total power that goes to secondary
            //  power-producing structure
            volScalarField fractionToSecondaryPower_;

            //- Energy group-wise list of discontinuity factor field (the
            //  factors of the zones; written when discontinuityFactors
            //  writes the factors)
            PtrList<volScalarField> discFactor_;

            //- 1 for the group pairs (from energyJ, to energyI) with a
            //  scattering cross section other than 0 in a zone, a state or a
            //  Legendre moment of nuclearData, and for every pair with
            //  isReadXS
            SquareMatrix<label> sigmaFromToYesNo_;


        // Disc factors

            //- Fuel fraction used to determine vol power IN the fuel
            //  starting from vol power from sigmaPow
            PtrList<scalar> fuelFractionList_;

            //- Volume fraction of secondary power-producing structure e.g.,
            //  graphite in MSRs
            PtrList<scalar> secondaryPowerVolumeFractionList_;

            //- Fraction of total power that goes to secondary
            //  power-producing structure
            PtrList<scalar> fractionToSecondaryPowerList_;

            //- Discontinuity factors of the zones (discFactor, integralFlux,
            //  dfAdjust; adjustDiscFactors, useGivenDiscFactors, groupsWoDF)
            discontinuityFactors discontinuityFactors_;


        // Parametrization flags

            //- List of energy group index to not use parametrization (use
            //  only the values from the reference state)
            List<int> doNotParametrize_;


        // Fields

            //- Mesh displacement
            volVectorField disp_;


        // Feedbacks Coefficients

            //- Constant inverse velocity data (zoneI -> energyI -> 1/v)
            PtrList<scalarField> IVList_;

            //- Constant prompt fission emission spectrum data
            //  (zoneI -> energyI -> chi_p)
            List<PtrList<nuclearDataOneEnergy>> chiPromptList_;

            //- Constant delayed neutron emission spectrum data
            //  (zoneI -> energyI -> chi_d)
            List<PtrList<nuclearDataOneEnergy>> chiDelayedList_;

            //- Constant delayed neutron fraction data
            //  (zoneI -> precursorK -> beta)
            PtrList<scalarField> BetaList_;

            //- Constant total delayed neutron fraction data (zoneI -> beta_tot)
            PtrList<scalar> BetaTotList_;

            //- Constant precursor decay constant data
            //  (zoneI -> precursorK -> lambda)
            PtrList<scalarField> lambdaList_;

            //- Variable diffusion coefficient data (zoneI -> energyI -> XS)
            List<PtrList<nuclearDataOneEnergy>> DList_;

            //- Variable fission neutron XS data (zoneI -> energyI -> XS)
            List<PtrList<nuclearDataOneEnergy>> nuSigmaEffList_;

            //- Variable fission energy release XS data (zoneI -> energyI -> XS)
            List<PtrList<nuclearDataOneEnergy>> sigmaPowList_;

            //- Variable removal XS data (zoneI -> energyI -> XS)
            List<PtrList<nuclearDataOneEnergy>> sigmaRemovalList_;

            //- Variable scattering matrix XS data
            //  (zoneI -> momentI -> energyJ -> energyI -> XS)
            List<List<List<PtrList<nuclearDataOneEnergy>>>> sigmaFromToList_;


        // For control rods

            //- Control rods of CRmove, created after the states are read
            autoPtr<controlRods> controlRods_;


        // Update

            //- For each energy group: false if doNotParametrize lists it (the
            //  group keeps the reference values), set by init()
            boolList isParametrize_;

            //- True until the end of the first correct(), which sets every
            //  zone and corrects every boundary condition
            bool firstUpdate_;

            //- For each zone of nuclearData: true if correct() sets its
            //  cross sections again after the first call: a variable is
            //  interpolated, it is the zone or the follower of a control
            //  rod, or it shares cells with such a zone; the same on every
            //  processor
            boolList varyingZones_;


    // Private Member Functions

        //- The dictionary neutronicsProperties registered by the neutronics
        //  solver; stops with an error if the file
        //  constant/<region>/neutronicsProperties does not exist
        static const dictionary& lookupNeutronicsProperties
        (
            const fvMesh& mesh
        );

        //- The list states of nuclearData; stops with an error if it is
        //  empty
        static PtrList<entry> lookupStates(const dictionary& nuclearData);

        //- Stop with an error if a zone is listed twice in a state
        static void checkZoneNames
        (
            const dictionary& nuclearData,
            const word& stateName,
            const PtrList<entry>& zones
        );

        //- Number of Legendre moments of the scattering: legendreMoments of
        //  neutronicsProperties (default 0) plus 1; stops with an error if
        //  legendreMoments is negative
        static label readLegendreMoments
        (
            const dictionary& neutronicsProperties
        );

        //- Unit vector of axialOrientation of neutronicsProperties (default
        //  (0 0 1)); stops with an error for a zero vector
        static vector readAxialOrientation
        (
            const dictionary& neutronicsProperties
        );

        //- polyharmonicSplineMode of neutronicsProperties (default 1);
        //  stops with an error if it is not 1, 2 or 3
        static label readPolyharmonicSplineMode
        (
            const dictionary& neutronicsProperties
        );

        //- Energy groups of doNotParametrize of neutronicsProperties
        //  (default none); stops with an error for an index outside 0 to
        //  energyGroups - 1
        static List<int> readDoNotParametrize
        (
            const dictionary& neutronicsProperties,
            const label energyGroups
        );

        //- Names of the zones of a state
        static wordList zoneNames(const PtrList<entry>& zones);

        //- Index of the cellZone of each zone of nuclearData (-1 for a zone
        //  that is not in the mesh)
        labelList meshZoneIds() const;

        //- Read the xsVariables and the states of nuclearData: the data of
        //  each zone of the reference state and the interpolation points of
        //  every state
        void readStates();

        //- Stop with an error if the interpolation of a zone is singular:
        //  two of its states at the same point, or states that do not vary
        //  the varied variables independently (rank of [1, values] below the
        //  number of varied variables plus 1); points are the values of the
        //  variables after the laws, one per state of the zone
        void checkInterpolationPoints
        (
            const word& zoneName,
            const UList<word>& stateNames,
            const UList<scalarList>& points
        ) const;

        //- Set the transfer mask sigmaFromToYesNo: 1 where the scattering
        //  is not 0 in a zone, a state or a Legendre moment, and everywhere
        //  with isReadXS
        void setTransferMask();

        //- With isReadXS: stop with an error if isLowMemory is true or if a
        //  cross-section file that the run uses as read (D, nuSigmaEff,
        //  sigmaPow, sigmaRemoval, chiPrompt, chiDelayed and the scattering
        //  per group) is missing in the start time
        void checkReadXSFiles() const;

        //- Create the cross-section fields and the variable fields of
        //  xsVariables that no other solver has registered; with isReadXS
        //  the cross sections are read from the start time
        void createFields();

        //- Set the groups of doNotParametrize, build the interpolation of
        //  every quantity, zone and group, then set the constant data and
        //  the precursor data
        void init();

        //- Set the reference-state values of each zone in its cells; stop if
        //  a cellZone of the mesh has no entry in nuclearData or a cell is in
        //  no zone of nuclearData
        void setConstantData();

        //- Set Beta and lambda of each zone in its cells
        void setPrecursorData();

        //- Compute the expansion variables axExp, (grad(disp & n)) & n, and
        //  radExp, div(disp - (disp & n) n)/2, with n the unit
        //  axialOrientation, and apply the laws of xsVariables
        void transformVariables();

        //- Interpolate the cross sections of the cells (after the first call
        //  only in the zones of varyingZones_) and set the discontinuity
        //  factors in every cell; the follower and rod cells beyond the tip
        //  of a control rod take every quantity of the other zone (with
        //  rods, IV, Beta, lambda, BetaTot and the fractions are set again
        //  in the zones of varyingZones_)
        void updateFields();

        //- Set varyingZones_ (after init())
        void findVaryingZones();


public:

    //- Runtime type information
    TypeName("XS");


    // Constructors

        //- Construct from the mesh of the neutronics region: read
        //  nuclearData, CRmove and the cross-section keywords of
        //  neutronicsProperties, create the fields and set them to the data
        //  of the reference state
        XS
        (
            const fvMesh& mesh
        );

        //- No copy construct
        XS(const XS&) = delete;

        //- No copy assignment
        void operator=(const XS&) = delete;


    //- Destructor
    virtual ~XS();


    // Member Functions

        //- Update the cross sections: control-rod positions, variables of
        //  xsVariables and the interpolated fields
        void correct();

        //- With adjustDiscFactors true, adjust the discontinuity factors of
        //  the zones to the zone integrals of fluxStar (f phi per group
        //  [1/m2/s])
        void adjustDiscFactors(const PtrList<volScalarField>& fluxStar);

        //- Scattering cross section [1/m] of moment momentI from group
        //  energyJ to group energyI, built on the fly with isLowMemory (else
        //  the stored field), so that the N_moment * N_energy * N_energy
        //  fields are not all kept in memory
        Foam::tmp<Foam::volScalarField> sigmaFromTo
        (
            label momentI,
            label energyJ,
            label energyI
        );


    // Access

        //- Number of energy groups
        label energyGroups() const noexcept
        {
            return energyGroups_;
        }

        //- Number of precursor groups
        label precGroups() const noexcept
        {
            return precGroups_;
        }

        //- Number of Legendre moments of the scattering (legendreMoments
        //  of neutronicsProperties plus 1)
        label legendreMoments() const noexcept
        {
            return legendreMoments_;
        }

        //- Inverse neutron velocity per energy group [s/m]
        const PtrList<volScalarField>& IV() const noexcept
        {
            return IV_;
        }

        //- Diffusion coefficient per energy group [m]
        const PtrList<volScalarField>& D() const noexcept
        {
            return D_;
        }

        //- Fission neutron production cross section per energy group [1/m]
        const PtrList<volScalarField>& nuSigmaEff() const noexcept
        {
            return nuSigmaEff_;
        }

        //- Fission energy release cross section per energy group [J/m]
        const PtrList<volScalarField>& sigmaPow() const noexcept
        {
            return sigmaPow_;
        }

        //- Removal cross section per energy group [1/m]
        const PtrList<volScalarField>& sigmaRemoval() const noexcept
        {
            return sigmaRemoval_;
        }

        //- Scattering cross sections [1/m] per Legendre moment, from group,
        //  to group; empty in low-memory mode (isLowMemory)
        const List<List<PtrList<volScalarField>>>& sigmaFromTo()
        const noexcept
        {
            return sigmaFromTo_;
        }

        //- Prompt fission spectrum per energy group [-]
        const PtrList<volScalarField>& chiPrompt() const noexcept
        {
            return chiPrompt_;
        }

        //- Delayed neutron spectrum per energy group [-]
        const PtrList<volScalarField>& chiDelayed() const noexcept
        {
            return chiDelayed_;
        }

        //- Delayed neutron fraction per precursor group [-]
        const PtrList<volScalarField>& Beta() const noexcept
        {
            return Beta_;
        }

        //- Total delayed neutron fraction [-]
        const volScalarField& BetaTot() const noexcept
        {
            return BetaTot_;
        }

        //- Decay constant per precursor group [1/s]
        const PtrList<volScalarField>& lambda() const noexcept
        {
            return lambda_;
        }

        //- Fuel volume per lattice volume [-]
        const volScalarField& fuelFraction() const noexcept
        {
            return fuelFraction_;
        }

        //- Volume fraction of the secondary power-producing structure [-]
        const volScalarField& secondaryPowerVolumeFraction() const noexcept
        {
            return secondaryPowerVolumeFraction_;
        }

        //- Fraction of the power deposited in the secondary structure [-]
        const volScalarField& fractionToSecondaryPower() const noexcept
        {
            return fractionToSecondaryPower_;
        }

        //- Discontinuity factor per energy group [-]
        const PtrList<volScalarField>& discFactor() const noexcept
        {
            return discFactor_;
        }

        //- Schmidt number of the precursor diffusion [-]
        scalar ScNo() const noexcept
        {
            return ScNo_;
        }

        //- 1 for the group pairs (from, to) with a scattering cross section
        //  other than 0 in a zone, a state or a Legendre moment of
        //  nuclearData, and for every pair with isReadXS (read by the SN
        //  scattering source)
        const SquareMatrix<label>& sigmaFromToYesNo() const noexcept
        {
            return sigmaFromToYesNo_;
        }

        //- True if the scattering fields are built on the fly instead of
        //  stored (isLowMemory)
        bool isLowMemory() const noexcept
        {
            return isLowMemory_;
        }

        //- True if adjustDiscFactors() changes the discontinuity factors
        //  (adjustDiscFactors of neutronicsProperties)
        bool adjustsDiscFactors() const noexcept
        {
            return discontinuityFactors_.adjusts();
        }
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
