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
    Foam::powerModels::lumpedNuclearStructure

Description
    Lumped-parameter structure with nodesNumber = N nodes per cell, with
    temperatures T[0] ... T[N-1] joined in series by the N+1 conductances
    H[0] ... H[N] (heatConductances):
    \verbatim
    Tmax --H[0]-- T[0] --H[1]-- T[1] -- ... -- T[N-1] --H[N]-- Tsurface --(H a/alpha)-- fluid
    \endverbatim
    Only T[i] are state variables; Tmax and Tsurface are computed after the
    solve. All terms are per unit volume of structure: H[i] [W/(m3 K)] is the
    heat flow between two nodes per kelvin divided by the volume of the
    structure, C[i] = volumeFractions[i]*rhoCp[i], and the power density of the
    structure is q = fractionOfPowerFromNeutronics*Q/max(alpha, SMALL), with Q
    the field cellPowerDensityStructure (power per unit cell volume) and alpha
    the structure fraction; node i receives q*f[i] (powerFractions). With
    Tc = HT/max(H, SMALL), Hc = H*a/alpha (a the volumetricArea) and
    G = H[N]*Hc/(H[N] + Hc), each update solves one implicit-Euler step,
    whatever the ddt scheme of fvSchemes:

        C[0](T[0] - T0[0])/dt = q f[0] + D[0] - H[1](T[0] - T[1])
        C[i](T[i] - T0[i])/dt = q f[i] + D[i] + H[i](T[i-1] - T[i])
                              - H[i+1](T[i] - T[i+1]),        0 < i < N-1
        C[N-1](T[N-1] - T0[N-1])/dt = q f[N-1] + D[N-1]
                              + H[N-1](T[N-2] - T[N-1]) - G(T[N-1] - Tc)

    (T0: values at the start of the time step). Node 0 has no H[0] term (no
    flux at the inner boundary); with one node the last equation alone holds,
    without the H[N-1] term. D[i] = kappaMatrix*laplacian(Tmatrix) at the
    node nodeMatrix when kappaMatrix is not 0, otherwise 0. After the solve
        Tmax = T[0] + q f[0]/H[0],
        Tsurface = (H[N] T[N-1] + Hc Tc)/(H[N] + Hc),
    and Tsurface is the temperature given to the fluid. The temperatures of
    the nodes nodeFuel and nodeClad are given to the neutronics as
    T.fuelAvForNeutronics and T.cladAvForNeutronics.

Usage
    The following sub-dictionary should be included as a powerModel
    in phaseProperties.

    Example for one node:
    \verbatim
        powerModel
        {
            type                lumpedNuclearStructure;
            volumetricArea      40;
            cellPowerDensity    5e6; // Power per unit cell volume, used when
                                     // cellPowerDensityStructure is not in
                                     // the start time
            nodesNumber         1; // Number of nodes
            nodeFuel            0; // Node whose temperature is given to the
                                   // neutronics as T.fuelAvForNeutronics
            nodeClad            0; // Node whose temperature is given to the
                                   // neutronics as T.cladAvForNeutronics. It
                                   // can represent another material, such as
                                   // the graphite of a pebble-bed reactor
            nodeMatrix          0; // optional: node whose temperature diffuses
                                   // between cells with kappaMatrix
            kappaMatrix         10; // optional: conductivity [W/(m K)] of the
                                    // diffusion of the matrix temperature;
                                    // 0 (default) turns it off
            heatConductances    (450000 225000); // H[0] (node 0 to Tmax) to
                                                // H[N] (last node to the
                                                // surface), W/K divided by
                                                // the volume of the
                                                // structure: nodesNumber + 1
                                                // values
            rhoCp               (53576.92); // for each node
            volumeFractions     (1); // Fraction of the volume of the structure
                                     // occupied by each node
            powerFractions      (1); // Fraction of the power of the structure
                                     // given to each node
            T0                  900; // Initial temperature of every node, not
                                     // read when T.lumpedNuclearStructure is
                                     // in the start time
        }
    \endverbatim

    Example for 3 nodes:
    \verbatim
        powerModel
        {
            type                lumpedNuclearStructure;
            volumetricArea      40;
            cellPowerDensity    5e6;
            nodesNumber         3;
            nodeFuel            0;
            nodeClad            1;
            nodeMatrix          2;
            kappaMatrix         12;
            heatConductances    (600000 240000 600000 1200000);
            rhoCp               (53576.92 53576.92 53576.92);
            volumeFractions     (0.75 0.125 0.125);
            powerFractions      (1 0 0);
            T0                  900;
        }
    \endverbatim

SourceFiles
    lumpedNuclearStructure.C

\mainauthor
    Carlo Fiorina (carlo.fiorina@outlook.com / carlo.fiorina@epfl.ch)
    Thomas Guilbaud (thomas.guilbaud@epfl.ch)

\*---------------------------------------------------------------------------*/

#ifndef lumpedNuclearStructure_H
#define lumpedNuclearStructure_H

#include "powerModel.H"
#include "IOFieldFields.H"
#include "Function1.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

namespace powerModels
{

/*---------------------------------------------------------------------------*\
                           Class lumpedNuclearStructure Declaration
\*---------------------------------------------------------------------------*/

class lumpedNuclearStructure
:
    public powerModel
{
protected:

    //- Field (over the global mesh) of scalarFields (over a 1-D mesh of size
    //  subMeshSize_) representing the temperatures in each node
    IOFieldField<Field, scalar> T_;

    //- Field representing max temperature
    volScalarField Tmax_;

    //- Field representing matrix temperature
    volScalarField Tmatrix_;

    //- Field representing surface temperature
    volScalarField Tsurface_;

    //- Field representing the laplacian of the matrix temperature
    volScalarField laplacianTmatrix_;

    //- Fraction of power from neutronics that goes to this powerModel
    //  This takes into account for instance cases where some of the
    //  heating goes to the moderator
    scalarList fractionOfPowerFromNeutronics_;

    //- Number of nodes
    labelList nodesNumber_;

    //- Node representing fuel for couling purposes
    labelList nodeFuel_;

    //- Node representing clad (or other structure) for coupling purposes
    labelList nodeClad_;

    //- Node representing matrix for heat diffusion
    labelList nodeMatrix_;

    //- Thermal conductivity for matrix node (only one matrix structure) in
    //  W/m/K
    scalarList kappaMatrix_;

    //-
    volScalarField kappaMatrixField_;

    //- Heat conductances between nodes (including first and last
    //  "half" resitances)
    scalarListList Hs_;

    //- Volumetric heat capacity for each node
    scalarListList rhoCp_;

    //- Fraction of volume of the structure of each node
    scalarListList volFraction_;

    //- Fraction of total power from neutronics that goes to each node
    scalarListList qFraction_;

    //- List that maps from cell index to region index
    labelList cellToRegion_;

    //- List that maps the region index to the region name
    wordList regionIndexToRegionName_;


public:

    //- Runtime type information
    TypeName("lumpedNuclearStructure");

    // Constructors

        lumpedNuclearStructure
        (
            structure& structure,
            const dictionary& dicts
        );

        //- Destructor
        virtual ~lumpedNuclearStructure();

    // Member Functions

        //- Update temperature profiles Tc, Tf, in a single domain cell with
        //  current system conditions
        void updateLocalTemperatureProfile
        (
            const label& celli,
            const scalar& ht,
            const scalar& h
        );

        //- In two-phase solvers :
        //  HT = H1*frac1*Tfluid1 + H2*frac2*Tfluid2
        //  H =  H1*frac1 + H2*frac2
        //- In a mono-phase solver :
        //  HT = H*Tfluid
        //  H = H
        virtual void correct
        (
            const volScalarField& HT,
            const volScalarField& H
        );

        //- Return surface temperature (i.e. outer cladding temperature)
        virtual void correctT(volScalarField& T) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace thermoSubstructures
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
