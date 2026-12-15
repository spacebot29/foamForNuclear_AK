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
    Foam::neutronicsModels::liquidFuelTransport

Description
    Fields that carry the delayed neutron precursors with a liquid fuel, for
    the five neutronics solvers: velocity, volume fraction, turbulent
    kinematic viscosity and dynamic viscosity of the fuel, mapped from the
    fluid region, the precursor face flux phi and the precursor diffusivity,
    and the coefficients of the precursor equation built from them:

    \f[
        D_{prec} = \frac{\nu_t}{Sc_t} + \frac{\mu}{\rho_{cool} \, Sc} ,
        \qquad
        (\alpha D_{prec})_f = \alpha_f \, (D_{prec})_f ,
        \qquad
        c = \frac{\partial \alpha}{\partial t} + \nabla \cdot \phi
    \f]

    where \f$\nu_t\f$ is the turbulent kinematic viscosity nut,
    \f$Sc_t\f$ and \f$Sc\f$ the turbulent and molecular Schmidt numbers
    passed by the solver (the ScNoTurbulent and ScNo entries of
    neutronicsProperties, default 1 each; in the spatial solvers XS reads
    ScNo), \f$\rho_{cool}\f$ the mapped coolant density,
    \f$(\alpha D_{prec})_f\f$ the face diffusivity of the
    precursor equation (linear interpolation of each factor) and \f$c\f$
    the coefficient of its continuity correction (without the time
    derivative in eigenvalue mode and in the steady solves).

    The face flux phi is the alphaPhi of the fluid region (fluidRegionName
    of the options), copied face by face, when the fluid mesh is identical
    to this mesh on every processor (cells, faces, patches, cell centres),
    else the flux of U alpha, which is not divergence-free (U is
    reconstructed from the fluid face flux and mapped). The choice is made
    at the first call of updatePrecursorFlux(), the same on every processor,
    and logged once. A patch empty in one region only gets no fuel flux in
    the copy.

    Fields, registered on the mesh of the neutronics region:
    \table
        Name          | Unit   | Read                 | Written
        U             | m/s    | if present           | yes
        alpha         | -      | no                   | point kinetics
        nut           | m2/s   | point kinetics, if present | point kinetics
        mu            | kg/m/s | no                   | no
        phi           | m3/s   | no                   | no
        diffCoeffPrec | m2/s   | no                   | no
    \endtable

    U, alpha, nut and mu are targets of the mappings of regionsDict.
    alpha starts at 1, nut at 0 (it stays 0 when no mapping fills it, as
    for a laminar fluid), mu at 0 in the spatial solvers and at the mu
    entry of nuclearData in point kinetics; phi starts as the flux of U.
    The solvers create the fields only with liquidFuel true. A mapping of
    regionsDict into alphat (the diffusivity field of earlier versions, into
    which the tutorials mapped the laminar thermal diffusivity thermo:alpha
    of the fluid) stops the construction with an error.

\mainauthor
    Carlo Fiorina <carlo.fiorina@outlook.com; carlo.fiorina@epfl.ch;>,
    EPFL (Switzerland); Thomas Guilbaud <thomas.guilbaud@epfl.ch>,
    EPFL/Transmutex SA (Switzerland); Stefan Radman
    <stefanradman92@gmail.com; stefan.radman@epfl.ch;>, EPFL (Switzerland):
    authors of the diffusion, SP3, SN, adjoint and point-kinetics solvers,
    from which the code was moved

\contribution
    Brenton Holladay <brent10@tamu.edu>, Texas A&M University (USA):
    conservative precursor flux copied from the fluid alphaPhi, continuity
    correction of the liquid-fuel precursor equations (moved from the
    point-kinetics solver);
    Carlo Fiorina <carlo.fiorina@tamu.edu>, Texas A&M University (USA):
    one class for the five copies; one precursor face flux and one
    precursor operator for all solvers; turbulent precursor diffusivity
    from nut

SourceFiles
    liquidFuelTransport.C

\par Documentation
    liquidFuelTransport.yaml

\*---------------------------------------------------------------------------*/

#ifndef liquidFuelTransport_H
#define liquidFuelTransport_H

#include "volFields.H"
#include "surfaceFields.H"
#include "dimensionedScalar.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace neutronicsModels
{

/*---------------------------------------------------------------------------*\
                     Class liquidFuelTransport Declaration
\*---------------------------------------------------------------------------*/

class liquidFuelTransport
{
public:

    // Public Data Types

        //- Read and write options that differ between the spatial solvers
        //  (the defaults) and point kinetics
        struct options
        {
            //- Write option of alpha (point kinetics: AUTO_WRITE)
            IOobject::writeOption alphaWrite = IOobject::NO_WRITE;

            //- Read option of nut (point kinetics: READ_IF_PRESENT)
            IOobject::readOption nutRead = IOobject::NO_READ;

            //- Write option of nut (point kinetics: AUTO_WRITE)
            IOobject::writeOption nutWrite = IOobject::NO_WRITE;

            //- Initial uniform value of mu [kg/m/s] (point kinetics: mu of
            //  nuclearData)
            dimensionedScalar mu{"", dimMass/dimLength/dimTime, 0.0};

            //- Fluid region whose alphaPhi gives the precursor face flux
            //  (fluidRegionName of nuclearData, else of
            //  neutronicsProperties)
            word fluidRegionName{"fluidRegion"};
        };


private:

    // Private Data

        //- Mesh of the neutronics region
        const fvMesh& mesh_;

        //- Fluid region whose alphaPhi gives the precursor face flux
        const word fluidRegionName_;

        //- True once selectFluxPath() has chosen the precursor face flux
        bool fluxPathSelected_;

        //- True when the precursor face flux is the fluid alphaPhi, copied
        //  face by face (identical meshes on every processor)
        bool copyAlphaPhi_;

        //- Fuel velocity "U" [m/s], mapped from the fluid region; read if
        //  present, written
        volVectorField U_;

        //- Fuel volume fraction "alpha" [-], mapped from the fluid region;
        //  not read, initial value 1
        volScalarField alpha_;

        //- Turbulent kinematic viscosity of the fuel "nut" [m2/s], mapped
        //  from the fluid region; initial value 0
        volScalarField nut_;

        //- Dynamic viscosity of the fuel "mu" [kg/m/s], mapped from the
        //  fluid region; not read, not written
        volScalarField mu_;

        //- Precursor face flux "phi" [m3/s], flux of U at construction,
        //  then set by updatePrecursorFlux(); not read, not written
        surfaceScalarField phi_;

        //- Precursor diffusivity "diffCoeffPrec" [m2/s]; not read, not
        //  written
        volScalarField diffCoeffPrec_;


    // Private Member Functions

        //- Difference between fluidMesh and this mesh on this processor,
        //  empty when they are identical: the same cells, internal faces
        //  with the same owner and neighbour, boundary patches with the
        //  same names and face cells (of any types), and cell centres
        //  within 1e-6 of the cube root of the cell volume
        string meshDifference(const fvMesh& fluidMesh) const;

        //- Choose, once per run and the same on every processor, the
        //  precursor face flux: the fluid alphaPhi when the fluid region
        //  has it and its mesh is identical to this mesh on every
        //  processor, else the flux of U*alpha; log the choice and the
        //  patches empty in one region only
        void selectFluxPath();

        //- Stop with FatalIOError when the mappings of regionsDict fill a
        //  field alphat of this mesh, the diffusivity of the precursor
        //  equations before nut (a mapping into a missing field is skipped
        //  without a message)
        void checkAlphatMapping() const;


public:

    // Constructors

        //- Construct the fields on the mesh of the neutronics region, in
        //  the order U, alpha, nut, mu, phi, diffCoeffPrec; stop when
        //  regionsDict maps a field into alphat
        liquidFuelTransport(const fvMesh& mesh, const options& opts);

        //- No copy construct
        liquidFuelTransport(const liquidFuelTransport&) = delete;

        //- No copy assignment
        void operator=(const liquidFuelTransport&) = delete;


    //- Destructor
    ~liquidFuelTransport() = default;


    // Member Functions

        //- Update the precursor face flux phi: the fluid alphaPhi copied
        //  face by face (zero on the patches empty in one region only), or
        //  the flux of U*alpha (selectFluxPath(), at the first call)
        void updatePrecursorFlux();

        //- Set diffCoeffPrec [m2/s] to
        //  nut/ScNoTurbulent + mu/(ScNo*rhoCool), with the molecular and
        //  turbulent Schmidt numbers ScNo and ScNoTurbulent [-] and the
        //  coolant density rhoCool [kg/m3]
        void correctDiffusivity
        (
            const scalar ScNo,
            const scalar ScNoTurbulent,
            const volScalarField& rhoCool
        );

        //- Face diffusivity of the precursor equations [m2/s], the same for
        //  all groups: interpolate(alpha)*interpolate(diffCoeffPrec)
        tmp<surfaceScalarField> faceDiffusivity() const;

        //- Coefficient of the continuity correction of the precursor
        //  equations [1/s], the same for all groups: ddt(alpha) + div(phi)
        //  with transient true, div(phi) without (eigenvalue mode, steady
        //  and pseudo-time solves)
        tmp<volScalarField> continuityCoeff(const bool transient) const;


    // Access

        //- Fuel velocity [m/s]
        const volVectorField& U() const noexcept
        {
            return U_;
        }

        //- Fuel volume fraction [-]
        const volScalarField& alpha() const noexcept
        {
            return alpha_;
        }

        //- Turbulent kinematic viscosity of the fuel [m2/s]
        const volScalarField& nut() const noexcept
        {
            return nut_;
        }

        //- Dynamic viscosity of the fuel [kg/m/s]
        const volScalarField& mu() const noexcept
        {
            return mu_;
        }

        //- Precursor face flux [m3/s]
        const surfaceScalarField& phi() const noexcept
        {
            return phi_;
        }

        //- Precursor diffusivity [m2/s]
        const volScalarField& diffCoeffPrec() const noexcept
        {
            return diffCoeffPrec_;
        }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace neutronicsModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
