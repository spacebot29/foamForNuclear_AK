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
    the five neutronics solvers: velocity, volume fraction, thermal
    diffusivity and viscosity of the fuel, mapped from the fluid region,
    and the face flux and precursor diffusivity derived from them:

    \f[
        \phi = \left(\vec{U} \alpha\right)_f \cdot \vec{S}_f ,
        \qquad
        D_{prec} = \frac{\alpha_t + \mu / Sc}{\rho_{cool}}
    \f]

    where \f$Sc\f$ is the Schmidt number passed by the solver (the ScNo
    entry of neutronicsProperties, default 1, read by XS in the spatial
    solvers and by point kinetics itself) and \f$\rho_{cool}\f$ the mapped
    coolant density.

    Fields, registered on the mesh of the neutronics region:
    \table
        Name          | Unit   | Read                 | Written
        U             | m/s    | if present           | yes
        alpha         | -      | no                   | point kinetics
        alphat        | kg/m/s | point kinetics, if present | point kinetics
        mu            | kg/m/s | no                   | no
        phi           | m3/s   | no                   | no
        diffCoeffPrec | m2/s   | no                   | no
    \endtable

    U, alpha, alphat and mu are targets of the mappings of regionsDict.
    alpha starts at 1, alphat at 0, mu at 0 in the spatial solvers and at
    the mu entry of nuclearData in point kinetics; phi starts as the flux
    of U. The solvers create the fields only with liquidFuel true.

\mainauthor
    Carlo Fiorina <carlo.fiorina@outlook.com; carlo.fiorina@epfl.ch;>,
    EPFL (Switzerland); Thomas Guilbaud <thomas.guilbaud@epfl.ch>,
    EPFL/Transmutex SA (Switzerland); Stefan Radman
    <stefanradman92@gmail.com; stefan.radman@epfl.ch;>, EPFL (Switzerland):
    authors of the diffusion, SP3, SN, adjoint and point-kinetics solvers,
    from which the code was moved

\contribution
    Carlo Fiorina <carlo.fiorina@tamu.edu>, Texas A&M University (USA):
    one class for the five copies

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

            //- Read option of alphat (point kinetics: READ_IF_PRESENT)
            IOobject::readOption alphatRead = IOobject::NO_READ;

            //- Write option of alphat (point kinetics: AUTO_WRITE)
            IOobject::writeOption alphatWrite = IOobject::NO_WRITE;

            //- Initial uniform value of mu [kg/m/s] (point kinetics: mu of
            //  nuclearData)
            dimensionedScalar mu{"", dimMass/dimLength/dimTime, 0.0};
        };


private:

    // Private Data

        //- Fuel velocity "U" [m/s], mapped from the fluid region; read if
        //  present, written
        volVectorField U_;

        //- Fuel volume fraction "alpha" [-], mapped from the fluid region;
        //  not read, initial value 1
        volScalarField alpha_;

        //- Thermal diffusivity of the fuel "alphat" [kg/m/s], mapped from
        //  the fluid region; initial value 0
        volScalarField alphat_;

        //- Dynamic viscosity of the fuel "mu" [kg/m/s], mapped from the
        //  fluid region; not read, not written
        volScalarField mu_;

        //- Precursor face flux "phi" [m3/s], flux of U at construction;
        //  not read, not written
        surfaceScalarField phi_;

        //- Precursor diffusivity "diffCoeffPrec" [m2/s]; not read, not
        //  written
        volScalarField diffCoeffPrec_;


public:

    // Constructors

        //- Construct the fields on the mesh of the neutronics region, in
        //  the order U, alpha, alphat, mu, phi, diffCoeffPrec
        liquidFuelTransport(const fvMesh& mesh, const options& opts);

        //- No copy construct
        liquidFuelTransport(const liquidFuelTransport&) = delete;

        //- No copy assignment
        void operator=(const liquidFuelTransport&) = delete;


    //- Destructor
    ~liquidFuelTransport() = default;


    // Member Functions

        //- Set phi to the flux of U*alpha
        void correctFlux();

        //- Set diffCoeffPrec [m2/s] to (alphat + mu/ScNo)/rhoCool, with
        //  the Schmidt number ScNo [-] and the coolant density rhoCool
        //  [kg/m3]
        void correctDiffusivity
        (
            const scalar ScNo,
            const volScalarField& rhoCool
        );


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

        //- Thermal diffusivity of the fuel [kg/m/s]
        const volScalarField& alphat() const noexcept
        {
            return alphat_;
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

        //- Precursor face flux [m3/s], writable (point kinetics copies the
        //  fluid alphaPhi into it)
        surfaceScalarField& phiRef() noexcept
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
