/*---------------------------------------------------------------------------*\
|       ______          _   __           ______                               |
|      / ____/  ___    / | / /          / ____/  ____   ____ _   ____ ___     |
|     / / __   / _ \  /  |/ /  ______  / /_     / __ \ / __ `/  / __ `__ \    |
|    / /_/ /  /  __/ / /|  /  /_____/ / __/    / /_/ // /_/ /  / / / / / /    |
|    \____/   \___/ /_/ |_/          /_/       \____/ \__,_/  /_/ /_/ /_/     |
|    Copyright (C) 2015 - 2026 EPFL                                           |
|                                                                             |
|    Built on OpenFOAM v2606                                                  |
|    Copyright 2011-2016 OpenFOAM Foundation, 2017-2026 OpenCFD Ltd.          |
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

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

Class
    Foam::tritiumGasSurfaceFvPatchScalarField

Description
    Base class for the tritium boundary conditions of a surface in contact
    with hydrogen-isotope gas (sieverts, recombination). It provides the gas
    pressure seen by the surface, either

    - prescribed: a Function1 of time, or
    - computed: the surface faces a closed gas volume (enclosure) whose
      pressure rises with the atoms released through the patch:

          dp/dt = kB Tgas/(2 V) * G

      where G [atoms/s] is the total flux into the gas and the factor 2
      converts atoms into diatomic molecules.

    A derived class gives the surface law in two parts: the flux into the
    gas written as G(p) = G0 - G1 p^n (n = 1/2 or 1), and the patch
    coefficients for a given pressure. With that form the implicit Euler
    balance of the enclosure is solved in closed form at every boundary
    update, so the pressure converges together with the solver iterations.
    In a steady run the gas is in equilibrium with the surface, G(p) = 0.

    The diffusivity is taken from the field D registered by the solver.

Usage
    Prescribed pressure (default 0, i.e. vacuum):
    \verbatim
        pressure        1000;           // [Pa], or any Function1 of time
    \endverbatim

    Closed gas volume:
    \verbatim
        enclosure
        {
            volume          1e-3;       // [m3]
            temperature     300;        // gas temperature [K]
        }
        pressure        0;              // initial pressure [Pa]
    \endverbatim

SourceFiles
    tritiumGasSurfaceFvPatchScalarField.C

\mainauthor
    Giovanni Nervi (giovanni.nervi@epfl.ch)

\*---------------------------------------------------------------------------*/

#ifndef tritiumGasSurfaceFvPatchScalarField_H
#define tritiumGasSurfaceFvPatchScalarField_H

#include "mixedFvPatchFields.H"
#include "Function1.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
            Class tritiumGasSurfaceFvPatchScalarField Declaration
\*---------------------------------------------------------------------------*/

class tritiumGasSurfaceFvPatchScalarField
:
    public mixedFvPatchScalarField
{
    // Private Data

        //- Prescribed gas pressure [Pa] (unset when an enclosure is used)
        autoPtr<Function1<scalar>> pressure_;

        //- Enclosure volume [m3]; zero when the pressure is prescribed
        scalar volume_;

        //- Enclosure gas temperature [K]
        scalar Tgas_;

        //- Enclosure pressure [Pa]
        scalar p_;

        //- Enclosure pressure at the start of the time step [Pa]
        scalar p0_;

        //- Time index of p0_
        label timeIndex_;

        //- Relative change of the enclosure pressure at the last update
        scalar pChange_;


    // Private Member Functions

        //- Solve the enclosure balance for the new pressure
        void updateEnclosure();


protected:

    // Protected Member Functions

        //- Patch temperature [K]
        const scalarField& patchT() const;

        //- Patch diffusivity [m2/s]
        const scalarField& patchD() const;

        //- Inverse time step; zero in steady and local time-stepping runs,
        //  where the surface and the gas go to equilibrium as the traps do
        scalar rDeltaT() const;

        //- Flux into the gas G(p) = G0 - G1*p^n [atoms/s], summed over the
        //  local patch faces (the base class adds up the processors)
        virtual void gasFlux(scalar& G0, scalar& G1, scalar& n) const = 0;

        //- Set the mixed coefficients for gas pressure p [Pa]
        virtual void setCoefficients(const scalar p) = 0;

        //- Write the gas-side entries (pressure or enclosure)
        void writeGas(Ostream&) const;


public:

    //- Runtime type information
    TypeName("tritiumGasSurface");


    // Constructors

        //- Construct from patch and internal field
        tritiumGasSurfaceFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&
        );

        //- Construct from patch, internal field and dictionary
        tritiumGasSurfaceFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const dictionary&
        );

        //- Construct by mapping onto a new patch
        tritiumGasSurfaceFvPatchScalarField
        (
            const tritiumGasSurfaceFvPatchScalarField&,
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const fvPatchFieldMapper&
        );

        //- No copy without an internal field
        tritiumGasSurfaceFvPatchScalarField
        (
            const tritiumGasSurfaceFvPatchScalarField&
        ) = delete;

        //- Copy construct setting internal field reference
        tritiumGasSurfaceFvPatchScalarField
        (
            const tritiumGasSurfaceFvPatchScalarField&,
            const DimensionedField<scalar, volMesh>&
        );


    // Member Functions

        //- True if the surface faces a closed gas volume
        bool hasEnclosure() const
        {
            return volume_ > 0;
        }

        //- Current gas pressure [Pa]
        scalar pressure() const;

        //- Flux into the gas, all processors [atoms/s]
        scalar releaseRate() const;

        //- True if the surface itself holds atoms (kinetic surface)
        virtual bool storesAtoms() const
        {
            return false;
        }

        //- Atoms held by the surface, all processors [atoms]
        virtual scalar surfaceInventory() const
        {
            return 0;
        }

        //- Relative change of the boundary state (enclosure pressure) at
        //  the last update; the solver iterates until it is small
        virtual scalar change() const
        {
            return pChange_;
        }

        //- Update the enclosure pressure, then the patch coefficients
        virtual void updateCoeffs();

        //- Write
        virtual void write(Ostream&) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
