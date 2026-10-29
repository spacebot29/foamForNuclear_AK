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
    Foam::kineticSurfaceFvPatchScalarField

Description
    Surface with a population of adsorbed atoms Cs [1/m2] between the gas
    and the bulk (kinetic surface model, Pick and Sonnenberg). With the
    coverage theta = Cs/ns, each face follows

        dCs/dt = Kd p (1 - theta)^2 - Kr Cs^2 - ksb Cs + kbs Cm (1 - theta)
               - sigma G_ion Cs

    adsorption from the gas, desorption into it, absorption into the bulk,
    resurfacing from it and, under plasma exposure, desorption knocked out
    by the incident ions (flux G_ion, cross-section sigma). The bulk loses
    the flux kbs Cm (1 - theta) - ksb Cs, with Cm the concentration on the
    face. All rates are K = K0 exp(-E/(kB T)) at the patch temperature:

        Kd      dissociative adsorption [1/m2/s/Pa]
        Kr      recombinative desorption [m2/s]
        ksb     surface to bulk [1/s]
        kbs     bulk to surface [m/s]

    In equilibrium with the gas, Cm = (ksb/kbs) sqrt(Kd/Kr) sqrt(p): the
    Sieverts law. Out of equilibrium the surface stores atoms and limits
    uptake and release.

    The surface equation is advanced with implicit Euler and linearised
    together with the bulk flux (Newton) at every solver iteration. The gas
    pressure is prescribed or computed from a closed gas volume (see
    tritiumGasSurfaceFvPatchScalarField); the release into the gas and the
    surface inventory are written in the balance file of the region.

Usage
    \verbatim
    upstream
    {
        type            kineticSurface;
        ns              1.95e19;        // adsorption sites [1/m2]
        Kd0             4.1e19;         // [1/m2/s/Pa]
        Ed              0;              // [eV]
        Kr0             1.03e-6;        // [m2/s]
        Er              0.80;           // [eV]
        ksb0            1e13;           // [1/s]
        Esb             1.32;           // [eV]
        kbs0            3.79e2;         // [m/s]
        Ebs             0.65;           // [eV]
        pressure        5e4;            // [Pa], default 0 (vacuum)
        Cs              uniform 0;      // initial population [1/m2]
        value           uniform 0;
    }
    \endverbatim

    Plasma exposure (optional): ion flux [1/m2/s] as a function of time and
    the cross-section for ion-induced desorption [m2]
    \verbatim
        ionFlux         table ((0 6e19) (259200 6e19) (259201 0));
        desorptionCrossSection 4.1e-15;
    \endverbatim

SourceFiles
    kineticSurfaceFvPatchScalarField.C

\mainauthor
    Giovanni Nervi (giovanni.nervi@epfl.ch)

\*---------------------------------------------------------------------------*/

#ifndef kineticSurfaceFvPatchScalarField_H
#define kineticSurfaceFvPatchScalarField_H

#include "tritiumGasSurfaceFvPatchScalarField.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
              Class kineticSurfaceFvPatchScalarField Declaration
\*---------------------------------------------------------------------------*/

class kineticSurfaceFvPatchScalarField
:
    public tritiumGasSurfaceFvPatchScalarField
{
    // Private Data

        //- Adsorption sites [1/m2]
        scalar ns_;

        //- Rate pre-exponential factors and activation energies [eV]
        scalar Kd0_, Ed_;
        scalar Kr0_, Er_;
        scalar ksb0_, Esb_;
        scalar kbs0_, Ebs_;

        //- Surface population [1/m2] and its value at the start of the step
        scalarField Cs_;
        scalarField Cs0_;

        //- Linearised surface population, Cs = a + b Cm(face)
        scalarField a_;
        scalarField b_;

        //- True once a_ and b_ hold a linearisation
        bool linearised_;

        //- Time index of Cs0_
        label timeIndex_;

        //- Relative change of the surface population at the last update
        scalar CsChange_;

        //- Ion flux on the surface [1/m2/s]; unset without plasma
        autoPtr<Function1<scalar>> ionFlux_;

        //- Cross-section for ion-induced desorption [m2]
        scalar sigma_;


    // Private Member Functions

        //- Rate K0 exp(-E/(kB T)) on the patch faces
        tmp<scalarField> rate(const scalar K0, const scalar E) const;

        //- Ion-induced desorption rate per adsorbed atom [1/s]
        scalar lossRate() const;

        //- Surface population for the current face values
        tmp<scalarField> surfacePopulation() const;


protected:

    // Protected Member Functions

        //- Desorption minus adsorption, summed on the faces
        virtual void gasFlux(scalar& G0, scalar& G1, scalar& n) const;

        //- Update the surface and linearise the bulk flux for pressure p
        virtual void setCoefficients(const scalar p);


public:

    //- Runtime type information
    TypeName("kineticSurface");


    // Constructors

        //- Construct from patch and internal field
        kineticSurfaceFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&
        );

        //- Construct from patch, internal field and dictionary
        kineticSurfaceFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const dictionary&
        );

        //- Construct by mapping onto a new patch
        kineticSurfaceFvPatchScalarField
        (
            const kineticSurfaceFvPatchScalarField&,
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const fvPatchFieldMapper&
        );

        //- No copy without an internal field
        kineticSurfaceFvPatchScalarField
        (
            const kineticSurfaceFvPatchScalarField&
        ) = delete;

        //- Copy construct setting internal field reference
        kineticSurfaceFvPatchScalarField
        (
            const kineticSurfaceFvPatchScalarField&,
            const DimensionedField<scalar, volMesh>&
        );

        //- Return a clone setting internal field reference
        virtual tmp<fvPatchScalarField> clone
        (
            const DimensionedField<scalar, volMesh>& iF
        ) const
        {
            return fvPatchScalarField::Clone(*this, iF);
        }


    // Member Functions

        //- The surface stores atoms
        virtual bool storesAtoms() const
        {
            return true;
        }

        //- Atoms on the surface, all processors [atoms]
        virtual scalar surfaceInventory() const;

        //- Relative change of the surface population and of the enclosure
        //  pressure at the last update
        virtual scalar change() const
        {
            return max(CsChange_, tritiumGasSurfaceFvPatchScalarField::change());
        }

        //- Map from self
        virtual void autoMap(const fvPatchFieldMapper&);

        //- Reverse map the given patch field onto this one
        virtual void rmap(const fvPatchScalarField&, const labelList&);

        //- Write
        virtual void write(Ostream&) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
