/*--------------------------------------------------------------------------*\
|       ______ ______ _   __    |                                            |
|      / ____// ____// | / /    | foamForNuclear                             |
|     / /_   / /_   /  |/ /     | Website: https://gitlab.com/foamForNuclear |
|    / __/  / __/  / /|  /      |                                            |
|   /_/    /_/    /_/ |_/       |                                            |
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
    Foam::porousStructureCoupledTemperatureFvPatchScalarField

Description
    Couples the temperature of a wall resolved by the mesh to the sub-scale
    structure of a porous-medium coolant region (onePhase or twoPhase), e.g.
    the wall of a cooling channel meshed in 3-D, with the coolant solved on a
    coarse mesh of the channel (one cell across) whose structure carries the
    wall heat transfer and its closures (forced convection, boiling).

    The condition is set on the temperature of the wall side: the patch of a
    solid region, or the patch of a resolved fluid with thin wall layers
    between it and the coolant. Each face samples the nearest cell of the
    coolant region (sampleMode nearestOnlyCell). In that cell, the closures
    of the coolant give the conductance H = sum_k htc_k and the reference
    temperature T_ref = sum_k htc_k T_k/H of the structure-fluid heat
    transfer (htc of the fluid-structure pair of each phase, with its
    contact partition). On the wall side the condition is

        q = h (T_f - T_ref),    1/h = A_f/(H A_c) + sum_i t_i/kappa_i,

    a mixed condition, where A_c = iA V is the wetted area that the coolant
    cell assumes, A_f the area of the faces mapped to that cell, and t_i and
    kappa_i the thickness and conductivity of optional layers between the
    patch and the coolant (thin walls that are not meshed).

    After each evaluation, the heat Q_c that leaves the faces mapped to each
    coolant cell is given to the structure of that cell (structureModel):

      - fixedPower (default): the power of the structure, alpha q''' V = Q_c,
        with alpha the volumeFraction of the power model. The coolant then
        computes the structure temperature with its own closures and
        receives Q_c in every iteration. This is the robust choice when H
        depends strongly on the wall temperature (nucleate boiling), with a
        large enough heat capacity of the structure (see below);
      - fixedTemperature: the structure temperature T_s = T_ref + Q_c/(H A_c),
        with H of the last coolant solution. The coolant receives Q_c only
        when H does not change; with boiling the exchange may not converge.

    At convergence both give the same solution, and the coolant receives the
    heat that the wall gives (the energy balance of the coupling closes).
    The closures of the coolant, subcooled boiling included, act on the
    structure temperature.

    The exchange is iterated by the region loop: the coolant takes the new
    power or temperature at its next update of the structure. The cells of
    the coolant that receive heat must have an active structure with the
    chosen power model (volumetricArea > 0; for fixedPower also
    volumeFraction > 0, which with its rho and Cp only sets a fictitious heat
    capacity), and all the faces that exchange heat with a coolant cell must
    be in one patch with this condition.

    With boiling, the coolant updates the structure temperature with the htc
    of its previous PIMPLE iteration. In nucleate boiling the wall heat flux
    rises steeply with the wall temperature (Gorenflo at 15.5 MPa:
    dq/dT_w ~ 2.6 q/(T_w - T_sat), about 5e5 W/m2/K at 0.3 MW/m2), and this
    iteration converges only if volumeFraction rho Cp/deltaT of the structure
    exceeds about volumetricArea dq/dT_w. Otherwise the PIMPLE loop of the
    coolant ends in a cycle of two iterations ("PIMPLE: not converged" in
    the log), whose written fields can look steady. The structure is
    fictitious: use a large volumeFraction (e.g. 1) for steady states, and
    check the log.

Usage
    \verbatim
    // 0/<solidRegion>/T
    channelWall
    {
        type            porousStructureCoupledTemperature;
        sampleRegion    water;              // the coolant region
        kappaMethod     lookup;             // temperatureCoupledBase
        kappa           k;                  // conductivity field (OFFBEAT)
        // structureModel  fixedPower;      // default; or fixedTemperature
        // thicknessLayers (0.00125 0.0001 0.00148);  // optional layers
        // kappaLayers     (30 80 30);
        value           $internalField;
    }
    \endverbatim

    The coolant region needs, in the cells next to the wall, a structure with
    a fixedPower power model (volumetricArea: the wetted area per unit volume
    of the cell, e.g. 4/D for a channel of diameter D meshed with one cell
    across; a volumeFraction, e.g. 1, see above), and the closures of the
    fluid-structure pair(s) (e.g. multiRegimeBoiling).

SourceFiles
    porousStructureCoupledTemperatureFvPatchScalarField.C

\mainauthor
    Carlo Fiorina <carlo.fiorina@tamu.edu>, Texas A&M University (USA), 2026

\*---------------------------------------------------------------------------*/

#ifndef porousStructureCoupledTemperatureFvPatchScalarField_H
#define porousStructureCoupledTemperatureFvPatchScalarField_H

#include "mixedFvPatchFields.H"
#include "temperatureCoupledBase.H"
#include "mappedPatchBase.H"
#include "DynamicList.H"
#include "HashTable.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class fvMesh;

/*---------------------------------------------------------------------------*\
        Class porousStructureCoupledTemperatureFvPatchScalarField Declaration
\*---------------------------------------------------------------------------*/

class porousStructureCoupledTemperatureFvPatchScalarField
:
    public mixedFvPatchScalarField,
    public temperatureCoupledBase,
    public mappedPatchBase
{
    // Private Data

        //- Power model of the coolant structure that receives the heat:
        //  fixedPower (its power density) or fixedTemperature (its
        //  temperature)
        word structureModel_;

        //- Thicknesses of the layers between the patch and the coolant [m]
        scalarList thicknessLayers_;

        //- Conductivities of the layers [W/m/K]
        scalarList kappaLayers_;

        //- Conductance between the faces and the coolant [W/m2/K]
        scalarField h_;

        //- Reference temperature of the coolant at the faces [K]
        scalarField Tref_;

        //- True once the configuration of the coolant has been checked
        mutable bool checked_;


    // Private Member Functions

        //- Sampling dictionary: the entry, with sampleMode nearestOnlyCell
        //  and a zero offset unless given
        static dictionary samplingDict(const dictionary& dict);

        //- Thermal resistance per area of the layers [m2 K/W]
        scalar layerResistance() const;

        //- True when the coolant region and its structure are constructed
        //  (the same answer on all processors)
        bool coolantReady() const;

        //- The coolant mesh
        const fvMesh& coolantMesh() const;

        //- Conductance H and htc-weighted temperature H T_ref of the
        //  structure-fluid heat transfer in the cells of the coolant
        void coolantConductance(scalarField& H, scalarField& HT) const;

        //- Wetted area of the active structure in each coolant cell
        tmp<scalarField> coolantArea() const;

        //- Sum face values into the cells of the coolant they sample.
        //  mappedPatchBase::reverseDistribute needs sampleSize(), which in
        //  OpenFOAM v2606 does not handle nearestOnlyCell
        void reverseToCoolant(scalarField& lst) const;

        //- Map the conductance and the reference temperature to the faces
        void mapCoolant();

        //- Set the structure temperature of the coolant cells from the heat
        //  that leaves the faces
        void updateCoolant();

        //- Patch that gives heat to each coolant cell, per coolant region:
        //  an index in ownerNames(), or -1 (for the check that a cell
        //  receives heat from one patch only)
        static HashTable<labelList>& cellOwners();

        //- Names (region:patch) of the patches in cellOwners()
        static DynamicList<word>& ownerNames();


public:

    //- Runtime type information
    TypeName("porousStructureCoupledTemperature");


    // Constructors

        //- Construct from patch and internal field
        porousStructureCoupledTemperatureFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&
        );

        //- Construct from patch, internal field and dictionary
        porousStructureCoupledTemperatureFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const dictionary&
        );

        //- Construct by mapping given field onto a new patch
        porousStructureCoupledTemperatureFvPatchScalarField
        (
            const porousStructureCoupledTemperatureFvPatchScalarField&,
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const fvPatchFieldMapper&
        );

        //- Copy construct setting internal field reference
        porousStructureCoupledTemperatureFvPatchScalarField
        (
            const porousStructureCoupledTemperatureFvPatchScalarField&,
            const DimensionedField<scalar, volMesh>&
        );

        //- No copy without an internal field
        porousStructureCoupledTemperatureFvPatchScalarField
        (
            const porousStructureCoupledTemperatureFvPatchScalarField&
        ) = delete;

        //- Clone with an internal field reference
        virtual tmp<fvPatchField<scalar>> clone
        (
            const DimensionedField<scalar, volMesh>& iF
        ) const
        {
            return fvPatchField<scalar>::Clone(*this, iF);
        }


    // Member Functions

        // Mapping

            //- Map (and resize as needed) from self given a mapping object
            virtual void autoMap(const fvPatchFieldMapper&);

            //- Reverse map the given fvPatchField onto this fvPatchField
            virtual void rmap(const fvPatchScalarField&, const labelList&);


        // Evaluation

            //- Update the coefficients of the mixed condition from the
            //  coolant
            virtual void updateCoeffs();

            //- Evaluate the patch field, then set the structure temperature
            //  of the coolant
            virtual void evaluate
            (
                const Pstream::commsTypes commsType =
                    Pstream::commsTypes::buffered
            );


        //- Write
        virtual void write(Ostream&) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
