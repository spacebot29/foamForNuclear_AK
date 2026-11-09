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

\*---------------------------------------------------------------------------*/

#include "ZircaloyOuterCorrosion.H"
#include "addToRunTimeSelectionTable.H"
#include "resistiveLayerFvPatchScalarField.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(ZircaloyOuterCorrosion, 0);

    addToRunTimeSelectionTable
    (
        corrosionModel,
        ZircaloyOuterCorrosion,
        dictionary
    );
}


// * * * * * * * * * * * * * Static Member Functions * * * * * * * * * * * * //


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //


// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::ZircaloyOuterCorrosion::ZircaloyOuterCorrosion
(
    const fvMesh& mesh,
    const dictionary& dict,
    const label patchID
)
:
    corrosionModel(mesh, dict, patchID),
    kineticsModel_(),
    oxideConductivity_
    (
        oxideConductivityModel::New(dict.subOrEmptyDict("oxideConductivity"))
    )
{
    // Select the oxidation kinetics model
    word kineticsType;
    dictionary kineticsDict(dict);

    if (dict.found("oxidationKineticsModel"))
    {
        dict.lookup("oxidationKineticsModel") >> kineticsType;

        WarningIn("ZircaloyOuterCorrosion::ZircaloyOuterCorrosion(const fvMesh&, const dictionary&, const label)")
            << "Keyword 'oxidationKineticsModel' is deprecated. "
            << "Please create an 'oxidationKinetics' dictionary instead, where the typeName of the model is expressed via a keyword 'type'." << nl << endl;
    }
    else
    {
        kineticsDict = dict.subDict("oxidationKinetics");
        kineticsDict.lookup("type") >> kineticsType;
    }

    kineticsModel_ = oxidationKineticsModel::New(kineticsType, kineticsDict);

    // The oxide resistance enters the thermal problem through the boundary
    // conductivity: install a resistiveLayer patch on k if not already set
    volScalarField& k = mesh_.lookupObjectRef<volScalarField>("k");

    if (!isA<resistiveLayerFvPatchScalarField>(k.boundaryField()[patchID_]))
    {
        Info<< "Setting " << resistiveLayerFvPatchScalarField::typeName
            << " boundary condition for k on patch "
            << mesh_.boundary()[patchID_].name() << endl;

        const scalarField kb(k.boundaryField()[patchID_]);

        k.boundaryFieldRef().set
        (
            patchID_,
            new resistiveLayerFvPatchScalarField(mesh_.boundary()[patchID_], k)
        );

        k.boundaryFieldRef()[patchID_] = kb;
    }
}

// * * * * * * * * * * * * * * * * Selectors * * * * * * * * * * * * * * * * //


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::ZircaloyOuterCorrosion::~ZircaloyOuterCorrosion()
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::ZircaloyOuterCorrosion::correct
(
    surfaceScalarField& oxideThickness,
    const label& patchID
)
{
    // Legend for the following lines:
    //  - Tp cell-center temperature for cells attached to patch
    //  - Tb face-center temperature on outer surface of oxide
    //  - Ti - temperature at oxide/metal interface

    // Current and oldTime oxide layer thickness
    const fvPatch& patch(mesh_.boundary()[patchID]);
    scalarField& S(oxideThickness.boundaryFieldRef()[patchID]);
    const scalarField& Sold(oxideThickness.oldTime().boundaryField()[patchID]);

    // Delta time
    scalar deltaT = mesh_.time().deltaTValue();

    // Inverse cell to patch face distances
    const scalarField d = patch.deltaCoeffs();

    // Temperature on the patch (= oxide outer surface temperature)
    const fvPatchScalarField& Tb
        = patch.lookupPatchField<volScalarField, scalar>("T");

    // Find temperatures of cells adjacents to patch
    const scalarField Tp = Tb.patchInternalField();

    // Fast flux on the patch
    const scalarField& phi
        = patch.lookupPatchField<volScalarField, scalar>("fastFlux");

    // Thermal conductivity
    volScalarField& k = mesh_.lookupObjectRef<volScalarField>("k");
    resistiveLayerFvPatchScalarField& kb =
        refCast<resistiveLayerFvPatchScalarField>(k.boundaryFieldRef()[patchID]);

    // Pilling-Bedworth ratio for Zr
    const scalar Rpb = 1.56;

    const scalarField kp = kb.patchInternalField();
    scalarField Ti(Tb.size());
    scalarField kox(Tb.size());
    scalarField alpha_ox(Tb.size());

    // Calculate the boundary effective thermal conductivity and
    // interface temperature
    forAll(patch, i)
    {
        // Oxide conductivity at the oxide outer surface temperature
        kox[i] = oxideConductivity_->k(Tb[i]);

        const scalar dox = max(0.5*(Sold[i] + S[i]), SMALL);

        // Eroded metal thickness
        const scalar dmetal = dox/Rpb;

        // Effective HTC of oxide layer minus the eroded metal
        const scalar rOx = dox/kox[i] - dmetal/kp[i];

        if (rOx <= 0)
        {
            FatalErrorInFunction
                << "Oxide conductivity " << kox[i] << " W/m/K is not below "
                << Rpb << " times the cladding conductivity " << kp[i]
                << " W/m/K on patch " << patch.name()
                << ": the oxide resistance would be negative."
                << abort(FatalError);
        }

        alpha_ox[i] = 1/rOx;

        // Effective HTC
        const scalar alpha_m = kp[i]*d[i];
        const scalar beta = alpha_ox[i] / (alpha_ox[i] + alpha_m);

        // Interface temperature
        Ti[i] = beta*Tb[i] + (1-beta)*Tp[i];
    }

    // Correct the boundary conductivity with the oxide layer HTC
    kb.alpha() = alpha_ox;
    kb = kp;

    if (debug)
    {
        const scalarField& Ap = patch.magSf();
        scalar Atot = gSum(Ap);
        
        Info<< "Corrosion for patch " << patch.name() << nl
            << tab << "Internal temperature: " << gSum(Tp*Ap)/Atot << nl
            << tab << "Interface temperature: " << gSum(Ti*Ap)/Atot << nl
            << tab << "Boundary temperature: " << gSum(Tb*Ap)/Atot << nl
            << tab << "Internal conductivity: " << gSum(kp*Ap)/Atot << nl
            << tab << "Effective conductivity: " << gSum(kb*Ap)/Atot << nl
            << tab << "Oxide thermal conductivity: " << gSum(kox*Ap)/Atot << nl
            << endl;
    }

    // Heat flux through the oxide (W/m2, positive outwards)
    const scalarField q(alpha_ox*(Ti - Tb));

    kineticsModel_->correctOxideThickness(S, Sold, Ti, Tb, q, phi, deltaT);

    updateMesh_ = false;
};


void Foam::ZircaloyOuterCorrosion::updateDMetalThickness
(
    const surfaceScalarField& oxideThickness,
    surfaceScalarField& DMetalThickness,
    const label& patchID
)
{
    // Pilling-Bedworth ratio for Zr
    const scalar Rpb = 1.56;

    // Oxide layer increase over the time step
    const scalarField& S(oxideThickness.boundaryField()[patchID]);
    const scalarField& Sold(oxideThickness.oldTime().boundaryField()[patchID]);
    scalarField& DS_metal = DMetalThickness.boundaryFieldRef()[patchID];

    DS_metal = (S - Sold)/Rpb;
};

// ************************************************************************* //
