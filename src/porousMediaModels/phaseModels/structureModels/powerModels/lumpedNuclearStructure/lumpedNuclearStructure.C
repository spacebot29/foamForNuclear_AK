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

\*---------------------------------------------------------------------------*/

#include "lumpedNuclearStructure.H"
#include "structure.H"
#include "addToRunTimeSelectionTable.H"
#include "SquareMatrix.H"
#include "fvCFD.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace powerModels
{
    defineTypeNameAndDebug(lumpedNuclearStructure, 0);
    addToRunTimeSelectionTable
    (
        powerModel,
        lumpedNuclearStructure,
        powerModels
    );
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::powerModels::lumpedNuclearStructure::lumpedNuclearStructure
(
    structure& structureRef,
    const dictionary& dicts
)
:
    powerModel
    (
        structureRef,
        dicts
    ),
    T_
    (
        IOobject
        (
            "T."+typeName,
            mesh_.time().timeName(),
            mesh_,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        mesh_.cells().size()
    ),
    Tmax_
    (
        IOobject
        (
            "Tmax."+typeName,
            mesh_.time().timeName(),
            mesh_,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        mesh_,
        dimensionedScalar("", dimTemperature, 0),
        zeroGradientFvPatchScalarField::typeName
    ),
    Tmatrix_
    (
        IOobject
        (
            "Tmatrix."+typeName,
            mesh_.time().timeName(),
            mesh_,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        mesh_,
        dimensionedScalar("", dimTemperature, 0),
        zeroGradientFvPatchScalarField::typeName
    ),
    Tsurface_
    (
        IOobject
        (
            "Tsurface."+typeName,
            mesh_.time().timeName(),
            mesh_,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        mesh_,
        dimensionedScalar("", dimTemperature, 0),
        zeroGradientFvPatchScalarField::typeName
    ),
    laplacianTmatrix_
    (
        IOobject
        (
            "laplacianTmatrix."+typeName,
            mesh_.time().timeName(),
            mesh_,
            IOobject::READ_IF_PRESENT,
            IOobject::NO_WRITE
        ),
        mesh_,
        dimensionedScalar("", dimTemperature/dimArea, 0),
        zeroGradientFvPatchScalarField::typeName
    ),
    fractionOfPowerFromNeutronics_(0),
    nodesNumber_(0),
    nodeFuel_(0),
    nodeClad_(0),
    nodeMatrix_(0),
    kappaMatrix_(0),
    kappaMatrixField_
    (
        IOobject
        (
            "kappaMatrixField."+typeName,
            mesh_.time().timeName(),
            mesh_,
            IOobject::READ_IF_PRESENT,
            IOobject::NO_WRITE
        ),
        mesh_,
        dimensionedScalar("", dimPower/dimTemperature/dimLength, 0),
        zeroGradientFvPatchScalarField::typeName
    ),
    Hs_(0),
    rhoCp_(0),
    volFraction_(0),
    qFraction_(0),
    cellToRegion_(mesh_.cells().size(), 0),
    regionIndexToRegionName_(0)
{
    this->setInterfacialArea();
    checkCellPowerDensityKeyword();
    structure_.setRegionField(*this, structureRef.powerDensityNeutronics(), "cellPowerDensity");

    typedef IOFieldField<Field, scalar> scalarFieldField;

    // Surface temperature read from the start time, or set below
    const bool TsurfaceRead(Tsurface_.headerOk());
    bool foundT
    (
        T_.typeHeaderOk<scalarFieldField>(true)
    );

    scalarList T0(0);
    forAll(this->toc(), regioni)
    {
        word region(this->toc()[regioni]);
        const dictionary& dict(this->subDict(region));
        // Setup cellToRegion_ mapping
        const labelList& regionCells
        (
            structure_.cellLists()[region]
        );
        forAll(regionCells, i)
        {
            label celli(regionCells[i]);
            cellToRegion_[celli] = regioni;
        }

        // Add to regionIndexToRegionName_ mapping
        regionIndexToRegionName_.append(region);

        // Read region dict entries
        scalar fractionOfPowerFromNeutronics(dict.getOrDefault<scalar>("fractionOfPowerFromNeutronics",1.0));
        label nodesNumber(dict.get<label>("nodesNumber"));
        label nodeFuel(dict.get<label>("nodeFuel"));
        label nodeClad(dict.get<label>("nodeClad"));
        label nodeMatrix(dict.getOrDefault<label>("nodeMatrix", 0));
        scalar kappaMatrix(dict.getOrDefault<scalar>("kappaMatrix", 0.0));
        scalarList Hs(dict.get<scalarList>("heatConductances"));
        scalarList rhoCp(dict.get<scalarList>("rhoCp"));
        scalarList volFraction(dict.get<scalarList>("volumeFractions"));
        scalarList qFraction(dict.get<scalarList>("powerFractions"));

        // Sizes read by the node equations: one conductance more than the
        // nodes (the first gives the maximum temperature), one heat
        // capacity, volume and power fraction per node, node indices below
        // the number of nodes
        if (nodesNumber < 1)
        {
            FatalIOErrorInFunction(dict)
                << "nodesNumber of region " << region << " is "
                << nodesNumber << ": give at least 1"
                << exit(FatalIOError);
        }
        const auto checkSize = [&](const scalarList& l, const word& key,
                                   const label n)
        {
            if (l.size() != n)
            {
                FatalIOErrorInFunction(dict)
                    << key << " of region " << region << " has " << l.size()
                    << " values: give " << n << " (nodesNumber = "
                    << nodesNumber << ")"
                    << exit(FatalIOError);
            }
        };
        checkSize(Hs, "heatConductances", nodesNumber + 1);
        checkSize(rhoCp, "rhoCp", nodesNumber);
        checkSize(volFraction, "volumeFractions", nodesNumber);
        checkSize(qFraction, "powerFractions", nodesNumber);
        const auto checkNode = [&](const label node, const word& key)
        {
            if (node < 0 || node >= nodesNumber)
            {
                FatalIOErrorInFunction(dict)
                    << key << " of region " << region << " is " << node
                    << ": give a node from 0 to " << nodesNumber - 1
                    << exit(FatalIOError);
            }
        };
        checkNode(nodeFuel, "nodeFuel");
        checkNode(nodeClad, "nodeClad");
        if (kappaMatrix != 0)
        {
            checkNode(nodeMatrix, "nodeMatrix");
        }

        // The coolant conductance is divided by the structure fraction
        forAll(regionCells, i)
        {
            if (this->alpha_[regionCells[i]] <= 0)
            {
                FatalIOErrorInFunction(dict)
                    << "Region " << region << " has a structure volume "
                    << "fraction of " << this->alpha_[regionCells[i]]
                    << " in cell " << regionCells[i] << ": the model needs a "
                    << "structure in every cell of its zone"
                    << exit(FatalIOError);
            }
        }

        if (!foundT)
        {
            T0.append(dict.get<scalar>("T0"));
        }

        // Fill in lists for this region
        fractionOfPowerFromNeutronics_.append(fractionOfPowerFromNeutronics);
        nodesNumber_.append(nodesNumber);
        nodeFuel_.append(nodeFuel);
        nodeClad_.append(nodeClad);
        nodeMatrix_.append(nodeMatrix);
        kappaMatrix_.append(kappaMatrix);
        Hs_.append(Hs);
        rhoCp_.append(rhoCp);
        volFraction_.append(volFraction);
        qFraction_.append(qFraction);
    }

    // If T not found, init it from dictionary value T0 read previously
    if (!foundT)
    {
        forAll(mesh_.cells(), i)
        {
            T_.set(i, new Field<scalar>(0, 0));
        }

        Info<< "Reading lumpedNuclearStructure initial temperatures from "
            << "dictionary" << endl;

        forAll(this->cellList_, i)
        {
            label celli(this->cellList_[i]);
            label regioni(cellToRegion_[celli]);
            T_.set(celli, new Field<scalar>(nodesNumber_[regioni], 0));
            forAll(T_[celli], subCelli)
            {
                T_[celli][subCelli] = T0[regioni];
            }
        }
    }
    else
    {
        Info<< "Setting lumpedNuclearStructure initial temperatures from "
                << T_.name() << endl;
    }

    // Set I/O fields and compute initial scalar max, min
    forAll(this->cellList_, i)
    {
        label celli(this->cellList_[i]);
        label regioni(cellToRegion_[celli]);
        const scalarField& T(T_[celli]);

        // Node temperatures read from the start time (a restart): one per
        // node of the dictionary
        if (T.size() != nodesNumber_[regioni])
        {
            FatalErrorInFunction
                << T_.name() << " read from time " << mesh_.time().timeName()
                << " has " << T.size() << " nodes in cell " << celli
                << " of region " << this->toc()[regioni] << ": nodesNumber is "
                << nodesNumber_[regioni]
                << exit(FatalError);
        }

        // Update average fuel and clad temp used for coupling
        this->structureRef().TFuelAv()[celli] = T[nodeFuel_[regioni]];
        this->structureRef().TCladAv()[celli] = T[nodeClad_[regioni]];

        // Surface temperature before the first solve: that of the last node
        // (it was 0 K for the first fluid solve of a fresh start). A value
        // read at 0 K or below (written by earlier versions in a stage
        // without the energy equation, for instance) is replaced as well:
        // the wall temperature of the first fluid solve is taken from it
        if (!TsurfaceRead || Tsurface_[celli] <= 0)
        {
            Tsurface_[celli] = T[nodesNumber_[regioni] - 1];
        }

        // Update matrix temperature
        if (kappaMatrix_[regioni] != 0)
        {
            Tmatrix_[celli] = T[nodeMatrix_[regioni]];
            kappaMatrixField_[celli] = kappaMatrix_[regioni];
        }
    }

    // Old-time node temperatures created here, at the time index of the
    // start: created in the first time step (by the first cell), they would
    // be stored once more at the call for the second cell, after the first
    // cell was updated, so that the first cell of each processor was
    // integrated twice in the first time step
    T_.oldTime();
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::powerModels::lumpedNuclearStructure::~lumpedNuclearStructure()
{}

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void
Foam::powerModels::lumpedNuclearStructure::updateLocalTemperatureProfile
(
    const label& celli,
    const scalar& HTSumi,
    const scalar& HSumi
)
{
    scalarField& T(T_[celli]);

    // Read region values
    const label& regioni(cellToRegion_[celli]);
    const scalar& fractionOfPowerFromNeutronics(fractionOfPowerFromNeutronics_[regioni]);
    const label& nodesNumber(nodesNumber_[regioni]);
    const label& nodeFuel(nodeFuel_[regioni]);
    const label& nodeClad(nodeClad_[regioni]);
    const label& nodeMatrix(nodeMatrix_[regioni]);
    const scalar& kappaMatrix(kappaMatrix_[regioni]);
    const scalarList& Hs(Hs_[regioni]);
    const scalarList& rhoCp(rhoCp_[regioni]);
    const scalarList& volFraction(volFraction_[regioni]);
    const scalarList& qFraction(qFraction_[regioni]);

    const scalarField& TOld = T_.oldTime()[celli];

    const scalar& iA = this->iA_[celli];

    // Update power density, per unit volume of the structure: the power per
    // unit cell volume times fractionOfPowerFromNeutronics over the
    // structure fraction
    const scalar& qRef(structure_.powerDensityNeutronics()[celli]);
    scalar q =
        qRef*fractionOfPowerFromNeutronics/max(this->alpha_[celli], SMALL);

    // Recurrent quantities
    scalar dt(mesh_.time().deltaT().value());
    scalar Tcool(HTSumi / max(HSumi,SMALL));
    scalar Hcool(HSumi*iA/this->alpha_[celli]);

    scalar diffusion(0.0);

    if(nodesNumber>1)
    {
        // Init matrix, source
        SquareMatrix<scalar> M(nodesNumber, nodesNumber, Foam::zero());
        List<scalar> S(nodesNumber, 0.0);

        // Construct matrix, source
        {
            // Set "zeroGradient" BC at innermost node
            {
                diffusion *= 0.0;
                if (nodeMatrix == 0 && kappaMatrix != 0)
                {
                    diffusion = kappaMatrix * laplacianTmatrix_[celli];
                }
                M[0][1] =   -Hs[1];
                M[0][0] =   volFraction[0] * rhoCp[0] / dt + Hs[1];
                S[0] =      diffusion
                            + q * qFraction[0]
                            + TOld[0] * volFraction[0] * rhoCp[0] / dt;

            }

            // Bulk
            if(nodesNumber>2)
            {
                for (int i = 1; i < nodesNumber-1; i++)
                {
                    diffusion *= 0.0;
                    if (nodeMatrix == i && kappaMatrix != 0)
                    {
                        diffusion = kappaMatrix * laplacianTmatrix_[celli];
                    }
                    M[i][i+1] =     -Hs[i+1];
                    M[i][i-1] =     -Hs[i];
                    M[i][i] =       volFraction[i] * rhoCp[i] / dt + Hs[i+1] + Hs[i];
                    S[i] =          diffusion
                                    + q * qFraction[i]
                                    + TOld[i] * volFraction[i] * rhoCp[i] / dt;
                }
            }

            // Outer surface, convective BC with fluid(s) wetting the pin
            {
                label i(nodesNumber-1);
                diffusion *= 0.0;
                if (nodeMatrix == i && kappaMatrix != 0)
                {
                    diffusion = kappaMatrix * laplacianTmatrix_[celli];
                }

                scalar HtoCool(Hs[i+1]*Hcool/(Hs[i+1]+Hcool)); //total H from last node to coolant
                M[i][i-1] =     -Hs[i];
                M[i][i] =       volFraction[i] * rhoCp[i] / dt + Hs[i] + HtoCool;
                S[i] =          diffusion
                                + q * qFraction[i]
                                + TOld[i] * volFraction[i] * rhoCp[i] / dt
                                + HtoCool * Tcool;
            }
        }

        // Solve linear system
        solve(T, M, S);
    }
    else
    {
        diffusion *= 0.0;
        if (nodeMatrix == 0 && kappaMatrix != 0)
        {
            diffusion = kappaMatrix * laplacianTmatrix_[celli];
        }
        scalar HtoCool(Hs[1]*Hcool/(Hs[1]+Hcool)); // total H from last node to coolant
        scalar M(volFraction[0] * rhoCp[0] / dt + HtoCool);
        scalar S
                (
                    diffusion
                    + q * qFraction[0]
                    + TOld[0] * volFraction[0] * rhoCp[0] / dt
                    + HtoCool * Tcool
                );
        T = S/M;
    }

    // Set fields (max and outer)
    Tmax_[celli] = T[0] + q * qFraction[0] / Hs[0];
    Tsurface_[celli] = (Hs[nodesNumber] * T[nodesNumber-1] + Hcool * Tcool )
                        / (Hs[nodesNumber] + Hcool);

    // Update average fuel and clad temp used for coupling
    this->structureRef().TFuelAv()[celli] = T[nodeFuel];
    this->structureRef().TCladAv()[celli] = T[nodeClad];

    // Update matrix temperature
    if (kappaMatrix != 0)
    {
        Tmatrix_[celli] = T[nodeMatrix];
    }
}


void Foam::powerModels::lumpedNuclearStructure::correct
(
    const volScalarField& HTSum,  // == SUM_j [htc_j*T_j*frac_j]
    const volScalarField& HSum    // == SUM_j [htc_j*frac_j]
)
{
    forAll(this->toc(), regioni)
    {
        if(powerOffCriterionModelPtr_.set(regioni))
        {
            if(powerOffCriterionModelPtr_[regioni].powerOffCriterion())
            {
                word region(this->toc()[regioni]);
                const labelList& regionCells
                (
                    structure_.cellLists()[region]
                );
                forAll(regionCells, j)
                {
                    label cellj(regionCells[j]);
                    structure_.powerDensityNeutronics()[cellj] = 0.0;
                }
            }
        }
    }

    // Compute the laplacian of Tmatrix
    laplacianTmatrix_ = fvc::laplacian(Tmatrix_);
    Tmatrix_.correctBoundaryConditions();

    // Update temperatures cell-by-cell
    forAll(this->cellList_, i)
    {
        label celli(this->cellList_[i]);
        updateLocalTemperatureProfile(celli, HTSum[celli], HSum[celli]);
    }

    // Power given to the nodes [W]: the power per unit cell volume times
    // fractionOfPowerFromNeutronics and the sum of the power fractions of
    // the nodes
    const scalarField& V(mesh_.V());
    const scalarField& qRef(structure_.powerDensityNeutronics());
    scalar totalPower(0);
    forAll(this->cellList_, i)
    {
        const label celli(this->cellList_[i]);
        const label regioni(cellToRegion_[celli]);
        scalar sumQFraction(0);
        for (const scalar qf : qFraction_[regioni])
        {
            sumQFraction += qf;
        }
        totalPower +=
            qRef[celli]*fractionOfPowerFromNeutronics_[regioni]
           *sumQFraction*V[celli];
    }
    reduce(totalPower, sumOp<scalar>());
    Info<< "Total power in lumpedNuclearStructure = " << totalPower << " W"
        << endl;
}


void Foam::powerModels::lumpedNuclearStructure::correctT(volScalarField& T) const
{
    // Set T to surface temperature
    forAll(cellList_, i)
    {
        label celli(cellList_[i]);
        T[celli] = Tsurface_[celli];
    }
}

// ************************************************************************* //
