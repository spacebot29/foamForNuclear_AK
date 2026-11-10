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

Author
    Giovanni Zullo, Politecnico di Milano

\*---------------------------------------------------------------------------*/

// Compiled only if the SCIANTIX 2.5 submodule is present and not switched off
// with Allwmake --no-sciantix2 (FFN_SCIANTIX2 is set in Make/options)
#ifdef FFN_SCIANTIX2

#include "fgrSCIANTIX2.H"
#include "addToRunTimeSelectionTable.H"
#include "gapGasModel.H"
#include "zeroGradientFvPatchFields.H"
#include "globalFieldLists.H"
#include "sciantix2Interface.H"

#include <algorithm>
#include <string>

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(fgrSCIANTIX2, 0);
    addToRunTimeSelectionTable(fissionGasRelease, fgrSCIANTIX2, dictionary);
}

namespace
{
    struct stateVariable
    {
        int index;
        const char* name;
    };

    // Indices of Sciantix_variables that must survive between time steps (see
    // update_sciantix_variable in SCIANTIX). Grain radius, burnup, density and
    // the swellings are stored in OFFBEAT's own fields.
    // Variables of models that readSCIANTIXinput refuses are left out.
    const stateVariable stateTable[] =
    {
        {1, "Xe_produced"},
        {2, "Xe_grain"},
        {3, "Xe_grain_solution"},
        {4, "Xe_grain_bubbles"},
        {5, "Xe_boundary"},
        {6, "Xe_released"},
        {7, "Kr_produced"},
        {8, "Kr_grain"},
        {9, "Kr_grain_solution"},
        {10, "Kr_grain_bubbles"},
        {11, "Kr_boundary"},
        {12, "Kr_released"},
        {13, "Helium_produced"},
        {14, "Helium_grain"},
        {15, "Helium_grain_solution"},
        {16, "Helium_grain_bubbles"},
        {17, "Helium_boundary"},
        {18, "Helium_released"},
        {19, "Intragranular_bubble_concentration"},
        {20, "Intragranular_bubble_radius"},
        {21, "Intragranular_Xe_atoms_per_bubble"},
        {22, "Intragranular_Kr_atoms_per_bubble"},
        {23, "Intragranular_He_atoms_per_bubble"},
        {25, "Intergranular_bubble_concentration"},
        {26, "Intergranular_Xe_atoms_per_bubble"},
        {27, "Intergranular_Kr_atoms_per_bubble"},
        {28, "Intergranular_He_atoms_per_bubble"},
        {29, "Intergranular_atoms_per_bubble"},
        {30, "Intergranular_vacancies_per_bubble"},
        {31, "Intergranular_bubble_radius"},
        {32, "Intergranular_bubble_area"},
        {33, "Intergranular_bubble_volume"},
        {34, "Intergranular_fractional_coverage"},
        {35, "Intergranular_saturation_fractional_coverage"},
        {37, "Intergranular_fractional_intactness"},
        {39, "Effective_burn_up"},
        {41, "U234"},
        {42, "U235"},
        {43, "U236"},
        {44, "U237"},
        {45, "U238"},
        {46, "Intergranular_vented_fraction"},
        {47, "Intergranular_venting_probability"},
        {64, "Intragranular_similarity_ratio"},
        {65, "Irradiation_time"},
        {69, "FIMA"},
        {70, "Porosity"},
        {71, "Fabrication_porosity"},
        {72, "Open_porosity"},
        {73, "Residual_porosity"},
        {74, "Densification_factor"},
        {152, "Theoretical_density"},
        {161, "U_content"},
        {162, "O_content"},
        {163, "Pu_content"},
        {166, "O_available_content"}
    };

    const int nState = sizeof(stateTable)/sizeof(stateTable[0]);

    // Position of a state variable in stateTable, -1 if absent
    int stateIndex(const char* name)
    {
        for (int i = 0; i < nState; ++i)
        {
            if (Foam::word(stateTable[i].name) == name)
            {
                return i;
            }
        }

        return -1;
    }

    // Order of the SCIANTIX option array (getInputVariableNames in SCIANTIX)
    const char* const optionNames[] =
    {
        "iGrainGrowth",
        "iFissionProductDiffusivity",
        "iDiffusionSolver",
        "iIntraGranularBubbleBehavior",
        "iResolutionRate",
        "iTrappingRate",
        "iNucleationRate",
        "iOutput",
        "iGrainBoundaryVacancyDiffusivity",
        "iGrainBoundaryBehaviour",
        "iGrainBoundaryMicroCracking",
        "iFuelMatrix",
        "iGrainBoundaryVenting",
        "iRadioactiveFissionGas",
        "iHelium",
        "iHeDiffusivity",
        "iGrainBoundarySweeping",
        "iHighBurnupStructureFormation",
        "iHighBurnupStructurePorosity",
        "iHeliumProductionRate",
        "iStoichiometryDeviation",
        "iBubbleDiffusivity",
        "iChromiumSolubility",
        "iDensification",
        "iReleaseMode",
        "iThermochimica"
    };

    const int nOptions = sizeof(optionNames)/sizeof(optionNames[0]);
    const int iDiffusionSolver = 2;

    // Not verified in this coupling: they can only be 0, and can be omitted
    const Foam::wordList offOptions
    ({
        "iOutput",
        "iFuelMatrix",
        "iRadioactiveFissionGas",
        "iHighBurnupStructureFormation",
        "iHighBurnupStructurePorosity",
        "iStoichiometryDeviation",
        "iChromiumSolubility",
        "iDensification",
        "iThermochimica"
    });

    // Order of the SCIANTIX scaling factors (scaling_factor_keys in SCIANTIX)
    const char* const scalingFactorNames[] =
    {
        "sf_resolution_rate",
        "sf_trapping_rate",
        "sf_nucleation_rate",
        "sf_diffusivity",
        "sf_temperature",
        "sf_fission_rate",
        "sf_diffusion_based_release",
        "sf_helium_production_rate",
        "sf_grain_boundary_energy",
        "sf_fabricated_porosity",
        "sf_cs_production"
    };

    const int nScalingFactors =
        sizeof(scalingFactorNames)/sizeof(scalingFactorNames[0]);

    const char* const gasFieldNames[] =
    {
        "Gas_produced",
        "Gas_grain",
        "Gas_grain_solution",
        "Gas_grain_bubbles",
        "Gas_boundary",
        "Gas_released"
    };

    const int nGasFields = 6;

    // Sciantix_variables holding the first gas field of each species
    const int firstXe = 1;
    const int firstKr = 7;

    const int iGrainRadius = 0;
    const int iXeReleased = 6;
    const int iKrReleased = 12;
    const int iHeReleased = 18;
    const int iIntraSwelling = 24;
    const int iInterSwelling = 36;
    const int iBurnup = 38;
    const int iDensity = 40;
    const int iU234 = 41;
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::fgrSCIANTIX2::readSCIANTIXinput()
{
    const dictionary& dict = inputSCIANTIX_;

    wordHashSet known;
    known.insert("Initial_composition_U");

    OFstream inputCheckFile(mesh_.time().path()/"input_check.txt");

    for (int i = 0; i < nOptions; ++i)
    {
        const word name(optionNames[i]);
        known.insert(name);

        const bool mustBeOff = offOptions.found(name);

        const label value =
            (mustBeOff && !dict.found(name))
          ? 0
          : readLabel(dict.lookup(name));

        if (mustBeOff && value != 0)
        {
            FatalErrorInFunction
                << "SCIANTIX option " << name << " is not supported by the "
                << "SCIANTIX2 fission gas release model and must be 0"
                << exit(FatalError);
        }

        options_[i] = value;
        inputCheckFile << name << " = " << value << endl;
    }

    if (options_[iDiffusionSolver] == 1)
    {
        // Xe, Kr and He
        modeBlocks_ = labelList({0, 3, 6});
    }
    else if (options_[iDiffusionSolver] == 2)
    {
        // Xe, Kr and He, solution and bubbles
        modeBlocks_ = labelList({1, 2, 4, 5, 7, 8});
    }
    else
    {
        FatalErrorInFunction
            << "iDiffusionSolver must be 1 or 2 in the SCIANTIX2 fission gas "
            << "release model" << exit(FatalError);
    }

    for (int i = 0; i < nScalingFactors; ++i)
    {
        const word name(scalingFactorNames[i]);
        known.insert(name);

        scalingFactors_[i] = dict.lookupOrDefault<scalar>(name, 1.0);
        inputCheckFile << name << " = " << scalingFactors_[i] << endl;
    }

    dict.lookup("Initial_composition_U") >> initialCompositionU_;

    if (initialCompositionU_.size() != 5)
    {
        FatalErrorInFunction
            << "Initial_composition_U must list the content (wt%) of U234, "
            << "U235, U236, U237 and U238" << exit(FatalError);
    }

    inputCheckFile
        << "Initial_composition_U = " << initialCompositionU_ << endl;

    const wordList entries(dict.toc());

    forAll(entries, i)
    {
        if (!known.found(entries[i]))
        {
            FatalErrorInFunction
                << "Unknown entry " << entries[i] << " in the SCIANTIX dictionary "
                << "of the SCIANTIX2 fission gas release model. Valid entries:"
                << nl << known.sortedToc() << exit(FatalError);
        }
    }
}


void Foam::fgrSCIANTIX2::prepare()
{
    if (Q_ == nullptr)
    {
        Q_ = &mesh_.lookupObject<volScalarField>("Q");
        Bu_ = &mesh_.lookupObject<volScalarField>("Bu");
        T_ = &mesh_.lookupObject<volScalarField>("T");
        rho_ = &mesh_.lookupObject<volScalarField>("rho");
        sigma_ = &mesh_.lookupObject<volSymmTensorField>("sigma");
    }

    if (cellsInitialised_)
    {
        return;
    }

    const scalarField& rho = rho_->internalField();
    const labelListList& matAddrList(mat_.matAddrList());

    forAll(mat_.materialsList(), i)
    {
        if (isA<fuelMaterial>(mat_.materialsList()[i]))
        {
            const labelList& addr(matAddrList[i]);

            forAll(addr, j)
            {
                const label cellI = addr[j];

                // Cells restored from a previous run are already initialised
                if ((*timeStepNumber_)[cellI] > 0)
                {
                    continue;
                }

                std::fill(variables_.begin(), variables_.end(), 0.0);

                variables_[iGrainRadius] = grainRadius_[cellI];
                variables_[iDensity] = rho[cellI];

                forAll(initialCompositionU_, k)
                {
                    variables_[iU234 + k] = initialCompositionU_[k];
                }

                sciantix2_initialize
                (
                    history_.data(),
                    variables_.data(),
                    modes_.data(),
                    thermochemistry_.data()
                );

                storeCell(cellI);
            }
        }
    }

    cellsInitialised_ = true;
}


void Foam::fgrSCIANTIX2::loadCell(const label cellI)
{
    // Start from zero, so that the result of a cell cannot depend on the
    // previous one
    std::fill(variables_.begin(), variables_.end(), 0.0);
    std::fill(modes_.begin(), modes_.end(), 0.0);

    for (int i = 0; i < nState; ++i)
    {
        variables_[stateTable[i].index] = (*stateFields_[i])[cellI];
    }

    variables_[iGrainRadius] = grainRadius_[cellI];
    variables_[iIntraSwelling] = tr(intragranularGasSwelling_[cellI])/3;
    variables_[iInterSwelling] = tr(intergranularGasSwelling_[cellI])/3;
    variables_[iBurnup] = Bu_->oldTime().internalField()[cellI]/1000;
    variables_[iDensity] = rho_->internalField()[cellI];

    forAll(modeBlocks_, b)
    {
        for (int i = 0; i < SCIANTIX2_N_MODES; ++i)
        {
            modes_[modeBlocks_[b]*SCIANTIX2_N_MODES + i] =
                (*modeFields_[b*SCIANTIX2_N_MODES + i])[cellI];
        }
    }
}


void Foam::fgrSCIANTIX2::storeCell(const label cellI)
{
    for (int i = 0; i < nState; ++i)
    {
        (*stateFields_[i])[cellI] = variables_[stateTable[i].index];
    }

    for (int i = 0; i < nGasFields; ++i)
    {
        (*gasFields_[i])[cellI] =
            variables_[firstXe + i] + variables_[firstKr + i];
    }

    grainRadius_[cellI] = variables_[iGrainRadius];
    intragranularGasSwelling_[cellI] = variables_[iIntraSwelling]*I;
    intergranularGasSwelling_[cellI] = variables_[iInterSwelling]*I;

    forAll(modeBlocks_, b)
    {
        for (int i = 0; i < SCIANTIX2_N_MODES; ++i)
        {
            (*modeFields_[b*SCIANTIX2_N_MODES + i])[cellI] =
                modes_[modeBlocks_[b]*SCIANTIX2_N_MODES + i];
        }
    }
}


void Foam::fgrSCIANTIX2::advanceCell
(
    const label cellI,
    const scalarField& sigmaHOld,
    const scalarField& sigmaH
)
{
    loadCell(cellI);

    history_[0] = T_->oldTime().internalField()[cellI];
    history_[1] = T_->internalField()[cellI];
    history_[2] = max(Q_->oldTime().internalField()[cellI]/312.0e-13, SMALL);
    history_[3] = Q_->internalField()[cellI]/312.0e-13;
    history_[4] = sigmaHOld[cellI];
    history_[5] = sigmaH[cellI];
    history_[6] = mesh_.time().deltaTValue();
    history_[7] = mesh_.time().value()/3600;
    history_[8] = (*timeStepNumber_)[cellI];

    sciantix2_call
    (
        options_.data(),
        history_.data(),
        variables_.data(),
        scalingFactors_.data(),
        modes_.data(),
        thermochemistry_.data()
    );
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::fgrSCIANTIX2::fgrSCIANTIX2
(
    const fvMesh& mesh,
    const materials& mat,
    const dictionary& fissionGasReleaseDict
)
:
    fissionGasRelease(mesh, mat, fissionGasReleaseDict),
    regIOobject
    (
        IOobject
        (
            "SCIANTIX_Fields",
            mesh.time().timeName(),
            "uniform",
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        )
    ),
    sciantixFieldsDict_
    (
        headerOk() ?
        readStream(this->typeName) :
        dictionary::null
    ),
    addToRegistry_
    (
        fissionGasReleaseDict_.lookupOrDefault("addToRegistry", false)
    ),
    refabricatedRod_
    (
        fissionGasReleaseDict_.lookupOrDefault("refabricatedRod", false)
    ),
    inputSCIANTIX_(fissionGasReleaseDict_.subDict("SCIANTIX")),
    stateFields_(nState),
    gasFields_(nGasFields),
    modeFields_(),
    modeBlocks_(),
    gasReleasedT0_(nullptr),
    timeStepNumber_(nullptr),
    options_(SCIANTIX2_N_OPTIONS, 0),
    history_(SCIANTIX2_N_HISTORY, 0.0),
    variables_(SCIANTIX2_N_VARIABLES, 0.0),
    scalingFactors_(SCIANTIX2_N_SCALING_FACTORS, 1.0),
    modes_(SCIANTIX2_N_MODE_BLOCKS*SCIANTIX2_N_MODES, 0.0),
    thermochemistry_(SCIANTIX2_N_THERMOCHEMISTRY, 0.0),
    initialCompositionU_(),
    time_(mesh_.time().value()),
    outerIteration_(0),
    nFrequency_(fissionGasReleaseDict_.lookupOrDefault("nFrequency", 1)),
    relax_(fissionGasReleaseDict_.lookupOrDefault("relax", 1.0)),
    Q_(nullptr),
    Bu_(nullptr),
    T_(nullptr),
    rho_(nullptr),
    sigma_(nullptr),
    cellsInitialised_(false),
    molXe_(0),
    fgrPercent_(0),
    fgrM3_(0),
    fgpM3_(0)
{
    readSCIANTIXinput();

    for (int i = 0; i < nState; ++i)
    {
        stateFields_[i] = &createOrRead<scalar>
        (
            mesh,
            word("SCIANTIX::") + stateTable[i].name,
            sciantixFieldsDict_,
            addToRegistry_
        );
    }

    for (int i = 0; i < nGasFields; ++i)
    {
        gasFields_[i] = &createOrRead<scalar>
        (
            mesh,
            word("SCIANTIX::") + gasFieldNames[i],
            sciantixFieldsDict_,
            addToRegistry_
        );
    }

    gasReleasedT0_ = &createOrRead<scalar>
    (
        mesh,
        "SCIANTIX::Gas_released_t0",
        sciantixFieldsDict_,
        addToRegistry_ && refabricatedRod_
    );

    timeStepNumber_ = &createOrRead<scalar>
    (
        mesh,
        "SCIANTIX::timeStepNumber",
        sciantixFieldsDict_,
        addToRegistry_
    );

    // One scalarField per mode and block, as in fgrSCIANTIX. A single packed
    // field would be lighter on disk if the number of modes grows.
    modeFields_.setSize(modeBlocks_.size()*SCIANTIX2_N_MODES);

    forAll(modeFields_, i)
    {
        modeFields_[i] = &createOrRead<scalar>
        (
            mesh,
            "SCIANTIX::grainModes_" + std::to_string(i),
            sciantixFieldsDict_,
            false
        );
    }

    // Calculate current fgr value
    const scalarField& gasProduced = *gasFields_[0];
    const scalarField& gasReleased = *gasFields_[nGasFields - 1];

    scalarField produced(mesh_.V()*gasProduced*pos(grainRadius_));
    scalarField released(mesh_.V()*gasReleased*pos(grainRadius_));

    if (refabricatedRod_)
    {
        if (gSum(*gasReleasedT0_) < SMALL)
        {
            *gasReleasedT0_ = gasReleased;
        }

        scalarField released0(mesh_.V()*(*gasReleasedT0_)*pos(grainRadius_));
        fgr_ = (released - released0)/max(produced - released0, SMALL)*100;
    }
    else
    {
        fgr_ = released/max(produced, SMALL)*100;
    }

    fgr0_ = fgr_;
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::fgrSCIANTIX2::~fgrSCIANTIX2()
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::fgrSCIANTIX2::correct()
{
    prepare();

    intragranularGasSwelling_.storeOldTimes();
    intergranularGasSwelling_.storeOldTimes();

    if (mesh_.time().value() > time_)
    {
        time_ = mesh_.time().value();
        outerIteration_ = 0;
    }

    if (outerIteration_ % nFrequency_ == 0)
    {
        // Hydrostatic stress (MPa)
        const scalarField sigmaH(tr(sigma_->internalField())/3/1e6);
        const scalarField sigmaHOld
        (
            tr(sigma_->oldTime().internalField())/3/1e6
        );

        const scalarField& V = mesh_.V();

        const scalar molFGRprev(molFGR_);
        const scalar molXePrev(molXe_);

        scalar molFGR = 0;
        scalar molXe = 0;
        molHe_ = 0;

        const labelListList& matAddrList(mat_.matAddrList());

        forAll(mat_.materialsList(), i)
        {
            if (isA<fuelMaterial>(mat_.materialsList()[i]))
            {
                const labelList& addr(matAddrList[i]);

                forAll(addr, j)
                {
                    const label cellI = addr[j];

                    // Previous values, before SCIANTIX overwrites the arrays
                    loadCell(cellI);
                    const scalar XeOld = variables_[iXeReleased];
                    const scalar KrOld = variables_[iKrReleased];
                    const scalar HeOld = variables_[iHeReleased];

                    advanceCell(cellI, sigmaHOld, sigmaH);

                    intragranularGasSwelling_[cellI] =
                    (
                        relax_*variables_[iIntraSwelling]*I
                      + (1 - relax_)*intragranularGasSwelling_[cellI]
                    );

                    intergranularGasSwelling_[cellI] =
                    (
                        relax_*variables_[iInterSwelling]*I
                      + (1 - relax_)*intergranularGasSwelling_[cellI]
                    );

                    const scalar dXe =
                        (variables_[iXeReleased] - XeOld)*V[cellI]/6.02e23;
                    const scalar dKr =
                        (variables_[iKrReleased] - KrOld)*V[cellI]/6.02e23;

                    molXe += dXe;
                    molFGR += dXe + dKr;
                    molHe_ +=
                        (variables_[iHeReleased] - HeOld)*V[cellI]/6.02e23;
                }
            }
        }

        reduce(molFGR, sumOp<scalar>());
        reduce(molXe, sumOp<scalar>());
        reduce(molHe_, sumOp<scalar>());

        molFGR_ = (1 - relax_)*molFGRprev + relax_*molFGR;
        molXe_ = (1 - relax_)*molXePrev + relax_*molXe;
    }

    outerIteration_++;
}


void Foam::fgrSCIANTIX2::updateVariables()
{
    prepare();

    if (mesh_.time().value() > time_)
    {
        time_ = mesh_.time().value();
    }

    const scalarField sigmaH(tr(sigma_->internalField())/3/1e6);
    const scalarField sigmaHOld(tr(sigma_->oldTime().internalField())/3/1e6);

    const labelListList& matAddrList(mat_.matAddrList());

    forAll(mat_.materialsList(), i)
    {
        if (isA<fuelMaterial>(mat_.materialsList()[i]))
        {
            const labelList& addr(matAddrList[i]);

            forAll(addr, j)
            {
                const label cellI = addr[j];

                advanceCell(cellI, sigmaHOld, sigmaH);
                storeCell(cellI);

                (*timeStepNumber_)[cellI] += 1;
            }
        }
    }

    const scalarField& gasProduced = *gasFields_[0];
    const scalarField& gasReleased = *gasFields_[nGasFields - 1];

    scalarField produced(mesh_.V()*pos(grainRadius_)*gasProduced);
    scalarField released(mesh_.V()*pos(grainRadius_)*gasReleased);
    scalarField released0(mesh_.V()*(*gasReleasedT0_)*pos(grainRadius_));

    // Update fgr and fgr0 (for time stepping)
    fgr0_ = fgr_;

    if (refabricatedRod_)
    {
        fgr_ = (released - released0)/max(produced - released0, SMALL)*100;
    }
    else
    {
        fgr_ = released/max(produced, SMALL)*100;
    }

    Info << "fission gas (Xe/Kr) atoms produced " << gSum(produced) << endl;
    Info << "fission gas (Xe/Kr) atoms released " << gSum(released) << endl;

    const globalOptions& globalOpt
    (
        mesh_.lookupObject<globalOptions>("globalOptions")
    );

    // Volumes at T= 293 K and P=101325 Pa in the 360 deg rod (functionObject)
    const scalar toM3 =
        8.314*293/101325/6.022e23/globalOpt.angularFraction();

    fgrM3_ = gSum(released)*toM3;
    fgpM3_ = gSum(produced)*toM3;
    fgrPercent_ = gSum(released)/max(gSum(produced), SMALL)*100;

    Info << "fgr% " << fgrPercent_ << endl;

    if (refabricatedRod_)
    {
        Info << "fgr% refabricated "
            << gSum(released - released0)
              /max(gSum(produced - released0), SMALL)*100
            << nl << endl;
    }

    grainRadius_.correctBoundaryConditions();
    intergranularGasSwelling_.correctBoundaryConditions();
    intragranularGasSwelling_.correctBoundaryConditions();
}


const Foam::wordList Foam::fgrSCIANTIX2::gasComponents() const
{
    wordList gasComp(3);
    gasComp[0] = "Xe";
    gasComp[1] = "Kr";
    gasComp[2] = "He";

    return gasComp;
}


const Foam::scalarList Foam::fgrSCIANTIX2::gasMols() const
{
    scalarList gasMol(3, 0.0);

    gasMol[0] = molXe_;
    gasMol[1] = molFGR_ - molXe_;
    gasMol[2] = molHe_;

    return gasMol;
}


bool Foam::fgrSCIANTIX2::writeData(Ostream& os) const
{
    const globalOptions& globalOpt
    (
        mesh_.lookupObject<globalOptions>("globalOptions")
    );

    // Obtain model angular fraction to calculate the release for the
    // corresponding 360 degrees 3-D rod
    const scalar angularFraction = globalOpt.angularFraction();

    const scalarField weight(mesh_.V()*pos(grainRadius_));

    const int iHeProduced = stateIndex("Helium_produced");
    const int iHeReleased = stateIndex("Helium_released");

    const scalar produced(gSum(weight*(*gasFields_[0])));
    const scalar released(gSum(weight*(*gasFields_[nGasFields - 1])));
    const scalar HeProduced
    (
        iHeProduced < 0 ? 0 : gSum(weight*(*stateFields_[iHeProduced]))
    );
    const scalar HeReleased
    (
        iHeReleased < 0 ? 0 : gSum(weight*(*stateFields_[iHeReleased]))
    );

    os.writeKeyword("fgr produced (in the OFFBEAT model)")
        << produced << token::END_STATEMENT << nl << nl;
    os.writeKeyword("fgr produced (in the corresponding 360 degree rod)")
        << produced/angularFraction << token::END_STATEMENT << nl << nl;
    os.writeKeyword("fgr released (in the OFFBEAT model)")
        << released << token::END_STATEMENT << nl << nl;
    os.writeKeyword("fgr released (in the corresponding 360 degree rod)")
        << released/angularFraction << token::END_STATEMENT << nl << nl;
    os.writeKeyword("fgr%")
        << released/max(produced, SMALL)*100
        << token::END_STATEMENT << nl << nl;
    os.writeKeyword("He produced (in the OFFBEAT model)")
        << HeProduced << token::END_STATEMENT << nl << nl;
    os.writeKeyword("He produced (in the corresponding 360 degree rod)")
        << HeProduced/angularFraction << token::END_STATEMENT << nl << nl;
    os.writeKeyword("He released (in the OFFBEAT model)")
        << HeReleased << token::END_STATEMENT << nl << nl;
    os.writeKeyword("He released (in the corresponding 360 degree rod)")
        << HeReleased/angularFraction << token::END_STATEMENT << nl << nl;
    os.writeKeyword("He%")
        << HeReleased/max(HeProduced, SMALL)*100
        << token::END_STATEMENT << nl << nl;

    // With addToRegistry these fields are written as volumetric fields
    if (!addToRegistry_)
    {
        for (int i = 0; i < nState; ++i)
        {
            os.writeKeyword(word(word("SCIANTIX::") + stateTable[i].name))
                << *stateFields_[i] << token::END_STATEMENT << nl << nl;
        }

        for (int i = 0; i < nGasFields; ++i)
        {
            os.writeKeyword(word(word("SCIANTIX::") + gasFieldNames[i]))
                << *gasFields_[i] << token::END_STATEMENT << nl << nl;
        }

        os.writeKeyword("SCIANTIX::Gas_released_t0")
            << *gasReleasedT0_ << token::END_STATEMENT << nl << nl;
        os.writeKeyword("SCIANTIX::timeStepNumber")
            << *timeStepNumber_ << token::END_STATEMENT << nl << nl;
    }

    // The modes are always needed to restart, and are never registered
    forAll(modeFields_, i)
    {
        os.writeKeyword(word("SCIANTIX::grainModes_" + std::to_string(i)))
            << *modeFields_[i] << token::END_STATEMENT << nl << nl;
    }

    return os.good();
}

#endif

// ************************************************************************* //
