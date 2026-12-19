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

#if defined __has_include
#  if __has_include(<commDataLayer.H>)
#    include <commDataLayer.H>
#    define isCommDataLayerIncluded
#  endif
#endif

#ifdef isCommDataLayerIncluded

#include "nuclearFuelFMU.H"
#include "structure.H"
#include "addToRunTimeSelectionTable.H"
#include "SquareMatrix.H"
#include "LUscalarMatrix.H"
#include "commDataLayer.H"
#include "latticeMap.H"
#include "listConversion.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace powerModels
{
    defineTypeNameAndDebug(nuclearFuelFMU, 0);
    addToRunTimeSelectionTable
    (
        powerModel,
        nuclearFuelFMU,
        powerModels
    );
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::powerModels::nuclearFuelFMU::nuclearFuelFMU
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
    fmiState_
    (
        IOobject
        (
            "nuclearFuelFMU",
            mesh_.time().timeName(),
            "uniform/fmiState",
            mesh_,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        )
    ),
    Tfav_
    (
        IOobject
        (
            "Tfav."+typeName,
            mesh_.time().timeName(),
            mesh_,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        mesh_,
        dimensionedScalar("", dimTemperature, 0),
        zeroGradientFvPatchScalarField::typeName
    ),
    Tcav_
    (
        IOobject
        (
            "Tcav."+typeName,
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
    interpolationCorrectFactor_
    (
        IOobject
        (
            "interpolationCorrectFactor."+typeName,
            mesh_.time().timeName(),
            mesh_,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        mesh_,
        dimensionedScalar("", dimless, 1.0),
        zeroGradientFvPatchScalarField::typeName
    ),
    isHeatFluxInput_(0),
    isRhoCpdTdtInput_(0),
    fractionOfPowerFromNeutronics_(0),
    fuelFraction_(0),
    isFuelTemperatureFieldFromFMU_(0),
    isCladTemperatureFieldFromFMU_(0),
    relaxationFactorTfluid_(0),
    relaxationFactorTstruct_(0),
    relaxationFactorProfilePowerDensity_(0),
    relaxationFactorHtc_(0),
    oldTfluid_(0),
    oldTstruct_(0),
    oldProfilePowerDensity_(0),
    oldHtc_(0),
    currentTfluid_(0),
    currentTstruct_(0),
    currentProfilePowerDensity_(0),
    currentHtc_(0),
    relaxTimeIndex_(0),
    xPos_(0),
    yPos_(0),
    axialLoc_(0),
    fuelLength_(0),
    zMethod_(0),
    radialBasisFunctionMethod_(0),
    epsilon_(0),
    krigingType_(0),
    krigingA_(0),
    krigingC_(0),
    krigingC0_(0),
    krigingWeight_(0),
    krigingTypeFuel_(0),
    krigingAfuel_(0),
    krigingCfuel_(0),
    krigingC0fuel_(0),
    krigingWeightFuel_(0),
    krigingTypeClad_(0),
    krigingAclad_(0),
    krigingCclad_(0),
    krigingC0clad_(0),
    krigingWeightClad_(0),
    regionIndexToRegionName_(0),
    cellToRegion_(mesh_.cells().size(), -1),
    sampleCell_(this->toc().size()),
    sampleProc_(this->toc().size()),
    sampleCellsFound_(this->toc().size(), false)
{
    // The state of the exchanges with the FMUs is kept under
    // <time>/<region>/uniform/fmiState, which decomposePar and reconstructPar
    // carry; earlier versions wrote it under <time>/uniform/fmiState, which is
    // read when the new one is absent
    const bool fmiStateRead(fmiState_.headerOk());
    bool fmiStateFound(fmiStateRead);
    if (!fmiStateRead)
    {
        IOobject oldStateIO
        (
            "nuclearFuelFMU",
            mesh_.time().timeName(),
            "uniform/fmiState",
            mesh_.time(),
            IOobject::MUST_READ,
            IOobject::NO_WRITE,
            IOobject::NO_REGISTER
        );
        if (oldStateIO.typeHeaderOk<IOdictionary>(true))
        {
            fmiState_.merge(IOdictionary(oldStateIO));
            fmiStateFound = true;
        }
    }

    checkCellPowerDensityKeyword();
    forAll(this->toc(), regioni)
    {
        const dictionary& dict(this->subDict(this->toc()[regioni]));
        if (dict.found("initPowerDensity"))
        {
            FatalIOErrorInFunction(dict)
                << "initPowerDensity of earlier versions (power per unit "
                << "volume of fuel) is replaced by cellPowerDensity, a power "
                << "per unit cell volume: multiply the value by fuelFraction "
                << "and rename it."
                << exit(FatalIOError);
        }
    }
    structure_.setRegionField(*this, structureRef.powerDensityNeutronics(), "cellPowerDensity");

    // Temperatures read from the start time are kept (restart); the others
    // are set to initTstruct below
    const bool TfavRead(Tfav_.headerOk());
    const bool TcavRead(Tcav_.headerOk());
    const bool TsurfaceRead(Tsurface_.headerOk());
    if (TsurfaceRead && !fmiStateFound)
    {
        WarningInFunction
            << "Restart without uniform/fmiState at time "
            << mesh_.time().timeName() << ": the relaxation of the values sent "
            << "starts from the initial values, and the values received from "
            << "the FMUs from initHeatFlux and initRhoCpdTdt" << endl;
    }

    this->setInterfacialArea();

    // Communicating with the FMU
    const Time& runTime = this->db().time();
    commDataLayer& data = commDataLayer::New(runTime);

    // Resize usefull objects for faster field reconstruction
    krigingWeight_.resize(this->toc().size());
    krigingWeightFuel_.resize(this->toc().size());
    krigingWeightClad_.resize(this->toc().size());
    invRBFmatrix_.resize(this->toc().size());
    // invRBFintegralMatrix_.resize(this->toc().size());
    invRBFmatrixFuel_.resize(this->toc().size());
    invRBFmatrixClad_.resize(this->toc().size());

    forAll(this->toc(), regioni)
    {
        const word region(this->toc()[regioni]);
        const dictionary& dict(this->subDict(region));

        // Setup cellToRegion_ mapping
        const labelList& regionCells(structure_.cellLists()[region]);
        forAll(regionCells, i)
        {
            const label celli(regionCells[i]);
            cellToRegion_[celli] = regioni;
        }

        // Read region dict entries
        scalar fractionOfPowerFromNeutronics
        (
            dict.getOrDefault<scalar>("fractionOfPowerFromNeutronics", 1.0)
        );
        scalar fuelFraction
        (
            dict.getOrDefault<scalar>("fuelFraction", 1.0)
        );
        if (!dict.found("fuelFraction"))
        {
            WarningInFunction
                << "fuelFraction of region " << region << " is not given: "
                << "1 is used, so that the power density sent to the FMUs is "
                << "the power per unit cell volume, not per unit volume of "
                << "fuel" << endl;
        }
        scalarList xPos(0);
        scalarList yPos(0);
        const scalarField axialLoc(dict.get<scalarField>("axialLocations"));
        // The axial profile is integrated along the line (an interpolation
        // table needs two points)
        if (axialLoc.size() < 2)
        {
            FatalIOErrorInFunction(dict)
                << "axialLocations of region " << this->toc()[regioni]
                << " has " << axialLoc.size() << " value(s): give at least "
                << "two heights along each sampling line"
                << exit(FatalIOError);
        }
        const scalar fuelLength(dict.getOrDefault<scalar>
        (
            "fuelLength", axialLoc[axialLoc.size()-1] - axialLoc[0]
        ));
        const word radialBasisFunctionMethod(dict.get<word>("radialBasisFunctionMethod"));

        // Get XY sampling positions
        {
            if (dict.found("xPos") && dict.found("yPos"))
            {
                Info<< "nuclearFuelFMU uses XY posisions from xPos and yPos in region "
                    << region << " (list mode)"
                    << endl;

                xPos = dict.get<scalarList>("xPos");
                yPos = dict.get<scalarList>("yPos");
            }
            else if (dict.found("xyPosLattice"))
            {
                Info<< "nuclearFuelFMU uses XY posisions from xyPosLattice in region "
                    << region << " (lattice mode)"
                    << endl;

                const latticeMap& latticeMap(dict.subDict("xyPosLattice"));
                xPos = latticeMap.getXpositions();
                yPos = latticeMap.getYpositions();
            }
            else
            {
                FatalErrorInFunction
                    << "None of (xPos, yPos) or xyPosLattice have been provided in region " << region
                    << ". It is mandatory to add XY-locations samples."
                    << exit(FatalError);
            }
            if (xPos.size() != yPos.size())
            {
                FatalErrorInFunction
                    << "xPos and yPos lengths are different in region " << region
                    << exit(FatalError);
            }
            // Two lines at one position give identical samples, and a
            // singular interpolation matrix with every method
            for (label i = 0; i < xPos.size(); ++i)
            {
                for (label j = i + 1; j < xPos.size(); ++j)
                {
                    if
                    (
                        mag(xPos[i] - xPos[j]) <= SMALL
                     && mag(yPos[i] - yPos[j]) <= SMALL
                    )
                    {
                        FatalIOErrorInFunction(dict)
                            << "The sampling lines " << i << " and " << j
                            << " of region " << region << " have the same "
                            << "position (" << xPos[i] << " " << yPos[i]
                            << ")" << exit(FatalIOError);
                    }
                }
            }
        }
        if
        (
            !dict.found("heatFluxNameFromFMU")
         && !dict.found("rhoCpdTdtNameFromFMU")
        )
        {
            FatalIOErrorInFunction(dict)
                << "Region " << region << " gives neither heatFluxNameFromFMU "
                << "nor rhoCpdTdtNameFromFMU: give at least one"
                << exit(FatalIOError);
        }

        // Fill in lists for this region
        fractionOfPowerFromNeutronics_.append(fractionOfPowerFromNeutronics);
        fuelFraction_.append(fuelFraction);
        const bool isFuelTemperatureFieldFromFMU(dict.found("TFuelNameFromFMU"));
        const bool isCladTemperatureFieldFromFMU(dict.found("TCladNameFromFMU"));
        const bool isHeatFluxInput(dict.found("heatFluxNameFromFMU"));
        const bool isRhoCpdTdtInput(dict.found("rhoCpdTdtNameFromFMU"));
        isFuelTemperatureFieldFromFMU_.append(isFuelTemperatureFieldFromFMU);
        isCladTemperatureFieldFromFMU_.append(isCladTemperatureFieldFromFMU);
        isHeatFluxInput_.append(isHeatFluxInput);
        isRhoCpdTdtInput_.append(isRhoCpdTdtInput);
        xPos_.append(xPos);
        yPos_.append(yPos);
        axialLoc_.append(axialLoc);
        fuelLength_.append(fuelLength);
        zMethod_.append((InterpolateTableBaseGF::interpolationMethodNames_[
            dict.getOrDefault<word>("axialPowerInterpolationMethod", "linear")
        ]));
        radialBasisFunctionMethod_.append(radialBasisFunctionMethod);

        // Method parameters, appended for every region (indexed by region),
        // used only by the regions of their method
        epsilon_.append
        (
            radialBasisFunctionMethod == "gaussian"
          ? dict.get<scalarList>("epsilon")
          : scalarList(0)
        );
        krigingType_.append(radialBasisFunctionInterpolation::spherical);
        krigingA_.append(0);
        krigingC_.append(0);
        krigingC0_.append(0);
        krigingTypeFuel_.append(radialBasisFunctionInterpolation::spherical);
        krigingAfuel_.append(0);
        krigingCfuel_.append(0);
        krigingC0fuel_.append(0);
        krigingTypeClad_.append(radialBasisFunctionInterpolation::spherical);
        krigingAclad_.append(0);
        krigingCclad_.append(0);
        krigingC0clad_.append(0);

        // Compute recommanded RBF epsilon factors for Gaussian method
        if (radialBasisFunctionMethod == "gaussian")
        {
            // Two lines that the shape parameters do not separate give
            // identical rows of the interpolation matrix (it is singular)
            const scalarList& eps(epsilon_[regioni]);
            if (eps.size() != 3)
            {
                FatalIOErrorInFunction(dict)
                    << "epsilon of region " << region << " has " << eps.size()
                    << " values: give three, for x, y and z"
                    << exit(FatalIOError);
            }
            if (min(eps) < 0)
            {
                FatalIOErrorInFunction(dict)
                    << "epsilon of region " << region << " is " << eps
                    << ": the values must not be negative"
                    << exit(FatalIOError);
            }
            // The axial locations of one line differ only in z
            if (axialLoc.size() > 1 && eps[2] <= 0)
            {
                FatalIOErrorInFunction(dict)
                    << "epsilon of region " << region << " is " << eps
                    << ": with 0 for z the axial locations of a line give "
                    << "identical samples (the interpolation matrix is "
                    << "singular): give a positive value for z"
                    << exit(FatalIOError);
            }
            for (label i = 0; i < xPos.size(); ++i)
            {
                for (label j = i + 1; j < xPos.size(); ++j)
                {
                    if
                    (
                        eps[0]*sqr(xPos[i] - xPos[j])
                      + eps[1]*sqr(yPos[i] - yPos[j]) <= 0
                    )
                    {
                        FatalIOErrorInFunction(dict)
                            << "With epsilon " << eps << " the sampling lines "
                            << i << " and " << j << " of region " << region
                            << " give identical samples (the interpolation "
                            << "matrix is singular): give a non-zero epsilon "
                            << "in the direction in which they differ"
                            << exit(FatalIOError);
                    }
                }
            }

            const scalar epsilonX(computeEspilonForRBF(xPos));
            const scalar epsilonY(computeEspilonForRBF(yPos));
            const scalar epsilonZ(computeEspilonForRBF(axialLoc));
            Info<< "Recommended RBF epsilon parameters in cellZone " << region
                << nl
                << "   Epsilon X = " << epsilonX << nl
                << "   Epsilon Y = " << epsilonY << nl
                << "   Epsilon Z = " << epsilonZ
                << endl;
            // The Gaussian interpolation does not reproduce a constant; its
            // error between the sampling points grows quickly above the
            // recommended values
            const scalarList recommended({epsilonX, epsilonY, epsilonZ});
            forAll(recommended, k)
            {
                if (recommended[k] > 0 && eps[k] > 10*recommended[k])
                {
                    WarningInFunction
                        << "epsilon of region " << region << " is " << eps
                        << ", more than 10 times the recommended value "
                        << recommended[k] << " in direction " << k << ": the "
                        << "heat flux between the sampling points can then "
                        << "be far from the values received" << endl;
                }
            }
        }
        else if (radialBasisFunctionMethod == "polyharmonicSpline")
        {
            // The spline adds the terms 1, x, y and z, so that its matrix is
            // singular when the sampling points lie in one plane: pins on
            // one line in x-y (or a single pin)
            vector mean(Zero);
            label nPoints(0);
            forAll(xPos, i)
            {
                forAll(axialLoc, k)
                {
                    mean += vector(xPos[i], yPos[i], axialLoc[k]);
                    ++nPoints;
                }
            }
            mean /= max(nPoints, 1);
            symmTensor S(Zero);
            forAll(xPos, i)
            {
                forAll(axialLoc, k)
                {
                    S += sqr(vector(xPos[i], yPos[i], axialLoc[k]) - mean);
                }
            }
            const scalar scale(tr(S)/3);
            if (nPoints < 4 || scale <= 0 || det(S) <= 1e-10*pow3(scale))
            {
                FatalIOErrorInFunction(dict)
                    << "The sampling points of region " << region << " lie "
                    << "in one plane (pins on one line in x-y, or a single "
                    << "pin): the polyharmonic spline "
                    << "adds the terms 1, x, y and z and its matrix is "
                    << "singular. Use the Gaussian interpolation or kriging"
                    << exit(FatalIOError);
            }
        }
        else if (radialBasisFunctionMethod == "kriging")
        {
            readKrigingOptions
            (
                dict.subDict("krigingOptions"),
                krigingType_[regioni],
                krigingA_[regioni],
                krigingC_[regioni],
                krigingC0_[regioni]
            );

            if (isFuelTemperatureFieldFromFMU)
            {
                readKrigingOptions
                (
                    dict.subDict("krigingOptionsFuel"),
                    krigingTypeFuel_[regioni],
                    krigingAfuel_[regioni],
                    krigingCfuel_[regioni],
                    krigingC0fuel_[regioni]
                );
            }
            if (isCladTemperatureFieldFromFMU)
            {
                readKrigingOptions
                (
                    dict.subDict("krigingOptionsClad"),
                    krigingTypeClad_[regioni],
                    krigingAclad_[regioni],
                    krigingCclad_[regioni],
                    krigingC0clad_[regioni]
                );
            }
        }

        //  Add to regionIndexToRegionName_ mapping
        regionIndexToRegionName_.append(region);

        // Set default values from phaseProperties
        const word axialLocNameToFMU(dict.get<word>("axialLocationsNameToFMU"));
        const wordList avgPowerDensityNameToFMU(dict.get<wordList>("avgPowerDensityNameToFMU"));
        const wordList axialProfilePowerDensityNameToFMU(dict.get<wordList>("axialProfilePowerDensityNameToFMU"));
        const wordList TstructNameToFMU(dict.getOrDefault<wordList>("TstructNameToFMU", {}));
        const wordList TfluidNameToFMU(dict.getOrDefault<wordList>("TfluidNameToFMU", {}));
        const wordList htcNameToFMU(dict.getOrDefault<wordList>("htcNameToFMU", {}));
        const wordList TFuelNameFromFMU
        (
            isFuelTemperatureFieldFromFMU
                ? dict.get<wordList>("TFuelNameFromFMU")
                : wordList(0)
        );
        const wordList TCladNameFromFMU
        (
            isCladTemperatureFieldFromFMU
                ? dict.get<wordList>("TCladNameFromFMU")
                : wordList(0)
        );
        wordList heatFluxNameFromFMU(0);
        wordList rhoCpdTdtNameFromFMU(0);

        // Power density sent to the FMU: the power of the pins per unit
        // volume of fuel
        const scalar initPowerDensityFromDict
        (
            dict.get<scalar>("cellPowerDensity")*fractionOfPowerFromNeutronics
           /max(fuelFraction, SMALL)
        );
        const scalar initTemperatureFromDict(dict.get<scalar>("initTstruct"));
        relaxationFactorTfluid_.append(dict.getOrDefault<scalar>("relaxationFactorTfluid", 1.0));
        relaxationFactorTstruct_.append(dict.getOrDefault<scalar>("relaxationFactorTstruct", 1.0));
        relaxationFactorProfilePowerDensity_.append(dict.getOrDefault<scalar>("relaxationFactorPowerDensity", 1.0));
        relaxationFactorHtc_.append(dict.getOrDefault<scalar>("relaxationFactorHtc", 1.0));

        // Init old value lists for relaxation
        List<List<scalar>> oldTfluidTemp_(0);
        List<List<scalar>> oldTstructTemp_(0);
        List<List<scalar>> oldProfilePowerDensityTemp_(0);
        List<List<scalar>> oldHtcTemp_(0);
        // The values last sent are read from uniform/fmiState at a restart,
        // so that the relaxation continues from them
        const scalar samplingLength(axialLoc.last() - axialLoc.first());
        const scalarList initT(axialLoc.size(), initTemperatureFromDict);
        const scalarList initProfile
        (
            axialLoc.size(), samplingLength > 0 ? 1/samplingLength : 1.0
        );
        const scalarList initHtc(axialLoc.size(), 0.0);
        forAll(avgPowerDensityNameToFMU, nameI)
        {
            oldTfluidTemp_.append
            (
                TfluidNameToFMU.empty() ? initT
              : fmiState_.getOrDefault<scalarList>(TfluidNameToFMU[nameI], initT)
            );
            oldTstructTemp_.append
            (
                TstructNameToFMU.empty() ? initT
              : fmiState_.getOrDefault<scalarList>(TstructNameToFMU[nameI], initT)
            );
            oldProfilePowerDensityTemp_.append
            (
                fmiState_.getOrDefault<scalarList>
                (
                    axialProfilePowerDensityNameToFMU[nameI], initProfile
                )
            );
            oldHtcTemp_.append
            (
                htcNameToFMU.empty() ? initHtc
              : fmiState_.getOrDefault<scalarList>(htcNameToFMU[nameI], initHtc)
            );
        }
        oldTfluid_.append(oldTfluidTemp_);
        oldTstruct_.append(oldTstructTemp_);
        oldProfilePowerDensity_.append(oldProfilePowerDensityTemp_);
        oldHtc_.append(oldHtcTemp_);
        currentTfluid_.append(oldTfluidTemp_);
        currentTstruct_.append(oldTstructTemp_);
        currentProfilePowerDensity_.append(oldProfilePowerDensityTemp_);
        currentHtc_.append(oldHtcTemp_);
        relaxTimeIndex_.append(runTime.timeIndex());

        scalar initHeatFluxFromDict(0);
        scalar initRhoCpdTdtFromDict(0);

        if (isHeatFluxInput)
        {
            heatFluxNameFromFMU = dict.get<wordList>("heatFluxNameFromFMU");
            initHeatFluxFromDict = dict.get<scalar>("initHeatFlux");
        }
        if (isRhoCpdTdtInput)
        {
            rhoCpdTdtNameFromFMU = dict.get<wordList>("rhoCpdTdtNameFromFMU");
            initRhoCpdTdtFromDict = dict.get<scalar>("initRhoCpdTdt");
        }

        // Initialize structure temperatures not read from the start time
        forAll(regionCells, i)
        {
            const label celli(regionCells[i]);
            if (!TfavRead)
            {
                Tfav_[celli] = initTemperatureFromDict;
            }
            if (!TcavRead)
            {
                Tcav_[celli] = initTemperatureFromDict;
            }
            if (!TsurfaceRead)
            {
                Tsurface_[celli] = initTemperatureFromDict;
            }
        }

        // Check lengths of FMI port lists
        {
            const label nx(xPos.size());

            if (nx != avgPowerDensityNameToFMU.size())
            {
                FatalErrorInFunction
                    << "xPos and avgPowerDensityNameToFMU list lengths are "
                    << "different in region " << region
                    << exit(FatalError);
            }
            if (nx != axialProfilePowerDensityNameToFMU.size())
            {
                FatalErrorInFunction
                    << "xPos and axialProfilePowerDensityNameToFMU list lengths are "
                    << "different in region " << region
                    << exit(FatalError);
            }
            if (!TstructNameToFMU.empty() && nx != TstructNameToFMU.size())
            {
                FatalErrorInFunction
                    << "xPos and TstructNameToFMU list lengths are different in "
                    << "region " << region
                    << exit(FatalError);
            }
            if (!TfluidNameToFMU.empty() && nx != TfluidNameToFMU.size())
            {
                FatalErrorInFunction
                    << "xPos and TfluidNameToFMU list lengths are different in "
                    << "region " << region
                    << exit(FatalError);
            }
            if (!htcNameToFMU.empty() && nx != htcNameToFMU.size())
            {
                FatalErrorInFunction
                    << "xPos and htcNameToFMU list lengths are different in "
                    << "region " << region
                    << exit(FatalError);
            }
            if (isHeatFluxInput && nx != heatFluxNameFromFMU.size())
            {
                FatalErrorInFunction
                    << "xPos and heatFluxNameFromFMU list lengths are different "
                    << "in region " << region
                    << exit(FatalError);
            }
            if (isRhoCpdTdtInput && nx != rhoCpdTdtNameFromFMU.size())
            {
                FatalErrorInFunction
                    << "xPos and rhoCpdTdtNameFromFMU list lengths are different "
                    << "in region " << region
                    << exit(FatalError);
            }
            if (isFuelTemperatureFieldFromFMU && nx != TFuelNameFromFMU.size())
            {
                FatalErrorInFunction
                    << "xPos and TFuelNameFromFMU list lengths are different "
                    << "in region " << region
                    << exit(FatalError);
            }
            if (isCladTemperatureFieldFromFMU && nx != TCladNameFromFMU.size())
            {
                FatalErrorInFunction
                    << "xPos and TCladNameFromFMU list lengths are different "
                    << "in region " << region
                    << exit(FatalError);
            }
        }

        // Axial location
        word axialLocStringified(Foam::listConversion::stringify<scalar>(axialLoc));
        data.storeObj
        (
            axialLocStringified,
            axialLocNameToFMU,
            commDataLayer::causality::out
        );

        // The initialization needs to be improved, not clean enough, need the
        // full distribution for each pin
        Info<< "nuclearFuelFMU region " << region << endl;
        forAll(avgPowerDensityNameToFMU, nameI)
        {
            Info<< "    " << xPos[nameI] << " " << yPos[nameI] << " : "
                << avgPowerDensityNameToFMU[nameI] << " "
                << axialProfilePowerDensityNameToFMU[nameI] << " ";
                // << TstructNameToFMU[nameI] << " "
                if (!heatFluxNameFromFMU.empty())
                {
                    Info<< heatFluxNameFromFMU[nameI] << " ";
                }
                if (!rhoCpdTdtNameFromFMU.empty())
                {
                    Info<< rhoCpdTdtNameFromFMU[nameI] << " ";
                }
                if (!TstructNameToFMU.empty())
                {
                    Info<< TstructNameToFMU[nameI] << " ";
                }
                if (!TfluidNameToFMU.empty())
                {
                    Info<< TfluidNameToFMU[nameI] << " ";
                }
                if (!htcNameToFMU.empty())
                {
                    Info<< htcNameToFMU[nameI] << " ";
                }
                if (isFuelTemperatureFieldFromFMU)
                {
                    Info<< TFuelNameFromFMU[nameI] << " ";
                }
                if (isCladTemperatureFieldFromFMU)
                {
                    Info<< TCladNameFromFMU[nameI];
                }
                Info<< endl;

            // Average power density
            data.storeObj
            (
                fmiState_.getOrDefault<scalar>
                (
                    avgPowerDensityNameToFMU[nameI], initPowerDensityFromDict
                ),
                avgPowerDensityNameToFMU[nameI],
                commDataLayer::causality::out
            );

            // Axial distribution of power density
            scalarList initPowerDensity
            (
                fmiState_.getOrDefault<scalarList>
                (
                    axialProfilePowerDensityNameToFMU[nameI],
                    oldProfilePowerDensityTemp_[nameI]
                    // scalarList(axialLoc.size(), 1.0)
                )
            );
            data.storeObj
            (
                Foam::listConversion::stringify(initPowerDensity),
                axialProfilePowerDensityNameToFMU[nameI],
                commDataLayer::causality::out
            );

            // Temperature
            if (!TstructNameToFMU.empty())
            {
                scalarList initTstruct
                (
                    fmiState_.getOrDefault<scalarList>
                    (
                        TstructNameToFMU[nameI],
                        oldTstructTemp_[nameI]
                        // scalarList(axialLoc.size(), initTemperatureFromDict)
                    )
                );
                data.storeObj
                (
                    // initTstruct,
                    Foam::listConversion::stringify(initTstruct),
                    TstructNameToFMU[nameI],
                    commDataLayer::causality::out
                );
            }
            if (!TfluidNameToFMU.empty())
            {
                scalarList initTfluid
                (
                    fmiState_.getOrDefault<scalarList>
                    (
                        TfluidNameToFMU[nameI],
                        oldTfluidTemp_[nameI]
                        // scalarList(axialLoc.size(), initTemperatureFromDict)
                    )
                );
                data.storeObj
                (
                    Foam::listConversion::stringify(initTfluid),
                    TfluidNameToFMU[nameI],
                    commDataLayer::causality::out
                );
            }
            if (!htcNameToFMU.empty())
            {
                scalarList initHtc
                (
                    fmiState_.getOrDefault<scalarList>
                    (
                        htcNameToFMU[nameI],
                        oldHtcTemp_[nameI]
                        // scalarList(axialLoc.size(), 0.0)
                    )
                );
                data.storeObj
                (
                    Foam::listConversion::stringify(initHtc),
                    htcNameToFMU[nameI],
                    commDataLayer::causality::out
                );
            }

            if (isFuelTemperatureFieldFromFMU)
            {
                // Fuel temperature
                scalarList initTFuel
                (
                    fmiState_.getOrDefault<scalarList>
                    (
                        TFuelNameFromFMU[nameI],
                        scalarList(axialLoc.size(), initTemperatureFromDict)
                    )
                );
                data.storeObj
                (
                    Foam::listConversion::stringify(initTFuel),
                    TFuelNameFromFMU[nameI],
                    commDataLayer::causality::in
                );
            }
            if (isCladTemperatureFieldFromFMU)
            {
                // Cladding temperature
                scalarList initTClad
                (
                    fmiState_.getOrDefault<scalarList>
                    (
                        TCladNameFromFMU[nameI],
                        scalarList(axialLoc.size(), initTemperatureFromDict)
                    )
                );
                data.storeObj
                (
                    Foam::listConversion::stringify(initTClad),
                    TCladNameFromFMU[nameI],
                    commDataLayer::causality::in
                );
            }

            // Heat flux
            if (isHeatFluxInput)
            {
                scalarList initHeatFlux
                (
                    fmiState_.getOrDefault<scalarList>
                    (
                        heatFluxNameFromFMU[nameI],
                        scalarList(axialLoc.size(), initHeatFluxFromDict)
                    )
                );
                data.storeObj
                (
                    Foam::listConversion::stringify(initHeatFlux),
                    heatFluxNameFromFMU[nameI],
                    commDataLayer::causality::in
                );
            }
            if (isRhoCpdTdtInput)
            {
                scalarList initRhoCpdTdt
                (
                    fmiState_.getOrDefault<scalarList>
                    (
                        rhoCpdTdtNameFromFMU[nameI],
                        scalarList(axialLoc.size(), initRhoCpdTdtFromDict)
                    )
                );
                data.storeObj
                (
                    Foam::listConversion::stringify(initRhoCpdTdt),
                    rhoCpdTdtNameFromFMU[nameI],
                    commDataLayer::causality::in
                );
            }
        }
        Info<< endl;
    }

    Tfav_.correctBoundaryConditions();
    Tcav_.correctBoundaryConditions();
    Tsurface_.correctBoundaryConditions();
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::powerModels::nuclearFuelFMU::~nuclearFuelFMU()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::powerModels::nuclearFuelFMU::correct
(
    const volScalarField& HTSum,  // == SUM_j [htc_j*T_j*frac_j]
    const volScalarField& HSum    // == SUM_j [htc_j*frac_j]
)
{
    //  Power off: the power density of the neutronics is zeroed, as in the
    //  other power models; the FMUs then receive a zero power density
    forAll(this->toc(), regioni)
    {
        if
        (
            powerOffCriterionModelPtr_.set(regioni)
         && powerOffCriterionModelPtr_[regioni].powerOffCriterion()
        )
        {
            const labelList& regionCells
            (
                structure_.cellLists()[this->toc()[regioni]]
            );
            forAll(regionCells, j)
            {
                structure_.powerDensityNeutronics()[regionCells[j]] = 0.0;
            }
        }
    }

    forAll(this->toc(), regioni)
    {
        // Update surface temperature from FMU using heat flux from FMUs
        correctHeatFluxInputsFromFMUs(HTSum, HSum, regioni);

        // Update surface temperature and power density sample lines for FMUs
        correctInputsForFMUs(HTSum, HSum, regioni);

        if (mesh_.time().writeTime())
        {
            fmiState_.set(this->toc()[regioni], axialLoc_[regioni]);
        }
    }
}

void Foam::powerModels::nuclearFuelFMU::correctHeatFluxInputsFromFMUs
(
    const volScalarField& HTSum,  // == SUM_j [htc_j*T_j*frac_j]
    const volScalarField& HSum,   // == SUM_j [htc_j*frac_j]
    const label regioni
)
{
    // Communicating with the FMU, extract default values stored in
    // commDataLayer
    const Time& runTime = this->db().time();
    commDataLayer& data = commDataLayer::New(runTime);

    // Volume of the cells
    const scalarList& V(mesh_.V());

    // Get dict in the cellZone power model
    word region(this->toc()[regioni]);
    const labelList& regionCells(structure_.cellLists()[region]);
    const dictionary& dict(this->subDict(region));

    const bool isHeatFluxInput(isHeatFluxInput_[regioni]);
    const bool isRhoCpdTdtInput(isRhoCpdTdtInput_[regioni]);
    const bool isFuelTemperatureFieldFromFMU(isFuelTemperatureFieldFromFMU_[regioni]);
    const bool isCladTemperatureFieldFromFMU(isCladTemperatureFieldFromFMU_[regioni]);
    const word radialBasisFunctionMethod(radialBasisFunctionMethod_[regioni]);

    const scalarField axialLoc(axialLoc_[regioni]);

    // Get field name for heat flux reconstruction
    wordList heatFluxFieldNameFromFMU(0);
    wordList rhoCpdTdtFieldNameFromFMU(0);
    if (isHeatFluxInput)
    {
        heatFluxFieldNameFromFMU = dict.get<wordList>("heatFluxNameFromFMU");
    }
    if (isRhoCpdTdtInput)
    {
        rhoCpdTdtFieldNameFromFMU = dict.get<wordList>("rhoCpdTdtNameFromFMU");
    }

    // Get field name for the fuel pin temperature (how to generalize it for
    // pebble bed?)
    wordList TFuelFieldNameFromFMU(0);
    wordList TCladFieldNameFromFMU(0);
    if (isFuelTemperatureFieldFromFMU)
    {
        TFuelFieldNameFromFMU = dict.get<wordList>("TFuelNameFromFMU");
    }
    if (isCladTemperatureFieldFromFMU)
    {
        TCladFieldNameFromFMU = dict.get<wordList>("TCladNameFromFMU");
    }

    // List of positions and values for the interpolation algorithm
    const label nFMIports(max(heatFluxFieldNameFromFMU.size(), rhoCpdTdtFieldNameFromFMU.size()));
    const label nAxialLoc(axialLoc.size());
    scalarList xPosList(nFMIports * nAxialLoc);
    scalarList yPosList(nFMIports * nAxialLoc);
    scalarList zPosList(nFMIports * nAxialLoc);
    scalarList heatFluxFieldFromFMUList(nFMIports * nAxialLoc);
    scalarList rhoCpdTdtFieldFromFMUList(nFMIports * nAxialLoc);
    // scalarList totalPowerNormalizedFieldFromFMUList
    // (
    //     isHeatFluxInput && isRhoCpdTdtInput
    //         ? nFMIports * nAxialLoc
    //         : 0,
    //     0.0
    // );
    scalarList TFuelFieldFromFMUList(nFMIports * nAxialLoc);
    scalarList TCladFieldFromFMUList(nFMIports * nAxialLoc);

    // Extract x, y, z, heat flux (or enthalpy) into list
    // forAll(heatFluxFieldNameFromFMU, nameI)
    for (label nameI=0; nameI < nFMIports; nameI++)
    {
        const scalar& xPos(xPos_[regioni][nameI]);
        const scalar& yPos(yPos_[regioni][nameI]);

        // x, y, z positions
        forAll(axialLoc, locI)
        {
            xPosList[nAxialLoc * nameI + locI] = xPos;
            yPosList[nAxialLoc * nameI + locI] = yPos;
            zPosList[nAxialLoc * nameI + locI] = axialLoc[locI];
        }

        // Extract heat flux or enthalpy
        word& heatFluxFieldFromFMU = data.getObj<word>
        (
            !heatFluxFieldNameFromFMU.empty()
                ? heatFluxFieldNameFromFMU[nameI]
                : rhoCpdTdtFieldNameFromFMU[nameI],
            commDataLayer::causality::in
        );
        word& rhoCpdTdtFieldFromFMU = data.getObj<word>
        (
            !rhoCpdTdtFieldNameFromFMU.empty()
                ? rhoCpdTdtFieldNameFromFMU[nameI]
                : heatFluxFieldNameFromFMU[nameI],
            commDataLayer::causality::in
        );

        // Dirty way but needs to be instantiated
        // To avoid errors, give the FMI from heat flux, but is is 'fine'
        // because the value is never used
        word& TFuelFieldFromFMU = data.getObj<word>
        (
            isFuelTemperatureFieldFromFMU
                ? TFuelFieldNameFromFMU[nameI]
                : (
                    !heatFluxFieldNameFromFMU.empty()
                        ? heatFluxFieldNameFromFMU[nameI]
                        : rhoCpdTdtFieldNameFromFMU[nameI]
                ),
            commDataLayer::causality::in
        );
        word& TCladFieldFromFMU = data.getObj<word>
        (
            isCladTemperatureFieldFromFMU
                ? TCladFieldNameFromFMU[nameI]
                : (
                    !heatFluxFieldNameFromFMU.empty()
                        ? heatFluxFieldNameFromFMU[nameI]
                        : rhoCpdTdtFieldNameFromFMU[nameI]
                ),
            commDataLayer::causality::in
        );

        // Split string to list of scalar
        word value;
        scalarList heatFluxFieldFromFMUListTemp(0);
        scalarList rhoCpdTdtFieldFromFMUListTemp(0);
        scalarList TFuelFieldFromFMUListTemp(0);
        scalarList TCladFieldFromFMUListTemp(0);

        if (isHeatFluxInput)
        {
            std::stringstream ssHeatFlux(heatFluxFieldFromFMU);
            while (getline(ssHeatFlux, value, ' '))
            {
                heatFluxFieldFromFMUListTemp.append(std::stod(value));
            }
        }
        if (isRhoCpdTdtInput)
        {
            std::stringstream ssRhoCpdTdt(rhoCpdTdtFieldFromFMU);
            while (getline(ssRhoCpdTdt, value, ' '))
            {
                rhoCpdTdtFieldFromFMUListTemp.append(std::stod(value));
            }
        }
        if (isFuelTemperatureFieldFromFMU)
        {
            std::stringstream ssTFuel(TFuelFieldFromFMU);
            while (getline(ssTFuel, value, ' '))
            {
                TFuelFieldFromFMUListTemp.append(std::stod(value));
            }
        }
        if (isCladTemperatureFieldFromFMU)
        {
            std::stringstream ssTClad(TCladFieldFromFMU);
            while (getline(ssTClad, value, ' '))
            {
                TCladFieldFromFMUListTemp.append(std::stod(value));
            }
        }

        // Fill the lists: one value (uniform along the line) or one per
        // axial location, for each input given
        auto fillList = [&]
        (
            const scalarList& received,
            scalarList& samples,
            const word& portName
        )
        {
            if (received.size() == 1)
            {
                forAll(axialLoc, locI)
                {
                    samples[nAxialLoc*nameI + locI] = received[0];
                }
            }
            else if (received.size() == nAxialLoc)
            {
                forAll(axialLoc, locI)
                {
                    samples[nAxialLoc*nameI + locI] = received[locI];
                }
            }
            else
            {
                FatalErrorInFunction
                    << "FMI port " << portName << " of region " << region
                    << " gives " << received.size() << " values: give 1 or "
                    << "one per axial location (" << nAxialLoc << ")"
                    << exit(FatalError);
            }
        };

        if (isHeatFluxInput)
        {
            fillList
            (
                heatFluxFieldFromFMUListTemp,
                heatFluxFieldFromFMUList,
                heatFluxFieldNameFromFMU[nameI]
            );
        }
        if (isRhoCpdTdtInput)
        {
            fillList
            (
                rhoCpdTdtFieldFromFMUListTemp,
                rhoCpdTdtFieldFromFMUList,
                rhoCpdTdtFieldNameFromFMU[nameI]
            );
        }
        if (isFuelTemperatureFieldFromFMU)
        {
            fillList
            (
                TFuelFieldFromFMUListTemp,
                TFuelFieldFromFMUList,
                TFuelFieldNameFromFMU[nameI]
            );
        }
        if (isCladTemperatureFieldFromFMU)
        {
            fillList
            (
                TCladFieldFromFMUListTemp,
                TCladFieldFromFMUList,
                TCladFieldNameFromFMU[nameI]
            );
        }

        if (mesh_.time().writeTime()) // This .write() is slowing down the code (x20)!
        {
            if (isHeatFluxInput)
            {
                fmiState_.set
                (
                    heatFluxFieldNameFromFMU[nameI], heatFluxFieldFromFMUListTemp
                );
            }
            if (isRhoCpdTdtInput)
            {
                fmiState_.set
                (
                    rhoCpdTdtFieldNameFromFMU[nameI], rhoCpdTdtFieldFromFMUListTemp
                );
            }
            if (isFuelTemperatureFieldFromFMU)
            {
                fmiState_.set
                (
                    TFuelFieldNameFromFMU[nameI], TFuelFieldFromFMUListTemp
                );
            }
            if (isCladTemperatureFieldFromFMU)
            {
                fmiState_.set
                (
                    TCladFieldNameFromFMU[nameI], TCladFieldFromFMUListTemp
                );
            }
        }
    }


    // Compute total neutronics power in cellZone
    scalar totalPowerNeutronics(0);
    scalar Vtot(0);
    Info<< "fractionOfPowerFromNeutronics = " << fractionOfPowerFromNeutronics_[regioni]
        << "; "
        << "fuelFraction = " << fuelFraction_[regioni]
        << endl;
    forAll(regionCells, i)
    {
        const label celli(regionCells[i]);

        // Power per unit cell volume (cellPowerDensity)
        const scalar powerDensity
        (
            fractionOfPowerFromNeutronics_[regioni]
          * structure_.powerDensityNeutronics()[celli]
        );

        totalPowerNeutronics += powerDensity * V[celli];

        Vtot += V[celli];
    }

    reduce(totalPowerNeutronics, sumOp<scalar>());
    reduce(Vtot, sumOp<scalar>());

    Info<< "Computed totalPowerNeutronics " << totalPowerNeutronics << " W" << endl;


    // Generate weight for RBF (only polyharmonicSpline and gaussian)
    scalarList interpolationWeightsHeatFlux(0);
    scalarList interpolationWeightsRhoCpdTdt(0);
    // scalarList interpolationWeightsCorrectionFactor(0);
    scalarList interpolationWeightsTFuel(0);
    scalarList interpolationWeightsTClad(0);
    if (radialBasisFunctionMethod == "polyharmonicSpline")
    {
        // if (isHeatFluxInput && isRhoCpdTdtInput)
        // {
        //     if (totalPowerNeutronics > 0)
        //     {
        //         const scalar iA(dict.get<scalar>("volumetricArea"));
        //         // const scalar alpha(dict.get<scalar>("volumeFraction"));

        //         forAll(totalPowerNormalizedFieldFromFMUList, i)
        //         {
        //             if (!isFuelTemperatureFieldFromFMU || TFuelFieldFromFMUList[i] > 0)
        //             {
        //                 totalPowerNormalizedFieldFromFMUList[i] =
        //                     mag(iA * heatFluxFieldFromFMUList[i] + /*alpha **/ rhoCpdTdtFieldFromFMUList[i]);
        //                     // /
        //                     // totalPowerNeutronics;
        //             }

        //             // Clipping to avoid huge disturbances in the correction of
        //             // the heat flux and rhocpdTdt RBFs
        //             // if (totalPowerNormalizedFieldFromFMUList[i] < 0.9 || 1.1 < totalPowerNormalizedFieldFromFMUList[i])
        //             // {
        //             //     totalPowerNormalizedFieldFromFMUList[i] = 1.0;
        //             // }
        //         }

        //         interpolationWeightsCorrectionFactor = Foam::radialBasisFunctionInterpolation::solvePolyharmonicSplineIntegral
        //         (
        //             xPosList, yPosList, zPosList, totalPowerNormalizedFieldFromFMUList,
        //             // 1.0, // Total integral has been normalized so 1
        //             totalPowerNeutronics, // Total integral = total power
        //             regionCells, mesh_, invRBFintegralMatrix_[regioni]
        //         );
        //     }
        // }
        if (isHeatFluxInput)
        {
            interpolationWeightsHeatFlux = Foam::radialBasisFunctionInterpolation::solvePolyharmonicSpline
            (
                xPosList, yPosList, zPosList, heatFluxFieldFromFMUList, invRBFmatrix_[regioni]
            );
        }
        if (isRhoCpdTdtInput)
        {
            interpolationWeightsRhoCpdTdt = Foam::radialBasisFunctionInterpolation::solvePolyharmonicSpline
            (
                xPosList, yPosList, zPosList, rhoCpdTdtFieldFromFMUList, invRBFmatrix_[regioni]
            );
        }
        if (isFuelTemperatureFieldFromFMU)
        {
            interpolationWeightsTFuel = Foam::radialBasisFunctionInterpolation::solvePolyharmonicSpline
            (
                xPosList, yPosList, zPosList, TFuelFieldFromFMUList, invRBFmatrix_[regioni]
            );
        }
        if (isCladTemperatureFieldFromFMU)
        {
            interpolationWeightsTClad = Foam::radialBasisFunctionInterpolation::solvePolyharmonicSpline
            (
                xPosList, yPosList, zPosList, TCladFieldFromFMUList, invRBFmatrix_[regioni]
            );
        }
    }
    else if (radialBasisFunctionMethod == "gaussian")
    {
        if (isHeatFluxInput)
        {
            interpolationWeightsHeatFlux = Foam::radialBasisFunctionInterpolation::solveGaussianRadialBasisFunction
            (
                xPosList, yPosList, zPosList, heatFluxFieldFromFMUList, epsilon_[regioni], invRBFmatrix_[regioni]
            );
        }
        if (isRhoCpdTdtInput)
        {
            interpolationWeightsRhoCpdTdt = Foam::radialBasisFunctionInterpolation::solveGaussianRadialBasisFunction
            (
                xPosList, yPosList, zPosList, rhoCpdTdtFieldFromFMUList, epsilon_[regioni], invRBFmatrix_[regioni]
            );
        }
        if (isFuelTemperatureFieldFromFMU)
        {
            interpolationWeightsTFuel = Foam::radialBasisFunctionInterpolation::solveGaussianRadialBasisFunction
            (
                xPosList, yPosList, zPosList, TFuelFieldFromFMUList, epsilon_[regioni], invRBFmatrix_[regioni]
            );
        }
        if (isCladTemperatureFieldFromFMU)
        {
            interpolationWeightsTClad = Foam::radialBasisFunctionInterpolation::solveGaussianRadialBasisFunction
            (
                xPosList, yPosList, zPosList, TCladFieldFromFMUList, epsilon_[regioni], invRBFmatrix_[regioni]
            );
        }
    }
    else if (radialBasisFunctionMethod == "kriging")
    {
        // Compute Kriging weights once for each cell of interest, and again
        // when the mesh changes (they depend on the cell centres)
        if (mesh_.changing())
        {
            krigingWeight_[regioni].clear();
        }
        if (krigingWeight_[regioni].size() == 0)
        {
            krigingWeight_[regioni].resize(regionCells.size());

            if (isFuelTemperatureFieldFromFMU)
            {
                krigingWeightFuel_[regioni].resize(regionCells.size());
            }
            if (isCladTemperatureFieldFromFMU)
            {
                krigingWeightClad_[regioni].resize(regionCells.size());
            }

            forAll(regionCells, i)
            {
                const label celli(regionCells[i]);

                // Get cell position
                const scalar xCell(mesh_.C().internalField()[celli].x());
                const scalar yCell(mesh_.C().internalField()[celli].y());
                const scalar zCell(mesh_.C().internalField()[celli].z());

                krigingWeight_[regioni][i] = Foam::radialBasisFunctionInterpolation::solveKriging
                (
                    xPosList, yPosList, zPosList,
                    krigingType_[regioni],
                    krigingA_[regioni], krigingC_[regioni], krigingC0_[regioni],
                    xCell, yCell, zCell,
                    invRBFmatrix_[regioni]
                );

                if (isFuelTemperatureFieldFromFMU)
                {
                    krigingWeightFuel_[regioni][i] = Foam::radialBasisFunctionInterpolation::solveKriging
                    (
                        xPosList, yPosList, zPosList,
                        krigingTypeFuel_[regioni],
                        krigingAfuel_[regioni], krigingCfuel_[regioni], krigingC0fuel_[regioni],
                        xCell, yCell, zCell,
                        invRBFmatrixFuel_[regioni]
                    );
                }
                if (isCladTemperatureFieldFromFMU)
                {
                    krigingWeightClad_[regioni][i] = Foam::radialBasisFunctionInterpolation::solveKriging
                    (
                        xPosList, yPosList, zPosList,
                        krigingTypeClad_[regioni],
                        krigingAclad_[regioni], krigingCclad_[regioni], krigingC0clad_[regioni],
                        xCell, yCell, zCell,
                        invRBFmatrixClad_[regioni]
                    );
                }
            }
        }
    }
    else
    {
        FatalErrorInFunction
            << radialBasisFunctionMethod << " is an incorrect "
            << "radial basis function method provided in region " << region
            << ". Available methods: polyharmonicSpline, gaussian, kriging"
            << exit(FatalError);
    }

    scalar totalPowerFromHeatFlux(0), totalPowerEnthalpy(0);
    // Cells where the surface temperature is limited, and the extremes
    label nTsurfaceLow(0), nTsurfaceHigh(0);
    scalar TsurfaceMin(GREAT), TsurfaceMax(-GREAT);

    // Update all Tsurface cells in the region using heat flux interpolated
    forAll(regionCells, i)
    {
        const label celli(regionCells[i]);

        // Get coolant temperature
        const scalar HSumi(HSum[celli]);
        if (HSumi == 0)
        {
            FatalErrorInFunction
                << "No heat transfer model provided in region " << region
                << " (see phaseProperties.physicsModels.heatTransferModels)"
                << exit(FatalError);
        }
        const scalar Tcool(HTSum[celli] / max(HSumi, SMALL));

        // Get cell position
        const scalar xCell(mesh_.C().internalField()[celli].x());
        const scalar yCell(mesh_.C().internalField()[celli].y());
        const scalar zCell(mesh_.C().internalField()[celli].z());

        // Interpolate heat flux at x, y, z position
        scalar interpolatedValueHeatFlux(0);
        scalar interpolatedValueRhoCpdTdt(0);
        // scalar interpolatedValueTotalPower(1);
        scalar interpolatedValueTFuel(0);
        scalar interpolatedValueTClad(0);
        if (radialBasisFunctionMethod == "polyharmonicSpline")
        {
            if (isHeatFluxInput)
            {
                interpolatedValueHeatFlux = Foam::radialBasisFunctionInterpolation::polyharmonicSpline
                (
                    interpolationWeightsHeatFlux, xPosList, yPosList, zPosList,
                    xCell, yCell, zCell
                );
            }
            if (isRhoCpdTdtInput)
            {
                interpolatedValueRhoCpdTdt = Foam::radialBasisFunctionInterpolation::polyharmonicSpline
                (
                    interpolationWeightsRhoCpdTdt, xPosList, yPosList, zPosList,
                    xCell, yCell, zCell
                );
            }
            // if (isHeatFluxInput && isRhoCpdTdtInput && totalPowerNeutronics > 0)
            // {
            //     interpolatedValueTotalPower = Foam::radialBasisFunctionInterpolation::polyharmonicSplineIntegral
            //     (
            //         interpolationWeightsCorrectionFactor, xPosList, yPosList, zPosList,
            //         xCell, yCell, zCell
            //     );

            //     // if (interpolatedValueTotalPower > 0)
            //     // {
            //         const scalar k
            //         (
            //             interpolatedValueTotalPower
            //             /
            //             (iA_[celli] * interpolatedValueHeatFlux + interpolatedValueRhoCpdTdt)
            //         );


            //         if (0.5 < k && k < 1.5)
            //         {
            //             Info<< k << endl;
            //             interpolatedValueHeatFlux *= k;
            //             interpolatedValueRhoCpdTdt *= k;
            //         }
            //         else
            //         {
            //             interpolatedValueHeatFlux = 0.0;
            //             interpolatedValueRhoCpdTdt = 0.0;
            //         }
            //     // }
            // }

            if (isFuelTemperatureFieldFromFMU)
            {
                interpolatedValueTFuel = Foam::radialBasisFunctionInterpolation::polyharmonicSpline
                (
                    interpolationWeightsTFuel, xPosList, yPosList, zPosList,
                    xCell, yCell, zCell
                );
            }
            if (isCladTemperatureFieldFromFMU)
            {
                interpolatedValueTClad = Foam::radialBasisFunctionInterpolation::polyharmonicSpline
                (
                    interpolationWeightsTClad, xPosList, yPosList, zPosList,
                    xCell, yCell, zCell
                );
            }
        }
        else if (radialBasisFunctionMethod == "gaussian")
        {
            if (isHeatFluxInput)
            {
                interpolatedValueHeatFlux = Foam::radialBasisFunctionInterpolation::gaussianRadialBasisFunction
                (
                    interpolationWeightsHeatFlux, xPosList, yPosList, zPosList,
                    xCell, yCell, zCell,
                    epsilon_[regioni]
                );
            }
            if (isRhoCpdTdtInput)
            {
                interpolatedValueRhoCpdTdt = Foam::radialBasisFunctionInterpolation::gaussianRadialBasisFunction
                (
                    interpolationWeightsRhoCpdTdt, xPosList, yPosList, zPosList,
                    xCell, yCell, zCell,
                    epsilon_[regioni]
                );
            }

            if (isFuelTemperatureFieldFromFMU)
            {
                interpolatedValueTFuel = Foam::radialBasisFunctionInterpolation::gaussianRadialBasisFunction
                (
                    interpolationWeightsTFuel, xPosList, yPosList, zPosList,
                    xCell, yCell, zCell,
                    epsilon_[regioni]
                );
            }
            if (isCladTemperatureFieldFromFMU)
            {
                interpolatedValueTClad = Foam::radialBasisFunctionInterpolation::gaussianRadialBasisFunction
                (
                    interpolationWeightsTClad, xPosList, yPosList, zPosList,
                    xCell, yCell, zCell,
                    epsilon_[regioni]
                );
            }
        }
        else if (radialBasisFunctionMethod == "kriging")
        {
            if (isHeatFluxInput)
            {
                interpolatedValueHeatFlux = Foam::radialBasisFunctionInterpolation::kriging
                (
                    krigingWeight_[regioni][i], heatFluxFieldFromFMUList
                );
            }
            if (isRhoCpdTdtInput)
            {
                interpolatedValueRhoCpdTdt = Foam::radialBasisFunctionInterpolation::kriging
                (
                    krigingWeight_[regioni][i], rhoCpdTdtFieldFromFMUList
                );
            }

            if (isFuelTemperatureFieldFromFMU)
            {
                interpolatedValueTFuel = Foam::radialBasisFunctionInterpolation::kriging
                (
                    krigingWeightFuel_[regioni][i], TFuelFieldFromFMUList
                );
            }
            if (isCladTemperatureFieldFromFMU)
            {
                interpolatedValueTClad = Foam::radialBasisFunctionInterpolation::kriging
                (
                    krigingWeightClad_[regioni][i], TCladFieldFromFMUList
                );
            }
        }
        // else
        // {
        //     interpolatedValue = fractionOfPowerFromNeutronics_[regioni]
        //         * structure_.powerDensityNeutronics()[celli]
        //         * alpha_[celli] / iA_[celli];
        // }
        // A singular interpolation matrix gives huge or undefined values
        if
        (
            !std::isfinite(interpolatedValueHeatFlux)
         || !std::isfinite(interpolatedValueRhoCpdTdt)
         || mag(interpolatedValueHeatFlux) > 1e20
         || mag(interpolatedValueRhoCpdTdt) > 1e20
        )
        {
            FatalErrorInFunction
                << "Interpolated heat flux " << interpolatedValueHeatFlux
                << " W/m2 and stored power " << interpolatedValueRhoCpdTdt
                << " W/m3 in cell " << celli << " of region " << region
                << ": the interpolation matrix is singular or ill-conditioned"
                << " (check the sampling positions and the method parameters)"
                << exit(FatalError);
        }

        // Power per unit cell volume (cellPowerDensity)
        const scalar powerDensity
        (
            fractionOfPowerFromNeutronics_[regioni]
          * structure_.powerDensityNeutronics()[celli]
        );

        if (isHeatFluxInput && !isRhoCpdTdtInput)
        {
            interpolatedValueRhoCpdTdt = (powerDensity - interpolatedValueHeatFlux * iA_[celli]); // / alpha_[celli];
        }
        if (isRhoCpdTdtInput && !isHeatFluxInput) // rho Cp dT/dt = interpolatedValue
        {
            interpolatedValueHeatFlux = (powerDensity - interpolatedValueRhoCpdTdt /** alpha_[celli]*/) / iA_[celli];
        }

        totalPowerFromHeatFlux += interpolatedValueHeatFlux * iA_[celli] * V[celli];
        totalPowerEnthalpy += interpolatedValueRhoCpdTdt /** alpha_[celli]*/ * V[celli];

        // Correct after the summation
        if (isHeatFluxInput && isRhoCpdTdtInput)
        {
            const scalar correctionFactor
            (
                interpolationCorrectFactor_.oldTime().internalField()[celli]
            );
            interpolatedValueHeatFlux *= correctionFactor;
            interpolatedValueRhoCpdTdt *= correctionFactor;
        }

        // Update Tsurface, limited to 10 to 10000 K (one warning per zone
        // below)
        scalar TsurfaceTemp(Tcool + interpolatedValueHeatFlux / HSumi);
        if (0.0 < TsurfaceTemp && TsurfaceTemp < 10000.0)
        {
            Tsurface_[celli] = TsurfaceTemp;
        }
        else
        {
            TsurfaceMin = min(TsurfaceMin, TsurfaceTemp);
            TsurfaceMax = max(TsurfaceMax, TsurfaceTemp);
            if (TsurfaceTemp <= 0.0)
            {
                Tsurface_[celli] = 10.0;
                ++nTsurfaceLow;
            }
            else
            {
                Tsurface_[celli] = 10000.0;
                ++nTsurfaceHigh;
            }
        }

        // Update TClad and TFuel
        if (isFuelTemperatureFieldFromFMU)
        {
            Tfav_[celli] = interpolatedValueTFuel;

            // Update average fuel temperature used for coupling
            this->structureRef().TFuelAv()[celli] = Tfav_[celli];
        }
        if (isCladTemperatureFieldFromFMU)
        {
            Tcav_[celli] = interpolatedValueTClad;

            // Update average cladding temperature used for coupling
            this->structureRef().TCladAv()[celli] = Tcav_[celli];
        }
    }

    reduce(totalPowerFromHeatFlux, sumOp<scalar>());
    reduce(totalPowerEnthalpy, sumOp<scalar>());

    reduce(nTsurfaceLow, sumOp<label>());
    reduce(nTsurfaceHigh, sumOp<label>());
    reduce(TsurfaceMin, minOp<scalar>());
    reduce(TsurfaceMax, maxOp<scalar>());
    if (nTsurfaceLow + nTsurfaceHigh > 0)
    {
        WarningInFunction
            << "Surface temperature T + q''/H outside 0 to 10000 K in cellZone "
            << region << ": set to 10 K in " << nTsurfaceLow << " cells and "
            << "to 10000 K in " << nTsurfaceHigh << " cells (values from "
            << TsurfaceMin << " to " << TsurfaceMax << " K)" << endl;
    }

    if (Vtot > 0)
    {
        scalar TfuelV(0), TcladV(0);
        forAll(regionCells, i)
        {
            const label celli(regionCells[i]);
            TfuelV += Tfav_[celli]*V[celli];
            TcladV += Tcav_[celli]*V[celli];
        }
        reduce(TfuelV, sumOp<scalar>());
        reduce(TcladV, sumOp<scalar>());

        Info<< "Average temperature in cellZone " << region << ":" << nl
            << "    Tfuel avg = " << TfuelV/Vtot << " K" << nl
            << "    Tclad avg = " << TcladV/Vtot << " K" << nl
            << endl;
    }

    // The factor is uniform in the zone; processors without cells of the
    // zone take it from the others
    scalar oldCorrectionFactor
    (
        regionCells.size()
      ? interpolationCorrectFactor_.oldTime().internalField()[regionCells[0]]
      : -GREAT
    );
    reduce(oldCorrectionFactor, maxOp<scalar>());
    Info<< "Applied correction factor in cellZone " << region << ":"
        << oldCorrectionFactor << endl;
    Info<< "Integrated power in cellZone " << region << ":" << nl
        << "    " << region << ":heat flux  = " << totalPowerFromHeatFlux * oldCorrectionFactor << " W" << nl
        << "    " << region << ":rhoCpdTdt  = " << totalPowerEnthalpy * oldCorrectionFactor << " W" << nl
        << "    " << region << ":neutronics = " << totalPowerNeutronics << " W"
        << endl;

    scalar newCorrectionFactor(1.0);

    if (totalPowerFromHeatFlux + totalPowerEnthalpy != 0 && totalPowerNeutronics != 0)
    {
        newCorrectionFactor = totalPowerNeutronics / (totalPowerFromHeatFlux + totalPowerEnthalpy);
    }
    // Cancel the correction if outside range, newCorrectionFactor should always
    // be close to 1
    if (1.0/1.5 > newCorrectionFactor || newCorrectionFactor > 1.5)
    {
        newCorrectionFactor = 1.0;
        Info<< "Correction factor out of range in cellZone " << region
            << ", put to 1.0." << endl;
    }
    forAll(regionCells, i)
    {
        const label celli(regionCells[i]);

        interpolationCorrectFactor_[celli] = newCorrectionFactor;
    }

    Info<< "New correction factor in cellZone " << region << ": "
        << newCorrectionFactor
        << endl;
}


void Foam::powerModels::nuclearFuelFMU::correctInputsForFMUs
(
    const volScalarField& HTSum,  // == SUM_j [htc_j*T_j*frac_j]
    const volScalarField& HSum,   // == SUM_j [htc_j*frac_j]
    const label regioni
)
{
    // Communicating with the FMU, extract default values stored in
    // commDataLayer
    const Time& runTime = this->db().time();
    commDataLayer& data = commDataLayer::New(runTime);

    // Get dictionary of the cellZone power model
    word region(this->toc()[regioni]);
    const dictionary& dict(this->subDict(region));

    const scalarField axialLoc(axialLoc_[regioni]);
    const scalar alphaTstruct(relaxationFactorTstruct_[regioni]);
    const scalar alphaTfluid(relaxationFactorTfluid_[regioni]);
    const scalar alphaHtc(relaxationFactorHtc_[regioni]);
    const scalar alphaProfilePow(relaxationFactorProfilePowerDensity_[regioni]);

    // Update axial locations if necessary
    const word axialLocNameToFMU(dict.get<word>("axialLocationsNameToFMU"));
    word axialLocToFMUtemp(Foam::listConversion::stringify<scalar>(axialLoc));
    word& axialLocToFMU = data.getObj<word>
    (
        axialLocNameToFMU,
        commDataLayer::causality::out
    );
    axialLocToFMU = axialLocToFMUtemp;

    // Get name of the FMI ports for output to the FMUs
    const wordList avgPowerDensityNameToFMU(dict.get<wordList>("avgPowerDensityNameToFMU"));
    const wordList axialProfilePowerDensityNameToFMU(dict.get<wordList>("axialProfilePowerDensityNameToFMU"));
    const wordList TstructNameToFMU(dict.getOrDefault<wordList>("TstructNameToFMU", {}));
    const wordList TfluidNameToFMU(dict.getOrDefault<wordList>("TfluidNameToFMU", {}));
    const wordList htcNameToFMU(dict.getOrDefault<wordList>("htcNameToFMU", {}));

    // Read region values
    // const scalar& fractionOfPowerFromNeutronics(fractionOfPowerFromNeutronics_[regioni]);

    // The relaxation starts from the values sent at the last exchange with
    // the FMUs (once per time step, at its end): at the first call of a time
    // step, the values computed in the previous one become the old values
    if (runTime.timeIndex() != relaxTimeIndex_[regioni])
    {
        relaxTimeIndex_[regioni] = runTime.timeIndex();
        oldTstruct_[regioni] = currentTstruct_[regioni];
        oldTfluid_[regioni] = currentTfluid_[regioni];
        oldHtc_[regioni] = currentHtc_[regioni];
        oldProfilePowerDensity_[regioni] = currentProfilePowerDensity_[regioni];
    }

    // Values at the sampling points of all the lines (index
    // nameI*nAxialLocations + locI), each taken once, on the processor that
    // holds its cell: the structure and fluid temperatures, H, and the power
    // density of the pins per unit volume of fuel
    // (fractionOfPowerFromNeutronics x cellPowerDensity/fuelFraction)
    if (!sampleCellsFound_[regioni] || mesh_.changing())
    {
        findSamplingCells(regioni);
        sampleCellsFound_[regioni] = true;
    }
    const labelList& sampleCell(sampleCell_[regioni]);
    const labelList& sampleProc(sampleProc_[regioni]);
    scalarField TstructAll(sampleCell.size(), 0);
    scalarField TfluidAll(sampleCell.size(), 0);
    scalarField htcAll(sampleCell.size(), 0);
    scalarField profileAll(sampleCell.size(), 0);
    forAll(sampleCell, k)
    {
        if (sampleProc[k] == Pstream::myProcNo())
        {
            const label celli(sampleCell[k]);
            TstructAll[k] = Tsurface_[celli];
            TfluidAll[k] = HTSum[celli]/max(HSum[celli], SMALL);
            htcAll[k] = HSum[celli];
            profileAll[k] =
                fractionOfPowerFromNeutronics_[regioni]
               *structure_.powerDensityNeutronics()[celli]
               /max(fuelFraction_[regioni], SMALL);
        }
    }
    Pstream::listCombineReduce(TstructAll, plusEqOp<scalar>());
    Pstream::listCombineReduce(TfluidAll, plusEqOp<scalar>());
    Pstream::listCombineReduce(htcAll, plusEqOp<scalar>());
    Pstream::listCombineReduce(profileAll, plusEqOp<scalar>());

    // Loop over the fuel models
    forAll(avgPowerDensityNameToFMU, nameI)
    {

        // Create strings for list stringification
        scalarList TstructToFMUtemp(oldTstruct_[regioni][nameI]);
        scalarList TfluidToFMUtemp(oldTfluid_[regioni][nameI]);
        scalarList htcToFMUtemp(oldHtc_[regioni][nameI]);
        scalarList axialProfilePowerDensityToFMUtemp(oldProfilePowerDensity_[regioni][nameI]);

        // Values at the sampling points of this line
        const label first(nameI*axialLoc.size());
        scalarField TstructSample(SubField<scalar>(TstructAll, axialLoc.size(), first));
        scalarField TfluidSample(SubField<scalar>(TfluidAll, axialLoc.size(), first));
        scalarField htcSample(SubField<scalar>(htcAll, axialLoc.size(), first));
        scalarField profileData(SubField<scalar>(profileAll, axialLoc.size(), first));

        forAll(axialLoc, locI)
        {
            TstructToFMUtemp[locI] =
                alphaTstruct*TstructSample[locI]
              + (1.0 - alphaTstruct)*TstructToFMUtemp[locI];
            TfluidToFMUtemp[locI] =
                alphaTfluid*TfluidSample[locI]
              + (1.0 - alphaTfluid)*TfluidToFMUtemp[locI];
            htcToFMUtemp[locI] =
                alphaHtc*htcSample[locI]
              + (1.0 - alphaHtc)*htcToFMUtemp[locI];
        }

        // Rescale data
        scalarInterpolateTableGF zTable(axialLoc, profileData, zMethod_[regioni]);
        const scalar linPowerIntegral(zTable.integral(1));
        const scalar zLength(fuelLength_[regioni]);

        if (linPowerIntegral > 0.0)
        {
            // Normalization
            forAll(profileData, sampleI)
            {
                axialProfilePowerDensityToFMUtemp[sampleI] =
                    alphaProfilePow * profileData[sampleI] / linPowerIntegral
                    + (1.0 - alphaProfilePow) * axialProfilePowerDensityToFMUtemp[sampleI];
            }
        }
        else
        {
            // No power (for instance after power off): a uniform profile of
            // unit integral along the line
            const scalar L(axialLoc.last() - axialLoc.first());
            forAll(profileData, sampleI)
            {
                axialProfilePowerDensityToFMUtemp[sampleI] =
                    L > 0 ? 1/L : 1.0;
            }
            if (zeroPowerWarned_.insert(avgPowerDensityNameToFMU[nameI]))
            {
                WarningInFunction << nl
                    << "    The power density along "
                    << avgPowerDensityNameToFMU[nameI] << " is 0: a uniform "
                    << "normalised profile is sent (warned once)" << nl
                    << endl;
            }
        }


        // Extract from commDataLayer to send to FMI
        if (!TstructNameToFMU.empty())
        {
            word& TstructToFMU = data.getObj<word>
            (
                TstructNameToFMU[nameI],
                commDataLayer::causality::out
            );

            // TstructToFMU = TstructToFMUtemp;
            TstructToFMU = Foam::listConversion::stringify<scalar>
            (
                TstructToFMUtemp
            );
        }
        if (!TfluidNameToFMU.empty())
        {
            word& TfluidToFMU = data.getObj<word>
            (
                TfluidNameToFMU[nameI],
                commDataLayer::causality::out
            );

            TfluidToFMU = Foam::listConversion::stringify<scalar>
            (
                TfluidToFMUtemp
            );
        }
        if (!htcNameToFMU.empty())
        {
            word& htcToFMU = data.getObj<word>
            (
                htcNameToFMU[nameI],
                commDataLayer::causality::out
            );

            htcToFMU = Foam::listConversion::stringify<scalar>
            (
                htcToFMUtemp
            );
        }
        scalar& avgPowerDensityToFMU = data.getObj<scalar>
        (
            avgPowerDensityNameToFMU[nameI],
            commDataLayer::causality::out
        );
        word& axialProfilePowerDensityToFMU = data.getObj<word>
        (
            axialProfilePowerDensityNameToFMU[nameI],
            commDataLayer::causality::out
        );

        // Update the values in FMI to FMUs
        avgPowerDensityToFMU = linPowerIntegral / zLength; // correct
        // axialProfilePowerDensityToFMU = axialProfilePowerDensityToFMUtemp;
        axialProfilePowerDensityToFMU = Foam::listConversion::stringify<scalar>
        (
            axialProfilePowerDensityToFMUtemp
        );

        // Values of this time step, sent at its end
        currentTstruct_[regioni][nameI] = TstructToFMUtemp;
        currentTfluid_[regioni][nameI] = TfluidToFMUtemp;
        currentHtc_[regioni][nameI] = htcToFMUtemp;
        currentProfilePowerDensity_[regioni][nameI] = axialProfilePowerDensityToFMUtemp;

        //  Write FMI state
        if (mesh_.time().writeTime())
        {
            if (!TstructNameToFMU.empty())
            {
                fmiState_.set
                (
                    TstructNameToFMU[nameI],
                    TstructToFMUtemp
                );
            }
            if (!TfluidNameToFMU.empty())
            {
                fmiState_.set
                (
                    TfluidNameToFMU[nameI],
                    TfluidToFMUtemp
                );
            }
            if (!htcNameToFMU.empty())
            {
                fmiState_.set
                (
                    htcNameToFMU[nameI],
                    htcToFMUtemp
                );
            }
            fmiState_.set
            (
                avgPowerDensityNameToFMU[nameI],
                avgPowerDensityToFMU
            );
            fmiState_.set
            (
                axialProfilePowerDensityNameToFMU[nameI],
                axialProfilePowerDensityToFMUtemp
            );
        }
    }
}


void Foam::powerModels::nuclearFuelFMU::correctT(volScalarField& T) const
{
    //  Set T to surface temperature
    forAll(cellList_, i)
    {
        label celli(cellList_[i]);
        T[celli] = Tsurface_[celli];
    }
}


// * * * * * * * * * * * * * * Private Data Members * * * * * * * * * * * * * //

Foam::scalar Foam::powerModels::nuclearFuelFMU::computeEspilonForRBF
(
    const scalarList list
) const
{
    // From the distances of the positions to their nearest distinct
    // neighbour; 0 when all positions are equal (a single pin or a single
    // plane), where the epsilon of that direction is not used
    scalar average(0);
    label nDistinct(0);
    forAll(list, listI)
    {
        scalar dist(GREAT);
        forAll(list, listJ)
        {
            const scalar value(mag(list[listI] - list[listJ]));
            if (value > 0)
            {
                dist = min(value, dist);
            }
        }
        if (dist < GREAT)
        {
            average += dist;
            ++nDistinct;
        }
    }

    if (nDistinct == 0)
    {
        return 0;
    }

    return(4.0*log(1/0.97)/sqr(average/(list.size() - 1)));
}


void Foam::powerModels::nuclearFuelFMU::findSamplingCells
(
    const label regioni
)
{
    // A sampling point on a face, an edge or a vertex lies in several cells.
    // The cell taken is the one that holds the point moved by 1e-9 of the
    // size of the mesh towards (+x, +y, +z), or, when that cell is not in the
    // zone, towards the first of the other diagonal directions (in a fixed
    // order) that gives a cell of the zone. The moved point lies inside one
    // cell, so that the choice does not depend on round-off or on the
    // decomposition, and each point is taken on one processor.
    const word region(this->toc()[regioni]);
    const scalarField& axialLoc(axialLoc_[regioni]);
    const scalarList& xPos(xPos_[regioni]);
    const scalarList& yPos(yPos_[regioni]);
    const label nAxial(axialLoc.size());
    const scalar shift(1e-9*mesh_.bounds().mag());

    labelList cell(xPos.size()*nAxial, -1);
    labelList direction(cell.size(), 8);
    forAll(xPos, nameI)
    {
        forAll(axialLoc, locI)
        {
            const label k(nameI*nAxial + locI);
            const point p(xPos[nameI], yPos[nameI], axialLoc[locI]);
            for (label dir = 0; dir < 8; ++dir)
            {
                const vector s
                (
                    (dir & 1) ? -shift : shift,
                    (dir & 2) ? -shift : shift,
                    (dir & 4) ? -shift : shift
                );
                const label celli(mesh_.findCell(p + s));
                if (celli != -1 && cellToRegion_[celli] == regioni)
                {
                    cell[k] = celli;
                    direction[k] = dir;
                    break;
                }
            }
        }
    }

    // The first direction over the processors; the moved point lies in one
    // cell, so that one processor has it
    labelList firstDirection(direction);
    Pstream::listCombineReduce(firstDirection, minEqOp<label>());
    labelList proc(cell.size(), Pstream::nProcs());
    forAll(cell, k)
    {
        if (firstDirection[k] < 8 && direction[k] == firstDirection[k])
        {
            proc[k] = Pstream::myProcNo();
        }
    }
    Pstream::listCombineReduce(proc, minEqOp<label>());

    forAll(proc, k)
    {
        if (proc[k] == Pstream::nProcs())
        {
            const label nameI(k/nAxial);
            FatalErrorInFunction
                << "Sampling point "
                << point(xPos[nameI], yPos[nameI], axialLoc[k % nAxial])
                << " of region " << region << " (line " << nameI
                << ") is in no cell of the zone"
                << exit(FatalError);
        }
        if (proc[k] != Pstream::myProcNo())
        {
            cell[k] = -1;
        }
    }

    sampleCell_[regioni] = cell;
    sampleProc_[regioni] = proc;
}


void Foam::powerModels::nuclearFuelFMU::readKrigingOptions
(
    const dictionary& dict,
    radialBasisFunctionInterpolation::variogramType& type,
    scalar& a,
    scalar& c,
    scalar& c0
) const
{
    const word typeName(dict.get<word>("type"));
    if (typeName == "spherical")
    {
        type = radialBasisFunctionInterpolation::spherical;
    }
    else if (typeName == "gaussian")
    {
        type = radialBasisFunctionInterpolation::gaussian;
    }
    else if (typeName == "exponential")
    {
        type = radialBasisFunctionInterpolation::exponential;
    }
    else
    {
        FatalIOErrorInFunction(dict)
            << "Unknown kriging type " << typeName
            << ": give spherical, gaussian or exponential"
            << exit(FatalIOError);
    }
    a = dict.get<scalar>("a");
    c = dict.get<scalar>("c");
    c0 = dict.get<scalar>("c0");
}

#endif

// ************************************************************************* //
