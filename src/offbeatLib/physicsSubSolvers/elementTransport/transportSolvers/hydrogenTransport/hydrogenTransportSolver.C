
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

#include "hydrogenTransportSolver.H"
#include "hydrogenTransportFvPatchScalarField.H"
#include "zeroGradientFvPatchFields.H"
#include "calculatedFvPatchFields.H"
#include "HashSet.H"
#include "syncTools.H"
// #include "HSolverOneTSS.H"


// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{

defineTypeNameAndDebug(hydrogenTransportSolver, 0);

// * * * * * * * * * * * * * Static Member Functions * * * * * * * * * * * * //


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::hydrogenTransportSolver::initConcentrations()
{
    scalarField& Css = Css_.primitiveFieldRef();
    scalarField& Cpp = Cpp_.primitiveFieldRef();
    const scalarField& Ctot = Ctot_.primitiveField();
    const scalarField& TSSd = TSSd_.primitiveField();

    // Hydrogen above TSSd starts as hydrides
    forAll(initCells_, i)
    {
        const label cellI = initCells_[i];

        Css[cellI] = min(Ctot[cellI], TSSd[cellI]);
        Cpp[cellI] = Ctot[cellI] - Css[cellI];
    }

    // The Css boundary conditions need phiH: the solver updates them
    Cpp_.correctBoundaryConditions();

    // The first time step starts from the split values
    Css_.oldTime() == Css_;
    Cpp_.oldTime() == Cpp_;

    Info<< "Hydrogen: Css and Cpp initialised from Ctot with "
        << "Css = min(Ctot, TSSd)" << nl << endl;
}


void Foam::hydrogenTransportSolver::computeCtot()
{
    Ctot_ = Cpp_ + Css_;

    // Calculate volume averages and summary
    const scalarField& V = mesh_.V().field();

    scalar sumCtot = 0;
    scalar sumV = 0;

    const labelListList& matAddrList(mat_.matAddrList());

    forAll(mat_.materialsList(), materialI)
    {
        if (TSSdModel_.set(materialI))
        {
            const labelList& addr(matAddrList[materialI]);

            forAll(addr, i)
            {
                const label cellI = addr[i];
                sumV += V[cellI];
                sumCtot += Ctot_[cellI]*V[cellI];
            }
        }
    }

    reduce(sumV, sumOp<scalar>());
    reduce(sumCtot, sumOp<scalar>());

    Info<< "Hydrogen summary: " << nl
        << tab << "total hydrogen content: " << sumCtot << nl
        << tab <<"average hydrogen content: " << sumCtot / max(sumV, SMALL)
        << " wt.ppm" << nl
        << endl;

}


void Foam::hydrogenTransportSolver::correctReorientation()
{
    if (!hydrideReorientationModel_.valid())
    {
        return;
    }

    const labelListList& matAddrList(mat_.matAddrList());

    forAll(mat_.materialsList(), i)
    {
        if (TSSdModel_.set(i))
        {
            hydrideReorientationModel_->correctReorientation
            (
                matAddrList[i],
                TSSdModel_[i]
            );
        }
    }
}


Foam::scalar Foam::hydrogenTransportSolver::convertToAtomFrac
(
    const scalar& c
) const
{
    return c/(MH_*(c/MH_ + (1e6 - c)/MZr_));
}


Foam::scalar Foam::hydrogenTransportSolver::hydrideBoundaryFraction
(
    const scalar& T
)
{
     return -9.93e-11*pow(T,3) + 8.48e-8*pow(T, 2) - 5.73e-5*T + 0.623;
}


Foam::scalar Foam::hydrogenTransportSolver::hydrideVolFrac
(
    const scalar& T,
    const scalar& Cpp,
    const scalar& TSSd
)
{
    //- TSSd atomic fraction
    const scalar xalpha = convertToAtomFrac(TSSd);

    //- boundary fraction
    const scalar xdelta = hydrideBoundaryFraction(T);

    // Hydride atomic fraction
    const scalar xhydride = convertToAtomFrac(Cpp);

    return min(xhydride/(xdelta - xalpha), 1);
}

// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::hydrogenTransportSolver::hydrogenTransportSolver
(
    fvMesh& mesh,
    const materials& mat,
    const dictionary& elementTransportDict,
    const word& solverName
)
:
    regIOobject
    (
        IOobject
        (
            typeName,
            mesh.time().constant(),
            mesh
        )
    ),
    transportSolver(mesh, mat, elementTransportDict, solverName),
    Css_
    (
        IOobject
        (
            "Css",
            mesh_.time().timeName(),
            mesh_,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        mesh_,
        dimensionedScalar("", dimless, 0.0),
        hydrogenTransportFvPatchScalarField::typeName
    ),
    Cpp_
    (
        IOobject
        (
            "Cpp",
            mesh_.time().timeName(),
            mesh_,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        mesh_,
        dimensionedScalar("", dimless, 0.0),
        zeroGradientFvPatchField<scalar>::typeName
    ),
    Ctot_
    (
        IOobject
        (
            "Ctot",
            mesh_.time().timeName(),
            mesh_,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        Css_ + Cpp_
    ),
    TSSpModel_(),
    TSSdModel_(),
    HDiffusionCoefficientModel_(nullptr),
    hydrideReorientationModel_(nullptr),
    T_(mesh_.lookupObject<volScalarField>("T")),
    gradT_(mesh_.lookupObject<volVectorField>("gradT")),
    diffH_
    (
        IOobject
        (
            "DH",
            mesh_.time().timeName(),
            mesh_,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh_,
        dimensionedScalar("", dimArea/dimTime, 1.0),
        calculatedFvPatchField<scalar>::typeName
    ),
    soretTerm_
    (
        IOobject
        (
            "SoretTerm",
            mesh_.time().timeName(),
            mesh_,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh_,
        dimensionedScalar("", dimless, 0.0),
        calculatedFvPatchField<scalar>::typeName
    ),
    TSSd_
    (
        IOobject
        (
            "TSSd",
            mesh_.time().timeName(),
            mesh_,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh_,
        dimensionedScalar("", dimless, 0.0),
        calculatedFvPatchField<scalar>::typeName
    ),
    TSSp_
    (
        IOobject
        (
            "TSSp",
            mesh_.time().timeName(),
            mesh_,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh_,
        dimensionedScalar("", dimless, 0.0),
        calculatedFvPatchField<scalar>::typeName
    ),
    hydrideVolFrac_
    (
        IOobject
        (
            "hydridevolumeFraction",
            mesh_.time().timeName(),
            mesh_,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        mesh_,
        dimensionedScalar("", dimless, 0.0),
        calculatedFvPatchField<scalar>::typeName
    ),
    //- Gas constant
    Q_("Q*", dimEnergy/dimMoles, 25500),
    MH_(1.00784),
    MZr_(91.224),
    initFromCtot_(false)
{
    // Initial hydrogen given as Ctot only
    IOobject CtotHeader("Ctot", mesh_.time().timeName(), mesh_, IOobject::NO_READ);
    IOobject CppHeader("Cpp", mesh_.time().timeName(), mesh_, IOobject::NO_READ);

    initFromCtot_ =
        CtotHeader.typeHeaderOk<volScalarField>()
     && !CppHeader.typeHeaderOk<volScalarField>();

    // Old-time fields, saved once per time step from now on
    Css_.oldTime();
    Cpp_.oldTime();

    //- Read options for the hydrogen solver
    dictionary HDict
    (
        elementTransportDict.
        subOrEmptyDict("HSolverOptions")
    );     
    
    //- Read heat of transport
    if (HDict.found("Q*"))
    {
    #ifdef OPENFOAMFOUNDATION
        Q_.value() = HDict.lookup<scalar>("Q*");
    #elif OPENFOAMESI
        Q_.value() = HDict.get<scalar>("Q*");
    #endif
    }
        
    //- Init TSSd and TSSp for each material(cellZone) after reading subDict "materials"
    const dictionary& hydZonesDict = HDict.subDict("materials");

    TSSdModel_.setSize(mesh_.cellZones().size());
    TSSpModel_.setSize(mesh_.cellZones().size());

    // initialHydrogen applied in at least one cellZone
    bool initFromDict = false;

    label nKeys = hydZonesDict.keys().size();
    label nFoundZones = 0;
    label nFoundKeys = 0;
    wordHashSet matchedKeys(nKeys);

    forAll(mesh_.cellZones(), zoneI)
    {
        const word& zoneName = mesh_.cellZones()[zoneI].name();
        
        if (hydZonesDict.found(zoneName))
        {
            Info << tab << "Hydrogen transport enabled in cellZone " << zoneName << endl;

            const dictionary& currentZoneDict = hydZonesDict.subDict(zoneName);
            TSSdModel_.set(zoneI, TSSdModel::New(mesh_, mat, currentZoneDict));
            TSSpModel_.set(zoneI, TSSpModel::New(mesh_, mat, currentZoneDict));

            const labelList& addr = mesh_.cellZones()[zoneI];

            if (initFromCtot_)
            {
                initCells_.append(addr);
            }
            else if (currentZoneDict.found("initialHydrogen"))
            {
            #ifdef OPENFOAMFOUNDATION
                const scalar C0 = currentZoneDict.lookup<scalar>("initialHydrogen");
            #elif OPENFOAMESI
                const scalar C0 = currentZoneDict.get<scalar>("initialHydrogen");
            #endif

                // The fields win when they already hold hydrogen (e.g. restart)
                const scalar maxC = gMax
                (
                    mag(scalarField(UIndirectList<scalar>(Ctot_, addr)))
                );

                if (maxC <= 0)
                {
                    UIndirectList<scalar>(Ctot_.primitiveFieldRef(), addr) = C0;
                    initCells_.append(addr);
                    initFromDict = true;

                    Info<< tab << "Initial hydrogen " << C0
                        << " wt.ppm in cellZone " << zoneName << endl;
                }
                else
                {
                    Info<< tab << "initialHydrogen of cellZone " << zoneName
                        << " ignored: the fields at time "
                        << mesh_.time().timeName() << " hold hydrogen" << endl;
                }
            }


            const word& keyword = hydZonesDict.lookupEntry(zoneName, false, true).keyword();

            if (!matchedKeys.found(keyword))
            {
                matchedKeys.insert(keyword);
                nFoundKeys++;
            }

            nFoundZones++;
        }
    }

    if (nFoundKeys != nKeys)
    {
        FatalIOErrorInFunction(hydZonesDict)
            << "Supplied entries don't seem to match the available cellZones."
            << endl << abort(FatalIOError);
    }

    if (nFoundZones == 0)
    {
        FatalIOErrorInFunction(hydZonesDict)
            << "No cellZones found in which hydrogen transport is enabled."
            << endl << abort(FatalIOError);
    }

    initFromCtot_ = initFromCtot_ || initFromDict;

    // Cells outside the hydrogen cellZones
    boolList isHydrogenCell(mesh_.nCells(), false);

    forAll(TSSdModel_, zoneI)
    {
        if (TSSdModel_.set(zoneI))
        {
            UIndirectList<bool>(isHydrogenCell, mesh_.cellZones()[zoneI]) = true;
        }
    }

    outsideCells_ = findIndices(isHydrogenCell, false);

    // A face between a hydrogen and an outside cell would be a sink at Css = 0
    const labelUList& own = mesh_.owner();
    const labelUList& nei = mesh_.neighbour();

    // Neighbour cells across processor and cyclic patches
    boolList neiIsHydrogenCell;
    syncTools::swapBoundaryCellList(mesh_, isHydrogenCell, neiIsHydrogenCell);

    label nShared = 0;

    forAll(nei, faceI)
    {
        if (isHydrogenCell[own[faceI]] != isHydrogenCell[nei[faceI]])
        {
            nShared++;
        }
    }

    forAll(neiIsHydrogenCell, bFaceI)
    {
        const label faceI = mesh_.nInternalFaces() + bFaceI;

        // Counted from the hydrogen side only, so each face once
        if (isHydrogenCell[own[faceI]] && !neiIsHydrogenCell[bFaceI])
        {
            nShared++;
        }
    }

    reduce(nShared, sumOp<label>());

    if (nShared > 0)
    {
        FatalIOErrorInFunction(hydZonesDict)
            << "A hydrogen cellZone shares " << nShared << " faces with a "
            << "cellZone without hydrogen. Add that cellZone to the "
            << "materials subdict."
            << endl << abort(FatalIOError);
    }

    HDiffusionCoefficientModel_ = HDiffusionCoefficientModel::New(mesh, mat, HDict);

    // Reorientation only when selected; it needs sigmaCyl from mechanics
    if
    (
        HDict.found("hydrideReorientation")
     || HDict.found("hydrideReorientationModel")
    )
    {
        hydrideReorientationModel_ = hydrideReorientationModel::New(mesh, HDict);
    }
}
// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::hydrogenTransportSolver::~hydrogenTransportSolver()
{}

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::hydrogenTransportSolver::correct()
{
    const scalarField& Cpp = Cpp_.oldTime().field();
    const scalarField& TSSd = TSSd_.field();
    scalarField& TSSp = TSSp_.field();

    // The fitted TSSd and TSSp curves cross at 900-1100 K: above that all
    // hydrogen is in solution, below it TSSd > TSSp is an input error
    static const scalar TcrossMin = 700;

    const labelListList& matAddrList(mat_.matAddrList());


    // update solubility thesholds
    forAll(mat_.materialsList(), i)
    {
        if (TSSdModel_.set(i))
        {
            const labelList& addr(matAddrList[i]);

            TSSdModel_[i].correctTSSd(addr);
            TSSpModel_[i].correctTSSp(addr);

            forAll(addr, i)
            {
                const label cellI = addr[i];

                if (TSSd[cellI] > TSSp[cellI])
                {
                    if (T_[cellI] < TcrossMin)
                    {
                        FatalErrorInFunction()
                            << "TSSd is greater than TSSp in cell " << cellI
                            << " at T = " << T_[cellI] << " K. This suggests "
                            << "an input error. Please check."
                            << endl << abort(FatalError);
                    }

                    TSSp[cellI] = TSSd[cellI];
                }
            }
        }
    }

    TSSd_.correctBoundaryConditions();
    TSSp_.correctBoundaryConditions();

    if (initFromCtot_)
    {
        initConcentrations();
        initFromCtot_ = false;
        initCells_.clear();
    }

    forAll(mat_.materialsList(), i)
    {
        if (TSSdModel_.set(i))
        {
            const labelList& addr(matAddrList[i]);

            //- Update diffusion coefficient
            HDiffusionCoefficientModel_->correctDH(addr);

            //- Update hydride volume fraction
            forAll(addr, i)
            {
                const label cellI = addr[i];

                hydrideVolFrac_[cellI] = hydrideVolFrac(T_[cellI], Cpp[cellI], TSSd[cellI]);
            }
        }
    }
}


void Foam::hydrogenTransportSolver::fixOutsideCells(fvScalarMatrix& eqn) const
{
    eqn.setValues(outsideCells_, scalarField(outsideCells_.size(), 0));

    // Keep their rows (DH = 1 by default) out of the residual normalisation
    const scalarField& V = mesh_.V().field();
    const scalar deltaT = mesh_.time().deltaTValue();

    forAll(outsideCells_, i)
    {
        const label cellI = outsideCells_[i];

        eqn.diag()[cellI] = V[cellI]/deltaT;
    }
}


Foam::scalar Foam::hydrogenTransportSolver::nextDeltaT()
{
    const dictionary& controlDict(mesh_.time().controlDict());
    
    scalar maxConcentrationChange = controlDict.lookupOrDefault<scalar>
    (
        "maxConcentrationChange", 
        GREAT
    );

    scalar nextDeltaT(0.0);
    scalar currentDeltaT = mesh_.time().deltaT().value();
    scalar deltaTMultiplier(1.0);

    dimensionedScalar maxDeltaCss = max(mag(Css_ - Css_.oldTime()));
    dimensionedScalar maxDeltaCpp = max(mag(Cpp_ - Cpp_.oldTime()));
    scalar maxDeltaC = max(maxDeltaCss, maxDeltaCpp).value();

    deltaTMultiplier = maxConcentrationChange / (maxDeltaC + SMALL);

    nextDeltaT = deltaTMultiplier * currentDeltaT;

    Info<< "Maximum deltaT calculated by relative change of hydrogen "
        << "concentration: " << mesh_.time().timeToUserTime(nextDeltaT)
        << " with a maximum change of " << maxDeltaC 
        << " wt.ppm"  << endl;
    
    return nextDeltaT;
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //

