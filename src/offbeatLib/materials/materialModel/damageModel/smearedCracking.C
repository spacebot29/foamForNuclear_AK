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

#include "smearedCracking.H"
#include "addToRunTimeSelectionTable.H"
#include "globalFieldLists.H"
#include "PstreamReduceOps.H"
#include "eig3.H"
#include "boundBox.H"
#include "wedgePolyPatch.H"
#include "Hasher.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(smearedCracking, 0);
    addToRunTimeSelectionTable
    (
        damageModel,
        smearedCracking,
        dictionary
    );

    // Relative tolerance of the crack strain iterations
    static const scalar crackStrainTol = 1e-12;

    // Iteration caps: Newton on the softening curve of one plane,
    // Gauss-Seidel over the three crack planes
    static const label maxNewtonIter = 100;
    static const label maxPlaneIter = 200;

    // Weibull sampling: cell centres rounded to 1 nm, range of the 32-bit
    // hash (2^32)
    static const scalar centreRounding = 1e-9;
    static const scalar hashRange = 4294967296.0;
}


// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //

Foam::scalar Foam::smearedCracking::softening
(
    const scalar e,
    const scalar sCr,
    const scalar eS
) const
{
    // eS = 0: crack plane switched to abrupt softening on snap-back
    if (softening_ == abruptSoftening or eS <= 0)
    {
        return 0;
    }
    else if (softening_ == exponentialSoftening)
    {
        return sCr*exp(-e/eS);
    }

    return sCr*max(1 - e/eS, 0);
}


Foam::scalar Foam::smearedCracking::softeningSlope
(
    const scalar e,
    const scalar sCr,
    const scalar eS
) const
{
    if (softening_ == abruptSoftening or eS <= 0)
    {
        return 0;
    }
    else if (softening_ == exponentialSoftening)
    {
        return -softening(e, sCr, eS)/eS;
    }

    return (e < eS) ? -sCr/eS : 0;
}


Foam::scalar Foam::smearedCracking::softeningStrain
(
    const scalar sCr,
    const scalar h
) const
{
    if (softening_ == linearSoftening)
    {
        return 2*Gf_/(sCr*h);
    }

    return Gf_/(sCr*h);
}


Foam::scalar Foam::smearedCracking::maxCrackingStress
(
    const scalar h,
    const scalar mu
) const
{
    // Steepest softening slope sCr/eS kept below 90 % of 2 mu, the limit
    // with several cracks opening
    const scalar Hmax = 0.9*2*mu;

    if (softening_ == linearSoftening)
    {
        return sqrt(2*Gf_*Hmax/h);
    }

    return sqrt(Gf_*Hmax/h);
}


Foam::scalar Foam::smearedCracking::cellWidth
(
    const label cellI,
    const vector& n
) const
{
    const labelList& cellPoints = mesh_.cellPoints()[cellI];
    const pointField& points = mesh_.points();

    scalar minX = GREAT;
    scalar maxX = -GREAT;

    forAll(cellPoints, pointI)
    {
        const scalar x = points[cellPoints[pointI]] & n;

        minX = min(minX, x);
        maxX = max(maxX, x);
    }

    return maxX - minX;
}


Foam::scalar Foam::smearedCracking::bandWidth
(
    const label cellI,
    const vector& n
) const
{
    if (h_ > 0)
    {
        return h_;
    }

    return cellWidth(cellI, n);
}


Foam::scalar Foam::smearedCracking::maxBandWidth(const label cellI) const
{
    if (h_ > 0)
    {
        return h_;
    }

    return boundBox(mesh_.points(), mesh_.cellPoints()[cellI], false).mag();
}


bool Foam::smearedCracking::crackAllowed
(
    const label cellI,
    const vector& n
) const
{
    // No crack normal to a non-solved direction
    const Vector<label>& solD = mesh_.solutionD();

    for (direction d = 0; d < vector::nComponents; d++)
    {
        if (solD[d] < 0 and mag(n[d]) > sqrt(0.5))
        {
            return false;
        }
    }

    return true;
}


bool Foam::smearedCracking::axisymmetric() const
{
    forAll(mesh_.boundaryMesh(), patchI)
    {
        if (isA<wedgePolyPatch>(mesh_.boundaryMesh()[patchI]))
        {
            return true;
        }
    }

    return false;
}


void Foam::smearedCracking::checkMesh() const
{
    if (axisymmetric())
    {
        FatalErrorInFunction
            << "Hoop cracks cannot localise on an axisymmetric (wedge) mesh: "
            << "their band would be the wedge arc." << nl
            << "Use type smearedCrackingAxisymmetric."
            << exit(FatalError);
    }
}


void Foam::smearedCracking::setCrackingStress(const labelList& addr)
{
    const scalarField& V(mesh_.V());
    const vectorField& C(mesh_.C());

    scalarField& sCr = crackingStress_.ref();

    // Scale of the Weibull distribution with mean sigmaCr_
    const scalar scale =
        weibullModulus_ > 0
      ? sigmaCr_/std::tgamma(1 + 1/weibullModulus_)
      : 0;

    forAll(addr, addrI)
    {
        const label cellI = addr[addrI];

        if (!crackingStressRead_)
        {
            sCr[cellI] = sigmaCr_;

            if (weibullModulus_ > 0)
            {
                // Uniform number in (0, 1) from the cell centre rounded to
                // 1 nm, the same in serial and parallel
                const int64_t x[4] =
                {
                    int64_t(seed_),
                    int64_t(std::llround(C[cellI].x()/centreRounding)),
                    int64_t(std::llround(C[cellI].y()/centreRounding)),
                    int64_t(std::llround(C[cellI].z()/centreRounding))
                };
                const scalar U = (Hasher(x, sizeof(x)) + 0.5)/hashRange;

                scalar sizeFactor = 1;

                if (weibullVolume_ > 0)
                {
                    sizeFactor =
                        pow(weibullVolume_/V[cellI], 1/weibullModulus_);
                }

                sCr[cellI] =
                    scale*sizeFactor*pow(-log(U), 1/weibullModulus_);
            }
        }

        // Band width for the lower bound of the cracking stress over all
        // crack normals (at most the cell diagonal, or 2 pi r/N)
        if
        (
            snapBack_ == reduceStrengthSnapBack
         and softening_ != abruptSoftening
        )
        {
            hMax_[cellI] = maxBandWidth(cellI);
        }
    }

    crackingStress_.correctBoundaryConditions();
}


Foam::scalar Foam::smearedCracking::normalCrackStrain
(
    const scalar sigmaN,
    const scalar K,
    const scalar eMaxOld,
    const scalar sCr,
    const scalar eS,
    const scalar h
) const
{
    // Closed crack
    if (sigmaN <= 0)
    {
        return 0;
    }

    // Unloading or reloading along the secant to the origin
    if (eMaxOld > SMALL)
    {
        const scalar kS = softening(eMaxOld, sCr, eS)/eMaxOld;
        const scalar e = sigmaN/(K + kS);

        if (e <= eMaxOld)
        {
            return e;
        }
    }
    else if (sigmaN <= sCr)
    {
        // No crack yet
        return 0;
    }

    if (softening_ != abruptSoftening and eS > 0 and K <= sCr/eS)
    {
        FatalErrorInFunction
            << "Crack band width " << h << " m is larger than the maximum "
            << h*K*eS/sCr << " m allowed by the softening law (snap-back)."
            << nl << "Reduce the band width or the cell size, or set "
            << "snapBack reduceStrength or abrupt."
            << exit(FatalError);
    }

    // Loading along the softening curve: Newton from the old maximum
    // (exact in one step on a linear branch)
    scalar e = eMaxOld;

    for (label iter = 0; iter < maxNewtonIter; iter++)
    {
        const scalar de =
            (sigmaN - K*e - softening(e, sCr, eS))
           /(K + softeningSlope(e, sCr, eS));

        e += de;

        if (mag(de) <= crackStrainTol*(e + sCr/K))
        {
            return e;
        }
    }

    FatalErrorInFunction
        << "No convergence of the crack strain on the softening curve."
        << exit(FatalError);

    return e;
}


Foam::vector Foam::smearedCracking::normalCrackStrains
(
    const vector& sigmaN,
    const scalar mu,
    const scalar lambda,
    const vector& eMaxOld,
    const vector& sCr,
    const vector& eS,
    const vector& h
) const
{
    const scalar K = lambda + 2*mu;

    // Gauss-Seidel over the crack planes, coupled through lambda
    vector e(vector::zero);

    for (label iter = 0; iter < maxPlaneIter; iter++)
    {
        scalar maxDe = 0;

        for (direction i = 0; i < 3; i++)
        {
            const scalar sN = sigmaN[i] - lambda*(cmptSum(e) - e[i]);
            const scalar eI =
                normalCrackStrain(sN, K, eMaxOld[i], sCr[i], eS[i], h[i]);

            maxDe = max(maxDe, mag(eI - e[i]));
            e[i] = eI;
        }

        if (maxDe <= crackStrainTol*(cmptMax(cmptMag(e)) + cmptMin(sCr)/K))
        {
            // Two or more cracks loading: tangent must stay positive
            if (softening_ != abruptSoftening)
            {
                label nLoading = 0;
                scalar hMax = 0;
                scalar HMax = 0;

                for (direction i = 0; i < 3; i++)
                {
                    if (e[i] > eMaxOld[i] and eS[i] > 0)
                    {
                        nLoading++;

                        if (sCr[i]/eS[i] > HMax)
                        {
                            HMax = sCr[i]/eS[i];
                            hMax = h[i];
                        }
                    }
                }

                if (nLoading > 1 and 2*mu <= HMax)
                {
                    FatalErrorInFunction
                        << "Crack band width " << hMax << " m is larger "
                        << "than the maximum " << hMax*2*mu/HMax << " m "
                        << "allowed with several cracks opening "
                        << "(snap-back)." << nl
                        << "Reduce the band width or the cell size, or set "
                        << "snapBack reduceStrength or abrupt."
                        << exit(FatalError);
                }
            }

            return e;
        }
    }

    FatalErrorInFunction
        << "No convergence of the coupled crack strains." << nl
        << "The crack band width may be too large (snap-back)." << nl
        << "sigmaN " << sigmaN << ", K " << K << ", lambda " << lambda
        << ", eMaxOld " << eMaxOld << ", sCr " << sCr << ", eS " << eS
        << ", h " << h << ", e " << e << exit(FatalError);

    return e;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::smearedCracking::smearedCracking
(
    const fvMesh& mesh,
    const dictionary& damageDict,
    const dictionary& baseDict
)
:
    damageModel(mesh, damageDict, baseDict),
    crackStrain_
    (
        createOrLookup<symmTensor>(mesh, "crackStrain", dimless,
            symmTensor::zero, zeroGradientFvPatchField<symmTensor>::typeName)
    ),
    crackFrame_
    (
        createOrLookup<tensor>(mesh, "crackFrame", dimless,
            tensor::zero, zeroGradientFvPatchField<tensor>::typeName)
    ),
    crackStrainLocal_
    (
        createOrLookup<vector>(mesh, "crackStrainLocal", dimless,
            vector::zero, zeroGradientFvPatchField<vector>::typeName)
    ),
    crackStrainMax_
    (
        createOrLookup<vector>(mesh, "crackStrainMax", dimless,
            vector::zero, zeroGradientFvPatchField<vector>::typeName)
    ),
    nCrackPlanes_
    (
        createOrLookup<scalar>(mesh, "nCrackPlanes", dimless,
            0.0, zeroGradientFvPatchField<scalar>::typeName)
    ),
    crackingStress_
    (
        createOrLookup<scalar>(mesh, "crackingStress", dimPressure,
            0.0, zeroGradientFvPatchField<scalar>::typeName)
    ),
    crackingStressRead_(false),
    crackingStressSet_(false),
    hMax_(mesh.nCells(), 0),
    sigmaCr_(0),
    Gf_(0),
    softening_(linearSoftening),
    h_(damageDict.lookupOrDefault<scalar>("characteristicLength", 0)),
    snapBack_(fatalSnapBack),
    weibullModulus_(0),
    weibullVolume_(0),
    seed_(0),
    beta_(damageDict.lookupOrDefault<scalar>("shearRetention", 1.0)),
    tol_(damageDict.lookupOrDefault<scalar>("convergenceTolerance", 1e-6)),
    maxChange_(0),
    crackInitiation_(iterationInitiation),
    initiationDeltaT_(GREAT),
    initiationAllowed_(mesh.nCells(), false),
    initiationBlocked_(mesh.nCells(), false),
    nBlocked_(0),
    initiationTimeIndex_(-1),
    maxSofteningIncrement_
    (
        damageDict.lookupOrDefault<scalar>("maxSofteningIncrement", 0.2)
    ),
    maxSoftening_(0),
    maxOverstress_(0.01),
    maxStressRatio_(0),
    maxStressRatioOld_(0),
    blockedField_(),
    stressRatioField_()
{
    // Crack initiation: a word, or a dictionary with type and the time step
    // limits of timeStep
    word initiationName("iteration");

    if (damageDict.isDict("initiation"))
    {
        const dictionary& initDict = damageDict.subDict("initiation");

        initiationName = initDict.get<word>("type");
        initiationDeltaT_ =
            initDict.lookupOrDefault<scalar>("maxDeltaT", GREAT);
        maxOverstress_ = initDict.lookupOrDefault<scalar>("maxOverstress", 0.01);
    }
    else
    {
        initiationName =
            damageDict.lookupOrDefault<word>("initiation", "iteration");
    }

    if (initiationName == "timeStep")
    {
        crackInitiation_ = timeStepInitiation;
    }
    else if (initiationName != "iteration")
    {
        FatalIOErrorInFunction(damageDict)
            << "initiation " << initiationName << " unknown;"
            << " valid: iteration timeStep"
            << exit(FatalIOError);
    }

    // Cracking stress: a number (uniform), or a dictionary with the
    // distribution of the cell values
    if (damageDict.isDict("crackingStress"))
    {
        const dictionary& sDict = damageDict.subDict("crackingStress");
        const word distribution(sDict.get<word>("type"));

        if (distribution != "Weibull")
        {
            FatalIOErrorInFunction(sDict)
                << "crackingStress type " << distribution << " unknown;"
                << " valid: Weibull" << exit(FatalIOError);
        }

        sigmaCr_ = sDict.get<scalar>("mean");
        weibullModulus_ = sDict.get<scalar>("modulus");
        weibullVolume_ = sDict.lookupOrDefault<scalar>("referenceVolume", 0);
        seed_ = sDict.lookupOrDefault<label>("seed", 0);

        if (weibullModulus_ <= 0 || weibullVolume_ < 0)
        {
            FatalIOErrorInFunction(sDict)
                << "Weibull modulus must be positive and referenceVolume "
                << "not negative." << exit(FatalIOError);
        }
    }
    else
    {
        // Missing, or a word (often the dictionary form without braces):
        // name both accepted forms
        bool isNumber = false;

        if (damageDict.found("crackingStress"))
        {
            token firstToken(damageDict.lookup("crackingStress"));
            isNumber = firstToken.isNumber();
        }

        if (!isNumber)
        {
            FatalIOErrorInFunction(damageDict)
                << "crackingStress missing or not a number. Give a number"
                << " (Pa) or a dictionary, e.g." << nl
                << "    crackingStress 130e6;" << nl
                << "    crackingStress { type Weibull; mean 130e6;"
                << " modulus 10; }" << exit(FatalIOError);
        }

        sigmaCr_ = damageDict.get<scalar>("crackingStress");
    }

    Gf_ = damageDict.get<scalar>("fractureEnergy");

    if (sigmaCr_ <= 0 || Gf_ <= 0)
    {
        FatalIOErrorInFunction(damageDict)
            << "crackingStress (" << sigmaCr_ << ") and fractureEnergy ("
            << Gf_ << ") must be positive." << exit(FatalIOError);
    }

    if (beta_ <= 0 || beta_ > 1)
    {
        FatalIOErrorInFunction(damageDict)
            << "shearRetention (" << beta_ << ") must be in (0, 1]."
            << exit(FatalIOError);
    }

    const word softeningName
    (
        damageDict.lookupOrDefault<word>("softening", "linear")
    );

    if (softeningName == "exponential")
    {
        softening_ = exponentialSoftening;
    }
    else if (softeningName == "abrupt")
    {
        softening_ = abruptSoftening;
    }
    else if (softeningName != "linear")
    {
        FatalIOErrorInFunction(damageDict)
            << "softening " << softeningName << " unknown;"
            << " valid: linear exponential abrupt" << exit(FatalIOError);
    }

    if (damageDict.found("characteristicLength") and h_ <= 0)
    {
        FatalIOErrorInFunction(damageDict)
            << "characteristicLength (" << h_ << ") must be positive."
            << exit(FatalIOError);
    }

    const word snapBackName
    (
        damageDict.lookupOrDefault<word>("snapBack", "fatal")
    );

    if (snapBackName == "reduceStrength")
    {
        snapBack_ = reduceStrengthSnapBack;
    }
    else if (snapBackName == "abrupt")
    {
        snapBack_ = abruptSnapBack;
    }
    else if (snapBackName != "fatal")
    {
        FatalIOErrorInFunction(damageDict)
            << "snapBack " << snapBackName << " unknown;"
            << " valid: fatal reduceStrength abrupt" << exit(FatalIOError);
    }

    // Cracking stress given as a field (input or restart)
    crackingStressRead_ = IOobject
    (
        "crackingStress",
        mesh.time().timeName(),
        mesh,
        IOobject::MUST_READ
    ).typeHeaderOk<volScalarField>(true);

    // State kept between time steps of the timeStep rule (written; values on
    // disk win on restart)
    if (crackInitiation_ == timeStepInitiation)
    {
        blockedField_.reset
        (
            new volScalarField
            (
                IOobject
                (
                    "crackBlocked",
                    mesh.time().timeName(),
                    mesh,
                    IOobject::READ_IF_PRESENT,
                    IOobject::AUTO_WRITE
                ),
                mesh,
                dimensionedScalar("crackBlocked", dimless, 0.0),
                zeroGradientFvPatchField<scalar>::typeName
            )
        );

        stressRatioField_.reset
        (
            new volScalarField
            (
                IOobject
                (
                    "maxStressRatio",
                    mesh.time().timeName(),
                    mesh,
                    IOobject::READ_IF_PRESENT,
                    IOobject::AUTO_WRITE
                ),
                mesh,
                dimensionedScalar("maxStressRatio", dimless, 0.0),
                zeroGradientFvPatchField<scalar>::typeName
            )
        );

        forAll(initiationBlocked_, cellI)
        {
            initiationBlocked_[cellI] = blockedField_()[cellI] > 0.5;

            if (initiationBlocked_[cellI])
            {
                nBlocked_++;
            }
        }

        reduce(nBlocked_, sumOp<label>());

        maxStressRatio_ = gMax(stressRatioField_().primitiveField());
    }

    // Keep the history of the previous time step
    crackFrame_.oldTime();
    crackStrainMax_.oldTime();
    nCrackPlanes_.oldTime();
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::smearedCracking::~smearedCracking()
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::smearedCracking::correct
(
    volScalarField& sigmaHyd,
    volSymmTensorField& sigmaDev,
    volSymmTensorField& epsilonEl,
    const labelList& addr
)
{
    const volScalarField& mu(mesh_.lookupObject<volScalarField>("mu"));
    const volScalarField& lambda(mesh_.lookupObject<volScalarField>("lambda"));

    if (!crackingStressSet_)
    {
        checkMesh();
        setCrackingStress(addr);
        crackingStressSet_ = true;
    }

    const scalarField& sCrCell(crackingStress_.internalField());

    // History of the previous time step
    const tensorField& frame0(crackFrame_.oldTime().internalField());
    const vectorField& eMax0(crackStrainMax_.oldTime().internalField());
    const scalarField& nPlanes0(nCrackPlanes_.oldTime().internalField());

    symmTensorField& epsCr = crackStrain_.ref();
    tensorField& frame = crackFrame_.ref();
    vectorField& eLocal = crackStrainLocal_.ref();
    vectorField& eMax = crackStrainMax_.ref();
    scalarField& nPlanes = nCrackPlanes_.ref();

    maxChange_ = 0;
    nBlocked_ = 0;
    maxSoftening_ = 0;
    maxStressRatio_ = 0;

    forAll(addr, addrI)
    {
        const label cellI = addr[addrI];

        const scalar muI = mu[cellI];
        const scalar lambdaI = lambda[cellI];

        // Crack strain removed from the elastic strain in this update
        const symmTensor epsCrPrev = epsCr[cellI];

        // Stress of the cell without crack strain
        const symmTensor sigmaUnc =
            sigmaHyd[cellI]*I + sigmaDev[cellI]
          + 2*muI*epsCrPrev + lambdaI*tr(epsCrPrev)*I;

        // Crack frame: fixed once cracked at the previous time step,
        // otherwise the principal directions sorted by stress
        tensor R = frame0[cellI];

        // Maximum principal stress over strength of an uncracked cell
        scalar stressRatio = 0;

        if (nPlanes0[cellI] < 0.5)
        {
            R = tensor::zero;

            // Cheap upper bound of the maximum principal stress
            const scalar sigmaBound = max
            (
                sigmaUnc.xx() + mag(sigmaUnc.xy()) + mag(sigmaUnc.xz()),
                max
                (
                    sigmaUnc.yy() + mag(sigmaUnc.xy()) + mag(sigmaUnc.yz()),
                    sigmaUnc.zz() + mag(sigmaUnc.xz()) + mag(sigmaUnc.yz())
                )
            );

            stressRatio = sigmaBound/sCrCell[cellI];

            // Lower bound of the cracking stress over all crack normals,
            // used to skip cells below it, with the current shear modulus
            scalar sigmaCrMin = sCrCell[cellI];

            if (hMax_[cellI] > 0)
            {
                sigmaCrMin =
                    min(sigmaCrMin, maxCrackingStress(hMax_[cellI], muI));
            }

            // Eigen-decomposition only in cells above the cheap bound
            if (sigmaBound > sigmaCrMin)
            {
                // Eigenvectors are returned as rows
                vector eigenVal(vector::zero);
                tensor eigenVec(tensor::zero);
                eig3::eigen_decomposition(sigmaUnc, eigenVec, eigenVal);

                // Only directions that may crack
                stressRatio = 0;

                for (direction i = 0; i < 3; i++)
                {
                    vector n = eigenVec.vectorComponent(i);
                    n /= mag(n);

                    if (crackAllowed(cellI, n))
                    {
                        stressRatio =
                            max(stressRatio, eigenVal[i]/sCrCell[cellI]);
                    }
                }

                if (cmptMax(eigenVal) > sigmaCrMin)
                {
                    // Sort the directions, largest stress first
                    label order[3] = {0, 1, 2};

                    for (label i = 0; i < 2; i++)
                    {
                        for (label j = i + 1; j < 3; j++)
                        {
                            if (eigenVal[order[j]] > eigenVal[order[i]])
                            {
                                Swap(order[i], order[j]);
                            }
                        }
                    }

                    vector n[3];

                    for (label i = 0; i < 3; i++)
                    {
                        n[i] = eigenVec.vectorComponent(order[i]);
                        n[i] /= mag(n[i]);
                    }

                    R = tensor(n[0], n[1], n[2]);
                }
            }
        }

        // Crack strain in the crack frame
        symmTensor epsCrLocal(symmTensor::zero);
        vector eMaxNew(eMax0[cellI]);
        scalar cellSoftening = 0;
        label nCracked = 0;

        if (magSqr(R) > SMALL)
        {
            const symmTensor sigmaLocal = transform(R, sigmaUnc);

            // Band width, cracking stress and softening strain of each
            // crack plane; on snap-back the cracking stress is lowered or
            // the plane softens abruptly (eS = 0) if requested
            vector h, sCr, eS;

            for (direction i = 0; i < 3; i++)
            {
                const vector n = R.vectorComponent(i);

                h[i] = bandWidth(cellI, n);

                // Plane that may not crack: never reaches its strength
                if (!crackAllowed(cellI, n))
                {
                    sCr[i] = GREAT;
                    eS[i] = 0;
                    continue;
                }

                sCr[i] = sCrCell[cellI];
                eS[i] = softeningStrain(sCr[i], h[i]);

                if (softening_ != abruptSoftening)
                {
                    const scalar sMax = maxCrackingStress(h[i], muI);

                    if (sCr[i] > sMax)
                    {
                        if (snapBack_ == reduceStrengthSnapBack)
                        {
                            sCr[i] = sMax;
                            eS[i] = softeningStrain(sCr[i], h[i]);
                        }
                        else if (snapBack_ == abruptSnapBack)
                        {
                            eS[i] = 0;
                        }
                    }
                }
            }

            // Crack strains of the three planes (Gauss-Seidel, coupled
            // through lambda)
            const vector e = normalCrackStrains
            (
                vector(sigmaLocal.xx(), sigmaLocal.yy(), sigmaLocal.zz()),
                muI,
                lambdaI,
                eMax0[cellI],
                sCr,
                eS,
                h
            );

            epsCrLocal.xx() = e.x();
            epsCrLocal.yy() = e.y();
            epsCrLocal.zz() = e.z();

            eMaxNew = max(eMax0[cellI], e);

            // Drop of the normal stress along the softening law in this
            // time step; a new crack starts from the cracking stress, a
            // fully open crack has nothing left to soften
            for (direction i = 0; i < 3; i++)
            {
                if
                (
                    eMaxNew[i] > eMax0[cellI][i]
                and softening(eMaxNew[i], sCr[i], eS[i]) > 0
                )
                {
                    const scalar s0 =
                        eMax0[cellI][i] > 0
                      ? softening(eMax0[cellI][i], sCr[i], eS[i])
                      : sCr[i];

                    cellSoftening = max
                    (
                        cellSoftening,
                        (s0 - softening(eMaxNew[i], sCr[i], eS[i]))/sCr[i]
                    );
                }
            }

            // Shear across a crack plane: stress reduced to beta times the
            // uncracked shear stress
            const scalar fS = (1 - beta_)/(2*muI);

            // Planes x, y, z of the crack frame cracked now or before
            const bool cx = eMaxNew.x() > 0;
            const bool cy = eMaxNew.y() > 0;
            const bool cz = eMaxNew.z() > 0;

            if (cx or cy)
            {
                epsCrLocal.xy() = fS*sigmaLocal.xy();
            }
            if (cx or cz)
            {
                epsCrLocal.xz() = fS*sigmaLocal.xz();
            }
            if (cy or cz)
            {
                epsCrLocal.yz() = fS*sigmaLocal.yz();
            }

            nCracked = label(cx) + label(cy) + label(cz);
        }

        // initiation timeStep: a cell cracking for the first time waits for
        // the next time step (see correctInitiation)
        initiationBlocked_[cellI] = false;

        if
        (
            crackInitiation_ == timeStepInitiation
        and nCracked > 0
        and nPlanes0[cellI] < 0.5
        and !initiationAllowed_[cellI]
        )
        {
            initiationBlocked_[cellI] = true;
            nBlocked_++;

            nCracked = 0;
            epsCrLocal = symmTensor::zero;
            eMaxNew = eMax0[cellI];
            cellSoftening = 0;
        }

        maxSoftening_ = max(maxSoftening_, cellSoftening);

        if (nCracked == 0)
        {
            maxStressRatio_ = max(maxStressRatio_, stressRatio);
            R = tensor::zero;
        }

        const symmTensor epsCrNew = transform(R.T(), epsCrLocal);

        // Correct stress and elastic strain
        const symmTensor sigma =
            sigmaUnc - 2*muI*epsCrNew - lambdaI*tr(epsCrNew)*I;

        sigmaHyd[cellI] = tr(sigma)/3.0;
        sigmaDev[cellI] = dev(sigma);
        epsilonEl[cellI] += epsCrPrev - epsCrNew;

        // Same correction on the boundary faces of the cell
        const cell& c = mesh_.cells()[cellI];

        forAll(c, faceI)
        {
            const label patchID = mesh_.boundaryMesh().whichPatch(c[faceI]);

            if (patchID > -1 and sigmaDev.boundaryField()[patchID].size())
            {
                const label faceID =
                    mesh_.boundaryMesh()[patchID].whichFace(c[faceI]);

                const scalar muF = mu.boundaryField()[patchID][faceID];
                const scalar lambdaF = lambda.boundaryField()[patchID][faceID];

                scalar& sigmaHydF =
                    sigmaHyd.boundaryFieldRef()[patchID][faceID];
                symmTensor& sigmaDevF =
                    sigmaDev.boundaryFieldRef()[patchID][faceID];

                const symmTensor sigmaF =
                    sigmaHydF*I + sigmaDevF
                  + 2*muF*(epsCrPrev - epsCrNew)
                  + lambdaF*tr(epsCrPrev - epsCrNew)*I;

                sigmaHydF = tr(sigmaF)/3.0;
                sigmaDevF = dev(sigmaF);

                epsilonEl.boundaryFieldRef()[patchID][faceID] +=
                    epsCrPrev - epsCrNew;
            }
        }

        // Update crack state
        maxChange_ = max(maxChange_, mag(epsCrNew - epsCrPrev));

        epsCr[cellI] = epsCrNew;
        frame[cellI] = R;
        eLocal[cellI] =
            vector(epsCrLocal.xx(), epsCrLocal.yy(), epsCrLocal.zz());
        eMax[cellI] = eMaxNew;
        nPlanes[cellI] = nCracked;
    }

    reduce(maxChange_, maxOp<scalar>());
    reduce(nBlocked_, sumOp<label>());
    reduce(maxSoftening_, maxOp<scalar>());
    reduce(maxStressRatio_, maxOp<scalar>());

    crackStrain_.correctBoundaryConditions();
    crackFrame_.correctBoundaryConditions();
    crackStrainLocal_.correctBoundaryConditions();
    crackStrainMax_.correctBoundaryConditions();
    nCrackPlanes_.correctBoundaryConditions();

    // Restart state of initiation timeStep, written with the fields
    if (blockedField_.valid())
    {
        scalarField& blocked = blockedField_.ref().primitiveFieldRef();

        forAll(blocked, cellI)
        {
            blocked[cellI] = initiationBlocked_[cellI] ? 1.0 : 0.0;
        }

        stressRatioField_.ref().primitiveFieldRef() = maxStressRatio_;
    }
}


void Foam::smearedCracking::correctEpsilonEl
(
    volSymmTensorField& epsilonEl,
    const labelList& addr
)
{
    forAll(addr, addrI)
    {
        const label cellI = addr[addrI];

        epsilonEl[cellI] -= crackStrain_[cellI];

        const cell& c = mesh_.cells()[cellI];

        forAll(c, faceI)
        {
            const label patchID = mesh_.boundaryMesh().whichPatch(c[faceI]);

            if (patchID > -1 and epsilonEl.boundaryField()[patchID].size())
            {
                const label faceID =
                    mesh_.boundaryMesh()[patchID].whichFace(c[faceI]);

                epsilonEl.boundaryFieldRef()[patchID][faceID] -=
                    crackStrain_[cellI];
            }
        }
    }
}


void Foam::smearedCracking::correctAdditionalStrain
(
    volSymmTensorField& additionalStrain,
    const labelList& addr
)
{
    forAll(addr, addrI)
    {
        const label cellI = addr[addrI];

        additionalStrain[cellI] += crackStrain_[cellI];
    }
}


void Foam::smearedCracking::correctInitiation(const labelList& addr)
{
    if
    (
        crackInitiation_ != timeStepInitiation
     or mesh_.time().timeIndex() == initiationTimeIndex_
    )
    {
        return;
    }

    initiationTimeIndex_ = mesh_.time().timeIndex();

    // Cells blocked at the end of the previous time step may crack in this
    // one
    initiationAllowed_ = initiationBlocked_;
    initiationBlocked_ = false;
    nBlocked_ = 0;

    maxStressRatioOld_ = maxStressRatio_;
}


Foam::scalar Foam::smearedCracking::nextDeltaT(const labelList& addr)
{
    scalar deltaT = GREAT;

    if (maxSoftening_ > SMALL)
    {
        deltaT =
            mesh_.time().deltaT().value()*maxSofteningIncrement_/maxSoftening_;
    }

    if (crackInitiation_ == timeStepInitiation)
    {
        // New cracks start in the next time step
        if (nBlocked_ > 0)
        {
            deltaT = min(deltaT, initiationDeltaT_);
        }

        // Next uncracked cell above its strength by at most maxOverstress,
        // from the growth of the stress ratio in this time step
        const scalar dt = mesh_.time().deltaT().value();
        const scalar rate = (maxStressRatio_ - maxStressRatioOld_)/dt;
        const scalar margin = 1 + maxOverstress_ - maxStressRatio_;

        if (rate > 0 and margin > 0)
        {
            deltaT = min(deltaT, margin/rate);
        }
    }

    if (deltaT < GREAT)
    {
        Info<< "Maximum deltaT calculated by smearedCracking model: "
            << mesh_.time().timeToUserTime(deltaT)
            << " with a softening of " << maxSoftening_
            << " of the cracking stress, " << nBlocked_
            << " new cracked cells and a stress ratio of "
            << maxStressRatio_ << endl;
    }

    return deltaT;
}


bool Foam::smearedCracking::converged() const
{
    return maxChange_ < tol_;
}


// ************************************************************************* //
