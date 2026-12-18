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

#include "meshHandler.H"
#include "solver.H"
#include "Time.H"
#include "interpolationCellPoint.H"
#include "radialBasisFunctionInterpolation.H"
#include "mergeOrSplitBaffles.H"
#include "hexCellFvMesh.H"
#include "dynamicFvMesh.H"
#include "staticFvMesh.H"
#include "IOList.H"
#include "IOmapDistribute.H"
#include "localIOdictionary.H"
#include "treeDataCell.H"
#include "indexedOctree.H"

namespace Foam
{
namespace
{
const label mappingCacheFormatVersion(1);
const label mappingCacheSignaturePrecision(17);
}
}



// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::meshHandler::meshHandler(const Time& runTime)
{
    // Read meshHandler dict. Will be used later
    IOdictionary multiRegionCouplingDict
    (
        IOobject
        (
            "regionsDict",
            runTime.time().system(),
            runTime.db(),
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    );

    IOdictionary controlDict
    (
        IOobject
        (
            "controlDict",
            runTime.system(),
            runTime.db(),
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    );

    mappingDict_ = multiRegionCouplingDict.subDict("mappings");

    const bool enableMappingCache
    (
        multiRegionCouplingDict.getOrDefault<bool>("enableMappingCache", false)
    );

    if (!enableMappingCache)
    {
        Info<< "Region-to-region mapping cache is disabled." << nl << endl;
    }

    // First create all the meshes -> they are created and handled by meshHandler

    wordList allRegions(multiRegionCouplingDict.subDict("regionSolvers").subDict("Level_0").toc());
    wordList meshNames(0);

    wordList availableSolvers =
    (
        Foam::solver::dynamicFvMeshConstructorTablePtr_->toc()
    );   

        static const HashSet<word> loopTypes = { "picardLoop", "picardLoopNoFluid", "FSILoop", "CHTLoop", "multiScaleLoop"};

    forAll(allRegions, regioni)
    {
        word solverName(multiRegionCouplingDict.subDict("regionSolvers").subDict("Level_0").get<word>(allRegions[regioni]));
        if (!(loopTypes.found(solverName)))
        {
            if(availableSolvers.found(solverName))
            {
                meshNames.append(allRegions[regioni]);
            }
            else
            {
                FatalErrorInFunction <<
                "Solver " << solverName <<
                " does not exist. Possible solvers are" <<
                Foam::solver::dynamicFvMeshConstructorTablePtr_->toc()
                <<endl<<exit(FatalError);
            }
        }
    }

    // If multiPhysicsSolvers are present, also add those extra solvers

    forAll(multiRegionCouplingDict.subDict("regionSolvers").toc(), MPsolvI) // loop over all multiphysics solvers
    {
        if(multiRegionCouplingDict.subDict("regionSolvers").toc()[MPsolvI] != "Level_0")
        {
            wordList subSolvers // get list of solvers belonging to multiphysics solver i
            (
                multiRegionCouplingDict
                    .subDict("regionSolvers")
                    .subDict(multiRegionCouplingDict.subDict("regionSolvers").toc()[MPsolvI])
                    .subDict("subSolvers").toc()
            );
    
            forAll(subSolvers, solvI) // loop over subsolvers and add them to list of meshes to create only if they are not sub-multiphysicssolvers
            {
                if (!(loopTypes.found(multiRegionCouplingDict
                    .subDict("regionSolvers")
                    .subDict(multiRegionCouplingDict.subDict("regionSolvers").toc()[MPsolvI])
                    .subDict("subSolvers")
                    .get<word>(subSolvers[solvI])))
                )
                {
                    meshNames.append(subSolvers[solvI]);


                    // Check if the solver is a multiScaleLoop

                    if(multiRegionCouplingDict
                       .subDict("regionSolvers")
                       .subDict(multiRegionCouplingDict.subDict("regionSolvers").toc()[MPsolvI])
                       .found("multiScaleLoopCoeffs")
                    )
                    {
                        dictionary mSLCDict = 
                        (
                            multiRegionCouplingDict
                            .subDict("regionSolvers")
                            .subDict(multiRegionCouplingDict.subDict("regionSolvers").toc()[MPsolvI])
                            .subDict("multiScaleLoopCoeffs")
                        );

                        vectorList locations = mSLCDict.get<vectorList>("locations");

                        word regionToReplicate = mSLCDict.get<word>("regionToReplicate");

                        forAll(locations, locI)
                        {
                            meshNames.append(regionToReplicate + Foam::name(locI));
                        }

                    }

                }
                else
                {
                    word solverIName(multiRegionCouplingDict
                    .subDict("regionSolvers")
                    .subDict(multiRegionCouplingDict.subDict("regionSolvers").toc()[MPsolvI])
                    .subDict("subSolvers")
                    .get<word>(subSolvers[solvI]));

                    if(!(availableSolvers.found(solverIName)))
                    {
                        FatalErrorInFunction <<
                        "Solver " << solverIName <<
                        " does not exist. Possible solvers are" <<
                        Foam::solver::dynamicFvMeshConstructorTablePtr_->toc()
                        <<endl<<exit(FatalError);
                    }
                }
            }
        }
    }

    meshes_.setSize(meshNames.size());

    forAll(meshNames, meshI)
    {
        meshes_.set
        (
            meshI,
            Foam::dynamicFvMesh::New
            (
                IOobject
                (
                    meshNames[meshI],
                    runTime.name(),
                    runTime,
                    IOobject::MUST_READ
                )
            )
        );
    }

    // Set size of list of (possibly) baffleLess meshes
    mappingMeshes_.setSize(meshes_.size());
    // Set size of list of couplingFields
    scalarCouplingFields_.setSize(meshes_.size());
    vectorCouplingFields_.setSize(meshes_.size());
    couplingFields_.setSize(meshes_.size());

    createBaffleLessMeshes(runTime);
    //createCouplingFields(runTime);


    // Create mappings
    mappingList_.setSize(meshes_.size());

    forAll(meshes_, i)
    {
        mappingList_.set
        (
            i,
            new PtrList<meshToMesh>
            (
                meshes_.size()
            )
        );
    }

    const label nMappings(meshes_.size()*meshes_.size());
    cachedSrcToTgtCellAddr_.setSize(nMappings);
    cachedSrcToTgtCellWght_.setSize(nMappings);
    cachedSrcToTgtMaps_.setSize(nMappings);
    cachedMappingDistributed_.setSize(nMappings, false);
    useCachedMapping_.setSize(nMappings, false);
    sourceCellZoneMasks_.setSize(nMappings);
    targetCellZoneMasks_.setSize(nMappings);
    useSourceCellZoneSelection_.setSize(nMappings, false);
    useTargetCellZoneSelection_.setSize(nMappings, false);

    // Loop over all regions
    forAll(meshes_, i)
    {
        // Check if i find entry in the meshHandler dict
        if (mappingDict_.found(meshes_[i].name()))
        {
            // Loop over all other regions
            forAll(meshes_, j)
            {
                // Check if i find entry in the meshHandler subDict
                if (mappingDict_.subDict(meshes_[i].name()).found(meshes_[j].name()))
                {
                    const dictionary iTojRegionmappingDict
                    (
                        mappingDict_.subDict(meshes_[i].name()).subDict(meshes_[j].name())
                    );

                    bool removeBaffles(false);
                    if(runTime.controlDict().found("removeBaffles"))
                    {
                        removeBaffles= runTime.controlDict().
                        subDict("removeBaffles").
                        getOrDefault<bool>(meshes_[j].name(),false);
                    }

                    const word interpolationMethodWord
                    (
                        iTojRegionmappingDict.getOrDefault<word>
                        (
                            "mapMethod",
                            iTojRegionmappingDict.getOrDefault<word>
                            (
                                "method",
                                "cellVolumeWeight"
                            )
                        )
                    );

                    const meshToMesh::interpolationMethod interpolationMethod
                    (
                        interpolationMethodFromWord(interpolationMethodWord)
                    );
                    const word interpolationMethodKey
                    (
                        interpolationMethodName(interpolationMethod)
                    );
                    const label mappingStorageI(mappingStorageIndex(i, j));
                    const fvMesh& mappingSourceMesh
                    (
                        removeBaffles
                            ? mappingMeshes_[j]
                            : meshes_[j]
                    );
                    const word mappingSourceMeshName
                    (
                        removeBaffles
                            ? mappingSourceMesh.name()
                            : meshes_[j].name()
                    );
                    const word mappingCacheName
                    (
                        mappingCacheBaseName
                        (
                            meshes_[i].name(),
                            mappingSourceMeshName,
                            interpolationMethodKey
                        )
                    );
                    const bool cacheableMapping
                    (
                        interpolationMethod
                     != meshToMesh::interpolationMethod::imCorrectedCellVolumeWeight
                    );
                    const wordList sourceCellZones
                    (
                        iTojRegionmappingDict.getOrDefault<wordList>
                        (
                            "sourceCellZones",
                            wordList()
                        )
                    );
                    const wordList targetCellZones
                    (
                        iTojRegionmappingDict.getOrDefault<wordList>
                        (
                            "targetCellZones",
                            wordList()
                        )
                    );
                    const bool useCellZoneSelection
                    (
                        sourceCellZones.size() || targetCellZones.size()
                    );

                    if
                    (
                        useCellZoneSelection
                     && interpolationMethod
                     != meshToMesh::interpolationMethod::imCellVolumeWeight
                    )
                    {
                        FatalErrorInFunction
                            << "Mapping from " << meshes_[j].name()
                            << " to " << meshes_[i].name()
                            << " uses cell-zone selection, which currently "
                            << "requires mapMethod cellVolumeWeight."
                            << exit(FatalError);
                    }

                    if (sourceCellZones.size())
                    {
                        sourceCellZoneMasks_[mappingStorageI] = cellZoneMask
                        (
                            mappingSourceMesh,
                            sourceCellZones,
                            "sourceCellZones"
                        );
                        useSourceCellZoneSelection_[mappingStorageI] = true;
                    }

                    if (targetCellZones.size())
                    {
                        targetCellZoneMasks_[mappingStorageI] = cellZoneMask
                        (
                            meshes_[i],
                            targetCellZones,
                            "targetCellZones"
                        );
                        useTargetCellZoneSelection_[mappingStorageI] = true;
                    }

                    if
                    (
                        enableMappingCache
                     && cacheableMapping
                     && readCachedMapping
                        (
                            runTime,
                            i,
                            mappingSourceMesh,
                            mappingCacheName,
                            interpolationMethodKey,
                            mappingStorageI
                        )
                    )
                    {
                        useCachedMapping_[mappingStorageI] = true;

                        if
                        (
                            interpolationMethod
                         == meshToMesh::interpolationMethod::imDirect
                        )
                        {
                            checkDirectMapping
                            (
                                cachedSrcToTgtCellAddr_[mappingStorageI],
                                meshes_[i],
                                mappingSourceMesh,
                                mappingSourceMeshName
                            );
                        }

                        Info<< "Read cached mapping " << mappingCacheName
                            << " for " << meshes_[j].name()
                            << " -> " << meshes_[i].name()
                            << nl << endl;
                    }
                    else
                    {
                        if (!cacheableMapping)
                        {
                            Info<< "Region mapping " << mappingCacheName
                                << " uses correctedCellVolumeWeight and will "
                                << "be recomputed to preserve second-order "
                                << "mapping corrections."
                                << nl << endl;
                        }

                        mappingList_[i].set
                        (
                            j,
                            new meshToMesh
                            (
                                meshes_[i],
                                mappingSourceMesh,
                                interpolationMethod,
                                Foam::meshToMesh::procMapMethod::pmAABB,
                                false
                            )
                        );

                        if
                        (
                            interpolationMethod
                         == meshToMesh::interpolationMethod::imDirect
                        )
                        {
                            checkDirectMapping
                            (
                                mappingList_[i][j].srcToTgtCellAddr(),
                                meshes_[i],
                                mappingSourceMesh,
                                mappingSourceMeshName
                            );
                        }

                        if (enableMappingCache && cacheableMapping)
                        {
                            writeCachedMapping
                            (
                                runTime,
                                i,
                                mappingCacheName,
                                interpolationMethodKey,
                                mappingList_[i][j]
                            );
                        }

                        // Apply selected cell-zone masks through the cached
                        // addressing path, which also handles distributed maps.
                        if (useCellZoneSelection)
                        {
                            cachedSrcToTgtCellAddr_[mappingStorageI] =
                                mappingList_[i][j].srcToTgtCellAddr();
                            cachedSrcToTgtCellWght_[mappingStorageI] =
                                mappingList_[i][j].srcToTgtCellWght();
                            cachedMappingDistributed_[mappingStorageI] =
                                mappingList_[i][j].distributed();

                            if (cachedMappingDistributed_[mappingStorageI])
                            {
                                cachedSrcToTgtMaps_.set
                                (
                                    mappingStorageI,
                                    new mapDistribute
                                    (
                                        *mappingList_[i][j].hasTgtMap()
                                    )
                                );
                            }

                            useCachedMapping_[mappingStorageI] = true;
                        }
                    }
                }
            }
        }
    }
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::meshHandler::~meshHandler()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::label Foam::meshHandler::mappingStorageIndex
(
    const label tgtFieldLabel,
    const label srcFieldLabel
) const
{
    return (tgtFieldLabel*meshes_.size() + srcFieldLabel);
}


Foam::word Foam::meshHandler::mappingCacheBaseName
(
    const word& tgtRegionName,
    const word& srcRegionName,
    const word& interpolationMethodName
) const
{
    return
        "regionToRegionMap_"
      + tgtRegionName
      + "_from_"
      + srcRegionName
      + "_"
      + interpolationMethodName;
}


Foam::meshToMesh::interpolationMethod
Foam::meshHandler::interpolationMethodFromWord
(
    const word& interpolationMethodName
) const
{
    if
    (
        interpolationMethodName == "cellVolumeWeight"
     || interpolationMethodName == "volWeighted"
     || interpolationMethodName == "volumeWeighted"
    )
    {
        return meshToMesh::interpolationMethod::imCellVolumeWeight;
    }
    if
    (
        interpolationMethodName == "correctedCellVolumeWeight"
     || interpolationMethodName == "correctedVolWeighted"
     || interpolationMethodName == "correctedVolumeWeighted"
    )
    {
        return meshToMesh::interpolationMethod::imCorrectedCellVolumeWeight;
    }
    if
    (
        interpolationMethodName == "mapNearest"
     || interpolationMethodName == "nearest"
    )
    {
        return meshToMesh::interpolationMethod::imMapNearest;
    }
    if (interpolationMethodName == "direct")
    {
        return meshToMesh::interpolationMethod::imDirect;
    }

    FatalErrorInFunction
        << "Unknown region mapping method " << interpolationMethodName << ". "
        << "Supported methods are: cellVolumeWeight, "
        << "correctedCellVolumeWeight, mapNearest, direct."
        << exit(FatalError);

    return meshToMesh::interpolationMethod::imCellVolumeWeight;
}


Foam::word Foam::meshHandler::interpolationMethodName
(
    const meshToMesh::interpolationMethod interpolationMethod
) const
{
    switch (interpolationMethod)
    {
        case meshToMesh::interpolationMethod::imCellVolumeWeight:
            return "cellVolumeWeight";
        case meshToMesh::interpolationMethod::imCorrectedCellVolumeWeight:
            return "correctedCellVolumeWeight";
        case meshToMesh::interpolationMethod::imMapNearest:
            return "mapNearest";
        case meshToMesh::interpolationMethod::imDirect:
            return "direct";
        default:
            FatalErrorInFunction
                << "Unsupported interpolation method enum value."
                << exit(FatalError);
            return "cellVolumeWeight";
    }
}


void Foam::meshHandler::checkDirectMapping
(
    const labelListList& tgtCellSources,
    const fvMesh& tgtMesh,
    const fvMesh& srcMesh,
    const word& srcRegionName
) const
{
    // Centres of the target cells that received no source cell
    DynamicList<point> unmapped;
    forAll(tgtCellSources, celli)
    {
        if (tgtCellSources[celli].empty())
        {
            unmapped.append(tgtMesh.cellCentres()[celli]);
        }
    }

    const label nUnmapped(returnReduce(unmapped.size(), sumOp<label>()));

    if (!nUnmapped)
    {
        return;
    }

    // Which of them lie inside the source mesh. In parallel every rank
    // tests the unmapped centres of all ranks against its part of the
    // source mesh (one gather, only of the unmapped cells)
    List<pointField> procUnmapped(Pstream::nProcs());
    procUnmapped[Pstream::myProcNo()] = unmapped;
    Pstream::allGatherList(procUnmapped);

    label nTotal(0);
    forAll(procUnmapped, proci)
    {
        nTotal += procUnmapped[proci].size();
    }

    boolList inside(nTotal, false);
    if (srcMesh.nCells())
    {
        const indexedOctree<treeDataCell>& srcTree = srcMesh.cellTree();

        label i(0);
        forAll(procUnmapped, proci)
        {
            for (const point& pt : procUnmapped[proci])
            {
                inside[i++] = (srcTree.findInside(pt) != -1);
            }
        }
    }
    Pstream::listCombineReduce(inside, orEqOp<bool>());

    label nInside(0);
    for (const bool in : inside)
    {
        if (in)
        {
            ++nInside;
        }
    }

    const label nCells(returnReduce(tgtCellSources.size(), sumOp<label>()));
    const word& tgtRegionName(tgtMesh.name());

    if (nInside)
    {
        FatalErrorInFunction
            << "Region mapping " << srcRegionName << " -> " << tgtRegionName
            << " with mapMethod direct left " << nInside << " of "
            << nCells << " cells of region " << tgtRegionName
            << " without a source cell, although their centres lie inside"
            << " region " << srcRegionName << ": they would keep their old"
            << " values";
        if (nUnmapped > nInside)
        {
            FatalError
                << " (another " << nUnmapped - nInside << " unmapped cells"
                << " lie outside region " << srcRegionName << ")";
        }
        FatalError
            << "." << nl
            << "    mapMethod direct walks the cells connected to its first"
            << " seed and does not re-seed, so it misses mesh parts that are"
            << " not connected to it (e.g. separate walls). In parallel, a"
            << " piece of a processor domain that is not connected to the"
            << " rest of it (e.g. a thin wall cut by the decomposition) can"
            << " be missed in the same way." << nl
            << "    Use mapMethod mapNearest (exact on identical meshes) or"
            << " cellVolumeWeight in system/regionsDict, mappings "
            << tgtRegionName << " { " << srcRegionName << " { ... } }."
            << exit(FatalError);
    }

    WarningInFunction
        << "Region mapping " << srcRegionName << " -> " << tgtRegionName
        << " with mapMethod direct: " << nUnmapped << " of " << nCells
        << " cells of region " << tgtRegionName << " lie outside region "
        << srcRegionName << " and are not mapped (partial overlap of the"
        << " meshes); they keep their values." << endl;
}


Foam::boolList Foam::meshHandler::cellZoneMask
(
    const fvMesh& mesh,
    const wordList& zoneNames,
    const word& selectorName
) const
{
    boolList selectedCells(mesh.nCells(), false);

    forAll(zoneNames, zoneI)
    {
        const label zoneId(mesh.cellZones().findZoneID(zoneNames[zoneI]));

        if (zoneId < 0)
        {
            FatalErrorInFunction
                << selectorName << " contains cell zone " << zoneNames[zoneI]
                << ", which does not exist on region " << mesh.name()
                << ". Available cell zones are " << mesh.cellZones().names()
                << exit(FatalError);
        }

        forAll(mesh.cellZones()[zoneId], zoneCellI)
        {
            selectedCells[mesh.cellZones()[zoneId][zoneCellI]] = true;
        }
    }

    label nSelected(0);
    scalar selectedVolume(0.0);

    forAll(selectedCells, cellI)
    {
        if (selectedCells[cellI])
        {
            ++nSelected;
            selectedVolume += mesh.V()[cellI];
        }
    }

    Info<< selectorName << " on region " << mesh.name()
        << " selects " << returnReduce(nSelected, sumOp<label>())
        << " cells with total volume "
        << returnReduce(selectedVolume, sumOp<scalar>()) << nl << endl;

    return selectedCells;
}


bool Foam::meshHandler::readCachedMapping
(
    const Time& runTime,
    const label tgtFieldLabel,
    const fvMesh& srcMesh,
    const word& mappingCacheBaseName,
    const word& interpolationMethodName,
    const label mappingStorageI
)
{
    bool cacheValid(true);
    const scalar targetVolumeSum(sum(meshes_[tgtFieldLabel].V().field()));
    const scalar sourceVolumeSum(sum(srcMesh.V().field()));
    const vector targetCellCentreSum
    (
        sum(meshes_[tgtFieldLabel].C().field())
    );
    const vector sourceCellCentreSum(sum(srcMesh.C().field()));
    const vector targetPointSum(sum(meshes_[tgtFieldLabel].points()));
    const vector sourcePointSum(sum(srcMesh.points()));

    IOobject metadataHeader
    (
        mappingCacheBaseName + "_properties",
        runTime.constant(),
        meshes_[tgtFieldLabel],
        IOobject::READ_IF_PRESENT,
        IOobject::NO_WRITE
    );

    IOobject srcToTgtAddrHeader
    (
        mappingCacheBaseName + "_srcToTgtCellAddr",
        runTime.constant(),
        meshes_[tgtFieldLabel],
        IOobject::READ_IF_PRESENT,
        IOobject::NO_WRITE
    );
    IOobject srcToTgtWghtHeader
    (
        mappingCacheBaseName + "_srcToTgtCellWght",
        runTime.constant(),
        meshes_[tgtFieldLabel],
        IOobject::READ_IF_PRESENT,
        IOobject::NO_WRITE
    );
    IOobject srcToTgtMapHeader
    (
        mappingCacheBaseName + "_srcToTgtMap",
        runTime.constant(),
        meshes_[tgtFieldLabel],
        IOobject::READ_IF_PRESENT,
        IOobject::NO_WRITE
    );

    bool cacheFilesPresent
    (
        fileHandler().isFile(metadataHeader.objectPath())
     || fileHandler().isFile(srcToTgtAddrHeader.objectPath())
     || fileHandler().isFile(srcToTgtWghtHeader.objectPath())
     || fileHandler().isFile(srcToTgtMapHeader.objectPath())
    );

    const bool metadataHeaderOk
    (
        metadataHeader.typeHeaderOk<localIOdictionary>(false)
    );
    const bool addressHeaderOk
    (
        srcToTgtAddrHeader.typeHeaderOk<IOList<labelList>>(false)
    );
    const bool weightHeaderOk
    (
        srcToTgtWghtHeader.typeHeaderOk<IOList<scalarList>>(false)
    );

    cacheValid = metadataHeaderOk && addressHeaderOk && weightHeaderOk;

    if (!cacheValid && cacheFilesPresent)
    {
        WarningInFunction
            << "Mapping-cache header check failed on processor "
            << UPstream::myProcNo() << " for " << mappingCacheBaseName << nl
            << "    properties: " << metadataHeaderOk << " ("
            << metadataHeader.objectPath() << ")" << nl
            << "    address: " << addressHeaderOk << " ("
            << srcToTgtAddrHeader.objectPath() << ")" << nl
            << "    weights: " << weightHeaderOk << " ("
            << srcToTgtWghtHeader.objectPath() << ")" << endl;
    }

    bool mappingDistributed(false);
    labelListList srcToTgtCellAddr;
    scalarListList srcToTgtCellWght;
    autoPtr<mapDistribute> srcToTgtMap;

    if (cacheValid)
    {
        const localIOdictionary metadata(metadataHeader);
        const bool metadataComplete
        (
            metadata.found("cacheVersion")
         && metadata.found("mapMethod")
         && metadata.found("targetRegion")
         && metadata.found("sourceRegion")
         && metadata.found("nProcessors")
         && metadata.found("processor")
         && metadata.found("distributed")
         && metadata.found("targetCells")
         && metadata.found("sourceCells")
         && metadata.found("targetPoints")
         && metadata.found("sourcePoints")
         && metadata.found("signaturePrecision")
         && metadata.found("targetVolumeSum")
         && metadata.found("sourceVolumeSum")
         && metadata.found("targetCellCentreSum")
         && metadata.found("sourceCellCentreSum")
         && metadata.found("targetPointSum")
         && metadata.found("sourcePointSum")
        );

        cacheValid = metadataComplete;

        if (!cacheValid)
        {
            WarningInFunction
                << "Mapping-cache metadata is incomplete on processor "
                << UPstream::myProcNo() << " for " << mappingCacheBaseName
                << nl << "    signaturePrecision present: "
                << metadata.found("signaturePrecision")
                << endl;
        }

        if (cacheValid)
        {
            mappingDistributed = metadata.get<bool>("distributed");
            const label cachedVersion(metadata.get<label>("cacheVersion"));
            const word cachedMethod(metadata.get<word>("mapMethod"));
            const word cachedTargetRegion
            (
                metadata.get<word>("targetRegion")
            );
            const word cachedSourceRegion
            (
                metadata.get<word>("sourceRegion")
            );
            const label cachedNProcessors(metadata.get<label>("nProcessors"));
            const label cachedProcessor(metadata.get<label>("processor"));
            const label cachedTargetCells(metadata.get<label>("targetCells"));
            const label cachedSourceCells(metadata.get<label>("sourceCells"));
            const label cachedTargetPoints(metadata.get<label>("targetPoints"));
            const label cachedSourcePoints(metadata.get<label>("sourcePoints"));
            const label cachedSignaturePrecision
            (
                metadata.get<label>("signaturePrecision")
            );

            cacheValid =
                cachedVersion == mappingCacheFormatVersion
             && cachedMethod == interpolationMethodName
             && cachedTargetRegion == meshes_[tgtFieldLabel].name()
             && cachedSourceRegion == srcMesh.name()
             && cachedNProcessors == UPstream::nProcs()
             && cachedProcessor == UPstream::myProcNo()
             && cachedTargetCells == meshes_[tgtFieldLabel].nCells()
             && cachedSourceCells == srcMesh.nCells()
             && cachedTargetPoints == meshes_[tgtFieldLabel].nPoints()
             && cachedSourcePoints == srcMesh.nPoints()
             && cachedSignaturePrecision == mappingCacheSignaturePrecision;

            if (!cacheValid)
            {
                WarningInFunction
                    << "Mapping-cache identity check failed on processor "
                    << UPstream::myProcNo() << " for "
                    << mappingCacheBaseName << nl
                    << "    version: cached=" << cachedVersion
                    << ", current=" << mappingCacheFormatVersion << nl
                    << "    method: cached=" << cachedMethod
                    << ", current=" << interpolationMethodName << nl
                    << "    target region: cached=" << cachedTargetRegion
                    << ", current=" << meshes_[tgtFieldLabel].name() << nl
                    << "    source region: cached=" << cachedSourceRegion
                    << ", current=" << srcMesh.name() << nl
                    << "    nProcessors: cached=" << cachedNProcessors
                    << ", current=" << UPstream::nProcs() << nl
                    << "    processor: cached=" << cachedProcessor
                    << ", current=" << UPstream::myProcNo() << nl
                    << "    target cells: cached=" << cachedTargetCells
                    << ", current=" << meshes_[tgtFieldLabel].nCells() << nl
                    << "    source cells: cached=" << cachedSourceCells
                    << ", current=" << srcMesh.nCells() << nl
                    << "    target points: cached=" << cachedTargetPoints
                    << ", current=" << meshes_[tgtFieldLabel].nPoints() << nl
                    << "    source points: cached=" << cachedSourcePoints
                    << ", current=" << srcMesh.nPoints() << nl
                    << "    signature precision: cached="
                    << cachedSignaturePrecision << ", current="
                    << mappingCacheSignaturePrecision << endl;
            }
        }

        if (cacheValid)
        {
            const scalar signatureTolerance(1e-10);
            const scalar cachedTargetVolume
            (
                metadata.get<scalar>("targetVolumeSum")
            );
            const scalar cachedSourceVolume
            (
                metadata.get<scalar>("sourceVolumeSum")
            );
            const vector cachedTargetCellCentre
            (
                metadata.get<vector>("targetCellCentreSum")
            );
            const vector cachedSourceCellCentre
            (
                metadata.get<vector>("sourceCellCentreSum")
            );
            const vector cachedTargetPoint
            (
                metadata.get<vector>("targetPointSum")
            );
            const vector cachedSourcePoint
            (
                metadata.get<vector>("sourcePointSum")
            );

            const scalar targetVolumeDifference
            (
                mag(cachedTargetVolume - targetVolumeSum)
            );
            const scalar sourceVolumeDifference
            (
                mag(cachedSourceVolume - sourceVolumeSum)
            );
            const scalar targetCellCentreDifference
            (
                mag(cachedTargetCellCentre - targetCellCentreSum)
            );
            const scalar sourceCellCentreDifference
            (
                mag(cachedSourceCellCentre - sourceCellCentreSum)
            );
            const scalar targetPointDifference
            (
                mag(cachedTargetPoint - targetPointSum)
            );
            const scalar sourcePointDifference
            (
                mag(cachedSourcePoint - sourcePointSum)
            );

            const scalar targetVolumeTolerance
            (
                signatureTolerance*max
                (
                    scalar(1),
                    max(mag(cachedTargetVolume), mag(targetVolumeSum))
                )
            );
            const scalar sourceVolumeTolerance
            (
                signatureTolerance*max
                (
                    scalar(1),
                    max(mag(cachedSourceVolume), mag(sourceVolumeSum))
                )
            );
            const scalar targetCellCentreTolerance
            (
                signatureTolerance*max
                (
                    scalar(1),
                    max
                    (
                        mag(cachedTargetCellCentre),
                        mag(targetCellCentreSum)
                    )
                )
            );
            const scalar sourceCellCentreTolerance
            (
                signatureTolerance*max
                (
                    scalar(1),
                    max
                    (
                        mag(cachedSourceCellCentre),
                        mag(sourceCellCentreSum)
                    )
                )
            );
            const scalar targetPointTolerance
            (
                signatureTolerance*max
                (
                    scalar(1),
                    max(mag(cachedTargetPoint), mag(targetPointSum))
                )
            );
            const scalar sourcePointTolerance
            (
                signatureTolerance*max
                (
                    scalar(1),
                    max(mag(cachedSourcePoint), mag(sourcePointSum))
                )
            );

            cacheValid =
                targetVolumeDifference <= targetVolumeTolerance
             && sourceVolumeDifference <= sourceVolumeTolerance
             && targetCellCentreDifference <= targetCellCentreTolerance
             && sourceCellCentreDifference <= sourceCellCentreTolerance
             && targetPointDifference <= targetPointTolerance
             && sourcePointDifference <= sourcePointTolerance;

            if (!cacheValid)
            {
                WarningInFunction
                    << "Mapping-cache geometry signature check failed on "
                    << "processor " << UPstream::myProcNo() << " for "
                    << mappingCacheBaseName << nl
                    << "    target volume: cached=" << cachedTargetVolume
                    << ", current=" << targetVolumeSum
                    << ", difference=" << targetVolumeDifference
                    << ", tolerance=" << targetVolumeTolerance << nl
                    << "    source volume: cached=" << cachedSourceVolume
                    << ", current=" << sourceVolumeSum
                    << ", difference=" << sourceVolumeDifference
                    << ", tolerance=" << sourceVolumeTolerance << nl
                    << "    target cell-centre sum: cached="
                    << cachedTargetCellCentre << ", current="
                    << targetCellCentreSum << ", difference="
                    << targetCellCentreDifference << ", tolerance="
                    << targetCellCentreTolerance << nl
                    << "    source cell-centre sum: cached="
                    << cachedSourceCellCentre << ", current="
                    << sourceCellCentreSum << ", difference="
                    << sourceCellCentreDifference << ", tolerance="
                    << sourceCellCentreTolerance << nl
                    << "    target point sum: cached=" << cachedTargetPoint
                    << ", current=" << targetPointSum << ", difference="
                    << targetPointDifference << ", tolerance="
                    << targetPointTolerance << nl
                    << "    source point sum: cached=" << cachedSourcePoint
                    << ", current=" << sourcePointSum << ", difference="
                    << sourcePointDifference << ", tolerance="
                    << sourcePointTolerance << endl;
            }
        }
    }

    if (cacheValid)
    {
        IOList<labelList> cachedAddr(srcToTgtAddrHeader);
        IOList<scalarList> cachedWght(srcToTgtWghtHeader);
        srcToTgtCellAddr = cachedAddr;
        srcToTgtCellWght = cachedWght;

        cacheValid =
            srcToTgtCellAddr.size() == srcToTgtCellWght.size()
         && srcToTgtCellAddr.size() == meshes_[tgtFieldLabel].nCells();

        if (!cacheValid)
        {
            WarningInFunction
                << "Mapping-cache addressing size check failed on processor "
                << UPstream::myProcNo() << " for " << mappingCacheBaseName
                << ": addresses=" << srcToTgtCellAddr.size()
                << ", weights=" << srcToTgtCellWght.size()
                << ", target cells=" << meshes_[tgtFieldLabel].nCells()
                << endl;
        }
    }

    if (cacheValid && mappingDistributed)
    {
        cacheValid = srcToTgtMapHeader.typeHeaderOk<IOmapDistribute>(false);
        if (!cacheValid)
        {
            WarningInFunction
                << "Mapping-cache distribute-map header check failed on "
                << "processor " << UPstream::myProcNo() << " for "
                << mappingCacheBaseName << " (" << srcToTgtMapHeader.objectPath()
                << ")" << endl;
        }

        if (cacheValid)
        {
            IOmapDistribute cachedMap(srcToTgtMapHeader);
            cacheValid =
                cachedMap.subMap().size() == UPstream::nProcs()
             && cachedMap.constructMap().size() == UPstream::nProcs();

            if (!cacheValid)
            {
                WarningInFunction
                    << "Mapping-cache distribute-map size check failed on "
                    << "processor " << UPstream::myProcNo() << " for "
                    << mappingCacheBaseName << ": sub-map="
                    << cachedMap.subMap().size() << ", construct-map="
                    << cachedMap.constructMap().size() << ", nProcessors="
                    << UPstream::nProcs() << endl;
            }

            if (cacheValid)
            {
                srcToTgtMap.reset(new mapDistribute(cachedMap));
            }
        }
    }

    if (cacheValid)
    {
        const label maxSrcAddr
        (
            mappingDistributed
                ? srcToTgtMap().constructSize()
                : srcMesh.nCells()
        );

        label invalidCell(-1);
        label invalidAddress(-1);
        label invalidSourceCell(-1);
        bool addressWeightSizeMismatch(false);

        forAll(srcToTgtCellAddr, cellI)
        {
            if
            (
                srcToTgtCellAddr[cellI].size()
             != srcToTgtCellWght[cellI].size()
            )
            {
                cacheValid = false;
                invalidCell = cellI;
                addressWeightSizeMismatch = true;
                break;
            }

            forAll(srcToTgtCellAddr[cellI], addrI)
            {
                const label srcCellI(srcToTgtCellAddr[cellI][addrI]);
                if (srcCellI < 0 || srcCellI >= maxSrcAddr)
                {
                    cacheValid = false;
                    invalidCell = cellI;
                    invalidAddress = addrI;
                    invalidSourceCell = srcCellI;
                    break;
                }
            }

            if (!cacheValid)
            {
                break;
            }
        }

        if (!cacheValid)
        {
            if (addressWeightSizeMismatch)
            {
                WarningInFunction
                    << "Mapping-cache addressing contents check failed on "
                    << "processor " << UPstream::myProcNo() << " for "
                    << mappingCacheBaseName << ": target cell=" << invalidCell
                    << ", addresses=" << srcToTgtCellAddr[invalidCell].size()
                    << ", weights=" << srcToTgtCellWght[invalidCell].size()
                    << endl;
            }
            else
            {
                WarningInFunction
                    << "Mapping-cache addressing contents check failed on "
                    << "processor " << UPstream::myProcNo() << " for "
                    << mappingCacheBaseName << ": target cell=" << invalidCell
                    << ", address index=" << invalidAddress
                    << ", source cell=" << invalidSourceCell
                    << ", valid range=[0, " << maxSrcAddr << ')' << endl;
            }
        }
    }

    if (UPstream::parRun())
    {
        cacheValid = returnReduceAnd(cacheValid);
        cacheFilesPresent = returnReduceOr(cacheFilesPresent);
    }

    if (!cacheValid)
    {
        if (cacheFilesPresent)
        {
            WarningInFunction
                << "Cached mapping " << mappingCacheBaseName
                << " is missing or incompatible. Recomputing mapping."
                << endl;
        }
        return false;
    }

    cachedSrcToTgtCellAddr_[mappingStorageI] = srcToTgtCellAddr;
    cachedSrcToTgtCellWght_[mappingStorageI] = srcToTgtCellWght;
    cachedMappingDistributed_[mappingStorageI] = mappingDistributed;

    if (mappingDistributed)
    {
        cachedSrcToTgtMaps_.set
        (
            mappingStorageI,
            srcToTgtMap.release()
        );
    }

    return true;
}


void Foam::meshHandler::writeCachedMapping
(
    const Time& runTime,
    const label tgtFieldLabel,
    const word& mappingCacheBaseName,
    const word& interpolationMethodName,
    const meshToMesh& mapper
) const
{
    // dictionary::add serializes scalar and vector values into tokens.
    const unsigned int previousWritePrecision
    (
        IOstream::defaultPrecision(mappingCacheSignaturePrecision)
    );

    dictionary metadata;
    metadata.add("cacheVersion", mappingCacheFormatVersion);
    metadata.add("mapMethod", interpolationMethodName);
    metadata.add("targetRegion", mapper.srcRegion().name());
    metadata.add("sourceRegion", mapper.tgtRegion().name());
    metadata.add("nProcessors", UPstream::nProcs());
    metadata.add("processor", UPstream::myProcNo());
    metadata.add("distributed", mapper.distributed());
    metadata.add("targetCells", mapper.srcRegion().nCells());
    metadata.add("sourceCells", mapper.tgtRegion().nCells());
    metadata.add("targetPoints", mapper.srcRegion().nPoints());
    metadata.add("sourcePoints", mapper.tgtRegion().nPoints());
    metadata.add("signaturePrecision", mappingCacheSignaturePrecision);
    metadata.add
    (
        "targetVolumeSum",
        sum(meshes_[tgtFieldLabel].V().field())
    );
    metadata.add("sourceVolumeSum", sum(mapper.tgtRegion().cellVolumes()));
    metadata.add
    (
        "targetCellCentreSum",
        sum(meshes_[tgtFieldLabel].C().field())
    );
    metadata.add("sourceCellCentreSum", sum(mapper.tgtRegion().cellCentres()));
    metadata.add("targetPointSum", sum(meshes_[tgtFieldLabel].points()));
    metadata.add("sourcePointSum", sum(mapper.tgtRegion().points()));

    localIOdictionary cacheMetadata
    (
        IOobject
        (
            mappingCacheBaseName + "_properties",
            runTime.constant(),
            meshes_[tgtFieldLabel],
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        metadata
    );
    cacheMetadata.writeObject
    (
        IOstreamOption(IOstreamOption::ASCII),
        true
    );

    if (mapper.distributed())
    {
        IOmapDistribute srcToTgtMap
        (
            IOobject
            (
                mappingCacheBaseName + "_srcToTgtMap",
                runTime.constant(),
                meshes_[tgtFieldLabel],
                IOobject::NO_READ,
                IOobject::AUTO_WRITE
            ),
            *mapper.hasTgtMap()
        );
        srcToTgtMap.writeObject
        (
            IOstreamOption(IOstreamOption::BINARY),
            true
        );
    }

    IOList<labelList> srcToTgtCellAddr
    (
        IOobject
        (
            mappingCacheBaseName + "_srcToTgtCellAddr",
            runTime.constant(),
            meshes_[tgtFieldLabel],
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mapper.srcToTgtCellAddr()
    );
    srcToTgtCellAddr.writeObject
    (
        IOstreamOption(IOstreamOption::BINARY),
        true
    );

    IOList<scalarList> srcToTgtCellWght
    (
        IOobject
        (
            mappingCacheBaseName + "_srcToTgtCellWght",
            runTime.constant(),
            meshes_[tgtFieldLabel],
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mapper.srcToTgtCellWght()
    );
    srcToTgtCellWght.writeObject
    (
        IOstreamOption(IOstreamOption::BINARY),
        true
    );

    IOstream::defaultPrecision(previousWritePrecision);

}


void Foam::meshHandler::mapAllFields(const Time& runTime)
{
    forAll(meshes_, i)
    {
        forAll(meshes_, j)
        {
            if (mappingDict_.subDict(meshes_[i].name()).found(meshes_[j].name()))
            {
                dictionary iTojRegionmappingDict_(mappingDict_.subDict(meshes_[i].name()).subDict(meshes_[j].name()));
                List<word> targetFields(iTojRegionmappingDict_.getOrDefault<List<word>>("targetFields", List<word>::null()));
                List<word> sourceFields(iTojRegionmappingDict_.getOrDefault<List<word>>("sourceFields",List<word>::null()));
                // List<word> fieldTypes(iTojRegionmappingDict_.getOrDefault<List<word>>("fieldTypes",List<word>::null()));

                bool removeBaffles(false);

                if (runTime.controlDict().found("removeBaffles"))
                {
                    const dictionary& removeBafflesDict(runTime.controlDict().subDict("removeBaffles"));

                    if (removeBafflesDict.getOrDefault<bool>(meshes_[j].name(), false))
                    {
                        forAll(sourceFields, sourcei)
                        {
                            sourceFields[sourcei]+=".baffleLess";
                        }
                        removeBaffles = true;
                    }
                }

                if (targetFields.size()!=sourceFields.size())
                {
                    FatalErrorInFunction
                        << "Number of target fields from region "
                        << meshes_[j].name()
                        << " is not equal to number of source fields to region "
                        << mappingMeshes_[i].name() << " !"
                        << exit(FatalError);
                }
                else
                {
                    forAll(sourceFields, fieldi)
                    {
                        map<scalar>(sourceFields[fieldi], targetFields[fieldi],i, j, removeBaffles);
                        map<vector>(sourceFields[fieldi], targetFields[fieldi],i, j, removeBaffles);
                        map<tensor>(sourceFields[fieldi], targetFields[fieldi],i, j, removeBaffles);
                        map<symmTensor>(sourceFields[fieldi], targetFields[fieldi],i, j, removeBaffles);
                    }
                }
            }
        }
    }

}


void Foam::meshHandler::mapTheseFields(const Time& runTime, wordList meshToMap)
{
    forAll(meshes_, i)
    {
        forAll(meshes_, j)
        {
            if(meshToMap.contains(meshes_[i].name()) and meshToMap.contains(meshes_[j].name()))
            {
                if(mappingDict_.subDict(meshes_[i].name()).found(meshes_[j].name()))
                {
                    dictionary iTojRegionmappingDict_(mappingDict_.subDict(meshes_[i].name()).subDict(meshes_[j].name()));
                    List<word> targetFields(iTojRegionmappingDict_.getOrDefault<List<word>>("targetFields", List<word>::null()));
                    List<word> sourceFields(iTojRegionmappingDict_.getOrDefault<List<word>>("sourceFields",List<word>::null()));

                    bool removeBaffles(false);

                    if (runTime.controlDict().found("removeBaffles"))
                    {
                        const dictionary& removeBafflesDict(runTime.controlDict().subDict("removeBaffles"));

                        if (removeBafflesDict.getOrDefault<bool>(meshes_[j].name(), false))
                        {
                            forAll(sourceFields, sourcei)
                            {
                                sourceFields[sourcei]+=".baffleLess";
                            }
                            removeBaffles = true;
                        }
                    }

                    if (targetFields.size() != sourceFields.size())
                    {
                        FatalErrorInFunction
                            << "Number of target fields from region "
                            << meshes_[j].name()
                            << " is not equal to number of source fields to region "
                            << mappingMeshes_[i].name() << "!"
                            << exit(FatalError);
                    }
                    else
                    {
                        forAll(sourceFields, fieldi)
                        {
                            map<scalar>(sourceFields[fieldi], targetFields[fieldi],i, j, removeBaffles);
                            map<vector>(sourceFields[fieldi], targetFields[fieldi],i, j, removeBaffles);
                            map<tensor>(sourceFields[fieldi], targetFields[fieldi],i, j, removeBaffles);
                            map<symmTensor>(sourceFields[fieldi], targetFields[fieldi],i, j, removeBaffles);
                        }
                    }
                }
            }
        }
    }

}



void Foam::meshHandler::checkRenamedPowerTargets() const
{
    forAll(meshes_, i)
    {
        const word& iName(meshes_[i].name());
        if (!mappingDict_.isDict(iName))
        {
            continue;
        }
        for (const entry& e : mappingDict_.subDict(iName))
        {
            if (!e.isDict())
            {
                continue;
            }
            for
            (
                const word& target
              : e.dict().getOrDefault<wordList>("targetFields", wordList())
            )
            {
                if
                (
                    (
                        target == "powerDensityStructure"
                     || target == "powerDensityLiquid"
                    )
                 && !meshes_[i].foundObject<volScalarField>(target)
                )
                {
                    FatalErrorInFunction
                        << "mappings/" << iName << "/" << e.keyword()
                        << " of regionsDict maps to " << target << ", which "
                        << "region " << iName << " does not have. The "
                        << "thermal-hydraulics receives the power per unit "
                        << "cell volume: map cellPowerDensity and "
                        << "secondaryCellPowerDensity of the neutronics to "
                        << "cellPowerDensityStructure and "
                        << "cellPowerDensityLiquid."
                        << exit(FatalError);
                }
            }
        }
    }
}


void Foam::meshHandler::initializeMappedFields
(
    const Time& runTime,
    const bool initializeMappedFields
)
{
    checkRenamedPowerTargets();

    forAll(meshes_, i)
    {
        forAll(meshes_, j)
        {
            if( mappingDict_.subDict(meshes_[i].name()).found(meshes_[j].name()))
            {
                dictionary iTojRegionmappingDict_(mappingDict_.subDict(meshes_[i].name()).subDict(meshes_[j].name()));
                List<word> targetFields(iTojRegionmappingDict_.getOrDefault<List<word>>("targetFields", List<word>::null()));
                List<word> sourceFields(iTojRegionmappingDict_.getOrDefault<List<word>>("sourceFields",List<word>::null()));

                bool removeBaffles(false);

                if (runTime.controlDict().found("removeBaffles"))
                {
                    const dictionary& removeBafflesDict(runTime.controlDict().subDict("removeBaffles"));

                    if (removeBafflesDict.getOrDefault<bool>(meshes_[j].name(), false))
                    {
                        forAll(sourceFields, sourcei)
                        {
                            sourceFields[sourcei] += ".baffleLess";
                        }
                        removeBaffles = true;
                    }
                }

                if (targetFields.size() != sourceFields.size())
                {
                    FatalErrorInFunction
                        << "Number of target fields from region "
                        << meshes_[j].name()
                        << " is not equal to number of source fields to region "
                        << mappingMeshes_[i].name()<<"!"
                        << exit(FatalError);
                }
                else
                {
                    forAll(sourceFields, fieldi)
                    {
                        mapAndWrite<scalar>(sourceFields[fieldi], targetFields[fieldi],i, j, removeBaffles, initializeMappedFields);
                        mapAndWrite<vector>(sourceFields[fieldi], targetFields[fieldi],i, j, removeBaffles, initializeMappedFields);
                        mapAndWrite<tensor>(sourceFields[fieldi], targetFields[fieldi],i, j, removeBaffles, initializeMappedFields);
                        mapAndWrite<symmTensor>(sourceFields[fieldi], targetFields[fieldi],i, j, removeBaffles, initializeMappedFields);
                    }
                }
            }
        }
    }
}


void Foam::meshHandler::createBaffleLessMeshes(const Time& runTime)
{
    forAll(meshes_, regioni)
    {
        autoPtr<fvMesh> baffleLessMesh;

        bool removeBaffleBool(false);

        if (runTime.controlDict().found("removeBaffles"))
        {
            const dictionary& removeBafflesDict = runTime.controlDict().subDict("removeBaffles");
            removeBaffleBool = removeBafflesDict.getOrDefault<bool>(meshes_[regioni].name(), "false");
        }

        if (removeBaffleBool)
        {

            Info<< "Creating baffleless mesh for region " << meshes_[regioni].name()
                << endl;
            if (UPstream::nProcs() > 1)
            {
                Info<< "WARNING: the removeBaffles feature is guaranteed to work only "
                    << "if each processor contains complete pairs of master and slave "
                    << "faces of baffe patches! Otherwise, projection artifacts can "
                    << " still occur" << nl << endl;
            }


            //  Copy internal geometric data from fluidMesh
            pointField points(meshes_[regioni].points());
            faceList faces(meshes_[regioni].faces());
            cellList cells(meshes_[regioni].cells());

            //  Copy boundary geometric data from fluidMesh
            const polyBoundaryMesh& patches = meshes_[regioni].boundaryMesh();
            wordList patchNames(patches.names());
            List<polyPatch*> pList;
            forAll(patchNames, i)
            {
                pList.append
                (
                    new polyPatch
                    (
                        patches[patchNames[i]],
                        patches
                    )
                );
            }

            //  Assemble mesh as copy from points, faces, cells with no boundary
            baffleLessMesh.reset
            (
                new Foam::fvMesh
                (
                    Foam::IOobject
                    (
                        IOobject::groupName(meshes_[regioni].name(), "baffleLess"),
                        runTime.timeName(),
                        runTime,
                        Foam::IOobject::NO_READ
                    ),
                    std::move(points),
                    std::move(faces),
                    std::move(cells)
                )
            );

            

            //  Add boundary data
            baffleLessMesh().addFvPatches(pList);

            //  One of the main issues when passing the actual runTime to removeBaffles
            //  was that the functionObjects execution flags were getting reset to
            //  false. Probably other aspects of runTime were getting modified too. To
            //  avoid all these issues, let removeBaffles operate with a dummy runTime
            //  created on the fly, which is deleted afterwards

            autoPtr<Time> dummyRunTimePtr
            (
                new Time
                (
                    Foam::Time::controlDictName,
                    meshes_[regioni].time().rootPath(),
                    meshes_[regioni].time().caseName()
                )
            );
            removeBaffles(baffleLessMesh(), dummyRunTimePtr());
            dummyRunTimePtr.clear();

            //  Copy mesh zones
            List<pointZone*> pointZonesNB(0);
            List<faceZone*> faceZonesNB(0);
            List<cellZone*> cellZonesNB(0);
            forAll(meshes_[regioni].pointZones().names(), i)
            {
                word name(meshes_[regioni].pointZones().names()[i]);
                const pointZone& origZone(meshes_[regioni].pointZones()[name]);
                pointZonesNB.append
                (
                    new pointZone
                    (
                        name,
                        origZone,
                        i,
                        meshes_[regioni].pointZones()
                    )
                );
            }
            forAll(meshes_[regioni].faceZones().names(), i)
            {
                word name(meshes_[regioni].faceZones().names()[i]);
                const faceZone& origZone(meshes_[regioni].faceZones()[name]);
                faceZonesNB.append
                (
                    new faceZone
                    (
                        name,
                        origZone,
                        origZone.flipMap(),
                        i,
                        meshes_[regioni].faceZones()
                    )
                );
            }
            forAll(meshes_[regioni].cellZones().names(), i)
            {
                word name(meshes_[regioni].cellZones().names()[i]);
                const cellZone& origZone(meshes_[regioni].cellZones()[name]);
                cellZonesNB.append
                (
                    new cellZone
                    (
                        name,
                        origZone,
                        i,
                        meshes_[regioni].cellZones()
                    )
                );
            }
            baffleLessMesh().addZones(pointZonesNB, faceZonesNB, cellZonesNB);
        }
        else
        {
            baffleLessMesh = nullptr;
        }

        mappingMeshes_.set(regioni,baffleLessMesh);
    }
}


void Foam::meshHandler::createCouplingFields(const Time& runTime)
{
    const IOdictionary couplingDict
    (
        IOobject
        (
            "regionsDict",
            runTime.time().system(),
            runTime.db(),
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    );

    const dictionary mappingDict(couplingDict.subDict("mappings"));
    const wordList regionsInDict(mappingDict.toc());

    forAll(meshes_, regioni) //iterate over the meshes
    {
        if (runTime.controlDict().found("removeBaffles"))
        {
            const dictionary& removeBafflesDict = runTime.controlDict().subDict("removeBaffles");
            if (removeBafflesDict.getOrDefault<bool>(meshes_[regioni].name(), false))
            {

                label nCouplingFields(0);

                couplingFields_[regioni].setSize(nCouplingFields+1);

                forAll(regionsInDict, i) //iterate over the regions found in the dictionary
                {
                    if (regionsInDict[i]!=meshes_[regioni].name()) // look for other (than regionMehses_[regioni]) regions source fields
                    {
                        const dictionary regionFromDict(mappingDict.subDict(regionsInDict[i]));
                        const wordList regionsFrom(regionFromDict.toc());
                        // scalarCouplingFields_[regioni].setSize(regionsFrom.size());

                        forAll(regionsFrom, regionFromi)// loop over regions in the sub-dict
                        {
                            if(regionsFrom[regionFromi] == meshes_[regioni].name())// if i find regionMehses_[regioni] in the subdict
                            {
                                const wordList fieldsList(regionFromDict.subDict(regionsFrom[regionFromi]).get<wordList>("sourceFields")); // list of fields to create
                                fvMesh& baffleLessMesh = const_cast<fvMesh&>(meshes_[regioni].time().lookupObject<fvMesh>(meshes_[regioni].name()+".baffleLess"));

                                forAll(fieldsList, fieldi)
                                {
                                   createBaffleLessField<scalar>(fieldsList[fieldi], regioni, baffleLessMesh, nCouplingFields);
                                   createBaffleLessField<vector>(fieldsList[fieldi], regioni, baffleLessMesh, nCouplingFields);
                                   createBaffleLessField<tensor>(fieldsList[fieldi], regioni, baffleLessMesh, nCouplingFields);
                                   createBaffleLessField<symmTensor>(fieldsList[fieldi], regioni, baffleLessMesh, nCouplingFields);
                                   createBaffleLessField<sphericalTensor>(fieldsList[fieldi], regioni, baffleLessMesh, nCouplingFields);
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    Info<< nl;
}

Foam::dynamicFvMesh& Foam::meshHandler::returnMesh(word meshName)
{
    if (meshName == "dummy")
    {
        return meshes_[0];
    }
    else
    {
        bool found(false);
        label meshIndex(0);
        forAll(meshes_, meshI)
        {
            if (meshes_[meshI].name() == meshName)
            {
                meshIndex = meshI;
                found = true;
                break;
            }
        }

        if (found)
        {
            return meshes_[meshIndex];
        }
        else
        {
            FatalErrorInFunction
                << "Mesh " << meshName << " not found" << nl
                << exit(FatalError);

            return meshes_[0]; //return dummy mesh for compiler
        }
    }
}


Foam::fvMesh& Foam::meshHandler::returnMappingMesh(word meshName)
{
    bool found(false);
    label meshIndex(0);
    forAll(mappingMeshes_,meshI)
    {
        if (mappingMeshes_[meshI].name() == (meshName+".baffleLess"))
        {
            found = true;
            meshIndex = meshI;
            break;
        }
    }

    if (found)
    {
        return mappingMeshes_[meshIndex];
    }
    else
    {
        FatalErrorInFunction
            << "Mesh " << meshName << " not found" << nl
            << exit(FatalError);

        return mappingMeshes_[0]; // return dummymesh for compiler
    }
}



void Foam::meshHandler::interpolateAndMapFields(const Time& runTime)
{

    const IOdictionary couplingDict
    (
        IOobject
        (
            "regionsDict",
            runTime.time().system(),
            runTime.db(),
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    );

    if(couplingDict.found("interpolatedMappings"))
    {
        const dictionary interpolatedMappingDict(couplingDict.subDict("interpolatedMappings"));

        forAll(meshes_, regioni)
        {
            if (interpolatedMappingDict.found(meshes_[regioni].name()))
            {
                const dictionary regionToDict(interpolatedMappingDict.subDict(meshes_[regioni].name()));

                scalarList fieldValues(0);
                scalarList xPos(0);
                scalarList yPos(0);
                scalarList zPos(0);

                List<word> regionsFrom(regionToDict.get<List<word>>("sourceRegions"));

                word fieldFromName(regionToDict.get<word>("sourceField"));
                word fieldToName(regionToDict.get<word>("targetField"));

                vector axialDir(regionToDict.get<vector>("axialDirection"));
                scalar magAd = mag(axialDir);
                if (magAd <= VSMALL)
                {
                    FatalErrorInFunction << "axialDirection must be non-zero." << exit(FatalError);
                }
                axialDir /= magAd; // unit axial direction

                scalarList axialLocs(regionToDict.get<List<scalar>>("axialLocations"));

                word interpolationType(regionToDict.get<word>("interpolationType"));

                volScalarField& fieldToBeMapped(const_cast<volScalarField&>(meshes_[regioni].lookupObject<volScalarField>(fieldToName)));

                // Store the old time before the cells are overwritten below
                // (once per time index), as in map()
                fieldToBeMapped.storeOldTimes();


                forAll(regionsFrom, regionFromi)
                {
                    label whichMesh(0);

                    // Get mesh reference
                    forAll(meshes_, i)
                    {
                        if(meshes_[i].name()==regionsFrom[regionFromi])
                            whichMesh = i;
                    }

                    dictionary avgOpts;

                    if (regionToDict.found("averageOptions"))
                    {
                        avgOpts = regionToDict.subDict("averageOptions");
                    }
                    
                    word avgType = avgOpts.get<word>("type");
                    if (avgType != "volumeAverage" and avgType != "patchAverage")
                    {
                        FatalErrorInFunction
                            << "Unknown average type " << avgType
                            << ". Available types: volumeAverage, patchAverage"
                            << exit(FatalError);
                    }

                    scalar dzHalf = 1e-8;
                    if (axialLocs.size() > 1)
                    {
                        scalar minDiff = GREAT;
                        for (auto i = 0; i < axialLocs.size() - 1; ++i)
                        {
                            minDiff = min(minDiff, mag(axialLocs[i+1] - axialLocs[i]));
                        }
                        dzHalf = 0.5*minDiff;
                    }

                    vector centerOfMass
                    (
                        gSum(meshes_[whichMesh].C().field()*meshes_[whichMesh].V().field())
                        / gSum(meshes_[whichMesh].V().field())
                    );

                    const vectorField& C = meshes_[whichMesh].C();
                    const scalarField& V = meshes_[whichMesh].V();
                
                    label patchID = -1;
                    if (avgType == "patchAverage")
                    {
                        word avgPatchName = avgOpts.get<word>("patchName"); // used if patchAverage

                        if (meshes_[whichMesh].boundaryMesh().findPatchID(avgPatchName)==-1)
                        {
                            FatalErrorInFunction << "Patch '" << avgPatchName << "' not found in mesh " << meshes_[whichMesh].name() << exit(FatalError);
                        }
                        patchID = meshes_[whichMesh].boundaryMesh().findPatchID(avgPatchName);
                    }
                
                
                    // --- per-axial-location loop
                    forAll(axialLocs, ai)
                    {
                        scalar sTarget = axialLocs[ai];                    // this is the axial coordinate along axialDir
                        scalar com_s = (centerOfMass & axialDir);         // projection of COM along axialDir

                        // Build a 3D sample point that has projection sTarget on axialDir
                        // i.e. translate the COM along axialDir by (sTarget - com_s)
                        vector sampleVec = centerOfMass + axialDir*(sTarget - com_s);
                        point samplePoint3D(sampleVec);

                        // append global coordinates (so RBF always gets global x,y,z)
                        xPos.append(samplePoint3D.x());
                        yPos.append(samplePoint3D.y());
                        zPos.append(samplePoint3D.z());

                        // compute average value in this axial slice
                        scalar num = 0.0;
                        scalar den = 0.0;
                        scalar avgVal = 0.0;

                        if (avgType == "volumeAverage")
                        {
                            // average over cells whose projection falls inside the slice
                            const volScalarField& srcField = meshes_[whichMesh].lookupObject<volScalarField>(fieldFromName);

                            forAll(C, cellI)
                            {
                                scalar s = (C[cellI] & axialDir);
                                if (mag(s - sTarget) <= dzHalf)
                                {
                                    num += srcField[cellI] * V[cellI];
                                    den += V[cellI];
                                }
                            }

                            // fallback: if slice empty, fallback to nearest cell via findCell(samplePoint3D)
                            if (den <= VSMALL)
                            {
                                label celli = meshes_[whichMesh].findCell(samplePoint3D);
                                if (celli >= 0)
                                {
                                    num = srcField[celli];
                                    den = 1.0;
                                }
                            }
                        }
                        else if (avgType == "patchAverage")
                        {
                            // get patch geometry
                            const polyPatch& pp = meshes_[whichMesh].boundaryMesh()[patchID];
                            const vectorField faceCentres = pp.faceCentres();
                            const fvPatch& patch = meshes_[whichMesh].boundary()[patchID];
                            const scalarField& faceAreas   = patch.magSf(); // face areas        // face areas

                            scalarField patchVals; 

                            const volScalarField& vField = meshes_[whichMesh].lookupObject<volScalarField>(fieldFromName);
                            patchVals = vField.boundaryField()[patchID];

                            // accumulate area-weighted average of faces inside slice
                            forAll(patchVals, fI)
                            {
                                scalar s = (faceCentres[fI] & axialDir);
                                if (mag(s - sTarget) <= dzHalf)
                                {
                                    num += patchVals[fI] * faceAreas[fI];
                                    den += faceAreas[fI];
                                }
                            }

                            // fallback: if den == 0, try to pick the face closest to samplePoint3D
                            if (den <= VSMALL)
                            {
                                // find nearest face in this patch (cheap linear search)
                                scalar bestDist = GREAT;
                                label bestFace = -1;
                                forAll(faceCentres, fI)
                                {
                                    scalar d = mag(faceCentres[fI] - samplePoint3D);
                                    if (d < bestDist) { bestDist = d; bestFace = fI; }
                                }
                                if (bestFace >= 0)
                                {
                                    num = patchVals[bestFace] * faceAreas[bestFace];
                                    den = faceAreas[bestFace];
                                }
                            }
                        }
                        else
                        {
                            FatalErrorInFunction << "Unknown averageOptions.type: " << avgType << exit(FatalError);
                        }

                        if (den > VSMALL) avgVal = num/den;
                        else avgVal = 0.0; // or handle differently

                        fieldValues.append(avgVal);
                    }

                }
                                    
                scalarList interpolationWeights(0);
                scalar interpolatedValue(0);
                 

                if (interpolationType == "polyharmonicSpline")
                {
                    interpolationWeights = Foam::radialBasisFunctionInterpolation::solvePolyharmonicSpline
                    (
                        xPos, yPos, zPos, fieldValues,  invRBFmatrix_
                    );

                    forAll(meshes_[regioni].C(), centerI)
                    {
                        interpolatedValue = Foam::radialBasisFunctionInterpolation::polyharmonicSpline
                        (
                            interpolationWeights,
                            xPos, yPos, zPos,
                            meshes_[regioni].C()[centerI][0], meshes_[regioni].C()[centerI][1],meshes_[regioni].C()[centerI][2]
                        );

                        fieldToBeMapped[centerI] = interpolatedValue;
                    }
                }
                else
                {
                    FatalErrorInFunction
                        << interpolationType << " is an incorrect "
                        << "radial basis function method. Available methods: polyharmonicSpline, gaussian, kriging"
                        << exit(FatalError);
                }
            }
        }
    }
}


bool Foam::meshHandler::contains(wordList list, word thisWord)
{
    bool found(false);
    forAll(list, wordi)
    {
        if (list[wordi] == thisWord)
        {
            found = true;
        }
    }

    return(found);
}


// ************************************************************************* //
