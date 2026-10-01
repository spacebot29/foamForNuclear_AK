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

Application
    reconstructParSMP

Description
    Parallel reconstructPar: builds the mesh once and forks worker processes that
    share it (copy-on-write). Refuses cases with lagrangian clouds or finite-area fields.

Usage
    \verbatim
        reconstructParSMP -allRegions -nJobs 16
    \endverbatim
    Options as reconstructPar, plus -nJobs (default $SLURM_CPUS_ON_NODE, else all cores).

\*---------------------------------------------------------------------------*/

#include "argList.H"
#include "timeSelector.H"

#include "fvCFD.H"
#include "IOobjectList.H"
#include "processorMeshes.H"
#include "fvFieldReconstructor.H"
#include "pointFieldReconstructor.H"
#include "regionProperties.H"
#include "cloud.H"

#include "cellSet.H"
#include "faceSet.H"
#include "pointSet.H"

#include "hexRef8Data.H"

#include <atomic>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <new>
#include <thread>
#include <vector>

#include <sys/mman.h>
#include <sys/wait.h>
#include <unistd.h>

using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

//- Finite-area mesh sub-directory (faMesh::meshSubDir, no finiteArea link)
static const word faMeshSubDir("faMesh");


//- One (time, field) item
struct workItem
{
    label timei;
    word name;
    int category;   // see fieldCategory
    int type;       // see fieldValueType
};

enum fieldCategory { catInternal = 0, catVolume, catSurface, catPoint };
enum fieldValueType { typScalar = 0, typVector, typSpherical, typSymm, typTensor };


bool haveAllTimes
(
    const wordHashSet& masterTimeDirSet,
    const instantList& timeDirs
)
{
    for (const instant& t : timeDirs)
    {
        if (!masterTimeDirSet.found(t.name()))
        {
            return false;
        }
    }
    return true;
}


//- Build all demand-driven mesh data before fork()
void warmUpMesh(const fvMesh& mesh)
{
    // Primitive mesh
    (void)mesh.points();
    (void)mesh.faces();
    (void)mesh.cells();
    (void)mesh.faceOwner();
    (void)mesh.faceNeighbour();
    (void)mesh.nInternalFaces();

    // Boundary patch lookup
    (void)mesh.boundaryMesh().patchID();
    (void)mesh.boundary();

    // Geometry and interpolation weights
    (void)mesh.V();
    (void)mesh.Sf();
    (void)mesh.magSf();
    (void)mesh.C();
    (void)mesh.Cf();
    (void)mesh.weights();
    (void)mesh.deltaCoeffs();
}


void warmUpMeshes(const fvMesh& mesh, const processorMeshes& procMeshes)
{
    warmUpMesh(mesh);

    forAll(procMeshes.meshes(), proci)
    {
        warmUpMesh(procMeshes.meshes()[proci]);
    }
}


label detectNJobs(const argList& args)
{
    label nJobs = 0;

    if (args.readIfPresent("nJobs", nJobs) && nJobs > 0)
    {
        return nJobs;
    }

    if (const char* env = std::getenv("SLURM_CPUS_ON_NODE"))
    {
        nJobs = atoi(env);
    }

    if (nJobs <= 0)
    {
        nJobs = static_cast<label>(std::thread::hardware_concurrency());
    }

    if (nJobs <= 0)
    {
        nJobs = 1;
    }

    return nJobs;
}


//- Refuse cases with lagrangian clouds or finite-area fields
void checkUnsupportedData
(
    const PtrList<Time>& databases,
    const instantList& timeDirs,
    const fileName& regionDir
)
{
    for (const instant& t : timeDirs)
    {
        const fileName cloudDir
        (
            fileHandler().filePath
            (
                databases[0].path()/t.name()/regionDir/cloud::prefix
            )
        );

        if (!cloudDir.empty() && fileHandler().isDir(cloudDir))
        {
            FatalErrorInFunction
                << "Case contains lagrangian data (" << cloudDir << ")." << nl
                << "reconstructParSMP does not reconstruct lagrangian clouds."
                << " Use reconstructPar for this case."
                << exit(FatalError);
        }
    }

    const fileName faDir
    (
        fileHandler().filePath
        (
            databases[0].path()/databases[0].constant()/regionDir/faMeshSubDir
        )
    );

    if (!faDir.empty() && fileHandler().isDir(faDir))
    {
        FatalErrorInFunction
            << "Case contains a finite-area mesh (" << faDir << ")." << nl
            << "reconstructParSMP does not reconstruct finite-area fields."
            << " Use reconstructPar for this case."
            << exit(FatalError);
    }
}


//- True if the mesh changes over the selected times (leaves the first time set)
bool meshChangesOverTime
(
    Time& runTime,
    PtrList<Time>& databases,
    fvMesh& mesh,
    processorMeshes& procMeshes,
    const instantList& timeDirs
)
{
    bool changes = false;

    forAll(timeDirs, timei)
    {
        runTime.setTime(timeDirs[timei], timei);
        forAll(databases, proci)
        {
            databases[proci].setTime(timeDirs[timei], timei);
        }

        if
        (
            mesh.readUpdate() != polyMesh::UNCHANGED
         || procMeshes.readUpdate() != polyMesh::UNCHANGED
        )
        {
            changes = true;
            break;
        }
    }

    runTime.setTime(timeDirs[0], 0);
    forAll(databases, proci)
    {
        databases[proci].setTime(timeDirs[0], 0);
    }
    mesh.readUpdate();
    procMeshes.readUpdate();

    return changes;
}


// * * * * * * * * * * * * * * Per-field reconstruction * * * * * * * * * * * //

template<class Type>
void reconstructInternalFieldTask
(
    const fvFieldReconstructor& reconstructor,
    const processorMeshes& procMeshes,
    const fvMesh& mesh,
    const word& fieldName,
    const word& timeName
)
{
    typedef DimensionedField<Type, volMesh> fieldType;

    PtrList<fieldType> procFields(procMeshes.meshes().size());

    forAll(procMeshes.meshes(), proci)
    {
        const fvMesh& procMesh = procMeshes.meshes()[proci];

        procFields.set
        (
            proci,
            new fieldType
            (
                IOobject
                (
                    fieldName,
                    timeName,
                    procMesh.thisDb(),
                    IOobject::MUST_READ,
                    IOobject::NO_WRITE,
                    false           // registerObject
                ),
                procMesh
            )
        );
    }

    reconstructor.reconstructField<Type>
    (
        IOobject
        (
            fieldName,
            timeName,
            mesh.thisDb(),
            IOobject::NO_READ,
            IOobject::NO_WRITE,
            false               // registerObject
        ),
        procFields
    )().write();
}


template<class Type>
void reconstructVolumeFieldTask
(
    const fvFieldReconstructor& reconstructor,
    const processorMeshes& procMeshes,
    const fvMesh& mesh,
    const word& fieldName,
    const word& timeName
)
{
    typedef GeometricField<Type, fvPatchField, volMesh> fieldType;

    PtrList<fieldType> procFields(procMeshes.meshes().size());

    forAll(procMeshes.meshes(), proci)
    {
        const fvMesh& procMesh = procMeshes.meshes()[proci];

        procFields.set
        (
            proci,
            new fieldType
            (
                IOobject
                (
                    fieldName,
                    timeName,
                    procMesh.thisDb(),
                    IOobject::MUST_READ,
                    IOobject::NO_WRITE,
                    false           // registerObject
                ),
                procMesh
            )
        );
    }

    reconstructor.reconstructField<Type>
    (
        IOobject
        (
            fieldName,
            timeName,
            mesh.thisDb(),
            IOobject::NO_READ,
            IOobject::NO_WRITE,
            false               // registerObject
        ),
        procFields
    )().write();
}


template<class Type>
void reconstructSurfaceFieldTask
(
    const fvFieldReconstructor& reconstructor,
    const processorMeshes& procMeshes,
    const fvMesh& mesh,
    const word& fieldName,
    const word& timeName
)
{
    typedef GeometricField<Type, fvsPatchField, surfaceMesh> fieldType;

    PtrList<fieldType> procFields(procMeshes.meshes().size());

    forAll(procMeshes.meshes(), proci)
    {
        const fvMesh& procMesh = procMeshes.meshes()[proci];

        procFields.set
        (
            proci,
            new fieldType
            (
                IOobject
                (
                    fieldName,
                    timeName,
                    procMesh.thisDb(),
                    IOobject::MUST_READ,
                    IOobject::NO_WRITE,
                    false           // registerObject
                ),
                procMesh
            )
        );
    }

    reconstructor.reconstructField<Type>
    (
        IOobject
        (
            fieldName,
            timeName,
            mesh.thisDb(),
            IOobject::NO_READ,
            IOobject::NO_WRITE,
            false               // registerObject
        ),
        procFields
    )().write();
}


//- Point fields (worker Time set to the item's time)
template<class Type>
void reconstructPointFieldTask
(
    pointFieldReconstructor& reconstructor,
    const fvMesh& mesh,
    const word& fieldName,
    const word& timeName
)
{
    reconstructor.reconstructPointField<Type>
    (
        IOobject
        (
            fieldName,
            timeName,
            mesh.thisDb(),
            IOobject::NO_READ,
            IOobject::NO_WRITE,
            false               // registerObject
        )
    )().write();
}


template<class Type>
void runTypedItem
(
    const int category,
    const fvFieldReconstructor& fvReconstructor,
    pointFieldReconstructor& pointReconstructor,
    const processorMeshes& procMeshes,
    const fvMesh& mesh,
    const word& fieldName,
    const word& timeName
)
{
    switch (category)
    {
        case catInternal:
            reconstructInternalFieldTask<Type>
            (
                fvReconstructor, procMeshes, mesh, fieldName, timeName
            );
            break;

        case catVolume:
            reconstructVolumeFieldTask<Type>
            (
                fvReconstructor, procMeshes, mesh, fieldName, timeName
            );
            break;

        case catSurface:
            reconstructSurfaceFieldTask<Type>
            (
                fvReconstructor, procMeshes, mesh, fieldName, timeName
            );
            break;

        case catPoint:
            reconstructPointFieldTask<Type>
            (
                pointReconstructor, mesh, fieldName, timeName
            );
            break;
    }
}


void runWorkItem
(
    const workItem& item,
    const instantList& timeDirs,
    const fvFieldReconstructor& fvReconstructor,
    pointFieldReconstructor& pointReconstructor,
    const processorMeshes& procMeshes,
    const fvMesh& mesh
)
{
    const word timeName(timeDirs[item.timei].name());

    switch (item.type)
    {
        case typScalar:
            runTypedItem<scalar>
            (
                item.category, fvReconstructor, pointReconstructor,
                procMeshes, mesh, item.name, timeName
            );
            break;

        case typVector:
            runTypedItem<vector>
            (
                item.category, fvReconstructor, pointReconstructor,
                procMeshes, mesh, item.name, timeName
            );
            break;

        case typSpherical:
            runTypedItem<sphericalTensor>
            (
                item.category, fvReconstructor, pointReconstructor,
                procMeshes, mesh, item.name, timeName
            );
            break;

        case typSymm:
            runTypedItem<symmTensor>
            (
                item.category, fvReconstructor, pointReconstructor,
                procMeshes, mesh, item.name, timeName
            );
            break;

        case typTensor:
            runTypedItem<tensor>
            (
                item.category, fvReconstructor, pointReconstructor,
                procMeshes, mesh, item.name, timeName
            );
            break;
    }
}


// * * * * * * * * * * * * * * * Work-list assembly * * * * * * * * * * * * * //

template<class FieldType>
void addFieldItems
(
    const IOobjectList& objects,
    const wordRes& selectedFields,
    const label timei,
    const int category,
    const int type,
    std::vector<workItem>& items
)
{
    const UPtrList<const IOobject> fieldObjects
    (
        selectedFields.empty()
      ? objects.csorted<FieldType>()
      : objects.csorted<FieldType>(selectedFields)
    );

    for (const IOobject& io : fieldObjects)
    {
        items.push_back(workItem{timei, io.name(), category, type});
    }
}


//- Every reconstructable field in one time directory becomes one work item.
void addTimeItems
(
    const IOobjectList& objects,
    const wordRes& selectedFields,
    const label timei,
    std::vector<workItem>& items
)
{
    #define INTERNAL_FIELD(Type) DimensionedField<Type, volMesh>
    #define VOLUME_FIELD(Type)   GeometricField<Type, fvPatchField, volMesh>
    #define SURFACE_FIELD(Type)  GeometricField<Type, fvsPatchField, surfaceMesh>
    #define POINT_FIELD(Type)    GeometricField<Type, pointPatchField, pointMesh>

    #undef  doLocalCode
    #define doLocalCode(Category, FieldTemplate)                              \
        addFieldItems<FieldTemplate(scalar)>                                  \
            (objects, selectedFields, timei, Category, typScalar, items);     \
        addFieldItems<FieldTemplate(vector)>                                  \
            (objects, selectedFields, timei, Category, typVector, items);     \
        addFieldItems<FieldTemplate(sphericalTensor)>                         \
            (objects, selectedFields, timei, Category, typSpherical, items);  \
        addFieldItems<FieldTemplate(symmTensor)>                              \
            (objects, selectedFields, timei, Category, typSymm, items);       \
        addFieldItems<FieldTemplate(tensor)>                                  \
            (objects, selectedFields, timei, Category, typTensor, items);

    doLocalCode(catInternal, INTERNAL_FIELD)
    doLocalCode(catVolume,   VOLUME_FIELD)
    doLocalCode(catSurface,  SURFACE_FIELD)
    doLocalCode(catPoint,    POINT_FIELD)

    #undef doLocalCode
    #undef INTERNAL_FIELD
    #undef VOLUME_FIELD
    #undef SURFACE_FIELD
    #undef POINT_FIELD
}


// * * * * * * * * * * * * * * * * The worker pool  * * * * * * * * * * * * * //

//- Work counter shared across fork()
class sharedCounter
{
    std::atomic<long>* value_;

public:

    sharedCounter()
    :
        value_(nullptr)
    {
        void* addr = mmap
        (
            nullptr,
            sizeof(std::atomic<long>),
            PROT_READ | PROT_WRITE,
            MAP_SHARED | MAP_ANONYMOUS,
            -1,
            0
        );

        if (addr == MAP_FAILED)
        {
            FatalErrorInFunction
                << "Failed to allocate shared memory for the work counter"
                << exit(FatalError);
        }

        value_ = new (addr) std::atomic<long>(0);

        if (!value_->is_lock_free())
        {
            FatalErrorInFunction
                << "Shared work counter is not lock-free; cannot be used"
                << " across processes"
                << exit(FatalError);
        }
    }

    ~sharedCounter()
    {
        if (value_)
        {
            munmap(static_cast<void*>(value_), sizeof(std::atomic<long>));
        }
    }

    sharedCounter(const sharedCounter&) = delete;
    void operator=(const sharedCounter&) = delete;

    //- Claim the next index. Returns -1 when the list is exhausted.
    long next(const long nItems)
    {
        const long i = value_->fetch_add(1);
        return (i < nItems ? i : -1);
    }
};


//- Reconstruct all items on nJobs forked workers (nJobs <= 1: in-process)
void runWorkers
(
    const std::vector<workItem>& items,
    label nJobs,
    Time& runTime,
    PtrList<Time>& databases,
    const instantList& timeDirs,
    const fvFieldReconstructor& fvReconstructor,
    pointFieldReconstructor& pointReconstructor,
    const processorMeshes& procMeshes,
    const fvMesh& mesh
)
{
    const long nItems = static_cast<long>(items.size());

    if (nItems == 0)
    {
        Info<< "No fields to reconstruct" << nl << endl;
        return;
    }

    // Never fork more workers than there is work for them
    if (nJobs > nItems)
    {
        nJobs = static_cast<label>(nItems);
    }

    // Needed by the point path
    auto setTimeFor = [&](const label timei)
    {
        runTime.setTime(timeDirs[timei], timei);
        forAll(databases, proci)
        {
            databases[proci].setTime(timeDirs[timei], timei);
        }
    };

    // ---- Serial reference path: no fork ----------------------------------
    if (nJobs <= 1)
    {
        Info<< "Reconstructing " << nItems << " fields in-process (nJobs=1)"
            << nl << endl;

        label currentTimei = -1;

        for (const workItem& item : items)
        {
            if (item.timei != currentTimei)
            {
                setTimeFor(item.timei);
                currentTimei = item.timei;
            }

            runWorkItem
            (
                item, timeDirs, fvReconstructor, pointReconstructor,
                procMeshes, mesh
            );
        }

        Info<< "Reconstructed " << nItems << " fields" << nl << endl;
        return;
    }

    // ---- Forked worker pool ----------------------------------------------

    Info<< "Reconstructing " << nItems << " fields on " << nJobs
        << " workers sharing one mesh (copy-on-write)" << nl << endl;

    sharedCounter counter;

    // Flush before fork
    Info.stream().flush();
    std::fflush(nullptr);

    std::vector<pid_t> children;
    children.reserve(nJobs);

    for (label job = 0; job < nJobs; ++job)
    {
        const pid_t pid = fork();

        if (pid < 0)
        {
            FatalErrorInFunction
                << "fork() failed while starting worker " << job
                << exit(FatalError);
        }

        if (pid == 0)
        {
            // Child: fatal errors become exceptions
            FatalError.throwExceptions();
            FatalIOError.throwExceptions();

            int status = 0;

            try
            {
                label currentTimei = -1;

                for (;;)
                {
                    const long i = counter.next(nItems);

                    if (i < 0)
                    {
                        break;
                    }

                    const workItem& item = items[static_cast<size_t>(i)];

                    if (item.timei != currentTimei)
                    {
                        setTimeFor(item.timei);
                        currentTimei = item.timei;
                    }

                    runWorkItem
                    (
                        item, timeDirs, fvReconstructor, pointReconstructor,
                        procMeshes, mesh
                    );
                }
            }
            catch (const std::exception& e)
            {
                std::fprintf
                (
                    stderr,
                    "\nreconstructParSMP worker %d failed:\n%s\n",
                    static_cast<int>(getpid()),
                    e.what()
                );
                status = 1;
            }
            catch (...)
            {
                std::fprintf
                (
                    stderr,
                    "\nreconstructParSMP worker %d failed with an unknown"
                    " error\n",
                    static_cast<int>(getpid())
                );
                status = 1;
            }

            std::fflush(nullptr);

            // Skip the parent's static destructors
            _exit(status);
        }

        children.push_back(pid);
    }

    // ---- parent: wait for every worker ------------------------------------

    label nFailed = 0;

    for (const pid_t pid : children)
    {
        int status = 0;

        if (waitpid(pid, &status, 0) < 0)
        {
            ++nFailed;
            continue;
        }

        if (!WIFEXITED(status) || WEXITSTATUS(status) != 0)
        {
            ++nFailed;
        }
    }

    if (nFailed)
    {
        FatalErrorInFunction
            << nFailed << " of " << nJobs << " workers failed while"
            << " reconstructing fields." << nl
            << "The reconstructed case is incomplete; see the worker errors"
            << " above."
            << exit(FatalError);
    }

    Info<< "Reconstructed " << nItems << " fields" << nl << endl;
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    argList::addNote
    (
        "Reconstruct fields of a parallel case using a pool of worker"
        " processes that share one copy of the mesh (copy-on-write)."
        " Does not handle lagrangian clouds or finite-area fields."
    );

    timeSelector::addOptions(true, true);  // constant(true), zero(true)
    argList::noParallel();

    #include "addAllRegionOptions.H"

    argList::addVerboseOption();
    argList::addOption
    (
        "fields",
        "wordRes",
        "Specify single or multiple fields to reconstruct (all by default)."
        " Eg, 'T' or '(p T U \"alpha.*\")'"
    );
    argList::addBoolOption
    (
        "no-fields",
        "Skip reconstructing fields"
    );
    argList::addBoolOption
    (
        "no-sets",
        "Skip reconstructing cellSets, faceSets, pointSets"
    );
    argList::addBoolOption
    (
        "newTimes",
        "Only reconstruct new times (i.e. that do not exist already)"
    );
    argList::addOption
    (
        "nJobs",
        "N",
        "Number of worker processes (default: $SLURM_CPUS_ON_NODE, else"
        " hardware concurrency, else 1). 1 runs in-process without forking."
    );

    // No finite-area models while reading fields
    regionModels::allowFaModels(false);

    #include "setRootCase.H"
    #include "createTime.H"

    // ------------------------------------------------------------------------
    // Configuration

    const bool doFields = !args.found("no-fields");
    wordRes selectedFields;

    if (doFields)
    {
        args.readListIfPresent<wordRe>("fields", selectedFields);
    }
    else
    {
        Info<< "Skipping reconstructing fields" << nl << endl;
    }

    const bool doReconstructSets = !args.found("no-sets");

    if (!doReconstructSets)
    {
        Info<< "Skipping reconstructing cellSets, faceSets and pointSets"
            << nl << endl;
    }

    const bool newTimes = args.found("newTimes");

    const label nJobs = detectNJobs(args);

    // Handle volume region selections
    #include "getAllRegionOptions.H"

    // Determine the processor count
    label nProcs{0};

    if (regionNames.empty())
    {
        FatalErrorInFunction
            << "No regions specified or detected."
            << exit(FatalError);
    }
    else if (regionNames[0] == polyMesh::defaultRegion)
    {
        nProcs = fileHandler().nProcs(args.path());
    }
    else
    {
        nProcs = fileHandler().nProcs(args.path(), regionNames[0]);

        if (regionNames.size() == 1)
        {
            Info<< "Using region: " << regionNames[0] << nl << endl;
        }
    }

    if (!nProcs)
    {
        FatalErrorInFunction
            << "No processor* directories found"
            << exit(FatalError);
    }

    const_cast<fileOperation&>(fileHandler()).nProcs(nProcs);

    // Create the processor databases
    PtrList<Time> databases(nProcs);

    forAll(databases, proci)
    {
        databases.set
        (
            proci,
            new Time
            (
                Time::controlDictName,
                args.rootPath(),
                args.caseName()/("processor" + Foam::name(proci)),
                args.allowFunctionObjects(),
                args.allowLibs()
            )
        );
    }

    instantList timeDirs = timeSelector::select
    (
        databases[0].times(),
        args
    );

    if (timeDirs.empty())
    {
        WarningInFunction << "No times selected";
        exit(1);
    }

    instantList masterTimeDirs;
    if (newTimes)
    {
        masterTimeDirs = runTime.times();
    }
    wordHashSet masterTimeDirSet(2*masterTimeDirs.size());
    for (const instant& t : masterTimeDirs)
    {
        masterTimeDirSet.insert(t.name());
    }

    forAll(databases, proci)
    {
        databases[proci].setTime(runTime);
    }

    Info<< "Workers: " << nJobs << nl << endl;

    forAll(regionNames, regioni)
    {
        const word& regionName = regionNames[regioni];
        const word& regionDir = polyMesh::regionName(regionName);

        Info<< "\n\nReconstructing fields" << nl
            << "region=" << regionName << nl << endl;

        if
        (
            newTimes
         && regionNames.size() == 1
         && regionDir.empty()
         && haveAllTimes(masterTimeDirSet, timeDirs)
        )
        {
            Info<< "Skipping region " << regionName
                << " since already have all times"
                << endl << endl;
            continue;
        }

        checkUnsupportedData(databases, timeDirs, regionDir);

        fvMesh mesh
        (
            IOobject
            (
                regionName,
                runTime.timeName(),
                runTime,
                Foam::IOobject::MUST_READ
            )
        );

        // Mesh and addressing built once, shared by the workers
        processorMeshes procMeshes(databases, regionName);

        const bool dynamicMesh = meshChangesOverTime
        (
            runTime, databases, mesh, procMeshes, timeDirs
        );

        if (dynamicMesh)
        {
            Info<< "Mesh changes over the selected times: forking per time"
                << " rather than once for the whole run." << nl << endl;
        }

        warmUpMeshes(mesh, procMeshes);

        fvFieldReconstructor fvReconstructor
        (
            mesh,
            procMeshes.meshes(),
            procMeshes.faceProcAddressing(),
            procMeshes.cellProcAddressing(),
            procMeshes.boundaryProcAddressing()
        );

        const pointMesh& pMesh = pointMesh::New
        (
            mesh,
            IOobject::READ_IF_PRESENT
        );

        pointFieldReconstructor pointReconstructor
        (
            pMesh,
            procMeshes.pointMeshes(),
            procMeshes.pointProcAddressing(),
            procMeshes.pointMeshBoundaryProcAddressing()
        );

        // Which of the selected times still need doing
        DynamicList<label> activeTimes(timeDirs.size());
        forAll(timeDirs, timei)
        {
            if (newTimes && masterTimeDirSet.found(timeDirs[timei].name()))
            {
                Info<< "Skipping time " << timeDirs[timei].name() << endl;
                continue;
            }
            activeTimes.append(timei);
        }

        // ------------------------------------------------------------------
        // Fields, in parallel

        if (doFields)
        {
            if (!dynamicMesh)
            {
                // One work list over all times
                std::vector<workItem> items;

                for (const label timei : activeTimes)
                {
                    const IOobjectList objects
                    (
                        procMeshes.meshes()[0],
                        timeDirs[timei].name(),
                        IOobjectOption::NO_REGISTER
                    );

                    addTimeItems(objects, selectedFields, timei, items);
                }

                runWorkers
                (
                    items, nJobs, runTime, databases, timeDirs,
                    fvReconstructor, pointReconstructor, procMeshes, mesh
                );
            }
            else
            {
                // Mesh changes: fork per time
                for (const label timei : activeTimes)
                {
                    runTime.setTime(timeDirs[timei], timei);
                    forAll(databases, proci)
                    {
                        databases[proci].setTime(timeDirs[timei], timei);
                    }

                    const polyMesh::readUpdateState meshStat =
                        mesh.readUpdate();
                    const polyMesh::readUpdateState procStat =
                        procMeshes.readUpdate();

                    if (procStat == polyMesh::POINTS_MOVED)
                    {
                        procMeshes.reconstructPoints(mesh);
                    }
                    else if (meshStat != procStat)
                    {
                        WarningInFunction
                            << "readUpdate for the reconstructed mesh:"
                            << meshStat << nl
                            << "readUpdate for the processor meshes  :"
                            << procStat << nl
                            << "These should be equal or your addressing"
                            << " might be incorrect."
                            << " Please check your time directories for any "
                            << "mesh directories." << endl;
                    }

                    warmUpMeshes(mesh, procMeshes);

                    const IOobjectList objects
                    (
                        procMeshes.meshes()[0],
                        timeDirs[timei].name(),
                        IOobjectOption::NO_REGISTER
                    );

                    std::vector<workItem> items;
                    addTimeItems(objects, selectedFields, timei, items);

                    Info<< "Time = " << runTime.timeName() << endl;

                    runWorkers
                    (
                        items, nJobs, runTime, databases, timeDirs,
                        fvReconstructor, pointReconstructor, procMeshes, mesh
                    );
                }
            }
        }

        // ------------------------------------------------------------------
        // Serial tail: sets, refinement history, uniform/

        for (const label timei : activeTimes)
        {
            runTime.setTime(timeDirs[timei], timei);
            forAll(databases, proci)
            {
                databases[proci].setTime(timeDirs[timei], timei);
            }

            if (dynamicMesh)
            {
                mesh.readUpdate();
                procMeshes.readUpdate();
            }

            if (doReconstructSets)
            {
                HashTable<label> cSetNames;
                HashTable<label> fSetNames;
                HashTable<label> pSetNames;

                forAll(procMeshes.meshes(), proci)
                {
                    const fvMesh& procMesh = procMeshes.meshes()[proci];

                    IOobjectList setObjects
                    (
                        procMesh,
                        databases[0].timeName(),
                        polyMesh::meshSubDir/"sets"
                    );

                    for (const IOobject& io : setObjects.csorted<cellSet>())
                    {
                        cSetNames.insert(io.name(), cSetNames.size());
                    }

                    for (const IOobject& io : setObjects.csorted<faceSet>())
                    {
                        fSetNames.insert(io.name(), fSetNames.size());
                    }

                    for (const IOobject& io : setObjects.csorted<pointSet>())
                    {
                        pSetNames.insert(io.name(), pSetNames.size());
                    }
                }

                if (cSetNames.size() || fSetNames.size() || pSetNames.size())
                {
                    PtrList<cellSet> cellSets(cSetNames.size());
                    PtrList<faceSet> faceSets(fSetNames.size());
                    PtrList<pointSet> pointSets(pSetNames.size());

                    Info<< "Reconstructing sets:" << endl;
                    if (cSetNames.size())
                    {
                        Info<< "    cellSets "
                            << cSetNames.sortedToc() << endl;
                    }
                    if (fSetNames.size())
                    {
                        Info<< "    faceSets "
                            << fSetNames.sortedToc() << endl;
                    }
                    if (pSetNames.size())
                    {
                        Info<< "    pointSets "
                            << pSetNames.sortedToc() << endl;
                    }

                    forAll(procMeshes.meshes(), proci)
                    {
                        const fvMesh& procMesh = procMeshes.meshes()[proci];

                        IOobjectList setObjects
                        (
                            procMesh,
                            databases[0].timeName(),
                            polyMesh::meshSubDir/"sets"
                        );

                        const labelList& cellMap =
                            procMeshes.cellProcAddressing()[proci];

                        for (const IOobject& io : setObjects.csorted<cellSet>())
                        {
                            const cellSet procSet(io);
                            const label seti = cSetNames[io.name()];
                            if (!cellSets.set(seti))
                            {
                                cellSets.set
                                (
                                    seti,
                                    new cellSet(mesh, io.name(), procSet.size())
                                );
                            }
                            cellSet& cSet = cellSets[seti];
                            cSet.instance() = runTime.timeName();

                            for (const label celli : procSet)
                            {
                                cSet.insert(cellMap[celli]);
                            }
                        }

                        const labelList& faceMap =
                            procMeshes.faceProcAddressing()[proci];

                        for (const IOobject& io : setObjects.csorted<faceSet>())
                        {
                            const faceSet procSet(io);
                            const label seti = fSetNames[io.name()];
                            if (!faceSets.set(seti))
                            {
                                faceSets.set
                                (
                                    seti,
                                    new faceSet(mesh, io.name(), procSet.size())
                                );
                            }
                            faceSet& fSet = faceSets[seti];
                            fSet.instance() = runTime.timeName();

                            for (const label facei : procSet)
                            {
                                fSet.insert(mag(faceMap[facei])-1);
                            }
                        }

                        const labelList& pointMap =
                            procMeshes.pointProcAddressing()[proci];

                        for (const IOobject& io : setObjects.csorted<pointSet>())
                        {
                            const pointSet procSet(io);
                            const label seti = pSetNames[io.name()];
                            if (!pointSets.set(seti))
                            {
                                pointSets.set
                                (
                                    seti,
                                    new pointSet
                                    (
                                        mesh,
                                        io.name(),
                                        procSet.size()
                                    )
                                );
                            }
                            pointSet& pSet = pointSets[seti];
                            pSet.instance() = runTime.timeName();

                            for (const label pointi : procSet)
                            {
                                pSet.insert(pointMap[pointi]);
                            }
                        }
                    }

                    for (const auto& set : cellSets) { set.write(); }
                    for (const auto& set : faceSets) { set.write(); }
                    for (const auto& set : pointSets) { set.write(); }
                }
            }

            // Refinement data
            {
                PtrList<hexRef8Data> procData(procMeshes.meshes().size());

                forAll(procMeshes.meshes(), proci)
                {
                    const fvMesh& procMesh = procMeshes.meshes()[proci];

                    procData.set
                    (
                        proci,
                        new hexRef8Data
                        (
                            IOobject
                            (
                                "dummy",
                                procMesh.time().timeName(),
                                polyMesh::meshSubDir,
                                procMesh,
                                IOobject::READ_IF_PRESENT,
                                IOobject::NO_WRITE,
                                IOobject::NO_REGISTER
                            )
                        )
                    );
                }

                const PtrList<labelIOList>& cellAddr =
                    procMeshes.cellProcAddressing();

                UPtrList<const labelList> cellMaps(cellAddr.size());
                forAll(cellAddr, i)
                {
                    cellMaps.set(i, &cellAddr[i]);
                }

                const PtrList<labelIOList>& pointAddr =
                    procMeshes.pointProcAddressing();

                UPtrList<const labelList> pointMaps(pointAddr.size());
                forAll(pointAddr, i)
                {
                    pointMaps.set(i, &pointAddr[i]);
                }

                UPtrList<const hexRef8Data> procRefs(procData.size());
                forAll(procData, i)
                {
                    procRefs.set(i, &procData[i]);
                }

                hexRef8Data
                (
                    IOobject
                    (
                        "dummy",
                        mesh.time().timeName(),
                        polyMesh::meshSubDir,
                        mesh,
                        IOobject::NO_READ,
                        IOobject::NO_WRITE,
                        IOobject::NO_REGISTER
                    ),
                    cellMaps,
                    pointMaps,
                    procRefs
                ).write();
            }

            // uniform/ directory from the master processor
            {
                const fileName uniformDir0
                (
                    fileHandler().filePath
                    (
                        databases[0].timePath()/regionDir/"uniform"
                    )
                );

                if (!uniformDir0.empty() && fileHandler().isDir(uniformDir0))
                {
                    fileHandler().cp(uniformDir0, runTime.timePath()/regionDir);
                }
            }

            if (regioni == 0 && !regionDir.empty())
            {
                const fileName uniformDir0
                (
                    fileHandler().filePath
                    (
                        databases[0].timePath()/"uniform"
                    )
                );

                if (!uniformDir0.empty() && fileHandler().isDir(uniformDir0))
                {
                    fileHandler().cp(uniformDir0, runTime.timePath());
                }
            }
        }
    }

    Info<< "\nEnd\n" << endl;

    return 0;
}


// ************************************************************************* //
