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

Class
    Foam::meshHandler

Description
    Class to hold all the region meshes and perform the volumetric mappings

Usage
    In regionsDict
    \verbatim
        mappings
        {
            <Name of region ONTO which I am mapping>
            {
                <Name of region FROM which I am mapping>
                {
                    sourceFields    (nameOfSourceField1 nameOfSourceField2);
                    targetFields    (nameOfTargetField1 nameOfTargetField2);
                }
            }
            neutroRegion
            {
                fluidRegion
                {
                    sourceFields    ( T U mu alpha );
                    targetFields    (TCool U mu alpha );
                    // Optional zone unions for cellVolumeWeight mappings
                    sourceCellZones ( core_fuel upper_plenum_fuel );
                    targetCellZones ( core_fuel upper_plenum_fuel );
                }
            }
        }
    \endverbatim

SourceFiles
    meshHandler.C

\mainauthor Author of this file (and associated .C or included .H files):
    Giovanni Nervi <giovanni.nervi@epfl.ch>, EPFL (Switzerland)

\*---------------------------------------------------------------------------*/

#ifndef mapping_H
#define mapping_H

#include "solver.H"
#include "meshToMesh.H"
#include "mapDistribute.H"
#include "zeroGradientFvPatchFields.H"
#include "meshHandler.H"
#include "volFields.H"
#include "dynamicFvMesh.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                      Class meshHandler Declaration
\*---------------------------------------------------------------------------*/

class meshHandler
{
    // Private Member Data

        //- Region meshes

        PtrList<dynamicFvMesh> meshes_;

        PtrList<fvMesh> mappingMeshes_;

        dictionary mappingDict_;
        PtrList<PtrList<meshToMesh>> mappingList_;
        List<labelListList> cachedSrcToTgtCellAddr_;
        List<scalarListList> cachedSrcToTgtCellWght_;
        PtrList<mapDistribute> cachedSrcToTgtMaps_;
        List<bool> cachedMappingDistributed_;
        List<bool> useCachedMapping_;
        List<boolList> sourceCellZoneMasks_;
        List<boolList> targetCellZoneMasks_;
        List<bool> useSourceCellZoneSelection_;
        List<bool> useTargetCellZoneSelection_;
        PtrList<PtrList<volScalarField>> scalarCouplingFields_;
        PtrList<PtrList<volVectorField>> vectorCouplingFields_;
        List<List<void*>> couplingFields_;

        SquareMatrix<scalar> invRBFmatrix_;

        label mappingStorageIndex
        (
            const label tgtFieldLabel,
            const label srcFieldLabel
        ) const;

        word mappingCacheBaseName
        (
            const word& tgtRegionName,
            const word& srcRegionName,
            const word& interpolationMethodName
        ) const;

        meshToMesh::interpolationMethod interpolationMethodFromWord
        (
            const word& interpolationMethodName
        ) const;

        word interpolationMethodName
        (
            const meshToMesh::interpolationMethod interpolationMethod
        ) const;

        //- Check of a mapping with mapMethod direct, whose addressing
        //  lists the source cells of each target cell. directMethod does
        //  not re-seed, so it skips the mesh parts not connected to its
        //  seed. Fatal error if a target cell without a source cell has its
        //  centre inside the source mesh; a warning if they all lie outside
        //  it (partial overlap of the meshes, legitimate)
        void checkDirectMapping
        (
            const labelListList& tgtCellSources,
            const fvMesh& tgtMesh,
            const fvMesh& srcMesh,
            const word& srcRegionName
        ) const;

        boolList cellZoneMask
        (
            const fvMesh& mesh,
            const wordList& zoneNames,
            const word& selectorName
        ) const;

        bool readCachedMapping
        (
            const Time& runTime,
            const label tgtFieldLabel,
            const fvMesh& srcMesh,
            const word& mappingCacheBaseName,
            const word& interpolationMethodName,
            const label mappingStorageI
        );

        void writeCachedMapping
        (
            const Time& runTime,
            const label tgtFieldLabel,
            const word& mappingCacheBaseName,
            const word& interpolationMethodName,
            const meshToMesh& mapper
        ) const;


public:

    //Outer loop controls


    // Constructors

        //- Construct from components
        meshHandler(const Time& runTime);

        //- Disallow default bitwise copy construction
        meshHandler(const meshHandler&) = delete;


    //- Destructor
    ~meshHandler();


    // Member Functions

        void mapAllFields(const Time& runTime);

        void mapTheseFields(const Time& runTime, wordList meshToMap);

        void initializeMappedFields
        (
            const Time& runTime,
            const bool initializeMappedFields
        );

        //- Stop if a mapping writes powerDensityStructure or
        //  powerDensityLiquid into a region that has no such field: the
        //  thermal-hydraulics receives the power per unit cell volume as
        //  cellPowerDensityStructure and cellPowerDensityLiquid. Called by
        //  initializeMappedFields
        void checkRenamedPowerTargets() const;

        void createBaffleLessMeshes(const Time& runTime);

        void createCouplingFields(const Time& runTime);

        void interpolateAndMapFields(const Time& runTime);

        dynamicFvMesh& returnMesh(word meshName);
        fvMesh& returnMappingMesh(word meshName);
        bool contains(wordList list, word thisWord);

        template<class Type>
        void map
        (
            word srcFieldName,
            word tgtFieldName,
            label tgtFieldLabel,
            label srcFieldLabel,
            bool removeBaffles
        );

        template<class Type>
        void mapAndWrite
        (
            word srcFieldName,
            word tgtFieldName,
            label tgtFieldLabel,
            label srcFieldLabel,
            bool removeBaffles,
            bool initializeMappedFields
        );

        template<class Type>
        void createBaffleLessField
        (
            word fieldName,
            label regionLabel,
            fvMesh& baffleLessMesh,
            label& nCouplingFields
        );


};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "meshHandlerTemplates.C"
#endif

#endif

// ************************************************************************* //
