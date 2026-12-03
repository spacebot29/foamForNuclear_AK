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

#include "sliceMapperAutoAxialSlices.H"
#include "addToRunTimeSelectionTable.H"
#include "SortableList.H"


// * * * * * * * * * * * * * Static Data Member  * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(sliceMapperAutoAxialSlices, 0);

    addToRunTimeSelectionTable
    (
        sliceMapper, 
        sliceMapperAutoAxialSlices, 
        dictionary
    );
}

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //


// * * * * * * * * * * * * * Static Member Functions * * * * * * * * * * * * //


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //


// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //

void Foam::sliceMapperAutoAxialSlices::calcAddressing() const
{
    // Initialize number of slices
    nSlices_ = 0;

    sliceAddrList_.clear();
    isFuel_.clear();
    const labelListList& matAddrList(mat_.matAddrList());

    // Reference to sliceField
    scalarField& sliceFieldRef = sliceID_->ref();

    // Add the list of flags for the cellZones used for the creation of the slices
    List<bool> alreadyProcessed(mat_.materialsList().size(), false);

    // Cell centers axial position
    const scalarField Cz = mesh_.C()&pinDirection_;


    forAll(mat_.materialsList(), i)
    {
        // Skip materials that have already been used for the creation of the slices
        if(alreadyProcessed[i]){
            continue;
        }

        // Check if there are merged materials
        labelList materialSlices(1, i); 
        wordList cellZoneNames;

        forAll(mergeMaterialGroups_, groupI){
            bool addMergeGroup = false;
            forAll(mergeMaterialGroups_[groupI], materialI){
                if (i == mergeMaterialGroups_[groupI][materialI]){
                    addMergeGroup = true;
                    break;
                }
            }
            if (addMergeGroup){
                materialSlices = mergeMaterialGroups_[groupI];
                break;
            }
        }

        // Check if the current group is formed by fuel or non-fuel materials
        const bool groupIsFuel = isA<fuelMaterial> (mat_.materialsList()[materialSlices[0]]);

        // HashTable for storing the slice addressing for current material
        HashTable<labelList, scalar> sliceAddrListI(1);

        forAll(materialSlices, kk){

            label k = materialSlices[kk];

            // Change the status of the current cellZone material
            alreadyProcessed[k] = true;

            // Cells of this cell zone (material index = cell zone index)
            const labelList& addrI(matAddrList[k]);

            cellZoneNames.append(mesh_.cellZones()[k].name());   


            // Create an entry of the hash table for each different axial location 
            // and append the cellID
            forAll(addrI, j)
            {
                const label cellI = addrI[j];
                
                scalar CzI = round(Cz[cellI]/precision_)*precision_;

                HashTable<labelList, scalar>::iterator iter = sliceAddrListI.find(CzI);

                if (iter != sliceAddrListI.end())
                {
                    iter().append(cellI);
                }
                else
                {
                    sliceAddrListI.insert(CzI, labelList(1, cellI));
                }
            }

        }

        // Handle multiprocessor simulations //

        // Gather HashTable.toc for each processor in one list 
        // (one height list per processor) and then redistribute
        List< List<scalar> > gatheredAxialLocationLists(Pstream::nProcs());
        gatheredAxialLocationLists[Pstream::myProcNo()] = sliceAddrListI.toc();
        Pstream::gatherList(gatheredAxialLocationLists);
        Pstream::scatterList(gatheredAxialLocationLists);

        // Create a global list of axial location in each processor and sort it
        // (some locations might be repeated in different processors)
        std::set<scalar> sortedAxialLocationList;
        forAll(gatheredAxialLocationLists, procI)
        {
            scalarList procList(gatheredAxialLocationLists[procI]);
            forAll(procList, hI)
            {
                sortedAxialLocationList.insert(procList[hI]);
            }
        }        

        // Create slices for current material keeping track of global number of 
        // slices (summing across the various materials)
        label matSlices(0);
        for(const scalar& zI :  sortedAxialLocationList)
        {
            // Append list of IDs
            // NOTE: in multiprocessor the list will be empty
            sliceAddrList_.append(new labelList(sliceAddrListI(zI)));
            isFuel_.append(groupIsFuel);
            forAll(sliceAddrList_[nSlices_ + matSlices], i)
            {
                label cellI = sliceAddrList_[nSlices_ + matSlices][i];
                sliceFieldRef[cellI] = nSlices_ + matSlices;
            }
            matSlices += 1;
        }

        // Check for empty slices
        forAll(sliceAddrList_, sliceI)
        {
            scalar sizeI(sliceAddrList_[sliceI].size());
            reduce(sizeI, sumOp<scalar>());

            if(sizeI <= 0)
            {
                FatalErrorIn("sliceMapperAutoAxialSlices")
                << "Found empty slice (i.e. a slice with no cells) when "
                << "creating slices for cell zones " << cellZoneNames << "." << nl
                << "Check the keyword \"nSlices\" in the corresponding materials "
                << "subdictionary within the solverDict." << nl
                << "As a general rule, the number of slices should be lower than " 
                << "the number of axial divisions in the mesh."
                << exit(FatalError);
            }
        }

        // Update total number of slice
        nSlices_ += matSlices;  

    }

    sliceID_->correctBoundaryConditions();
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::sliceMapperAutoAxialSlices::sliceMapperAutoAxialSlices
(
    const fvMesh& mesh,
    const materials& mat,
    const dictionary& sliceMapperDict
)
:
    sliceMapper(mesh, mat, sliceMapperDict),
    mergeMaterials_(),
    mergeMaterialGroups_(),
    precision_
    (       
#ifdef OPENFOAMFOUNDATION
        sliceMapperDict.isNull() ? 
#elif OPENFOAMESI
        sliceMapperDict.isNullDict() ? 
#endif             
        1e-6 :
        sliceMapperDict.lookupOrDefault("precision", 1e-6)
    )
{   
    // Check if the user requests to merge different materials within the same slice:
    if (sliceMapperDict.found("mergeMaterials"))
    {
        const dictionary& mergeDict = sliceMapperDict.subDict("mergeMaterials");

        // Read the materials groups
        const wordList groupNames = mergeDict.toc();

        // Set the dimension of the list of names
        mergeMaterials_.setSize(groupNames.size());

        // Construct the dictionary for each material group and print the information
        forAll(groupNames, groupI)
        {
            const dictionary& groupDict = mergeDict.subDict(groupNames[groupI]);

            groupDict.lookup("materials") >> mergeMaterials_[groupI];

            Info<< "    Group " << groupNames[groupI]
                << ": " << mergeMaterials_[groupI]
                << nl;
        }


        // Set the dimension of the external list of label lists
        mergeMaterialGroups_.setSize(groupNames.size()); 

        // Iterate on each group of materials to be merged
        forAll(mergeMaterials_, groupI){ 

            // Set the size of the list of each group
            mergeMaterialGroups_[groupI].setSize(mergeMaterials_[groupI].size());

            // Check that each merge material group contains at least 2 elements
            if (mergeMaterials_[groupI].size() < 2)
            {
                FatalErrorIn("sliceMapperAutoAxialSlices")
                    << "Merge group " << groupNames[groupI]
                    << " must contain at least two cell zones." << nl
                    << "Impossible to perform merging of materials for axial slices creation." << nl
                    << exit(FatalError);
            }

            // Iterate on each material within a group 
            forAll(mergeMaterials_[groupI], materialI){ 

                // Check if the cell zones to be merged appear in the cell zone list. 
                // Raise error otherwise 
                bool foundNameMat = false; 

                forAll(mesh_.cellZones(), zoneI){ 
                    
                    if (mesh_.cellZones()[zoneI].name() == mergeMaterials_[groupI][materialI]){
                        foundNameMat = true; 

                        // Get the label of the corresponding material
                        mergeMaterialGroups_[groupI][materialI] = zoneI;

                        break; 
                    } 
                }
                if (!foundNameMat){ 
                    FatalErrorIn("sliceMapperAutoAxialSlices")
                    << "Zone name: " << mergeMaterials_[groupI][materialI] 
                    << " does not appear in the list of cell zones. " << nl
                    << "Impossible to perform merging of materials for axial slices creation." << nl
                    << exit(FatalError);
                } 

                // check if two materials have in the same group have different classifications (fuel vs non-fuel)
                // If so, raise an error
                if (
                    isA<fuelMaterial>(mat_.materialsList()[mergeMaterialGroups_[groupI][0]]) 
                    !=  isA<fuelMaterial>(mat_.materialsList()[mergeMaterialGroups_[groupI][materialI]])
                )
                {
                    FatalErrorIn("sliceMapperAutoAxialSlices")
                    << "Zones: " << mergeMaterials_[groupI][0] << " and " << mergeMaterials_[groupI][materialI] 
                    << " are made by two incompatible materials (fuel and non-fuel). " << nl
                    << "Impossible to perform merging of materials for axial slices creation." << nl
                    << exit(FatalError);
                }

                // Check if a cellZone name appears multiple times in the merge dictionary,
                // If so, raise an error
                forAll(mergeMaterials_, groupJ){
                    forAll(mergeMaterials_[groupJ], materialJ){
                        if (
                            (mergeMaterials_[groupJ][materialJ] == mergeMaterials_[groupI][materialI])
                            && ((groupJ != groupI) || (materialJ != materialI))
                        ){
                            FatalErrorIn("sliceMapperAutoAxialSlices")
                            << "Zone: " << mergeMaterials_[groupI][materialI] 
                            << " appears multiple times in the merge materials dictionary." << nl
                            << "Impossible to perform merging of materials for axial slices creation." << nl
                            << exit(FatalError);
                        }
                    }
                }
            }
        }

        // Sanity check of the implementation:
        Info << "    Group Labels: " << nl;

        forAll(mergeMaterialGroups_, groupI){

            Info << "Group: " << groupNames[groupI] << ": ";

            forAll(mergeMaterialGroups_[groupI], materialI){
                Info << mergeMaterialGroups_[groupI][materialI] << " ";
            }

            Info << nl;
        }

    }

    createSliceID();
    
    const globalOptions& globalOpt
    (mesh_.lookupObject<globalOptions>("globalOptions"));

    pinDirection_ = (globalOpt.pinDirection());

    calcAddressing();
}

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //


// ************************************************************************* //
