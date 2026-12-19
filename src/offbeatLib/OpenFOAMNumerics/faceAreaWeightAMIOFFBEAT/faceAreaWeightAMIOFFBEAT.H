/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2013-2016 OpenFOAM Foundation
    Copyright (C) 2016 OpenCFD Ltd.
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

Class
    Foam::faceAreaWeightAMIOFFBEAT

Description
    Face area weighted Arbitrary Mesh Interface (AMI) method

    Searching is performed using an advancing front.

    OFFBEAT copy of OpenFOAM-v2606 faceAreaWeightAMI, built on
    advancingFrontAMIOFFBEAT. The functional differences are in parallel
    runs, in advancingFrontAMIOFFBEAT: the processor bounding boxes of the
    source patch are grown, so that target faces separated from the source
    by a small gap are not lost (calcProcMap), and target faces sent to no
    processor get their own area also when a match is required
    (nonConformalCorrection). Selected with AMIMethod
    faceAreaWeightAMIOFFBEAT (default for regionCoupledOFFBEAT patches in ESI
    builds); with the ESI method faceAreaWeightAMI, the target faces sent to
    no processor keep unassigned areas in parallel runs.

SourceFiles
    faceAreaWeightAMIOFFBEAT.C

\*---------------------------------------------------------------------------*/

#ifndef faceAreaWeightAMIOFFBEAT_H
#define faceAreaWeightAMIOFFBEAT_H

#include "advancingFrontAMIOFFBEAT.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                      Class faceAreaWeightAMIOFFBEAT Declaration
\*---------------------------------------------------------------------------*/

class faceAreaWeightAMIOFFBEAT
:
    public advancingFrontAMIOFFBEAT
{
private:

    // Private data

        //- Flag to restart uncovered source faces
        const bool restartUncoveredSourceFace_;


protected:

    // Protected Member Functions

        //- No copy assignment
        void operator=(const faceAreaWeightAMIOFFBEAT&) = delete;


        // Marching front

            //- Calculate addressing, weights and centroids using temporary
            //- storage
            virtual void calcAddressing
            (
                List<DynamicList<label>>& srcAddress,
                List<DynamicList<scalar>>& srcWeights,
                List<DynamicList<point>>& srcCentroids,
                List<DynamicList<label>>& tgtAddress,
                List<DynamicList<scalar>>& tgtWeights,
                label srcFacei,
                label tgtFacei
            );

            //- Determine overlap contributions for source face srcFacei
            virtual bool processSourceFace
            (
                const label srcFacei,
                const label tgtStartFacei,
                DynamicList<label>& nbrFaces,
                DynamicList<label>& visitedFaces,
                List<DynamicList<label>>& srcAddr,
                List<DynamicList<scalar>>& srcWght,
                List<DynamicList<point>>& srcCtr,
                List<DynamicList<label>>& tgtAddr,
                List<DynamicList<scalar>>& tgtWght
            );

            //- Attempt to re-evaluate source faces that have not been included
            virtual void restartUncoveredSourceFace
            (
                List<DynamicList<label>>& srcAddr,
                List<DynamicList<scalar>>& srcWght,
                List<DynamicList<point>>& srcCtr,
                List<DynamicList<label>>& tgtAddr,
                List<DynamicList<scalar>>& tgtWght
            );

            //- Set the source and target seed faces
            virtual bool setNextFaces
            (
                label& startSeedi,
                label& srcFacei,
                label& tgtFacei,
                const bitSet& mapFlag,
                labelList& seedFaces,
                const labelUList& visitedFaces,
                const bool errorOnNotFound = true
            ) const;


        // Evaluation

            //- Area of intersection between source and target faces
            virtual void calcInterArea
            (
                const label srcFacei,
                const label tgtFacei,
                scalar& area,
                vector& centroid
            ) const;

            //- Return true if faces overlap
            virtual bool overlaps
            (
                const label srcFacei,
                const label tgtFacei,
                const scalar threshold
            ) const;


public:

    //- Runtime type information
    TypeName("faceAreaWeightAMIOFFBEAT");


    // Constructors

        //- Construct from dictionary
        faceAreaWeightAMIOFFBEAT
        (
            const dictionary& dict,
            const bool reverseTarget = false
        );

        //- Construct from components
        faceAreaWeightAMIOFFBEAT
        (
            const bool requireMatch,
            const bool reverseTarget = false,
            const scalar lowWeightCorrection = -1,
            const faceAreaIntersect::triangulationMode triMode =
                faceAreaIntersect::tmMesh,
            const bool restartUncoveredSourceFace = true
        );

        //- Construct as copy
        faceAreaWeightAMIOFFBEAT(const faceAreaWeightAMIOFFBEAT& ami);

        //- Construct and return a clone
        virtual autoPtr<AMIInterpolation> clone() const
        {
            return autoPtr<AMIInterpolation>(new faceAreaWeightAMIOFFBEAT(*this));
        }


    //- Destructor
    virtual ~faceAreaWeightAMIOFFBEAT() = default;


    // Member Functions

        //- Update addressing, weights and (optional) centroids
        virtual bool calculate
        (
            const primitivePatch& srcPatch,
            const primitivePatch& tgtPatch,
            const autoPtr<searchableSurface>& surfPtr = nullptr
        );

        //- Write
        virtual void write(Ostream& os) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
