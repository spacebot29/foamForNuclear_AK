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

Class
    Foam::sliceMapperAutoAxialSlices

Description
    Slice mapper that automatically detects axial levels by grouping cell centres
    sharing the same axial coordinate (within a configurable precision). One slice
    per distinct axial level is created for each material.

    \par Documentation
        See sliceMapperAutoAxialSlices.yaml for full options reference.

SourceFiles
    sliceMapperAutoAxialSlices.C

\mainauthor
    A. Scolaro - EPFL (ECOLE POLYTECHNIQUE FEDERALE DE LAUSANNE, Switzerland, 
    Laboratory for Reactor Physics and Systems Behaviour)

\contribution
    E. Brunetto, C. Fiorina - EPFL\n
    I. Clifford - PSI (Paul Scherrer Institut, Switzerland)\n

\date 
    November 2021

\*---------------------------------------------------------------------------*/

#ifndef sliceMapperByPellet_H
#define sliceMapperByPellet_H

#include "sliceMapper.H"
#include "globalOptions.H"
#include "fuelMaterial.H"
#include <set>

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                         Class sliceMapperAutoAxialSlices Declaration
\*---------------------------------------------------------------------------*/

class sliceMapperAutoAxialSlices
:
    public sliceMapper
{
    // Private data

        //- Direction of fuel pin central axis
        vector pinDirection_;

        //- Groups of materials to be merged when creating axial slices
        List<wordList> mergeMaterials_;

        //- Groups of material indices corresponding to mergeMaterials_
        List<labelList> mergeMaterialGroups_;

        //- Precision of automatic slice division algorithm
        scalar precision_;
    

    // Private Member Functions
        
        //- Check that all cells are accounted for in zones
        void checkZoneDefinition();

        //- Disallow default bitwise copy construct
        sliceMapperAutoAxialSlices(const sliceMapperAutoAxialSlices&);

        //- Disallow default bitwise assignment
        void operator=(const sliceMapperAutoAxialSlices&);

protected:
    
    // Protected data  


    // Protected member function

        // Update addressing sliceAddrList
        virtual void calcAddressing() const;
        
public:

    //- Runtime type information
    TypeName("autoAxialSlices");


    // Constructors

        //- Construct from mesh
        sliceMapperAutoAxialSlices
        (
            const fvMesh& mesh,
            const materials& mat,
            const dictionary& sliceMapperDict
        );
    

    //- Destructor
    ~sliceMapperAutoAxialSlices()
    {}


    // Member Functions    
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
