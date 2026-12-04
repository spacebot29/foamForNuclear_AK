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
    Foam::smearedCrackingAxisymmetric

Description
    Smeared crack model for axisymmetric meshes (1D wedge, 1.5D, r-z),
    where the hoop direction is not resolved. Radial cracks (normal to the
    hoop direction) are smeared over the circumference: N cracks share it,
    so their band width is 2 pi r/N and by default they open abruptly at
    the cracking stress. Circumferential (normal close to r) and transverse
    (normal close to the pin axis) cracks follow the principal directions
    in the r-z plane, with the band width of smearedCracking. Each crack
    type can be switched off; transverse cracks are off by default when the
    axial direction is not solved (1D, 1.5D), where they act on the axial
    stress of each cell.

\par Documentation
    See smearedCrackingAxisymmetric.yaml for full options reference.

SourceFiles
    smearedCrackingAxisymmetric.C

\mainauthor
    Alessandro Scolaro (PSI)

\contribution

\date
    October 2026

\*---------------------------------------------------------------------------*/

#ifndef smearedCrackingAxisymmetric_H
#define smearedCrackingAxisymmetric_H

#include "smearedCracking.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                Class smearedCrackingAxisymmetric Declaration
\*---------------------------------------------------------------------------*/

class smearedCrackingAxisymmetric
:
    public smearedCracking
{
    // Private Member Functions

        //- Disallow default bitwise copy construct
        smearedCrackingAxisymmetric(const smearedCrackingAxisymmetric&);

        //- Disallow default bitwise assignment
        void operator=(const smearedCrackingAxisymmetric&);


protected:

    // Protected data

        //- Number of radial cracks
        label nRadialCracks_;

        //- Pin axis through the origin
        vector axis_;

        //- Allow radial cracks (normal to the hoop direction)
        bool radialCracks_;

        //- Allow circumferential cracks (normal close to r)
        bool circumferentialCracks_;

        //- Allow transverse cracks (normal close to the pin axis)
        bool transverseCracks_;

        //- Allow circumferential cracks in the cells touching the axis
        bool axisCellCircumferentialCracks_;

        //- Radial cracks allowed in the cells touching the axis
        bool axisCellRadialCracks_;

        //- Cells touching the pin axis
        boolList axisCell_;


    // Protected Member Functions

        //- Distance of the cell centre from the pin axis
        scalar radius(const label cellI) const;

        //- Return true if n is closer to the hoop direction than to r-z
        bool hoopNormal(const label cellI, const vector& n) const;

        //- Crack band width: 2 pi r/N for radial cracks
        virtual scalar bandWidth(const label cellI, const vector& n) const;

        //- Largest crack band width of a cell over all crack normals
        virtual scalar maxBandWidth(const label cellI) const;

        //- Return true if a crack with normal n can open in the cell
        virtual bool crackAllowed(const label cellI, const vector& n) const;

        //- Stop if the mesh is not axisymmetric
        virtual void checkMesh() const;


public:

    //- Runtime type information
    TypeName("smearedCrackingAxisymmetric");


    // Constructors

        //- Construct from mesh, damage dictionary and material dictionary
        smearedCrackingAxisymmetric
        (
            const fvMesh& mesh,
            const dictionary& damageDict,
            const dictionary& baseDict
        );


    //- Destructor
    virtual ~smearedCrackingAxisymmetric();
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
