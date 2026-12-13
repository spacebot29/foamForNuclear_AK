/*--------------------------------------------------------------------------*\
|       ______ ______ _   __    |                                            |
|      / ____// ____// | / /    | foamForNuclear                             |
|     / /_   / /_   /  |/ /     | Website: https://gitlab.com/foamForNuclear |
|    / __/  / __/  / /|  /      |                                            |
|   /_/    /_/    /_/ |_/       |                                            |
|  Copyright (C) 2015 - 2022 EPFL                                            |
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

Class
    Foam::neutronicsModels::SNQuadrature

Description
    Discrete-ordinates quadrature of the SN solver: the directions, their
    weights and the Legendre polynomials of the cosines between directions.

    The directions and weights of the first octant are read from
    constant/<region>/quadratureSet and mirrored into the eight octants:
    direction i + o N of octant o has the components of direction i
    multiplied by the signs of octant o, and the weight of direction i,
    where N is discreteDirectionsOct. The weights are then normalised to
    sum 1 (instead of 4 pi) and the directions to unit vectors. For each
    Legendre moment l, the matrix
    \f[
        P_{l,ij} = P_l(\Omega_i \cdot \Omega_j)
    \f]
    holds the Legendre polynomial of order l of the cosine between the
    directions i and j, for the orders 0 to 7: the constructor stops with
    FatalError for more than 8 moments (legendreMoments above 7 in
    neutronicsProperties). The constructor prints
    a consistency report of the directions and, for each moment, the
    smallest and largest integrals \f$ 4 \pi \sum_j w_j P_{l,ij} \f$ and
    \f$ 4 \pi \sum_j w_j |P_{l,ij}| \f$ over the directions i, with the
    theoretical value of the second (rows left-aligned; the format of
    the Info stream is restored after the table).

    On a mesh with empty directions (empty patches: 2-D, or 1-D with two;
    mesh.solutionD()) the faces that carry a flux have no area component
    along an empty direction, so a direction and its mirror about it have
    the same Omega . S_f on every face and the same angular flux. If every
    internal and non-empty boundary face has an area component below
    1e-10 |S_f| along each empty direction, only the octants with a
    positive component along each of them are kept (4 in 2-D, 2 in 1-D),
    after the report: the weight of a kept direction j becomes
    \f$ 2^E w_j \f$, with E the number of empty directions, and the
    Legendre matrices are folded with the images \f$ \Omega_{j^*} \f$
    of direction j under the mirrors about them (j included),
    \f[
        P_{l,ij} = 2^{-E} \sum_{j^*} P_l(\Omega_i \cdot \Omega_{j^*}),
    \f]
    so that \f$ w_j P_{l,ij} \f$ of the kept directions is, in 2-D,
    \f$ w_j [P_l(\Omega_i \cdot \Omega_j) + P_l(\Omega_i \cdot
    \Omega_{j^*})] \f$ with the weight of the eight octants: the sums over
    the kept directions equal those over all directions. The kept
    directions keep their index in the eight octants (fullSetIndex()) for
    the field names. A wedge is not folded (its sides are not empty
    patches), and the log prints one line on the fold or on why it was
    not made.

    Reads constant/<region>/quadratureSet (must be read):
    \table
        Property              | Description                  | Required
        discreteDirectionsOct | directions per octant        | no (1)
        directionUxOct        | x components, first octant   | yes
        directionUyOct        | y components, first octant   | yes
        directionUzOct        | z components, first octant   | yes
        directionWeightsOct   | weights, first octant        | yes
    \endtable

\mainauthor
    Carlo Fiorina <carlo.fiorina@outlook.com; carlo.fiorina@epfl.ch;>,
    EPFL (Switzerland): author of the SN solver, derived from the work of
    Manuele Aufiero (PhD dissertation, Politecnico di Milano), and of
    SN/include/readQuadratureSet.H, calcLegendreMatrices.H and
    legendrePoly.C, from which the code was moved

\contribution
    Thomas Guilbaud <thomas.guilbaud@epfl.ch>, EPFL/Transmutex SA
    (Switzerland): table of the Legendre integrals and clean-up of the SN
    solver;
    Carlo Fiorina <carlo.fiorina@tamu.edu>, Texas A&M University (USA):
    one class for the quadrature set

SourceFiles
    SNQuadrature.C

\par Documentation
    SNQuadrature.yaml

\*---------------------------------------------------------------------------*/

#ifndef SNQuadrature_H
#define SNQuadrature_H

#include "fvMesh.H"
#include "vectorField.H"
#include "scalarField.H"
#include "scalarMatrices.H"
#include "PtrList.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace neutronicsModels
{

/*---------------------------------------------------------------------------*\
                        Class SNQuadrature Declaration
\*---------------------------------------------------------------------------*/

class SNQuadrature
{
    // Private Data

        //- Number of discrete directions solved: 8 times
        //  discreteDirectionsOct, divided by 2 for each empty direction of
        //  the mesh
        label nDirections_;

        //- Unit vectors Omega_d of the directions
        vectorField directions_;

        //- Weights w_d of the directions, normalised to sum 1
        scalarField weights_;

        //- P_l(Omega_i . Omega_j), one matrix per Legendre moment l, folded
        //  with the mirror directions on a mesh with empty directions
        PtrList<scalarSquareMatrix> legendreMatrices_;

        //- Index of each direction in the eight octants, d of the field
        //  name angularFlux_<g>_d<d>
        labelList fullSetIndices_;

        //- Components (x 0, y 1, z 2) of the empty directions of the mesh
        //  about which the directions are folded; empty if not folded
        List<direction> foldedComponents_;


    // Private Member Functions

        //- Legendre polynomial of order n at mu: orders 0 to 7, 0 above
        static scalar legendrePolynomial(const label n, const scalar mu);

        //- Read the directions and weights of the first octant from the
        //  quadratureSet dictionary, mirror them into the eight octants,
        //  normalise them and print the consistency report
        void readDirections(const dictionary& quadratureSet);

        //- Compute the Legendre matrices and print the table of their
        //  integrals over the directions
        void calcLegendreMatrices();

        //- On a mesh with empty directions whose flux-carrying faces have
        //  no area component along them, keep the octants with positive
        //  components along them, with the weights and Legendre matrices of
        //  the mirror directions folded in; print one log line on a mesh
        //  with empty directions
        void foldEmptyDirections(const fvMesh& mesh);


public:

    // Constructors

        //- Construct from the mesh of the neutronics region, reading
        //  constant/<region>/quadratureSet, with nLegendreMoments Legendre
        //  matrices (1 + legendreMoments of neutronicsProperties; at most
        //  8, FatalError above)
        SNQuadrature(const fvMesh& mesh, const label nLegendreMoments);

        //- No copy construct
        SNQuadrature(const SNQuadrature&) = delete;

        //- No copy assignment
        void operator=(const SNQuadrature&) = delete;


    //- Destructor
    ~SNQuadrature() = default;


    // Access

        //- Number of discrete directions solved
        label size() const noexcept
        {
            return nDirections_;
        }

        //- Unit vectors of the directions
        const vectorField& directions() const noexcept
        {
            return directions_;
        }

        //- Weights of the directions, normalised to sum 1
        const scalarField& weights() const noexcept
        {
            return weights_;
        }

        //- Components about which the directions are folded: the Legendre
        //  matrices average the second direction over its mirror images
        //  about these components; empty if not folded
        const List<direction>& foldedComponents() const noexcept
        {
            return foldedComponents_;
        }

        //- Matrix P_l(Omega_i . Omega_j) of the Legendre moment l (folded
        //  with the mirror directions on a mesh with empty directions)
        const scalarSquareMatrix& legendreMatrix(const label l) const
        {
            return legendreMatrices_[l];
        }

        //- Index of direction directionI in the eight octants, used in the
        //  field name angularFlux_<g>_d<d> (directionI itself unless the
        //  octants are folded)
        label fullSetIndex(const label directionI) const
        {
            return fullSetIndices_[directionI];
        }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace neutronicsModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
