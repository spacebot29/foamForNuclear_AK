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
    Foam::smearedCracking

Description
    Fixed smeared crack model with up to three orthogonal cracks per cell.
    The first crack opens normal to the maximum principal stress once it
    exceeds the cracking stress; this sets the crack frame (the principal
    directions), in which the other two cracks can open later. Cracks are
    stored as an inelastic crack strain that is removed from the elastic
    strain like creep strain. The normal stress across each crack softens
    (linear or exponential) with its crack strain; the fracture energy is
    spread over a characteristic length (crack band). Unloading follows the
    secant to the origin and a closed crack carries the full compressive
    stress. Shear across a cracked plane is reduced by a retention factor.

    The crack band width is the cell size along the crack normal, or a
    constant length. No crack opens normal to a non-solved (empty)
    direction. The cracking stress can vary per cell: read from the
    crackingStress field or sampled from a Weibull distribution. If the
    band is too wide for the softening law (snap-back), the run stops, the
    cracking stress is lowered or the crack opens abruptly. Axisymmetric
    meshes (wedge) need smearedCrackingAxisymmetric.

    The crack frame can change during the outer iterations of a time step
    and is fixed from the next time step on.

\par Documentation
    See smearedCracking.yaml for full options reference.

SourceFiles
    smearedCracking.C

\mainauthor
    Alessandro Scolaro (PSI)

\contribution

\date
    October 2026

\*---------------------------------------------------------------------------*/

#ifndef smearedCracking_H
#define smearedCracking_H

#include "damageModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                        Class smearedCracking Declaration
\*---------------------------------------------------------------------------*/

class smearedCracking
:
    public damageModel
{
    // Private Member Functions

        //- Disallow default bitwise copy construct
        smearedCracking(const smearedCracking&);

        //- Disallow default bitwise assignment
        void operator=(const smearedCracking&);


protected:

    // Protected types

        //- Softening laws
        enum softeningType
        {
            linearSoftening,
            exponentialSoftening,
            abruptSoftening
        };

        //- Actions when the crack band is too wide for the softening law
        enum snapBackType
        {
            fatalSnapBack,
            reduceStrengthSnapBack,
            abruptSnapBack
        };


    // Protected data

        //- Crack strain tensor in the global frame
        volSymmTensorField& crackStrain_;

        //- Crack directions (rows are the crack normals)
        volTensorField& crackFrame_;

        //- Crack strain in each crack direction
        volVectorField& crackStrainLocal_;

        //- Maximum crack strain reached in each crack direction
        volVectorField& crackStrainMax_;

        //- Number of crack planes
        volScalarField& nCrackPlanes_;

        //- Cracking stress of each cell [Pa]
        volScalarField& crackingStress_;

        //- True if crackingStress was read from file
        bool crackingStressRead_;

        //- True once the cracking stress of the cells is set
        bool crackingStressSet_;

        //- Largest band width of each cell when the cracking stress is
        //  reduced against snap-back, otherwise 0 [m]
        scalarField hMax_;

        //- Mean cracking stress [Pa]
        scalar sigmaCr_;

        //- Fracture energy [J/m2]
        scalar Gf_;

        //- Softening law
        softeningType softening_;

        //- Constant crack band width (0: cell size) [m]
        scalar h_;

        //- Action on snap-back
        snapBackType snapBack_;

        //- Weibull modulus (0: uniform cracking stress)
        scalar weibullModulus_;

        //- Weibull reference volume (0: no size effect) [m3]
        scalar weibullVolume_;

        //- Seed of the Weibull sampling
        label seed_;

        //- Shear retention factor
        scalar beta_;

        //- Tolerance on the crack strain change between iterations
        scalar tol_;

        //- Maximum crack strain change in the last update
        scalar maxChange_;

        //- When a new crack may start: at any inner iteration (iteration)
        //  or at the next time step (timeStep)
        word crackInitiation_;

        //- Largest time step after new cracks were found (timeStep)
        scalar initiationDeltaT_;

        //- Cells allowed to start cracking in this time step
        boolList initiationAllowed_;

        //- Cells above the strength in the last update but not yet allowed
        //  to crack
        boolList initiationBlocked_;

        //- Number of blocked cells in the last update
        label nBlocked_;

        //- Time index of the initiation lists
        label initiationTimeIndex_;

        //- Largest drop of a crack's normal stress along the softening law
        //  per time step, as a fraction of the cracking stress
        scalar maxSofteningIncrement_;

        //- Largest drop of a crack's normal stress along the softening law
        //  in the last update, as a fraction of the cracking stress
        scalar maxSoftening_;

        //- Largest stress above the strength that an uncracked cell may
        //  reach in a time step, as a fraction of the strength (timeStep)
        scalar maxOverstress_;

        //- Largest ratio of maximum principal stress to strength of the
        //  uncracked cells in the last update
        scalar maxStressRatio_;

        //- Same ratio at the end of the previous time step
        scalar maxStressRatioOld_;

        //- Restart state of crackInitiation timeStep: blocked cells (0/1)
        autoPtr<volScalarField> blockedField_;

        //- Restart state of crackInitiation timeStep: maxStressRatio_ in
        //  every cell
        autoPtr<volScalarField> stressRatioField_;


    // Protected Member Functions

        //- Normal stress on the softening curve for a given crack strain,
        //  cracking stress sCr and softening strain eS
        scalar softening
        (
            const scalar e,
            const scalar sCr,
            const scalar eS
        ) const;

        //- Slope of the softening curve
        scalar softeningSlope
        (
            const scalar e,
            const scalar sCr,
            const scalar eS
        ) const;

        //- Softening strain (crack strain at zero stress for linear,
        //  decay strain for exponential) releasing Gf over the width h
        scalar softeningStrain(const scalar sCr, const scalar h) const;

        //- Largest cracking stress without snap-back for the width h and
        //  the shear modulus mu
        scalar maxCrackingStress(const scalar h, const scalar mu) const;

        //- Crack band width of a cell for the crack normal n
        virtual scalar bandWidth(const label cellI, const vector& n) const;

        //- Largest crack band width of a cell over all crack normals
        virtual scalar maxBandWidth(const label cellI) const;

        //- Return true if a crack with normal n can open in the cell
        virtual bool crackAllowed(const label cellI, const vector& n) const;

        //- Stop if the mesh does not suit the model
        virtual void checkMesh() const;

        //- Return true if the mesh has wedge patches
        bool axisymmetric() const;

        //- Projected width of a cell along n
        scalar cellWidth(const label cellI, const vector& n) const;

        //- Set the cracking stress of the cells (read, uniform or Weibull)
        //  and its lower bound after the snap-back reduction
        void setCrackingStress(const labelList& addr);

        //- New crack strain from the normal stress sigmaN without this
        //  crack strain, the stiffness K normal to the crack, the old
        //  maximum crack strain, the cracking stress, softening strain and
        //  band width
        scalar normalCrackStrain
        (
            const scalar sigmaN,
            const scalar K,
            const scalar eMaxOld,
            const scalar sCr,
            const scalar eS,
            const scalar h
        ) const;

        //- New crack strains of the three planes from the uncracked normal
        //  stresses in the crack frame
        vector normalCrackStrains
        (
            const vector& sigmaN,
            const scalar mu,
            const scalar lambda,
            const vector& eMaxOld,
            const vector& sCr,
            const vector& eS,
            const vector& h
        ) const;


public:

    //- Runtime type information
    TypeName("smearedCracking");


    // Constructors

        //- Construct from mesh, damage dictionary and material dictionary
        smearedCracking
        (
            const fvMesh& mesh,
            const dictionary& damageDict,
            const dictionary& baseDict
        );


    //- Destructor
    virtual ~smearedCracking();


    // Member Functions

        //- Update the crack strain and correct stress and elastic strain
        virtual void correct
        (
            volScalarField& sigmaHyd,
            volSymmTensorField& sigmaDev,
            volSymmTensorField& epsilonEl,
            const labelList& addr
        );

        //- Remove the crack strain from the elastic strain
        virtual void correctEpsilonEl
        (
            volSymmTensorField& epsilonEl,
            const labelList& addr
        );

        //- Add the crack strain to the given additional strain
        virtual void correctAdditionalStrain
        (
            volSymmTensorField& additionalStrain,
            const labelList& addr
        );

        //- Allow new cracks in the cells blocked at the end of the
        //  previous time step
        virtual void correctInitiation(const labelList& addr);

        //- Return the next time step limited by the softening in this step
        virtual scalar nextDeltaT(const labelList& addr);

        //- Return true if the crack strain change is below tolerance
        virtual bool converged() const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
