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
    Foam::relocationModel

Description
    Base class for fuel relocation models.

    The base model has type `none`. When selected, fuel relocation is not modeled,
    but the relocation-related fields are still created and registered.

    If a relocation field is provided in the initial time folder it is read;
    otherwise it is initialized to zero.

    \par Documentation
        See relocationModel.yaml for full options reference.

SourceFiles
    relocationModel.C

\mainauthor
    A. Scolaro - EPFL (ECOLE POLYTECHNIQUE FEDERALE DE LAUSANNE, Switzerland, 
    Laboratory for Reactor Physics and Systems Behaviour)

\contribution
    E. Brunetto, C. Fiorina - EPFL\n
    I. Clifford - PSI (Paul Scherrer Institut, Switzerland)

\date 
    November 2021

\*---------------------------------------------------------------------------*/

#ifndef relocationModel_H
#define relocationModel_H

#include "primitiveFields.H"
#include "fvMesh.H"
#include "volFields.H"

#include "userParameters.H"
#include "sliceMapper.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                         Class relocationModel Declaration
\*---------------------------------------------------------------------------*/

class relocationModel
{
    // Private data
    
    // Private Member Functions

        //- Disallow default bitwise copy construct
        relocationModel(const relocationModel&);

        //- Disallow default bitwise assignment
        void operator=(const relocationModel&);

protected:
    
    // Protected data
        
        //- Reference to object mesh
        const fvMesh& mesh_;

        //- Reference to relocation strain field
        volScalarField& epsilonRelocation_;

        //- Reference to recovered relocation strain field
        volScalarField& epsilonRecoveredRelocation_;

        
    //- Scaling parameters for UQ and SA
        
        //- Group name for parameter definition
        declareNameWithVirtual(relocationModel, group_, group);
    
        //- Relocation strain scaling factor [-]
        declareParameterWithVirtual(relocationModel, 
            F_epsilonRelocation_, F_epsilonRelocation);

        //- Relocation recovery strain scaling factor [-]
        declareParameterWithVirtual(relocationModel, 
            F_epsilonRelocationRecovery_, F_epsilonRelocationRecovery);
        
        //- Relocation strain offset [-]
        declareParameterWithVirtual(relocationModel, 
            delta_epsilonRelocation_, delta_epsilonRelocation);
        
        //- Relocation recovery strain offset [-]
        declareParameterWithVirtual(relocationModel, 
            delta_epsilonRelocationRecovery_, delta_epsilonRelocationRecovery);

    // Protected Member Functions

        //- Gap width of each fuel slice, taken as the minimum over the faces
        //  of the outer fuel patch
        void sliceGapWidth
        (
            scalarField& gWidth_1D,
            const label outerPatchID,
            const volScalarField& gapWidth,
            const sliceMapper& mapper
        ) const;

        //- Relocation limited to the growth that closes the current gap
        scalar limitAtGapClosure
        (
            const scalar relocation,
            const scalar relOld,
            const scalar rel,
            const scalar gapWidth,
            const scalar DiamCold
        ) const;

        //- Recovery of the relocation of one cell: sets the recovered
        //  relocation and the effective relocation strain
        void recoverRelocation
        (
            const scalar relocation,
            const scalar gapWidth,
            const scalar DiamCold,
            const scalar recFrac,
            const scalar relaxRecovery,
            const scalar F_relocationRecovery,
            const scalar delta_relocationRecovery,
            const scalar relRecoverOld,
            scalar& relRecover,
            scalar& rel
        ) const;

public:

    //- Runtime type information
    TypeName("none");


    // Declare run-time constructor selection table

        declareRunTimeSelectionTable
        (
            autoPtr,
            relocationModel,
            dictionary,
            (const fvMesh& mesh, const dictionary& dict, const dictionary& baseDict),
            (mesh, dict, baseDict)
        );


    // Constructors

        //- Construct from dictionary
        relocationModel
        (
            const fvMesh& mesh,
            const dictionary& dict,
            const dictionary& baseDict
        );


    // Selectors

        //- Select from dictionary
        static autoPtr<relocationModel> New
        (   
            const fvMesh& mesh,
            const dictionary& dict,
            const word defaultModel 
        );


    //- Destructor
    virtual ~relocationModel();


    //- Access functions

        //- Return relocation strain field
        virtual const volScalarField& epsilonRelocation() const
        {
            return epsilonRelocation_;
        };

        //- Return relocation recovery strain field
        virtual const volScalarField& epsilonRecoveredRelocation() const
        {
            return epsilonRecoveredRelocation_;
        };

    // Member Functions
    
        //- Update relocation strain 
        virtual void correct(const scalarField& T, const labelList& addr)
        {};    
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
