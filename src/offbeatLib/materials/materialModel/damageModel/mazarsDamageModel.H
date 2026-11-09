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
    Foam::mazarsDamageModel

Description
    Mazars scalar damage model for UO2. Describes the progressive loss of
    stiffness as \f$E_\mathrm{eff} = (1-D)\,E\f$, where \f$D \in [0,1]\f$ is a
    scalar damage variable driven by an equivalent strain measure.

    The model follows the Mazars mu-model (Mazars, Hamon and Grange, Mater.
    Struct. 48, 2015), parametrised by M. Reymond et al. for laser-heating
    experiments on UO2 representative of RIA conditions. Constant parameters
    can be given instead in the optional parameters subdictionary. The
    resulting damage field can also drive transient fission gas release (see
    ``fgrSCIANTIXRIA``).

    \note
    The numerical implementation is inspired by the MFront implementation by
    F. Hamon (EdF R&D) and T. Helfer (CEA).

\par Documentation
    See mazarsDamageModel.yaml for full options reference.

SourceFiles
    mazarsDamageModel.C

\todo 

\mainauthor
    Matthieu Reymond (LRS -- EPFL)

\contribution
    Alessandro Scolaro (LRS -- EPFL)
    Jerome Sercombe (CEA Cadarache)

\date 
    Feb. 2023

\*---------------------------------------------------------------------------*/

#ifndef mazarsDamageModel_H
#define mazarsDamageModel_H

#include "damageModel.H"
#include "Table.H"
#include "Time.H"
#include "mechanicsSubSolver.H"
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                         Class mazarsDamageModel Declaration
\*---------------------------------------------------------------------------*/

class mazarsDamageModel
:
    public damageModel
{
    // Private Member Functions
        
        //- Disallow default bitwise copy construct
        mazarsDamageModel(const mazarsDamageModel&);

        //- Disallow default bitwise assignment
        void operator=(const mazarsDamageModel&);

protected:

    // Protected data    

        //- Damage
        volScalarField& d_;

        //- Max traction equivalent strain
        volScalarField& Yt_;

        //- Max compression equivalent strain
        volScalarField& Yc_;;
        
        //- Driving variable
        volScalarField& Y_;

        //- Triaxial factor
        volScalarField& r_;

        //- Asymptotic shear
        scalar k_;

        //- True if constant parameters are given (else UO2 correlations)
        bool userParameters_;

        //- Constant parameters (used if userParameters_)
        scalar At_;
        scalar Bt_;
        scalar Ac_;
        scalar Bc_;
        scalar epsilonT0_;
        scalar epsilonC0_;

        //- Dmax value
        scalar d_max_;

        //- temperatureThreshold activating the crushing damage
        scalar temperatureThreshold_;

        //- Switch for usage of the threshold on equivalent strain rate
        bool equivalentStrainRateThreshold_;

        //- Value of the equivalent srain rate threshold
        scalar strainRateThreshold_;

        //- Do not consider axial cmpt for damage (necessary for smeared
        //  column simulations)
        Switch excludeAxialCmpt_;

        //- Relax factor for damage
        scalar relax_;
        
        //- CurrenTime
        scalar currentTime_;

    // protected Member Functions
        
        //- Compute variable A for traction
        virtual scalar At(const scalar&);

        //- Compute variable A for compression
        virtual scalar Ac(const scalar&);

        //- Compute variable B for traction
        virtual scalar Bt(const scalar&);

        //- Compute variable B for compression
        virtual scalar Bc(const scalar&);

        //- Compute temperature dependent threshold for traction
        virtual scalar epsilonEqt0(const scalar&);

        //- Compute temperature dependent threshold for compression
        virtual scalar epsilonEqc0(const scalar&);

        //- Compute the triaxialFactor for a given strain tensor
        //- Use the solid4FOAM eigen decomposition.
        virtual scalar triaxialFactor(
            const scalar&, const scalar&, const scalar&);

        //- Compute variable A
        virtual scalar A(
            const scalar&, const scalar&, const scalar&, const scalar&);
        
        //- Compute variable B
        virtual scalar B(const scalar&, const scalar&, const scalar&);

public:
 
    //- Runtime type information
    TypeName("mazars");

    // Constructors

        //- Construct from mesh, global options, materials , dict and labelList
        mazarsDamageModel
        (
            const fvMesh& mesh,
            const dictionary& damageDict,
            const dictionary& baseDict
        );


    //- Destructor
    ~mazarsDamageModel();


    // Member Functions

        //- Update damage and apply to stress
        virtual void correct
        (   
            volScalarField& sigmaHyd,
            volSymmTensorField& sigmaDev,
            volSymmTensorField& epsilonEl,
            const labelList& addr
        );

    // Access Functions

        //- Return a constant reference to the damage field
        virtual const volScalarField& d() const
        {
            return d_;
        };
 
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //