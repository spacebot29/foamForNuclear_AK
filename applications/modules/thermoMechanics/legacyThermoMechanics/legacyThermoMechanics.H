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

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

Class
    Foam::legacyThermoMechanics

Description
    Linear elastic thermo-mechanics solver native to GeN-Foam. Solves heat
    conduction and linear elasticity directly on OpenFOAM meshes using FVM.
    Suited for structural components (cladding, vessel, support structures)
    where linear elastic behaviour is sufficient.

    Reference publications [@FIORINA201524] [@FIORINA201515226].

    Author of this file (and associated .C or included .H files):
    Carlo Fiorina <carlo.fiorina@outlook.com; carlo.fiorina@epfl.ch;>, EPFL (Switzerland)

SourceFiles
    legacyThermoMechanics.C

\*---------------------------------------------------------------------------*/

#ifndef legacyThermoMechanics_H
#define legacyThermoMechanics_H

#include "volFields.H"
#include "rhoThermo.H"
#include "fvMatrices.H"
#include "autoPtr.H"
#include "coordinateSystem.H"
#include "fvCFD.H"
#include "turbulentFluidThermoModel.H"
#include "volPointInterpolation.H"
#include "meshToMesh.H"
#include "solver.H"
#include "IOdictionary.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

namespace solvers
{

/*---------------------------------------------------------------------------*\
                  Class legacyThermoMechanics Declaration
\*---------------------------------------------------------------------------*/

class legacyThermoMechanics
:
    public solver,
    public IOdictionary
{
protected:

    // Protected data — coupling fields (shared with neutronics/TH regions)

        //- Mesh displacement exported to neutronics
        volVectorField meshDisp_;
        bool correctDispForNeutroMesh_;
        autoPtr<volScalarField> fuelDisp_;
        autoPtr<volScalarField> CRDisp_;
        autoPtr<volVectorField> fuelDispVector_;
        vector fuelOrientation_;

        //- Temperature coupling fields
        volScalarField TStructFromTH_;
        volScalarField TFuel_;
        volScalarField TFuelRef_;
        volScalarField alphaFuel_;
        volScalarField TCRRef_;
        volScalarField alphaCR_;

        //- Convergence tracking
        double initialResidual_;

    // Protected data — elastic/thermal material and structural fields

        //- Material switches
        Switch solveDisplacement_;
        Switch solveThermo_;
        Switch planeStress_;
        Switch linkedFuel_;

        //- Materials dictionary and zone count
        dictionary TMEntries_;
        label TMZoneNumber_;

        //- Material property fields
        volScalarField rho_;
        volScalarField rhoE_;
        volScalarField nu_;
        volScalarField threeKalpha_;
        volScalarField DT_;
        volScalarField C_;
        volScalarField rhoK_;
        volScalarField alpha_;
        volScalarField E_;
        volScalarField mu_;
        volScalarField lambda_;
        volScalarField threeK_;

        //- Structural fields
        volVectorField disp_;
        volScalarField TStruct_;
        volScalarField TStructRef_;
        volSymmTensorField sigmaD_;
        volVectorField divSigmaExp_;
        volScalarField gapWidth;

        //- Mapped field
        volScalarField powerDensityNeutronics_;

        //- Derived from mapped field (flags porous cells for TH mapping)
        volScalarField isPorous_;

        //- Solver control
        int nCorr_;
        scalar convergenceTolerance_;
        Switch compactNormalStress_;
        scalar residual_;


private:

    // Private Member Functions

        //- Disallow default bitwise copy construct
        legacyThermoMechanics(const legacyThermoMechanics&);

        //- Disallow default bitwise assignment
        void operator=(const legacyThermoMechanics&);


public:

    //- Runtime type information
    TypeName("legacyThermoMechanics");


    // Constructors

        //- Construct from mesh, read data from IOdictionaries
        legacyThermoMechanics(dynamicFvMesh& mesh);

    // Selectors

        //- Level-1 New(): registered directly into solver table
        static autoPtr<solver> New(dynamicFvMesh& mesh)
        {
            return autoPtr<solver>(new legacyThermoMechanics(mesh));
        }

    //- Destructor
    virtual ~legacyThermoMechanics();


    // Member Functions

        //- Needed to remove abstractedness from IOdictionary
        virtual bool writeData(Ostream& os) const
        {
            return os.good();
        }

        //- Return mesh displacement
        const volVectorField& meshDisp() const
        {
            return meshDisp_;
        }

        //- Return initial residual
        double initialResidual() const
        {
            return initialResidual_;
        }

        //- Correct/update the properties
        virtual void correctPhysics();
        virtual void correctTightlyCoupledPhysics();
        virtual scalar maxDeltaT();
        virtual scalar getResidual()
        {
            return residual_;
        }

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
} // End namespace solvers
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
