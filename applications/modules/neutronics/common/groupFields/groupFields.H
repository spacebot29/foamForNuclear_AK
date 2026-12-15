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

InNamespace
    Foam::neutronicsModels

Description
    Functions that create the field families of the spatial neutronics
    solvers and their precursor class: one field per energy group or
    precursor group, named <familyName><i>, read if present and copied from
    a template field otherwise, and the names of the adjoint fields, which
    carry the prefix "adjoint" (adjointFlux<g>, adjointDefaultPrec, ...);
    the evaluation of the albedoSP3 patches of the default flux fields.

\mainauthor
    Carlo Fiorina <carlo.fiorina@outlook.com; carlo.fiorina@epfl.ch;>,
    EPFL (Switzerland): author of the field creation of the diffusion,
    SP3, SN and adjoint solvers, from which the code was moved

\contribution
    Carlo Fiorina <carlo.fiorina@tamu.edu>, Texas A&M University (USA):
    one function for the field families of the spatial solvers

SourceFiles
    groupFields.C

\*---------------------------------------------------------------------------*/

#ifndef groupFields_H
#define groupFields_H

#include "volFields.H"
#include "PtrList.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace neutronicsModels
{

//- Field name with the prefix of the solver: name itself for an empty
//  prefix, else the prefix followed by name with its first letter
//  capitalised ("adjoint" and "flux" give "adjointFlux")
word prefixedName(const word& prefix, const word& name);

//- Create the fields <familyName><i>, i = 0 ... fields.size() - 1, on the
//  mesh of templ: read if present, else copies of templ; written with
//  writeOpt
void createGroupFields
(
    PtrList<volScalarField>& fields,
    const word& familyName,
    const volScalarField& templ,
    const IOobject::writeOption writeOpt = IOobject::AUTO_WRITE
);

//- Evaluate the albedoSP3 patches of a default field (defaultFlux,
//  defaultFlux2) right after it is read. The condition keeps the face
//  values of its value entry; those of the default fields, which only
//  initialise the group fields, are computed from the internal values with
//  Dalbedo and fluxStarAlbedo as created (1 m and 0), as before
void evaluateAlbedoPatches(volScalarField& field);

} // End namespace neutronicsModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
