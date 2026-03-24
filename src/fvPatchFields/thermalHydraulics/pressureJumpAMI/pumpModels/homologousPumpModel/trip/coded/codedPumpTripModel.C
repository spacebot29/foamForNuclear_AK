/*---------------------------------------------------------------------------*\
|       ______          _   __           ______                               |
|      / ____/  ___    / | / /          / ____/  ____   ____ _   ____ ___     |
|     / / __   / _ \  /  |/ /  ______  / /_     / __ \ / __ `/  / __ `__ \    |
|    / /_/ /  /  __/ / /|  /  /_____/ / __/    / /_/ // /_/ /  / / / / / /    |
|    \____/   \___/ /_/ |_/          /_/       \____/ \__,_/  /_/ /_/ /_/     |
|    Copyright (C) 2015 - 2022 EPFL                                           |
|                                                                             |
|    Built on OpenFOAM v2506                                                  |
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

\*---------------------------------------------------------------------------*/

#include "codedPumpTripModel.H"
#include "dynamicCode.H"
#include "dynamicCodeContext.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(codedPumpTripModel, 0);
    addToRunTimeSelectionTable(pumpTripModel, codedPumpTripModel, dictionary);
}

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

// Templates are installed to $WM_PROJECT_USER_DIR/etc/codeTemplates/dynamicCode/
// by Allwmake.  pumpTripModel.H is also installed there so the template can
// find it without any extra include path gymnastics.
// findEtcFile searches ~/.OpenFOAM/<version>, ~/.OpenFOAM, then system etc.
// Allwmake installs the templates to ~/.OpenFOAM/<version>/codeTemplates/dynamicCode/
// so that findEtcFile can locate them.
const Foam::fileName Foam::codedPumpTripModel::templateDir_ =
    Foam::home()/".OpenFOAM"/Foam::getEnv("WM_PROJECT_VERSION")
   /"codeTemplates/dynamicCode";


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

Foam::pumpTripModel& Foam::codedPumpTripModel::redirect() const
{
    if (!redirectPtr_)
    {
        updateLibrary(name_);

        // Build a redirect dict whose 'type' is the compiled type name
        // (name_), NOT "coded" — otherwise New() would recurse back into
        // codedPumpTripModel indefinitely.
        dictionary redirectDict(dict_);
        redirectDict.set("type", name_);

        redirectPtr_ = pumpTripModel::New(mesh_, redirectDict);
    }
    return *redirectPtr_;
}


Foam::dlLibraryTable& Foam::codedPumpTripModel::libs() const
{
    // Use the global (Time) library table so that the compiled .so is shared
    // across all instances (including clones created by storePrevIter).
    // Per-instance dlLibraryTable makes updateLibrary treat every clone as
    // a fresh load, triggering clearRedirect() + full reload on every copy.
    return const_cast<Time&>(mesh_.time()).libs();
}


Foam::string Foam::codedPumpTripModel::description() const
{
    return "codedPumpTripModel " + name_;
}


void Foam::codedPumpTripModel::clearRedirect() const
{
    redirectPtr_.reset(nullptr);
}


const Foam::dictionary& Foam::codedPumpTripModel::codeDict() const
{
    return dict_;
}


void Foam::codedPumpTripModel::prepare
(
    dynamicCode& dynCode,
    const dynamicCodeContext& context
) const
{
    dynCode.setFilterVariable("typeName", name_);
    dynCode.setFilterVariable
    (
        "codeTrip",
        dict_.getOrDefault<string>("code", "")
    );

    // Templates are resolved via $FOAM_CODE_TEMPLATES or findEtcFile —
    // Allwmake installs them to $WM_PROJECT_USER_DIR/etc/codeTemplates/dynamicCode/
    dynCode.addCompileFile(codeTemplateC);
    dynCode.addCopyFile(codeTemplateH);

    // pumpTripModel.H is also installed to templateDir_ by Allwmake,
    // so adding that dir to EXE_INC is sufficient.
    dynCode.setMakeOptions
    (
        "EXE_INC = -g \\\n"
        "-I" + templateDir_ + " \\\n"
        "-I$(LIB_SRC)/finiteVolume/lnInclude \\\n"
        "-I$(LIB_SRC)/meshTools/lnInclude \\\n"
      + context.options()
      + "\n\nLIB_LIBS = \\\n"
        "    -lOpenFOAM \\\n"
        "    -lfiniteVolume \\\n"
        "    -lmeshTools \\\n"
      + context.libs()
    );
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::codedPumpTripModel::codedPumpTripModel
(
    const fvMesh& mesh,
    const dictionary& dict
)
:
    pumpTripModel(mesh, dict),
    codedBase(),
    dict_(dict),
    name_(dict.get<word>("name")),
    redirectPtr_(nullptr)
{
    dynamicCode::checkSecurity("codedPumpTripModel", dict_);
    setCodeContext(dict_);
    // Compile+load eagerly so syntax errors surface at startup, not at trip time.
    // redirect() is NOT called here — it is initialised lazily on the first
    // isTripped() call.  This avoids re-constructing the redirect object on every
    // BC clone (e.g. storePrevIter), which would spam "Selecting pump trip model".
    updateLibrary(name_);
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

bool Foam::codedPumpTripModel::isTripped(scalar t) const
{
    return redirect().isTripped(t);
}


Foam::autoPtr<Foam::pumpTripModel> Foam::codedPumpTripModel::clone() const
{
    return autoPtr<pumpTripModel>(new codedPumpTripModel(mesh_, dict_));
}


void Foam::codedPumpTripModel::write(Ostream& os) const
{
    os.writeEntry("type", type());
    os.writeEntry("name", name_);
    if (dict_.found("codeInclude"))
    {
        os.writeEntry("codeInclude", dict_.get<string>("codeInclude"));
    }
    os.writeEntry("code", dict_.get<string>("code"));
}

// ************************************************************************* //
