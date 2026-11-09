/*---------------------------------------------------------------------------*\
|       ______ ______ _   __    |                                            |
|      / ____// ____// | / /    | foamForNuclear                             |
|     / /_   / /_   /  |/ /     | Website: https://gitlab.com/foamForNuclear |
|    / __/  / __/  / /|  /      |                                            |
|   /_/    /_/    /_/ |_/       |                                            |
|                                                                            |
|  Built on OpenFOAM v2512                                                   |
|  Copyright 2011-2016 OpenFOAM Foundation, 2017-2025 OpenCFD Ltd.           |
-------------------------------------------------------------------------------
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

\*---------------------------------------------------------------------------*/

#include "weibullFailure.H"
#include "addToRunTimeSelectionTable.H"
#include "volFields.H"
#include "surfaceFields.H"
#include "globalOptions.H"
#include "offbeatTime.H"
#include "OSspecific.H"
#include "mathematicalConstants.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(weibullFailure, 0);
    addToRunTimeSelectionTable(functionObject, weibullFailure, dictionary);
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

bool Foam::weibullFailure::writeData()
{
    const fvMesh& mesh = time_.lookupObject<fvMesh>(meshName_);
    const offbeatTime& runTime = refCast<const offbeatTime>(time_);

    if (!mesh.foundObject<volSymmTensorField>(stressName_))
    {
        if (!stressWarned_)
        {
            WarningInFunction
                << "Stress field " << stressName_ << " not found, nothing "
                << "written until it exists" << endl;
            stressWarned_ = true;
        }

        return true;
    }

    const volSymmTensorField& sigma =
        mesh.lookupObject<volSymmTensorField>(stressName_);

    // Whole-body volume of each cell
    const scalar fraction =
        mesh.lookupObject<globalOptions>("globalOptions").angularFraction();
    const scalarField V(mesh.V()/fraction);

    // Radial direction from the particle centre
    const vectorField r(mesh.C().primitiveField() - centre_);
    const vectorField er(r/(mag(r) + VSMALL));

    if (Pstream::master())
    {
        filePtr_() << runTime.userTime();
    }

    forAll(layers_, i)
    {
        const label zoneID = mesh.cellZones().findZoneID(layers_[i]);

        if (zoneID < 0)
        {
            FatalErrorInFunction
                << "cellZone " << layers_[i] << " not found"
                << abort(FatalError);
        }

        const labelList& cells = mesh.cellZones()[zoneID];

        // Largest tensile principal stress and PIA volume integral
        scalar sigmaMax = 0;
        scalar risk = 0;

        forAll(cells, j)
        {
            const label cellI = cells[j];
            vector s = eigenValues(sigma[cellI]);

            // Tangential stress of a sphere: both tangential components, no radial
            if (tangential_[i])
            {
                const scalar st =
                    0.5*(tr(sigma[cellI]) - (er[cellI] & sigma[cellI] & er[cellI]));
                s = vector(st, st, 0);
            }

            sigmaMax = max(sigmaMax, cmptMax(s));

            if (volume_[i])
            {
                for (direction d = 0; d < vector::nComponents; d++)
                {
                    risk += pow(max(s[d], 0.0)/scale_[i], m_[i])*V[cellI];
                }
            }
        }

        reduce(sigmaMax, maxOp<scalar>());
        reduce(risk, sumOp<scalar>());

        if (!volume_[i])
        {
            risk = pow(sigmaMax/scale_[i], m_[i]);
        }

        const scalar Pf = -std::expm1(-factor_[i]*risk);
        PfMax_[i] = max(PfMax_[i], Pf);
        setProperty("PfMax_" + layers_[i], PfMax_[i]);

        if (Pstream::master())
        {
            filePtr_() << " " << Pf << " " << PfMax_[i] << " " << sigmaMax;
        }
    }

    // Radial stress on the internal faces between two zones, linear
    // interpolation of the two cell stresses; largest value (tension > 0)
    const labelList& own = mesh.owner();
    const labelList& nei = mesh.neighbour();
    const surfaceScalarField& w = mesh.weights();
    const vectorField rf(mesh.Cf().primitiveField() - centre_);

    forAll(interfaces_, i)
    {
        const label zoneA = mesh.cellZones().findZoneID(interfaces_[i].first());
        const label zoneB = mesh.cellZones().findZoneID(interfaces_[i].second());

        if (zoneA < 0 || zoneB < 0)
        {
            FatalErrorInFunction
                << "cellZone of interface " << interfaces_[i] << " not found"
                << abort(FatalError);
        }

        const cellZoneMesh& zones = mesh.cellZones();
        scalar sigmaRR = -GREAT;
        label nFaces = 0;

        forAll(nei, faceI)
        {
            const label zO = zones.whichZone(own[faceI]);
            const label zN = zones.whichZone(nei[faceI]);

            if ((zO == zoneA && zN == zoneB) || (zO == zoneB && zN == zoneA))
            {
                const symmTensor sf =
                    w[faceI]*sigma[own[faceI]]
                  + (1 - w[faceI])*sigma[nei[faceI]];
                const vector er(rf[faceI]/(mag(rf[faceI]) + VSMALL));

                sigmaRR = max(sigmaRR, er & sf & er);
                nFaces++;
            }
        }

        reduce(sigmaRR, maxOp<scalar>());
        reduce(nFaces, sumOp<label>());

        if (nFaces == 0)
        {
            FatalErrorInFunction
                << "No internal faces between the cellZones "
                << interfaces_[i].first() << " and " << interfaces_[i].second()
                << abort(FatalError);
        }

        if (Pstream::master())
        {
            filePtr_() << " " << sigmaRR;
        }
    }

    if (Pstream::master())
    {
        filePtr_() << endl;
    }

    return true;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::weibullFailure::weibullFailure
(
    const word& name,
    const Time& t,
    const dictionary& dict
)
:
    functionObjects::stateFunctionObject(name, t),
    meshName_(dict.lookupOrDefault<word>("region", polyMesh::defaultRegion)),
    stressName_(dict.lookupOrDefault<word>("stress", "sigma")),
    centre_(dict.lookupOrDefault<vector>("centre", Zero)),
    layers_(dict.subOrEmptyDict("layers").toc()),
    m_(layers_.size()),
    scale_(layers_.size()),
    factor_(layers_.size(), 1.0),
    volume_(layers_.size()),
    tangential_(layers_.size()),
    PfMax_(layers_.size(), 0.0),
    interfaces_
    (
        dict.lookupOrDefault<List<Pair<word>>>
        (
            "interfaces",
            List<Pair<word>>()
        )
    ),
    filePtr_(),
    stressWarned_(false)
{
    Info<< "Creating " << this->name() << " function object" << endl;

    // Failure probability reached before a restart
    forAll(layers_, i)
    {
        PfMax_[i] = getProperty<scalar>("PfMax_" + layers_[i], 0.0);
    }

    const dictionary& layersDict = dict.subOrEmptyDict("layers");

    forAll(layers_, i)
    {
        const dictionary& layerDict = layersDict.subDict(layers_[i]);

        m_[i] = readScalar(layerDict.lookup("weibullModulus"));
        const scalar strength = readScalar(layerDict.lookup("strength"));

        if (m_[i] <= 0 || strength <= 0)
        {
            FatalIOErrorInFunction(layerDict)
                << "weibullModulus (" << m_[i] << ") and strength ("
                << strength << ") must be > 0"
                << exit(FatalIOError);
        }

        const word method
        (
            layerDict.lookupOrDefault<word>("method", "volume")
        );
        const word definition
        (
            layerDict.lookupOrDefault<word>("strengthDefinition", "characteristic")
        );

        if (method != "volume" && method != "maxStress")
        {
            FatalIOErrorInFunction(layerDict)
                << "method " << method << " unknown, use volume or maxStress"
                << exit(FatalIOError);
        }
        volume_[i] = (method == "volume");

        const word component
        (
            layerDict.lookupOrDefault<word>("stressComponent", "principal")
        );

        if (component != "principal" && component != "tangential")
        {
            FatalIOErrorInFunction(layerDict)
                << "stressComponent " << component << " unknown, use"
                << " principal or tangential" << exit(FatalIOError);
        }
        tangential_[i] = (component == "tangential");

        // Scale and factor so that Pf = 1 - exp(-factor (sigma/scale)^m)
        scale_[i] = strength;

        if (definition == "median")
        {
            factor_[i] = Foam::log(2.0);
        }
        else if (definition == "mean")
        {
            scale_[i] = strength/std::tgamma(1 + 1/m_[i]);
        }
        else if (definition != "characteristic")
        {
            FatalIOErrorInFunction(layerDict)
                << "strengthDefinition " << definition << " unknown, use"
                << " characteristic, median or mean"
                << exit(FatalIOError);
        }

        if (volume_[i] && definition != "characteristic")
        {
            FatalIOErrorInFunction(layerDict)
                << "method volume needs the characteristic strength"
                << " (Pa m^(3/m))" << exit(FatalIOError);
        }
    }

    if (Pstream::master())
    {
        const offbeatTime& runTime = refCast<const offbeatTime>(time_);
        const word startTimeName =
            runTime.timeName(runTime.timeToUserTime(time_.startTime().value()));

        fileName historyDir;
        if (Pstream::parRun())
            historyDir = time_.path()/".."/"postProcessing/weibullFailure"/startTimeName;
        else
            historyDir = time_.path()/"postProcessing/weibullFailure"/startTimeName;

        mkDir(historyDir);

        filePtr_.reset(new OFstream(historyDir/name + ".dat"));

        filePtr_() << "# Time";
        forAll(layers_, i)
        {
            filePtr_() << " Pf_" << layers_[i] << " PfMax_" << layers_[i]
                << " sigmaMax_" << layers_[i];
        }
        forAll(interfaces_, i)
        {
            filePtr_() << " sigmaRR_" << interfaces_[i].first() << "_"
                << interfaces_[i].second();
        }
        filePtr_() << endl;
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

bool Foam::weibullFailure::start()
{
    return writeData();
}

bool Foam::weibullFailure::execute()
{
    return writeData();
}

bool Foam::weibullFailure::read(const dictionary&)
{
    return true;
}

bool Foam::weibullFailure::write()
{
    return true;
}

// ************************************************************************* //
