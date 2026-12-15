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

\*---------------------------------------------------------------------------*/

#include "liquidFuelTransport.H"
#include "zeroGradientFvPatchFields.H"
#include "emptyFvPatch.H"
#include "fvc.H"
#include "OStringStream.H"
#include "IOdictionary.H"

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

Foam::string Foam::neutronicsModels::liquidFuelTransport::meshDifference
(
    const fvMesh& fluidMesh
) const
{
    if (fluidMesh.nCells() != mesh_.nCells())
    {
        return
            Foam::name(fluidMesh.nCells()) + " cells in " + fluidMesh.name()
          + ", " + Foam::name(mesh_.nCells()) + " in " + mesh_.name();
    }

    if (fluidMesh.nInternalFaces() != mesh_.nInternalFaces())
    {
        return
            Foam::name(fluidMesh.nInternalFaces()) + " internal faces in "
          + fluidMesh.name() + ", " + Foam::name(mesh_.nInternalFaces())
          + " in " + mesh_.name();
    }

    // Owner and neighbour cells of the internal faces: the face numbering
    if
    (
        fluidMesh.owner() != mesh_.owner()
     || fluidMesh.neighbour() != mesh_.neighbour()
    )
    {
        return "the internal faces join other cells (owner, neighbour)";
    }

    // Boundary patches: names and cells (processor patches included).
    // Patches of other types with the same faces (wall in one region,
    // patch or empty in the other) are accepted; updatePrecursorFlux()
    // copies the pairs whose patch fields have the same size
    const polyBoundaryMesh& fluidPatches = fluidMesh.boundaryMesh();
    const polyBoundaryMesh& patches = mesh_.boundaryMesh();

    if (fluidPatches.size() != patches.size())
    {
        return
            Foam::name(fluidPatches.size()) + " boundary patches in "
          + fluidMesh.name() + ", " + Foam::name(patches.size()) + " in "
          + mesh_.name();
    }

    for (const polyPatch& fluidPatch : fluidPatches)
    {
        const label patchi = patches.findPatchID(fluidPatch.name());

        if
        (
            patchi == -1
         || patches[patchi].faceCells() != fluidPatch.faceCells()
        )
        {
            return
                "boundary patch " + fluidPatch.name() + " of "
              + fluidMesh.name() + " has no patch with the same faces in "
              + mesh_.name();
        }
    }

    // Cell centres: the same numbering on another part of the domain (a
    // processor of another decomposition) has the same topology
    const vectorField& fluidCentres = fluidMesh.cellCentres();
    const vectorField& centres = mesh_.cellCentres();
    const scalarField& volumes = mesh_.cellVolumes();

    forAll(centres, celli)
    {
        if
        (
            mag(fluidCentres[celli] - centres[celli])
          > 1e-6*Foam::cbrt(volumes[celli])
        )
        {
            OStringStream os;
            os  << "the centres of cell " << celli << " differ: "
                << fluidCentres[celli] << " m in " << fluidMesh.name()
                << ", " << centres[celli] << " m in " << mesh_.name();
            return os.str();
        }
    }

    return string();
}


void Foam::neutronicsModels::liquidFuelTransport::selectFluxPath()
{
    // The same on every processor: the fluid region and its alphaPhi are
    // registered by its solver on all processors or on none
    string reason;

    if (!mesh_.time().foundObject<fvMesh>(fluidRegionName_))
    {
        reason =
            "region '" + fluidRegionName_ + "' not found in object registry";
    }
    else
    {
        const fvMesh& fluidMesh =
            mesh_.time().lookupObject<fvMesh>(fluidRegionName_);

        if (!fluidMesh.foundObject<surfaceScalarField>("alphaPhi"))
        {
            reason =
                "field 'alphaPhi' not found on region '"
              + fluidRegionName_ + "'";
        }
        else
        {
            // Local comparison, then one decision for all processors
            List<string> differences(Pstream::nProcs());
            differences[Pstream::myProcNo()] = meshDifference(fluidMesh);
            Pstream::gatherList(differences);

            label nDiffer = 0;
            forAll(differences, proci)
            {
                if (!differences[proci].empty())
                {
                    if (nDiffer == 0)
                    {
                        reason =
                            (
                                Pstream::parRun()
                              ? "processor " + Foam::name(proci) + ": "
                              : string()
                            )
                          + differences[proci];
                    }
                    nDiffer++;
                }
            }

            // Only the master holds the gathered list
            copyAlphaPhi_ = returnReduceAnd(nDiffer == 0);

            if (!copyAlphaPhi_ && Pstream::parRun())
            {
                reason =
                    "the meshes of " + fluidRegionName_ + " and "
                  + mesh_.name() + " differ on " + Foam::name(nDiffer)
                  + " of " + Foam::name(Pstream::nProcs()) + " processors; "
                  + reason;
            }
        }
    }

    if (copyAlphaPhi_)
    {
        Info<< "updatePrecursorFlux: copied conservative flux from '"
            << fluidRegionName_ << "', whose mesh is identical to that of "
            << mesh_.name() << " (cells, faces, patches and cell centres"
            << (Pstream::parRun() ? ", on every processor" : "") << "), "
            << returnReduce(mesh_.nInternalFaces(), sumOp<label>())
            << " internal faces" << endl;

        // Patches empty in one region only get no fuel flux in the copy
        // (updatePrecursorFlux()); the patch types are the same on every
        // processor
        const fvMesh& fluidMesh =
            mesh_.time().lookupObject<fvMesh>(fluidRegionName_);

        for (const fvPatch& fluidPatch : fluidMesh.boundary())
        {
            const fvPatch& patch =
                mesh_.boundary()
                [
                    mesh_.boundaryMesh().findPatchID(fluidPatch.name())
                ];

            const bool fluidEmpty = isA<emptyFvPatch>(fluidPatch);

            if (fluidEmpty != bool(isA<emptyFvPatch>(patch)))
            {
                Info<< "updatePrecursorFlux: no fuel flux through boundary "
                    << "patch " << fluidPatch.name() << ", which is "
                    << fluidPatch.type() << " in " << fluidRegionName_
                    << " and " << patch.type() << " in " << mesh_.name()
                    << endl;
            }
        }
    }
    else
    {
        Info<< "updatePrecursorFlux: falling back to fvc::flux(U*alpha) ("
            << reason.c_str() << ") -- this message will not repeat."
            << endl;
    }

    fluxPathSelected_ = true;
}


void Foam::neutronicsModels::liquidFuelTransport::checkAlphatMapping() const
{
    // meshHandler maps only into existing fields: a mapping into alphat, the
    // diffusivity field before nut, would be skipped without a message.
    // Checked once, at construction
    const IOdictionary regionsDict
    (
        IOobject
        (
            "regionsDict",
            mesh_.time().system(),
            mesh_.time(),
            IOobject::READ_IF_PRESENT,
            IOobject::NO_WRITE,
            IOobject::NO_REGISTER
        )
    );

    const dictionary* mappingsPtr(regionsDict.findDict("mappings"));
    const dictionary* targetPtr
    (
        mappingsPtr ? mappingsPtr->findDict(mesh_.name()) : nullptr
    );

    if (!targetPtr)
    {
        return;
    }

    for (const entry& source : *targetPtr)
    {
        const dictionary* sourcePtr(source.dictPtr());

        if (!sourcePtr)
        {
            continue;
        }

        const wordList targetFields
        (
            sourcePtr->getOrDefault<wordList>("targetFields", wordList())
        );
        const label fieldi(targetFields.find("alphat"));

        if (fieldi < 0)
        {
            continue;
        }

        const wordList sourceFields
        (
            sourcePtr->getOrDefault<wordList>("sourceFields", wordList())
        );
        const word sourceField
        (
            fieldi < sourceFields.size() ? sourceFields[fieldi] : word("?")
        );

        FatalIOErrorInFunction(*sourcePtr)
            << "regionsDict maps " << sourceField << " of region "
            << source.keyword() << " into alphat of region " << mesh_.name()
            << ". The liquid-fuel precursor diffusivity no longer has a"
            << " field alphat: it is"
            << " nut/ScNoTurbulent + mu/(rhoCool*ScNo), with nut the"
            << " turbulent kinematic viscosity of the fuel [m2/s] and the"
            << " Schmidt numbers ScNoTurbulent and ScNo of"
            << " neutronicsProperties (default 1 each). Before, alphat"
            << " [kg/m/s] was added to mu/ScNo and the sum divided by"
            << " rhoCool, and the tutorials mapped into it thermo:alpha, the"
            << " laminar thermal diffusivity of the fluid. For a turbulent"
            << " fluid map nut into nut (nut in sourceFields and in"
            << " targetFields); for a laminar fluid delete the pair (nut is"
            << " then 0)"
            << exit(FatalIOError);
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::neutronicsModels::liquidFuelTransport::liquidFuelTransport
(
    const fvMesh& mesh,
    const options& opts
)
:
    mesh_(mesh),
    fluidRegionName_(opts.fluidRegionName),
    fluxPathSelected_(false),
    copyAlphaPhi_(false),
    U_
    (
        IOobject
        (
            "U",
            mesh.time().timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedVector("", dimVelocity, vector::zero),
        zeroGradientFvPatchVectorField::typeName
    ),
    alpha_
    (
        IOobject
        (
            "alpha",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            opts.alphaWrite
        ),
        mesh,
        dimensionedScalar("", dimless, 1.0),
        zeroGradientFvPatchScalarField::typeName
    ),
    nut_
    (
        IOobject
        (
            "nut",
            mesh.time().timeName(),
            mesh,
            opts.nutRead,
            opts.nutWrite
        ),
        mesh,
        dimensionedScalar("", dimArea/dimTime, 0.0),
        zeroGradientFvPatchScalarField::typeName
    ),
    mu_
    (
        IOobject
        (
            "mu",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        opts.mu,
        zeroGradientFvPatchScalarField::typeName
    ),
    phi_
    (
        IOobject
        (
            "phi",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        fvc::flux(U_)
    ),
    diffCoeffPrec_
    (
        IOobject
        (
            "diffCoeffPrec",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("", dimArea/dimTime, 0.0),
        zeroGradientFvPatchScalarField::typeName
    )
{
    checkAlphatMapping();
}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::neutronicsModels::liquidFuelTransport::updatePrecursorFlux()
{
    // fvc::flux(U*alpha) is not divergence-free, since U is reconstructed
    // from the fluid face flux. When the fluid mesh is this mesh, the fluid
    // alphaPhi is copied face by face instead (selectFluxPath(), at the
    // first call)
    if (!fluxPathSelected_)
    {
        selectFluxPath();
    }

    if (!copyAlphaPhi_)
    {
        phi_ = fvc::flux(U_*alpha_);
        return;
    }

    const fvMesh& fluidMesh =
        mesh_.time().lookupObject<fvMesh>(fluidRegionName_);
    const surfaceScalarField& alphaPhiFluid =
        fluidMesh.lookupObject<surfaceScalarField>("alphaPhi");

    // Internal faces, copied by index
    phi_.primitiveFieldRef() = alphaPhiFluid.primitiveField();

    // Boundary patches, matched by name. A patch empty in one region only
    // has patch fields of different sizes: no fuel flux through its faces
    // (nothing to set on an empty neutronics patch; zero on a neutronics
    // patch whose fluid patch is empty)
    surfaceScalarField::Boundary& phiBf = phi_.boundaryFieldRef();
    const surfaceScalarField::Boundary& alphaPhiBf =
        alphaPhiFluid.boundaryField();

    forAll(alphaPhiBf, patchi)
    {
        const label neuPatchi =
            mesh_.boundaryMesh().findPatchID
            (
                fluidMesh.boundary()[patchi].name()
            );

        if (phiBf[neuPatchi].size() == alphaPhiBf[patchi].size())
        {
            phiBf[neuPatchi] == alphaPhiBf[patchi];
        }
        else
        {
            phiBf[neuPatchi] == scalar(0);
        }
    }
}


void Foam::neutronicsModels::liquidFuelTransport::correctDiffusivity
(
    const scalar ScNo,
    const scalar ScNoTurbulent,
    const volScalarField& rhoCool
)
{
    diffCoeffPrec_ = nut_/ScNoTurbulent + mu_/(ScNo*rhoCool);
}


Foam::tmp<Foam::surfaceScalarField>
Foam::neutronicsModels::liquidFuelTransport::faceDiffusivity() const
{
    return fvc::interpolate(alpha_)*fvc::interpolate(diffCoeffPrec_);
}


Foam::tmp<Foam::volScalarField>
Foam::neutronicsModels::liquidFuelTransport::continuityCoeff
(
    const bool transient
) const
{
    // Zero for a conservative flux and a fixed fuel fraction; for a flux
    // that is not exactly conservative it removes the spurious source, so
    // that with fvm::ddt(alpha, C) the equation has alpha*ddt(C) +
    // phi.grad(C), as in boundedDdtScheme
    if (transient)
    {
        return fvc::ddt(alpha_) + fvc::div(phi_);
    }

    return fvc::div(phi_);
}


// ************************************************************************* //
