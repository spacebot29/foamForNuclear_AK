//- Update the precursor flux phiPtr_.
//
//  fvc::flux(U*alpha) is not divergence-free, since U is reconstructed from
//  the fluid face flux. If the fluid mesh matches the first cells and
//  internal faces of this mesh index for index, copy the fluid alphaPhi
//  directly. Otherwise fall back to fvc::flux(U*alpha).
//
//  The chosen path is logged once per run.
{
    static bool updatePrecursorFluxLogged = false;

    bool gotConservativeFlux = false;
    word fallbackReason = "not attempted";

    const word fluidRegionName
    (
        nuclearData_.lookupOrDefault<word>("fluidRegionName", "fluidRegion")
    );

    if (!mesh_.time().foundObject<fvMesh>(fluidRegionName))
    {
        fallbackReason =
            "region '" + fluidRegionName + "' not found in object registry";
    }
    else
    {
        const fvMesh& fluidMesh =
            mesh_.time().lookupObject<fvMesh>(fluidRegionName);

        if (!fluidMesh.foundObject<surfaceScalarField>("alphaPhi"))
        {
            fallbackReason =
                "field 'alphaPhi' not found on region '"
              + fluidRegionName + "'";
        }
        else if (fluidMesh.nCells() > mesh_.nCells())
        {
            fallbackReason =
                "fluid mesh has more cells (" + Foam::name(fluidMesh.nCells())
              + ") than this mesh (" + Foam::name(mesh_.nCells()) + ")";
        }
        else if (fluidMesh.nInternalFaces() > mesh_.nInternalFaces())
        {
            fallbackReason =
                "fluid mesh has more internal faces ("
              + Foam::name(fluidMesh.nInternalFaces())
              + ") than this mesh ("
              + Foam::name(mesh_.nInternalFaces()) + ")";
        }
        else
        {
            //- Check that the fluid mesh volume equals the volume of the
            //  first fluidMesh.nCells() cells of this mesh. This does not
            //  check cell or face ordering.
            const scalarField& fluidV = fluidMesh.V();
            const scalarField& neuV = mesh_.V();

            scalar fluidVol = 0;
            forAll(fluidV, celli)
            {
                fluidVol += fluidV[celli];
            }

            scalar leadingVol = 0;
            for (label celli = 0; celli < fluidMesh.nCells(); celli++)
            {
                leadingVol += neuV[celli];
            }

            if (!updatePrecursorFluxLogged)
            {
                Info << "updatePrecursorFlux: fluidVol=" << fluidVol
                     << " leadingVol=" << leadingVol
                     << " relDiff=" << mag(fluidVol - leadingVol)/fluidVol
                     << endl;
            }

            if (mag(fluidVol - leadingVol) >= 1e-6*fluidVol)
            {
                fallbackReason =
                    "volume checksum mismatch (fluidVol=" + Foam::name(fluidVol)
                  + ", leadingVol=" + Foam::name(leadingVol) + ")";
            }
            else
            {
                const surfaceScalarField& alphaPhiFluid =
                    fluidMesh.lookupObject<surfaceScalarField>("alphaPhi");

                surfaceScalarField& phiNeu = phiPtr_();

                //- Internal faces, copied by index
                scalarField& phiIn = phiNeu.primitiveFieldRef();
                const scalarField& alphaPhiIn =
                    alphaPhiFluid.primitiveField();

                forAll(alphaPhiIn, facei)
                {
                    phiIn[facei] = alphaPhiIn[facei];
                }

                //- Boundary patches, matched by name and size
                surfaceScalarField::Boundary& phiBf =
                    phiNeu.boundaryFieldRef();
                const surfaceScalarField::Boundary& alphaPhiBf =
                    alphaPhiFluid.boundaryField();

                label patchesCopied = 0;
                label patchesSkipped = 0;

                forAll(alphaPhiBf, patchi)
                {
                    const word& patchName =
                        fluidMesh.boundary()[patchi].name();
                    const label neuPatchID =
                        mesh_.boundaryMesh().findPatchID(patchName);

                    if
                    (
                        neuPatchID != -1
                     && phiBf[neuPatchID].size() == alphaPhiBf[patchi].size()
                    )
                    {
                        phiBf[neuPatchID] == alphaPhiBf[patchi];
                        patchesCopied++;
                    }
                    else
                    {
                        patchesSkipped++;
                    }
                }

                if (!updatePrecursorFluxLogged)
                {
                    Info << "updatePrecursorFlux: copied conservative flux from '"
                         << fluidRegionName << "', " << alphaPhiIn.size()
                         << " internal faces, " << patchesCopied
                         << " boundary patches copied, " << patchesSkipped
                         << " boundary patches skipped (no name/size match)"
                         << endl;
                }

                gotConservativeFlux = true;
            }
        }
    }

    if (!gotConservativeFlux)
    {
        phiPtr_() = fvc::flux(UPtr_()*alphaPtr_());

        if (!updatePrecursorFluxLogged)
        {
            Info << "updatePrecursorFlux: falling back to fvc::flux(U*alpha) ("
                 << fallbackReason << ") -- this message will not repeat."
                 << endl;
        }
    }
    updatePrecursorFluxLogged = true;
}
