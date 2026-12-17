//- Junction patches (discontinuousCyclicAMI). The fields built by the solver
//  (alpha, rAU, HbyA and their face values) are not coupled across them, so
//  that each side would build the flux of the shared faces from its own cell
//  values and the flux leaving one side would differ from the flux entering
//  the other one. Both sides of each face pair are given the same
//  conductance G = rAUf*|Sf| and the same predicted flux, those of the two
//  half-cells in series:
//
//      1/G = (1 - w)/G_s + w/G_n,
//      F   = G*((1 - w)*F_s/G_s + w*F_n/G_n),
//
//  with w the interpolation weight of the side (d_n/(d_s + d_n)), G_s, F_s
//  the values of the side and G_n, F_n those of the other side, F_n taken in
//  the direction of F_s. In steady one-dimensional flow this gives the exact
//  flux through the two half-cells. The faces of the two patches are paired
//  through the AMI interpolation, also across processors; G and F scale with
//  the face area, so that the pairing keeps the flux only for faces that
//  match one to one (each face overlaps one face of the other patch), as in
//  the one-dimensional pipe networks: other junctions stop the run.
//  junctionPhiHbyA0 keeps the predicted flux of each side. It is built in
//  every momentum mode and used by the velocity reconstruction of the
//  cellCentered mode, which takes on each face the difference between the
//  flux and the predicted flux of the cell.
PtrList<scalarField> junctionPhiHbyA0(mesh_.boundary().size());
{
    const surfaceScalarField::Boundary& wbf = mesh_.weights().boundaryField();
    const surfaceScalarField::Boundary& magSfbf = mesh_.magSf().boundaryField();
    surfaceScalarField::Boundary& rAUfbf = rAUf.boundaryFieldRef();
    surfaceScalarField::Boundary& phiHbyAbf = phiHbyA.boundaryFieldRef();

    //- Faces matched one to one (checked on the owner side, which holds
    //  the AMI)
    forAll(mesh_.boundary(), patchi)
    {
        if (isA<discontinuousCyclicAMIFvPatch>(mesh_.boundary()[patchi]))
        {
            const discontinuousCyclicAMIFvPatch& jp =
                refCast<const discontinuousCyclicAMIFvPatch>
                (
                    mesh_.boundary()[patchi]
                );

            if (jp.owner())
            {
                const AMIPatchToPatchInterpolation& ami = jp.AMI();

                bool oneToOne = true;
                for (const labelList& addr : ami.srcAddress())
                {
                    oneToOne = oneToOne && (addr.size() == 1);
                }
                for (const labelList& addr : ami.tgtAddress())
                {
                    oneToOne = oneToOne && (addr.size() == 1);
                }

                if (!returnReduceAnd(oneToOne))
                {
                    FatalErrorInFunction
                        << "Junction patches " << jp.name() << " and "
                        << jp.neighbPatch().name() << ": their faces do not"
                        << " match one to one (each face must overlap one"
                        << " face of the other patch). The fluxes of the two"
                        << " sides are paired face by face and would not be"
                        << " conserved" << exit(FatalError);
                }
            }
        }
    }

    //- Values of each side before the change
    PtrList<scalarField> G0(mesh_.boundary().size());
    PtrList<scalarField> F0(mesh_.boundary().size());

    forAll(mesh_.boundary(), patchi)
    {
        if (isA<discontinuousCyclicAMIFvPatch>(mesh_.boundary()[patchi]))
        {
            G0.set
            (
                patchi,
                new scalarField(max(rAUfbf[patchi]*magSfbf[patchi], VSMALL))
            );
            F0.set(patchi, new scalarField(phiHbyAbf[patchi]));
        }
    }

    forAll(mesh_.boundary(), patchi)
    {
        if (G0.set(patchi))
        {
            const discontinuousCyclicAMIFvPatch& jp =
                refCast<const discontinuousCyclicAMIFvPatch>
                (
                    mesh_.boundary()[patchi]
                );
            const label nbri = jp.neighbPatchID();

            const scalarField& w = wbf[patchi];
            const scalarField& Gs = G0[patchi];
            const scalarField Gn(jp.interpolate(G0[nbri]));
            const scalarField Fn(-jp.interpolate(F0[nbri]));

            const scalarField G(1.0/((1.0 - w)/Gs + w/Gn));

            phiHbyAbf[patchi] = G*((1.0 - w)*F0[patchi]/Gs + w*Fn/Gn);
            rAUfbf[patchi] = G/magSfbf[patchi];
            junctionPhiHbyA0.set(patchi, new scalarField(F0[patchi]));
        }
    }
}
