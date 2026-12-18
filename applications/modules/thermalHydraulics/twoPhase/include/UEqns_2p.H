//- Field refs
volVectorField& U1(fluid1_.U());
volVectorField& U2(fluid2_.U());
const volScalarField& alpha1(fluid1_);
const volScalarField& alpha2(fluid2_);
volScalarField& rho1(fluid1_.rho());
volScalarField& rho2(fluid2_.rho());
fvVectorMatrix UEqn1(U1, dimMass*dimLength/dimTime/dimTime);
fvVectorMatrix UEqn2(U2, dimMass*dimLength/dimTime/dimTime);

//- Correct turbulence with the phase fractions temporarily limited to
//  residualAlpha. The standard OpenFOAM turbulence models (e.g. kEpsilon) do
//  not limit the phase fraction before constructing the k and epsilon
//  equations, so a phase fraction of 0 gives null entries in their matrices.
//  The phase fractions are limited before the turbulence correction and then
//  reset to the unlimited values cached here, so that the standard models can
//  be used unchanged
volScalarField fluid10(fluid1_);
volScalarField fluid20(fluid2_);
fluid1_.volScalarField::operator=(max(fluid1_, fluid1_.residualAlpha()));
fluid2_.volScalarField::operator=(max(fluid2_, fluid2_.residualAlpha()));
fluid1_.turbulence().correct();
fluid2_.turbulence().correct();

fluid1_.volScalarField::operator=(fluid10);
fluid2_.volScalarField::operator=(fluid20);

//- Fluid-fluid drag
const volScalarField& Kd12(FFPair_.Kd());

//- Drag between fluid1 and structure
const volTensorField& Kd1s(F1SPair_.Kd());
const volTensorField& Kd2s(F2SPair_.Kd());

{
    volScalarField nuEff1(fluid1_.turbulence().nuEff()());
    volScalarField nuEff2(fluid2_.turbulence().nuEff()());
    
    UEqn1 =
    (
        fvm::div(fluid1_.alphaRhoPhi(), U1, "div(alphaRhoPhi,U)")
        
        //- Diffusion term (i.e. fluid1_.turbulence().divDevRhoReff(U1))
        //  but re-expressed so to: 1) either allow to use a tensor
        //  diffusivity (i.e. nuEff1*structure_.tortuosity()) if the 
        //  structure is tortuous; 2) if not tortuous, still allow the user
        //  to specify the div interpolation scheme ("div(alphaRhoPhiNu,U)")
    +   (
            (structure_.tortuosityPtr().good()) ? 
            (
            -   fvm::laplacian
                (
                    alpha1*rho1*nuEff1*structure_.tortuosity(), 
                    U1
                )
            -   fvc::div
                (
                    alpha1*rho1*nuEff1*structure_.tortuosity()
                &   dev2(T(fvc::grad(U1))), 
                    "div(alphaRhoPhiNu,U)"
                )
            ) :
            (
            -   fvm::laplacian(alpha1*rho1*nuEff1, U1)
            -   fvc::div
                (
                    alpha1*rho1*nuEff1*dev2(T(fvc::grad(U1))), 
                    "div(alphaRhoPhiNu,U)"
                )
            )
        )
        
        //- Implicit diagonal contribution of fluid-structure drag, 
        //  explicit off-diagonal contribution
    +   fvm::Sp((1.0/3.0)*tr(Kd1s), U1) + (dev(Kd1s)&U1)
    ==
        fvOptions_(alpha1, rho1, U1)
    );
    UEqn2 =
    (
        fvm::div(fluid2_.alphaRhoPhi(), U2, "div(alphaRhoPhi,U)")

        //- Diffusion term (i.e. fluid2_.turbulence().divDevRhoReff(U2))
        //  but re-expressed so to: 1) either allow to use a tensor
        //  diffusivity (i.e. nuEff2*structure_.tortuosity()) if the 
        //  structure is tortuous; 2) if not tortuous, still allow the user
        //  to specify the div interpolation scheme ("div(alphaRhoPhiNu,U)")
    +   (
            (structure_.tortuosityPtr().good()) ? 
            (
            -   fvm::laplacian
                (
                    alpha2*rho2*nuEff2*structure_.tortuosity(), 
                    U2
                )
            -   fvc::div
                (
                    alpha2*rho2*nuEff2*structure_.tortuosity()
                &   dev2(T(fvc::grad(U2))), 
                    "div(alphaRhoPhiNu,U)"
                )
            ) :
            (
            -   fvm::laplacian(alpha2*rho2*nuEff2, U2)
            -   fvc::div
                (
                    alpha2*rho2*nuEff2*dev2(T(fvc::grad(U2))), 
                    "div(alphaRhoPhiNu,U)"
                )
            )
        )

        //- Implicit diagonal contribution of fluid-structure drag,
        //  explicit off-diagonal contribution
    +   fvm::Sp((1.0/3.0)*tr(Kd2s), U2) + (dev(Kd2s)&U2) 
    ==
        fvOptions_(alpha2, rho2, U2)
    );

    //- Momentum transfer due to phase change: the mass that changes phase
    //  carries the velocity of the fluid that loses it. The continuity error
    //  of each fluid includes dmdt (dmdt > 0 from fluid1 to fluid2, see
    //  correctContErrs), so that, with the continuity-error term below, the
    //  equations without these terms would be, for dmdt > 0,
    //      alpha1*rho1*DU1/Dt - dmdt*U1 = F1
    //      alpha2*rho2*DU2/Dt + dmdt*U2 = F2
    //  With them they are
    //      alpha1*rho1*DU1/Dt = F1
    //      alpha2*rho2*DU2/Dt = F2 + dmdt*(U1 - U2)
    //  and the symmetric form for dmdt < 0, as in OpenFOAM's
    //  MomentumTransferPhaseSystem::addMassTransferMomentumTransfer
    if (FFPair_.phaseChange())
    {
        const volScalarField dmdt12(posPart(FFPair_.dmdt()));
        const volScalarField dmdt21(-negPart(FFPair_.dmdt()));
        UEqn1 += fvm::Sp(dmdt12, U1) - dmdt21*U2;
        UEqn2 += fvm::Sp(dmdt21, U2) - dmdt12*U1;
    }

    //- Add virtual mass forces, if applicable
    FFPair_.addVirtualMassForce(UEqn1);
    FFPair_.addVirtualMassForce(UEqn2);

    //- With partialEliminationMode implicit the fluid-fluid drag is
    //  included in the pressure equation (pEqn_2p.H, pEqnf_2p.H). In all the
    //  other modes its implicit part is added here
    if (partialEliminationMode_ != partialEliminationMode::implicit)
    {
        UEqn1 += fvm::Sp(Kd12, U1);
        UEqn2 += fvm::Sp(Kd12, U2);
    }

    //- In the faceCentered momentum mode the time derivative is added in the
    //  pressure equation (pEqnf_2p.H). Otherwise, add it here
    if (momentumMode_ != momentumMode::faceCentered) 
    {
        UEqn1 += fvm::ddt(alpha1, rho1, U1);
        UEqn2 += fvm::ddt(alpha2, rho2, U2);
    }

    scalar c
    (
        pimple_.dict().getOrDefault<scalar>
        (
            "continuityErrorScaleFactor", 
            1.0
        )
    );

    switch (UContErrCompensationMode_)
    {
        case contErrCompensationMode::none :
        {
            break;
        }
        case contErrCompensationMode::Su :
        {
            UEqn1 -= c*fluid1_.contErr()*U1;
            UEqn2 -= c*fluid2_.contErr()*U2;
            break;
        }
        case contErrCompensationMode::Sp :
        {
            UEqn1 -= fvm::Sp(c*fluid1_.contErr(), U1);
            UEqn2 -= fvm::Sp(c*fluid2_.contErr(), U2);
            break;
        }
        case contErrCompensationMode::SuSp :
        {
            UEqn1 += fvm::SuSp(-c*fluid1_.contErr(), U1);
            UEqn2 += fvm::SuSp(-c*fluid2_.contErr(), U2);
            break;
        }
    }

    //- Relaxation of the momentum matrices, only with an equation factor
    //  below 1: fvMatrix::relax(1) is not neutral (it makes the matrix
    //  diagonally dominant and moves boundary coefficients), and the
    //  two-phase tutorials, which set ".*" 1, do not converge with it
    //  together with the momentum transfer of phase change
    auto relaxBelowOne = [](fvVectorMatrix& UEqn)
    {
        const volVectorField& U = UEqn.psi();
        const word name(U.select(U.mesh().data().isFinalIteration()));
        scalar factor = 1;
        if (U.mesh().relaxEquation(name, factor) && factor < 1)
        {
            UEqn.relax(factor);
        }
    };
    relaxBelowOne(UEqn1);
    fvOptions_.constrain(UEqn1);
    fvOptions_.correct(U1);
    relaxBelowOne(UEqn2);
    fvOptions_.constrain(UEqn2);
    fvOptions_.correct(U2);
}
