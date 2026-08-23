#include "TchenSimonin/TchenSimonin.H"

#include "fluid.H"
#include "FFPair.H"
#include "fvCFD.H"
#include "zeroGradientFvPatchFields.H"

namespace Foam
{
namespace laminarModels
{


template<class BasicTurbulenceModel>
TchenSimonin<BasicTurbulenceModel>::TchenSimonin
(
    const alphaField& alpha,
    const rhoField& rho,
    const volVectorField& U,
    const surfaceScalarField& alphaRhoPhi,
    const surfaceScalarField& phi,
    const transportModel& transport,
    const word& propertiesName
)
:
    Base
    (
        typeName,
        alpha,
        rho,
        U,
        alphaRhoPhi,
        phi,
        transport,
        propertiesName
    ),

    dispersedPhaseName_
    (
        this->coeffDict_.template get<word>
        (
            "dispersedPhase"
        )
    ),

    continuousPhaseName_
    (
        this->coeffDict_.template get<word>
        (
            "continuousPhase"
        )
    ),

    Cmu_
    (
        this->coeffDict_.template get<scalar>("Cmu")
    ),

    Cvm_
    (
        this->coeffDict_.template get<scalar>("Cvm")
    ),

    sigmaAlpha_
    (
        this->coeffDict_.template get<scalar>("sigmaAlpha")
    ),

    minDiameter_
    (
        this->coeffDict_.template lookupOrDefault<scalar>
        (
            "minDiameter",
            1e-12
        )
    ),

    minCdRe_
    (
        this->coeffDict_.template lookupOrDefault<scalar>
        (
            "minCdRe",
            1e-12
        )
    ),

    minK_
    (
        this->coeffDict_.template lookupOrDefault<scalar>
        (
            "minK",
            1e-16
        )
    ),

    minEpsilon_
    (
        this->coeffDict_.template lookupOrDefault<scalar>
        (
            "minEpsilon",
            1e-16
        )
    ),

    minTimeScale_
    (
        this->coeffDict_.template lookupOrDefault<scalar>
        (
            "minTimeScale",
            1e-16
        )
    ),

    dispersedPtr_(nullptr),
    continuousPtr_(nullptr),
    pairPtr_(nullptr),

    kTchen_
    (
        IOobject
        (
            IOobject::groupName
            (
                "k",
                dispersedPhaseName_
            ),
            this->mesh_.time().timeName(),
            this->mesh_,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        this->mesh_,
        dimensionedScalar
        (
            "zero",
            sqr(dimVelocity),
            0.0
        ),
        zeroGradientFvPatchScalarField::typeName
    ),

    nutTchen_
    (
        IOobject
        (
            IOobject::groupName
            (
                "nut",
                dispersedPhaseName_
            ),
            this->mesh_.time().timeName(),
            this->mesh_,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        this->mesh_,
        dimensionedScalar
        (
            "zero",
            dimViscosity,
            0.0
        ),
        zeroGradientFvPatchScalarField::typeName
    ),

    etaTchen_
    (
        IOobject
        (
            IOobject::groupName
            (
                "etaTchen",
                dispersedPhaseName_
            ),
            this->mesh_.time().timeName(),
            this->mesh_,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        this->mesh_,
        dimensionedScalar
        (
            "zero",
            dimless,
            0.0
        ),
        zeroGradientFvPatchScalarField::typeName
    )
{
    if
    (
        dispersedPhaseName_
     == continuousPhaseName_
    )
    {
        FatalIOErrorInFunction(this->coeffDict_)
            << "dispersedPhase and continuousPhase "
            << "must be different"
            << exit(FatalIOError);
    }

    if (Cmu_ <= 0.0)
    {
        FatalIOErrorInFunction(this->coeffDict_)
            << "Cmu must be positive"
            << exit(FatalIOError);
    }

    if (Cvm_ < 0.0)
    {
        FatalIOErrorInFunction(this->coeffDict_)
            << "Cvm must be non-negative"
            << exit(FatalIOError);
    }

    if (sigmaAlpha_ <= 0.0)
    {
        FatalIOErrorInFunction(this->coeffDict_)
            << "sigmaAlpha must be positive"
            << exit(FatalIOError);
    }

    if
    (
        minDiameter_ <= 0.0
     || minCdRe_ <= 0.0
     || minK_ <= 0.0
     || minEpsilon_ <= 0.0
     || minTimeScale_ <= 0.0
    )
    {
        FatalIOErrorInFunction(this->coeffDict_)
            << "Tchen-Simonin numerical safeguards must "
            << "all be positive."
            << exit(FatalIOError);
    }

    Info<< nl
        << "Tchen-Simonin dispersed-phase turbulence response"
        << nl
        << "    dispersed phase  : "
        << dispersedPhaseName_ << nl
        << "    continuous phase : "
        << continuousPhaseName_ << nl
        << "    Cmu              : "
        << Cmu_ << nl
        << "    Cvm              : "
        << Cvm_ << nl
        << "    sigmaAlpha       : "
        << sigmaAlpha_ << nl
        << endl;
}


template<class BasicTurbulenceModel>
const fluid&
TchenSimonin<BasicTurbulenceModel>::dispersed() const
{
    if (!dispersedPtr_)
    {
        HashTable<const fluid*> fluids
        (
            this->mesh_.template lookupClass
            <
                const fluid
            >()
        );

        forAllConstIters(fluids, iter)
        {
            if
            (
                iter()->name()
             == dispersedPhaseName_
            )
            {
                dispersedPtr_ = iter();
                break;
            }
        }

        if (!dispersedPtr_)
        {
            FatalErrorInFunction
                << "Cannot find dispersed phase "
                << dispersedPhaseName_
                << exit(FatalError);
        }
    }

    return *dispersedPtr_;
}


template<class BasicTurbulenceModel>
const fluid&
TchenSimonin<BasicTurbulenceModel>::continuous() const
{
    if (!continuousPtr_)
    {
        HashTable<const fluid*> fluids
        (
            this->mesh_.template lookupClass
            <
                const fluid
            >()
        );

        forAllConstIters(fluids, iter)
        {
            if
            (
                iter()->name()
             == continuousPhaseName_
            )
            {
                continuousPtr_ = iter();
                break;
            }
        }

        if (!continuousPtr_)
        {
            FatalErrorInFunction
                << "Cannot find continuous phase "
                << continuousPhaseName_
                << exit(FatalError);
        }
    }

    return *continuousPtr_;
}


template<class BasicTurbulenceModel>
const FFPair&
TchenSimonin<BasicTurbulenceModel>::pair() const
{
    if (!pairPtr_)
    {
        const word keyCD
        (
            IOobject::groupName
            (
                continuousPhaseName_,
                dispersedPhaseName_
            )
        );

        const word keyDC
        (
            IOobject::groupName
            (
                dispersedPhaseName_,
                continuousPhaseName_
            )
        );

        if
        (
            this->mesh_.template
            foundObject<FFPair>(keyCD)
        )
        {
            pairPtr_ =
                &(
                    this->mesh_.template
                    lookupObject<FFPair>(keyCD)
                );
        }
        else if
        (
            this->mesh_.template
            foundObject<FFPair>(keyDC)
        )
        {
            pairPtr_ =
                &(
                    this->mesh_.template
                    lookupObject<FFPair>(keyDC)
                );
        }
        else
        {
            FatalErrorInFunction
                << "Cannot find FFPair for "
                << continuousPhaseName_
                << " and "
                << dispersedPhaseName_
                << exit(FatalError);
        }
    }

    return *pairPtr_;
}


template<class BasicTurbulenceModel>
void
TchenSimonin<BasicTurbulenceModel>::updateTchenFields()
{
    const fluid& d = dispersed();
    const fluid& c = continuous();

    if (!d.isGas() || !c.isLiquid())
    {
        FatalErrorInFunction
            << "Current Tchen-Simonin implementation is for "
            << "dispersed gas in continuous liquid."
            << exit(FatalError);
    }

    if (!pair().hasDragModel())
    {
        FatalErrorInFunction
            << "Tchen-Simonin requires an active drag model."
            << exit(FatalError);
    }

    const volScalarField& rhoD = d.rho();
    const volScalarField& rhoC = c.rho();
    const volScalarField& muC  = c.mu();

    const volScalarField& db =
        d.Dh();

    const volVectorField& Ud =
        d.U();

    const volVectorField& Uc =
        c.U();

    const volScalarField& CdRe =
        pair().CdRe();

    const tmp<volScalarField> tkC
    (
        c.turbulence().k()
    );

    const tmp<volScalarField> tEpsC
    (
        c.turbulence().epsilon()
    );

    const volScalarField& kC =
        tkC();

    const volScalarField& epsC =
        tEpsC();

    forAll(kTchen_, celli)
    {
        const scalar k =
            max(kC[celli], minK_);

        const scalar eps =
            max(epsC[celli], minEpsilon_);

        const scalar diameter =
            max(db[celli], minDiameter_);

        const vector Ur =
            Ud[celli] - Uc[celli];

        const scalar magUr =
            mag(Ur);

        /*
         * Drag function:
         *
         *     Cd = 24/Re * f
         *
         * therefore
         *
         *     f = CdRe/24.
         */
        const scalar dragFunction =
            max
            (
                CdRe[celli]/24.0,
                minCdRe_
            );

        /*
         * Dispersed-phase response time including
         * added-mass inertia.
         */
        /*
         * Particle relaxation time.
         *
         * Tchen response-time formulation:
         *
         *     tau_D =
         *         rho_d d^2/(18 mu_c f)
         *
         *     tau_R =
         *         tau_D
         *        *(1 + Cvm rho_c/rho_d)
         *
         * with f = CdRe/24 for the general drag law.
         */
        const scalar tauR =
            max
            (
                rhoD[celli]
               *sqr(diameter)
               /(
                    18.0
                   *max(muC[celli], VSMALL)
                   *dragFunction
                )
               *(
                    1.0
                  + Cvm_
                   *rhoC[celli]
                   /max(rhoD[celli], VSMALL)
                ),
                minTimeScale_
            );

        /*
         * Energetic-eddy time scale.
         */
        const scalar tauEddy =
            max
            (
                1.5*Cmu_*k/eps,
                minTimeScale_
            );

        /*
         * Crossing-trajectories correction.
         */
        const scalar fluctuationVelocity =
            sqrt
            (
                max
                (
                    (2.0/3.0)*k,
                    VSMALL
                )
            );

        const scalar xi =
            magUr/fluctuationVelocity;

        scalar cosTheta = 0.0;

        const scalar denom =
            mag(Ud[celli])*magUr;

        if (denom > VSMALL)
        {
            cosTheta =
                (Ud[celli] & Ur)/denom;

            cosTheta =
                min
                (
                    max
                    (
                        cosTheta,
                        scalar(-1)
                    ),
                    scalar(1)
                );
        }

        const scalar Cbeta =
            1.8
          - 1.35*sqr(cosTheta);

        const scalar tauInteraction =
            max
            (
                tauEddy
               /(
                    sigmaAlpha_
                   *sqrt
                    (
                        1.0
                      + Cbeta*sqr(xi)
                    )
                ),
                minTimeScale_
            );

        const scalar eta =
            tauInteraction/tauR;

        /*
         * Tchen response coefficient:
         *
         *     b =
         *         (1 + Cvm)
         *        /(rho_d/rho_c + Cvm)
         *
         * For light bubbles and Cvm = 0.5,
         * b tends toward 3.
         */
        const scalar b =
            (1.0 + Cvm_)
           /(
                rhoD[celli]
               /max(rhoC[celli], VSMALL)
              + Cvm_
            );

        const scalar kD =
            k
           *(
                sqr(b) + eta
            )
           /(
                1.0 + eta
            );

        /*
         * Tchen-Simonin dispersed-phase eddy viscosity.
         *
         * The full algebraic closure is
         *
         *     D_t,cd = 1/3 k_cd tau_I
         *
         *     nut_d =
         *         D_t,cd
         *       + (2/3 k_d - b/3 k_cd) tau_R
         *
         * with
         *
         *     eta  = tau_I/tau_R
         *     k_d  = k_c (b^2 + eta)/(1 + eta)
         *     k_cd = 2 k_c (b + eta)/(1 + eta).
         *
         * Substitution gives exactly
         *
         *     nut_d = 2/3 k_c tau_I.
         *
         * The reduced form is evaluated here to avoid subtractive
         * cancellation in the mathematically equivalent expanded
         * expression.
         */
        const scalar nutD =
            (2.0/3.0)
           *k
           *tauInteraction;

        kTchen_[celli] =
            kD;

        nutTchen_[celli] =
            nutD;

        etaTchen_[celli] =
            eta;
    }

    kTchen_.correctBoundaryConditions();
    nutTchen_.correctBoundaryConditions();
    etaTchen_.correctBoundaryConditions();
}


template<class BasicTurbulenceModel>
tmp<volScalarField>
TchenSimonin<BasicTurbulenceModel>::nuEff() const
{
    return
        volScalarField::New
        (
            IOobject::groupName
            (
                "nuEff",
                this->alphaRhoPhi_.group()
            ),
            IOobject::NO_REGISTER,
            this->nu() + nutTchen_
        );
}


template<class BasicTurbulenceModel>
tmp<scalarField>
TchenSimonin<BasicTurbulenceModel>::nuEff
(
    const label patchi
) const
{
    return
        this->nu(patchi)
      + nutTchen_.boundaryField()[patchi];
}


template<class BasicTurbulenceModel>
bool
TchenSimonin<BasicTurbulenceModel>::read()
{
    if
    (
        !laminarModel
        <
            BasicTurbulenceModel
        >::read()
    )
    {
        return false;
    }

    this->coeffDict_.readIfPresent("Cmu", Cmu_);
    this->coeffDict_.readIfPresent("Cvm", Cvm_);
    this->coeffDict_.readIfPresent
    (
        "sigmaAlpha",
        sigmaAlpha_
    );

    this->coeffDict_.readIfPresent
    (
        "minDiameter",
        minDiameter_
    );

    this->coeffDict_.readIfPresent
    (
        "minCdRe",
        minCdRe_
    );

    this->coeffDict_.readIfPresent
    (
        "minK",
        minK_
    );

    this->coeffDict_.readIfPresent
    (
        "minEpsilon",
        minEpsilon_
    );

    this->coeffDict_.readIfPresent
    (
        "minTimeScale",
        minTimeScale_
    );

    if
    (
        Cmu_ <= 0.0
     || Cvm_ < 0.0
     || sigmaAlpha_ <= 0.0
    )
    {
        FatalErrorInFunction
            << "Invalid Tchen-Simonin model coefficient: "
            << "Cmu must be positive, Cvm non-negative, "
            << "and sigmaAlpha positive."
            << exit(FatalError);
    }

    if
    (
        minDiameter_ <= 0.0
     || minCdRe_ <= 0.0
     || minK_ <= 0.0
     || minEpsilon_ <= 0.0
     || minTimeScale_ <= 0.0
    )
    {
        FatalErrorInFunction
            << "Tchen-Simonin numerical safeguards must "
            << "all be positive."
            << exit(FatalError);
    }

    return true;
}


template<class BasicTurbulenceModel>
void
TchenSimonin<BasicTurbulenceModel>::correct()
{
    laminarModel
    <
        BasicTurbulenceModel
    >::correct();

    updateTchenFields();
}


} // End namespace laminarModels
} // End namespace Foam
