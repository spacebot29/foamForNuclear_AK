#ifndef TchenSimonin_H
#define TchenSimonin_H

#include "laminarModel.H"
#include "linearViscousStress.H"

namespace Foam
{

class fluid;
class FFPair;

namespace laminarModels
{

/*
 * Algebraic dispersed-phase turbulence response based on
 * Tchen theory.
 *
 * No k or epsilon transport equations are solved for the
 * dispersed phase.
 *
 * Continuous-phase turbulence supplies k_c and epsilon_c.
 * The dispersed-phase response is obtained from the ratio
 * between particle/bubble relaxation and eddy-interaction
 * time scales.
 */
template<class BasicTurbulenceModel>
class TchenSimonin
:
    public linearViscousStress
    <
        laminarModel<BasicTurbulenceModel>
    >
{
    typedef
        linearViscousStress
        <
            laminarModel<BasicTurbulenceModel>
        >
        Base;

    // Phase names
    word dispersedPhaseName_;
    word continuousPhaseName_;

    // Model parameters
    scalar Cmu_;
    scalar Cvm_;
    scalar sigmaAlpha_;

    // Numerical safeguards only
    scalar minDiameter_;
    scalar minCdRe_;
    scalar minK_;
    scalar minEpsilon_;
    scalar minTimeScale_;

    // Delayed references
    mutable const fluid* dispersedPtr_;
    mutable const fluid* continuousPtr_;
    mutable const FFPair* pairPtr_;

    // Algebraic fields
    volScalarField kTchen_;
    volScalarField nutTchen_;

    // Useful diagnostic: tau_interaction/tau_response
    volScalarField etaTchen_;

    const fluid& dispersed() const;
    const fluid& continuous() const;
    const FFPair& pair() const;

    void updateTchenFields();

    TchenSimonin(const TchenSimonin&) = delete;
    void operator=(const TchenSimonin&) = delete;

public:

    typedef typename BasicTurbulenceModel::alphaField alphaField;
    typedef typename BasicTurbulenceModel::rhoField rhoField;
    typedef typename BasicTurbulenceModel::transportModel transportModel;

    TypeName("TchenSimonin");

    TchenSimonin
    (
        const alphaField& alpha,
        const rhoField& rho,
        const volVectorField& U,
        const surfaceScalarField& alphaRhoPhi,
        const surfaceScalarField& phi,
        const transportModel& transport,
        const word& propertiesName =
            turbulenceModel::propertiesName
    );

    virtual ~TchenSimonin()
    {}

    virtual const dictionary& coeffDict() const
    {
        return this->coeffDict_;
    }

    virtual bool read();

    virtual tmp<volScalarField> nut() const
    {
        return nutTchen_;
    }

    virtual tmp<scalarField> nut
    (
        const label patchi
    ) const
    {
        return nutTchen_.boundaryField()[patchi];
    }

    virtual tmp<volScalarField> nuEff() const;

    virtual tmp<scalarField> nuEff
    (
        const label patchi
    ) const;

    virtual tmp<volScalarField> k() const
    {
        return kTchen_;
    }

    /*
     * Tchen is not an epsilon transport model.
     * Leave epsilon at the zero-equation base value.
     */
    virtual tmp<volScalarField> epsilon() const
    {
        return
            laminarModel
            <
                BasicTurbulenceModel
            >::epsilon();
    }

    virtual void correct();
};

} // End namespace laminarModels
} // End namespace Foam

#ifdef NoRepository
    #include "TchenSimonin/TchenSimonin.C"
#endif

#endif
