#ifndef RNGkEpsilonSato_H
#define RNGkEpsilonSato_H

#include "RNGkEpsilon.H"

namespace Foam
{

class fluid;
class FFPair;

namespace RASModels
{

/*
 * RNG k-epsilon turbulence model with the Sato et al.
 * bubble-induced eddy-viscosity contribution:
 *
 *     nut = nut_RNG + Cnu*alpha_g*d_b*|U_g-U_l|
 *
 * The bubble-induced viscosity contributes to the momentum
 * closure and is excluded from the RNG k and epsilon transport
 * equations.
 */
template<class BasicTurbulenceModel>
class RNGkEpsilonSato
:
    public RNGkEpsilon<BasicTurbulenceModel>
{
    // Phase identification
    mutable word liquidName_;
    mutable word gasName_;

    // Delayed pointers: pair and diameter models are constructed
    // after the turbulence objects in the GeN-Foam setup.
    mutable const fluid* gasPtr_;
    mutable const FFPair* pairPtr_;

    // Sato coefficient
    dimensionedScalar Cnu_;

    // Disallow copy
    RNGkEpsilonSato(const RNGkEpsilonSato&) = delete;
    void operator=(const RNGkEpsilonSato&) = delete;

    void setFluidNames() const;

    const fluid& gas() const;
    const FFPair& pair() const;

protected:

    // Add Sato bubble-induced viscosity to the standard RNG viscosity.
    virtual void correctNut();

public:

    typedef typename BasicTurbulenceModel::alphaField alphaField;
    typedef typename BasicTurbulenceModel::rhoField rhoField;
    typedef typename BasicTurbulenceModel::transportModel transportModel;

    TypeName("RNGkEpsilonSato");

    RNGkEpsilonSato
    (
        const alphaField& alpha,
        const rhoField& rho,
        const volVectorField& U,
        const surfaceScalarField& alphaRhoPhi,
        const surfaceScalarField& phi,
        const transportModel& transport,
        const word& propertiesName = turbulenceModel::propertiesName,
        const word& type = typeName
    );

    virtual ~RNGkEpsilonSato()
    {}

    virtual void correct();

    virtual bool read();
};

} // End namespace RASModels
} // End namespace Foam

#ifdef NoRepository
    #include "RNGkEpsilonSato.C"
#endif

#endif
