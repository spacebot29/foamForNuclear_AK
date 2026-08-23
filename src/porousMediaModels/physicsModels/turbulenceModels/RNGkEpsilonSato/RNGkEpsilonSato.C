#include "RNGkEpsilonSato.H"

#include "fluid.H"
#include "FFPair.H"
#include "fvOptions.H"

namespace Foam
{
namespace RASModels
{

template<class BasicTurbulenceModel>
RNGkEpsilonSato<BasicTurbulenceModel>::RNGkEpsilonSato
(
    const alphaField& alpha,
    const rhoField& rho,
    const volVectorField& U,
    const surfaceScalarField& alphaRhoPhi,
    const surfaceScalarField& phi,
    const transportModel& transport,
    const word& propertiesName,
    const word& type
)
:
    RNGkEpsilon<BasicTurbulenceModel>
    (
        alpha,
        rho,
        U,
        alphaRhoPhi,
        phi,
        transport,
        propertiesName,
        type
    ),

    gasPtr_(nullptr),
    pairPtr_(nullptr),

    Cnu_
    (
        dimensioned<scalar>::lookupOrAddToDict
        (
            "Cnu",
            this->coeffDict_,
            0.6
        )
    )
{
    if (Cnu_.value() < 0.0)
    {
        FatalErrorInFunction
            << "Cnu must be non-negative. Current value: "
            << Cnu_.value()
            << exit(FatalError);
    }

    setFluidNames();

    // This model represents the continuous liquid phase only.
    const word expectedAlphaName
    (
        IOobject::groupName
        (
            "alpha",
            liquidName_
        )
    );

    if (this->alpha_.name() != expectedAlphaName)
    {
        FatalErrorInFunction
            << "RNGkEpsilonSato must be assigned to the "
            << "continuous liquid phase." << nl
            << "Current phase field: "
            << this->alpha_.name() << nl
            << "Expected: "
            << expectedAlphaName
            << exit(FatalError);
    }

    if (type == typeName)
    {
        this->printCoeffs(type);
    }
}


template<class BasicTurbulenceModel>
void
RNGkEpsilonSato<BasicTurbulenceModel>::setFluidNames() const
{
    const fvMesh& mesh(this->mesh_);

    HashTable<const fluid*> fluids
    (
        mesh.lookupClass<const fluid>()
    );

    if (fluids.size() != 2)
    {
        FatalErrorInFunction
            << "RNGkEpsilonSato currently requires exactly "
            << "two fluid phases."
            << exit(FatalError);
    }

    const wordList names(fluids.toc());

    const fluid& fluid1 =
        *(fluids[names[0]]);

    const fluid& fluid2 =
        *(fluids[names[1]]);

    if
    (
        !(fluid1.isLiquid() && fluid2.isGas())
     && !(fluid2.isLiquid() && fluid1.isGas())
    )
    {
        FatalErrorInFunction
            << "RNGkEpsilonSato requires one liquid phase "
            << "and one gas phase. Set stateOfMatter "
            << "accordingly in the phase properties."
            << exit(FatalError);
    }

    liquidName_ =
        fluid1.isLiquid()
      ? fluid1.name()
      : fluid2.name();

    gasName_ =
        fluid1.isGas()
      ? fluid1.name()
      : fluid2.name();
}


template<class BasicTurbulenceModel>
const fluid&
RNGkEpsilonSato<BasicTurbulenceModel>::gas() const
{
    if (!gasPtr_)
    {
        gasPtr_ =
            &(
                this->mesh_.template lookupObject<fluid>
                (
                    IOobject::groupName
                    (
                        "alpha",
                        gasName_
                    )
                )
            );
    }

    return *gasPtr_;
}


template<class BasicTurbulenceModel>
const FFPair&
RNGkEpsilonSato<BasicTurbulenceModel>::pair() const
{
    if (!pairPtr_)
    {
        const word keyLG
        (
            IOobject::groupName
            (
                liquidName_,
                gasName_
            )
        );

        const word keyGL
        (
            IOobject::groupName
            (
                gasName_,
                liquidName_
            )
        );

        if (this->mesh_.template foundObject<FFPair>(keyLG))
        {
            pairPtr_ =
                &(
                    this->mesh_.template lookupObject<FFPair>
                    (
                        keyLG
                    )
                );
        }
        else if
        (
            this->mesh_.template foundObject<FFPair>
            (
                keyGL
            )
        )
        {
            pairPtr_ =
                &(
                    this->mesh_.template lookupObject<FFPair>
                    (
                        keyGL
                    )
                );
        }
        else
        {
            FatalErrorInFunction
                << "Cannot find liquid-gas FFPair for "
                << liquidName_ << " and "
                << gasName_
                << exit(FatalError);
        }
    }

    return *pairPtr_;
}


template<class BasicTurbulenceModel>
void
RNGkEpsilonSato<BasicTurbulenceModel>::correctNut()
{
    /*
     * Base RNG k-epsilon eddy viscosity:
     *
     *     nut_RNG = Cmu k^2 / epsilon
     *
     * Sato et al. bubble-induced contribution:
     *
     *     nut_BI =
     *         Cnu alpha_g d_b |Ug-Ul|
     *
     * No k or epsilon source terms are added.
     */

    this->nut_ =
        this->Cmu_
       *sqr(this->k_)
       /this->epsilon_
      + Cnu_
       *gas()
       *gas().Dh()
       *mag(pair().magUr());

    this->nut_.correctBoundaryConditions();

    fv::options::New
    (
        this->mesh_
    ).correct(this->nut_);

    BasicTurbulenceModel::correctNut();
}


template<class BasicTurbulenceModel>
void
RNGkEpsilonSato<BasicTurbulenceModel>::correct()
{
    /*
     * The Sato bubble-induced viscosity contributes to the
     * momentum closure, but is not part of the RNG k-epsilon
     * production or diffusion terms.
     *
     * RNGkEpsilon::correct() uses nut_ while solving k and epsilon
     * and calls the virtual correctNut() at the end.
     *
     * Therefore:
     *
     * 1. restore the single-phase RNG viscosity before solving
     *    the RNG transport equations;
     * 2. run the base RNG correction;
     * 3. the final virtual correctNut() call restores
     *    nut_RNG + nut_Sato for the momentum closure.
     */

    RNGkEpsilon<BasicTurbulenceModel>::correctNut();

    RNGkEpsilon<BasicTurbulenceModel>::correct();
}


template<class BasicTurbulenceModel>
bool
RNGkEpsilonSato<BasicTurbulenceModel>::read()
{
    if
    (
        RNGkEpsilon
        <
            BasicTurbulenceModel
        >::read()
    )
    {
        Cnu_.readIfPresent
        (
            this->coeffDict()
        );

        if (Cnu_.value() < 0.0)
        {
            FatalErrorInFunction
                << "Cnu must be non-negative. Current value: "
                << Cnu_.value()
                << exit(FatalError);
        }

        return true;
    }

    return false;
}

} // End namespace RASModels
} // End namespace Foam
