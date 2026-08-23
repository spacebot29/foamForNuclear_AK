#ifndef LopezDeBertodanoInterfacialMomentumModel_H
#define LopezDeBertodanoInterfacialMomentumModel_H

#include "interfacialMomentumModel.H"

namespace Foam
{
namespace interfacialMomentumModels
{

class LopezDeBertodanoInterfacialMomentumModel
:
    public interfacialMomentumModel
{
protected:

    // Turbulent-dispersion coefficient
    scalar Ctd_;

    word dispersedPhaseName_;
    word continuousPhaseName_;

    // Diagnostics
    volScalarField coefficient_;
    volVectorField gradAlphaD_;

public:

    TypeName("LopezDeBertodano");

    LopezDeBertodanoInterfacialMomentumModel
    (
        const word& modelName,
        const FFPair& pair,
        const dictionary& dict
    );

    virtual
    ~LopezDeBertodanoInterfacialMomentumModel()
    {}

    // Original small-bubble Lopez de Bertodano closure:
    //
    // M_TD,d = -Ctd*rho_c*k_c*grad(alpha_d)
    //
    // Returns the force density acting on the dispersed phase.
    static vector forceOnDispersed
    (
        const scalar Ctd,
        const scalar rhoC,
        const scalar kC,
        const vector& gradAlphaD
    );

    virtual void correct();
};

} // End namespace interfacialMomentumModels
} // End namespace Foam

#endif
