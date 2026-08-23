#ifndef TomiyamaModerateFFDragCoefficient_H
#define TomiyamaModerateFFDragCoefficient_H

#include "FFDragCoefficientModel.H"
#include "volFields.H"

namespace Foam
{
namespace FFDragCoefficientModels
{

class TomiyamaModerate
:
    public FFDragCoefficientModel
{
protected:

    //- Gas phase dispersed in the continuous liquid.
    word dispersedPhaseName_;

    //- Continuous liquid phase.
    word continuousPhaseName_;

    //- Constant gas/liquid surface tension [N/m].
    scalar surfaceTension_;

    //- Magnitude of gravitational acceleration [m/s2].
    //  Read automatically from the registered g field unless
    //  explicitly supplied for a unit test.
    scalar gravityMagnitude_;

    //- Minimum diameter used only for numerical protection [m].
    scalar minBubbleDiameter_;

    //- Runtime diagnostics.
    mutable volScalarField Eo_;
    mutable volScalarField CdSpherical_;
    mutable volScalarField CdDeformation_;
    mutable volScalarField Cd_;

public:

    TypeName("TomiyamaModerate");

    TomiyamaModerate
    (
        const FFPair& pair,
        const dictionary& dict,
        const objectRegistry& objReg
    );

    virtual ~TomiyamaModerate()
    {}

    //- Bubble Eotvos number.
    static scalar eotvosNumber
    (
        const scalar gravityMagnitude,
        const scalar rhoContinuous,
        const scalar rhoDispersed,
        const scalar bubbleDiameter,
        const scalar surfaceTension
    );

    //- Moderate-contamination spherical branch.
    static scalar sphericalBranch
    (
        const scalar Re
    );

    //- Deformation-controlled branch.
    static scalar deformationBranch
    (
        const scalar Eo
    );

    //- Complete Tomiyama moderate-contamination coefficient.
    static scalar dragCoefficient
    (
        const scalar Re,
        const scalar Eo
    );

    //- GeN-Foam legacy convention returns 3/2 Cd.
    virtual scalar value
    (
        const label& celli
    ) const;

    virtual bool supportsStandardDispersedDrag() const
    {
        return true;
    }

    //- Conventional dimensionless Tomiyama drag coefficient.
    virtual scalar physicalCd
    (
        const label& celli
    ) const;
};

} // End namespace FFDragCoefficientModels
} // End namespace Foam

#endif
