#ifndef IshiiZuberFFDragCoefficient_H
#define IshiiZuberFFDragCoefficient_H

#include "FFDragCoefficientModel.H"
#include "volFields.H"

namespace Foam
{
namespace FFDragCoefficientModels
{

class IshiiZuber
:
    public FFDragCoefficientModel
{
protected:

    word dispersedPhaseName_;
    word continuousPhaseName_;

    scalar surfaceTension_;
    scalar gravityMagnitude_;
    scalar minBubbleDiameter_;

public:

    TypeName("IshiiZuber");

    IshiiZuber
    (
        const FFPair& pair,
        const dictionary& dict,
        const objectRegistry& objReg
    );

    virtual ~IshiiZuber()
    {}

    // Conventional dimensionless Ishii-Zuber drag coefficient
    virtual scalar physicalCd
    (
        const label& celli
    ) const;

    // GeN-Foam historical convention: value = 3/2 Cd
    virtual scalar value
    (
        const label& celli
    ) const;

    virtual bool supportsStandardDispersedDrag() const
    {
        return true;
    }
};

} // End namespace FFDragCoefficientModels
} // End namespace Foam

#endif
