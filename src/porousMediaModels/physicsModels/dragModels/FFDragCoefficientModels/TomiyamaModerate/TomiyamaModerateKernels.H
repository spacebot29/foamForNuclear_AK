#ifndef TomiyamaModerateKernels_H
#define TomiyamaModerateKernels_H

#include "scalar.H"

namespace Foam
{
namespace FFDragCoefficientModels
{
namespace TomiyamaModerateKernels
{

//- Bubble Eotvos number.
scalar eotvosNumber
(
    const scalar gravityMagnitude,
    const scalar rhoContinuous,
    const scalar rhoDispersed,
    const scalar bubbleDiameter,
    const scalar surfaceTension
);

//- Moderate-contamination spherical branch.
scalar sphericalBranch
(
    const scalar Re
);

//- Deformation-controlled branch.
scalar deformationBranch
(
    const scalar Eo
);

//- Complete Tomiyama moderate-contamination coefficient.
scalar dragCoefficient
(
    const scalar Re,
    const scalar Eo
);

} // End namespace TomiyamaModerateKernels
} // End namespace FFDragCoefficientModels
} // End namespace Foam

#endif
