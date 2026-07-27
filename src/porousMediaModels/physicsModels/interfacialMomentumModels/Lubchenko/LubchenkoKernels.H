#ifndef LubchenkoKernels_H
#define LubchenkoKernels_H

#include "scalar.H"
#include "vector.H"

namespace Foam
{
namespace interfacialMomentumModels
{
namespace LubchenkoKernels
{

//- Geometric replacement for grad(alpha)/alpha [1/m].
//
//  G = (db - 2y)/(y(db - y)), y < db/2
//  G = 0,                        y >= db/2
scalar geometricGradientFactor
(
    const scalar wallDistance,
    const scalar bubbleDiameter
);

//- Lubchenko wall-normal drift velocity.
//
//  vWL = DTD*G/alphaC*nAway
vector wallDriftVelocity
(
    const scalar turbulentDiffusivity,
    const scalar alphaContinuous,
    const scalar geometricFactor,
    const vector& wallNormalAway
);

//- Wall-lubrication force acting on the continuous phase.
//
//  FWL,c = -AD*vWL
vector forceOnContinuous
(
    const scalar linearizedDragCoefficient,
    const vector& wallDriftVelocity
);

} // End namespace LubchenkoKernels
} // End namespace interfacialMomentumModels
} // End namespace Foam

#endif
