Info<< "Solving neutronics" << endl;

// Correct XS fields
xs_.correct(/*TFuel_, TClad_, rhoCool_, TCool_, disp_, TStructMech_*/);

#include "setXSFieldsSN.H"

// Read solver parameters from fvSolution
const dictionary& neutronTransport = mesh_.solutionDict().subDict("neutronTransport");
//const bool integralPredictor = neutronTransport.lookupOrDefault("integralPredictor", false);
//const bool implicitPredictor = neutronTransport.lookupOrDefault("implicitPredictor", false);
//const bool aitkenAcceleration = neutronTransport.lookupOrDefault("aitkenAcceleration", false);
const bool aitkenAccelerationEigenvalue =
    neutronTransport.lookupOrDefault("aitkenAccelerationEigenvalue", false);

scalar neutronIterationResidual =
    neutronTransport.lookupOrDefault<scalar>("neutronIterationResidual", 0.00001);

int maxNeutronIterations =
    neutronTransport.lookupOrDefault<int>("maxNeutronIterations", 10);

scalar innToOutTolerance =
    neutronTransport.lookupOrDefault<scalar>("innToOutTolerance", 0.01);

int maxInnerIter =
    neutronTransport.lookupOrDefault<int>("maxInnerIter", 3);


//for aitken
//List<scalar> integralFlux0(xs_.energyGroups());
//List<scalar> integralFlux1(xs_.energyGroups());
//List<scalar> integralFlux2(xs_.energyGroups());

if (aitkenAccelerationEigenvalue)
{
    #include "aitkenAccelerationEigenvalue.H"
}

// Update mapped fields
if (liquidFuel_)
{
    phiPtr_() = fvc::flux(UPtr_() * alphaPtr_());
    diffCoeffPrecPtr_() = (alphatPtr_() + muPtr_() / xs_.ScNo()) / rhoCool_;
}

#include "updateScalarFluxes.H"
scalar pTot(power());
#include "initializeNeutroSource.H"
#include "precEq.H"
#include "initializeDelayedNeutroSource.H"

if
(
    eigenvalueNeutronics_ &&
    (mesh_.time().timeIndex() - mesh_.time().startTimeIndex()) == 1
)
{
    #include "normFluxesSN.H"
}
#include "updateScalarFluxes.H"

/*
if(!eigenvalueNeutronics_ && couplingIter == 0)
{

    if(integralPredictor)
    {
        #include "integralPredictor.H"
    }
    if(implicitPredictor)
    {
        #include "implicitPredictor.H"
    }
}
*/

int neutroIter = 0;

//#include "createFluxMatricesSN.H"// Can be used to speed up, but costs a lot in memory

scalar neutroResidual = 0.0;

do
{
    Info<< nl << "Neutron iteration no:  " << neutroIter << endl;

    #include "fluxEqSN.H"
    //The part here below should be included for transients
    //#include "updateScalarFluxes.H"
    //#include "initializeNeutroSource.H"
    //#include "precEq.H"
    //#include "initializeDelayedNeutroSource.H"

    neutroIter++;

    Info<< "neutroResidual (neutroIter: " << neutroIter << "): "
        << neutroResidual << " after Aitken no: " << aitkenIterNo_
        << endl;
}
while
(
    (neutroResidual > neutronIterationResidual) &&
    (neutroIter < maxNeutronIterations) &&
    !eigenvalueNeutronics_
);

#include "updateScalarFluxes.H"

powerDensity_ *= 0.0;
forAll(flux_, energyI)
{
    powerDensity_ += flux_[energyI] * sigmaPow[energyI];
}

pTot = power();

Info<< "Final neutroResidual at neutroIter no " << neutroIter << ": "
    << neutroResidual << " - pow:" << pTot
    << endl;

// Determine power densities
secondaryPowerDensity_ = powerDensity_ / max(secondaryPowerVolumeFraction, SMALL) * fractionToSecondaryPower;
powerDensity_ /= max(fuelFraction, SMALL) * (1.0 - fractionToSecondaryPower);


if (eigenvalueNeutronics_)
{
    #include "calcKeff.H"

    #include "normFluxesSN.H"
}

// Output the integrated power in reactor state
reactorState_.set("power", pTot);

residual_ = max(residual_, neutroResidual);
