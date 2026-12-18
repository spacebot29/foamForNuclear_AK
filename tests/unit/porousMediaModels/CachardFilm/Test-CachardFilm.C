/*---------------------------------------------------------------------------*\
License
    This file is part of foamForNuclear, distributed under the GNU General
    Public License, version 2 or later (see the files of the repository).

Description
    Unit test of CachardFilm.H, the vapour-film thickness of the inverted
    annular film boiling models CachardLiquid and CachardVapour:
    - tube: TRACE V5.0 theory manual eq. 6-149,
      delta = Dh/2 (1 - sqrt(1 - alpha)), also checked through the inverse
      relation (1 - 2 delta/Dh)^2 = 1 - alpha (liquid core of a tube);
    - rod bundle: eq. 6-155 as printed in TRACE, with the square-lattice
      term 4/pi (P/D)^2 - 1, here for the PSBT lattice (P 12.6 mm,
      D 9.5 mm, Dh from P and D); the code writes the term as Dh/D, equal
      to it for a square lattice. The prefactor is the Dh/2 printed in
      TRACE: a film uniform around the rod would give D/2 (the models keep
      the TRACE form, with which the Nusselt correlation was fitted);
    - void fractions outside [0, 1] clipped;
    - readTube: the geometry entry (tube, rodBundle with pinDiameter) and
      the errors for an unknown geometry and a pinDiameter that is not
      positive.
    The references are computed independently (Python) and given to 15
    digits; the tolerance is relative 1e-14.

\*---------------------------------------------------------------------------*/

#include "CachardFilm.H"
#include "IStringStream.H"
#include "unitTest.H"

using namespace Foam;

//- True if readTube stops with an error for the dictionary text
static bool readTubeFails(const char* text)
{
    IStringStream is(text);
    const dictionary dict(is);
    scalar rodDiameter(-1);
    const bool old(FatalIOError.throwing(true));
    bool failed(false);
    try
    {
        CachardFilm::readTube(dict, rodDiameter);
    }
    catch (const Foam::error&)
    {
        failed = true;
    }
    FatalIOError.throwing(old);
    return failed;
}

int main(int argc, char *argv[])
{
    unitTest::checks checks("CachardFilm");

    //- Tube, Dh 11.8 mm
    const scalar Dt(0.0118);
    checks.absolute
    (
        "tube, alpha 0", CachardFilm::thickness(0, Dt, true, 0), 0, 1e-20
    );
    checks.relative
    (
        "tube, alpha 0.3", CachardFilm::thickness(0.3, Dt, true, 0),
        0.0009637058434489542, 1e-14
    );
    checks.relative
    (
        "tube, alpha 0.75", CachardFilm::thickness(0.75, Dt, true, 0),
        0.00295, 1e-14
    );
    checks.relative
    (
        "tube, alpha 1", CachardFilm::thickness(1, Dt, true, 0), 0.0059, 1e-14
    );
    {
        const scalar d(CachardFilm::thickness(0.42, Dt, true, 0));
        checks.relative
        (
            "tube, liquid core (1 - 2 delta/Dh)^2 = 1 - alpha (alpha 0.42)",
            sqr(1 - 2*d/Dt), 0.58, 1e-14
        );
    }

    //- Rod bundle, PSBT lattice: P 12.6 mm, D 9.5 mm,
    //  Dh = 4 (P^2 - pi D^2/4)/(pi D) = 11.7778431707531 mm
    const scalar D(0.0095);
    const scalar Dh(0.0117778431707531);
    checks.absolute
    (
        "rod bundle, alpha 0", CachardFilm::thickness(0, Dh, false, D), 0,
        1e-20
    );
    checks.relative
    (
        "rod bundle, alpha 0.2", CachardFilm::thickness(0.2, Dh, false, D),
        0.000689703903165146, 1e-14
    );
    checks.relative
    (
        "rod bundle, alpha 0.62", CachardFilm::thickness(0.62, Dh, false, D),
        0.001942811087922593, 1e-14
    );
    checks.relative
    (
        "rod bundle, alpha 1", CachardFilm::thickness(1, Dh, false, D),
        0.0029243625265534005, 1e-14
    );

    //- Clipping of the void fraction
    checks.absolute
    (
        "clipped, alpha -0.1 (tube)", CachardFilm::thickness(-0.1, Dt, true, 0),
        0, 1e-20
    );
    checks.relative
    (
        "clipped, alpha 1.2 (rod bundle)",
        CachardFilm::thickness(1.2, Dh, false, D), 0.0029243625265534005,
        1e-14
    );

    //- Geometry entry
    {
        IStringStream is("geometry tube;");
        const dictionary dict(is);
        scalar rodDiameter(-1);
        const bool tube(CachardFilm::readTube(dict, rodDiameter));
        checks.condition("readTube: geometry tube", tube && rodDiameter == 0);
    }
    {
        IStringStream is("pinDiameter 0.0095;");
        const dictionary dict(is);
        scalar rodDiameter(-1);
        const bool tube(CachardFilm::readTube(dict, rodDiameter));
        checks.condition
        (
            "readTube: rodBundle by default, pinDiameter read",
            !tube && rodDiameter == 0.0095
        );
    }
    checks.condition
    (
        "readTube: unknown geometry stops",
        readTubeFails("geometry annulus; pinDiameter 0.0095;")
    );
    checks.condition
    (
        "readTube: rodBundle without pinDiameter stops",
        readTubeFails("geometry rodBundle;")
    );
    checks.condition
    (
        "readTube: pinDiameter 0 stops", readTubeFails("pinDiameter 0;")
    );

    return checks.report();
}

// ************************************************************************* //
