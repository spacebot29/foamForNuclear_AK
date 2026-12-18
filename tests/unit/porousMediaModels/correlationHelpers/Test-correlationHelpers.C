/*---------------------------------------------------------------------------*\
License
    This file is part of foamForNuclear, distributed under the GNU General
    Public License, version 2 or later (see the files of the repository).

Description
    Unit test of the helpers shared by the porous-medium correlations:
    - FSDragCoefficientModel::blendLaminarTurbulent, the laminar-turbulent
      blend of the wire-wrap friction correlations (Engel, modifiedEngel,
      NoKazimi, BaxiDalleDonne), checked with the Engel constants
      f_lam = 99/Re, f_turb = 0.48/Re^0.25 between Re = 400 and 5000;
    - FSHeatTransferCoefficientModel::NusseltNumber, Nu = A + B Re^C Pr^D,
      the Peclet form and B = 0;
    - myOps::split, the splitting of compound zone names "a:b".
    The references are computed independently (Python) and given to 15
    digits; the tolerance is relative 1e-14.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "FSDragCoefficientModel.H"
#include "FSHeatTransferCoefficientModel.H"
#include "myOps.H"
#include "unitTest.H"

using namespace Foam;

int main(int argc, char *argv[])
{
    unitTest::checks checks("correlationHelpers");

    //- Laminar-turbulent blend, Engel constants
    const auto engel = [](const scalar Re)
    {
        return FSDragCoefficientModel::blendLaminarTurbulent
        (
            Re, 99.0/Re, 0.48/Foam::pow(Re, scalar(0.25)), 400, 5000
        );
    };
    checks.relative("blend, laminar (Re 100)", engel(100), 0.99, 1e-14);
    checks.relative("blend, laminar limit (Re 400)", engel(400), 0.2475, 1e-14);
    checks.relative
    (
        "blend, transition (Re 1000)", engel(1000), 0.12314545048333582, 1e-14
    );
    checks.relative
    (
        "blend, transition (Re 2700)", engel(2700), 0.07301254394563014, 1e-14
    );
    checks.relative
    (
        "blend, turbulent limit (Re 5000)", engel(5000), 0.057081941520130616,
        1e-14
    );
    checks.relative
    (
        "blend, turbulent (Re 20000)", engel(20000), 0.0403630279321783, 1e-14
    );
    //  Continuity at both ends of the transition. The blend uses sqrt(psi),
    //  continuous with an infinite slope at the ends: a relative step of
    //  1e-12 in Re moves f by about 1e-7
    checks.relative
    (
        "blend, continuous at ReLam",
        engel(400*(1 + 1e-12)), engel(400), 1e-6
    );
    checks.relative
    (
        "blend, continuous at ReTurb",
        engel(5000*(1 - 1e-12)), engel(5000), 1e-6
    );

    //- Nusselt number
    checks.relative
    (
        "Nusselt, Dittus-Boelter (Re 1e4, Pr 0.7)",
        FSHeatTransferCoefficientModel::NusseltNumber
        (
            1e4, 0.7, 0, 0.023, 0.8, 0.4, false
        ),
        31.60581924471418, 1e-14
    );
    checks.relative
    (
        "Nusselt, with factor 1.2",
        FSHeatTransferCoefficientModel::NusseltNumber
        (
            1e4, 0.7, 0, 0.023, 0.8, 0.4, false, 1.2
        ),
        37.926983093657014, 1e-14
    );
    checks.relative
    (
        "Nusselt, Peclet form (Re 1e4, Pr 0.01)",
        FSHeatTransferCoefficientModel::NusseltNumber
        (
            1e4, 0.01, 5, 0.025, 0.8, 0.8, true
        ),
        5.995267926383743, 1e-14
    );
    checks.relative
    (
        "Nusselt, B = 0 gives A",
        FSHeatTransferCoefficientModel::NusseltNumber
        (
            1e4, 0.7, 4.36, 0, 0.8, 0.4, false
        ),
        4.36, 1e-14
    );

    //- Splitting of compound zone names
    const wordList ab(myOps::split(word("inner:outer"), ':'));
    checks.condition
    (
        "split \"inner:outer\" -> (inner outer)",
        ab.size() == 2 && ab[0] == "inner" && ab[1] == "outer"
    );
    const wordList dbl(myOps::split(word("inner::outer"), ':'));
    checks.condition
    (
        "split \"inner::outer\" skips the empty item",
        dbl.size() == 2 && dbl[0] == "inner" && dbl[1] == "outer"
    );
    const wordList edges(myOps::split(word(":inner:"), ':'));
    checks.condition
    (
        "split \":inner:\" -> (inner)",
        edges.size() == 1 && edges[0] == "inner"
    );
    const wordList none(myOps::split(word(""), ':'));
    checks.condition("split \"\" -> ()", none.empty());

    return checks.report();
}
