/*---------------------------------------------------------------------------*\
License
    This file is part of foamForNuclear, distributed under the GNU General
    Public License, version 2 or later (see the files of the repository).

Description
    Unit test of dryoutWallFriction.H, the wall friction of the two-phase
    friction multipliers at dryout (dryoutModel of
    twoPhaseDragMultiplierModel):
    - wettedFraction, the fraction of the wall wetted by the rivulets of
      filmBreakdown, min(alpha_m Dh/(4 delta_c), 1) (TRACE theory manual,
      eq. 4-181): zero with no liquid, values below 1, the limit 1, and
      the threshold given in the descriptor (25 micron and Dh = 5 mm:
      f_w < 1 above a void fraction of 0.98);
    - filmBreakdown: two-phase friction on the wetted part and the friction
      of the other fluid on the dry part, with non-diagonal tensors; the
      limits of a fully wetted and of a dry wall;
    - vapourFloor: no extra friction while the two-phase friction exceeds
      that of the other fluid alone; above it, the total equals the
      friction of the other fluid alone (isotropic tensors); the vanished
      multiplier fluid; equal norms; a directional drag, where the floor
      compares the norms of the tensors and scales the whole tensor (it is
      not applied direction by direction, a limitation documented in the
      descriptor).
    The references are computed independently (Python, decimal arithmetic);
    the tolerance is relative 1e-14.

\*---------------------------------------------------------------------------*/

#include "dryoutWallFriction.H"
#include "unitTest.H"

using namespace Foam;

//- Componentwise comparison of two tensors (absolute where the reference
//  component is zero)
static void checkTensor
(
    unitTest::checks& checks,
    const string& name,
    const tensor& value,
    const tensor& ref
)
{
    const char* comp[9] =
        {"xx", "xy", "xz", "yx", "yy", "yz", "zx", "zy", "zz"};
    for (direction k = 0; k < 9; ++k)
    {
        const string n(name + " " + comp[k]);
        if (ref[k] == 0)
        {
            checks.absolute(n, value[k], 0, 1e-14);
        }
        else
        {
            checks.relative(n, value[k], ref[k], 1e-14);
        }
    }
}

int main(int argc, char *argv[])
{
    unitTest::checks checks("dryoutWallFriction");

    //- Wetted fraction, delta_c 25 micron (the TRACE value)
    const scalar dc(25e-6);
    checks.absolute
    (
        "wettedFraction, alpha_m 0",
        dryoutWallFriction::wettedFraction(0, 0.0118, dc), 0, 1e-20
    );
    checks.relative
    (
        "wettedFraction, alpha_m 0.005, Dh 11.8 mm",
        dryoutWallFriction::wettedFraction(0.005, 0.0118, dc), 0.59, 1e-14
    );
    checks.relative
    (
        "wettedFraction, alpha_m 0.008, Dh 11.8 mm",
        dryoutWallFriction::wettedFraction(0.008, 0.0118, dc), 0.944, 1e-14
    );
    checks.relative
    (
        "wettedFraction, alpha_m 0.3, Dh 11.8 mm (limit 1)",
        dryoutWallFriction::wettedFraction(0.3, 0.0118, dc), 1, 1e-14
    );
    checks.relative
    (
        "wettedFraction, alpha_m 1 (limit 1)",
        dryoutWallFriction::wettedFraction(1, 0.0118, dc), 1, 1e-14
    );
    checks.relative
    (
        "wettedFraction, alpha_m 0.019, Dh 5 mm",
        dryoutWallFriction::wettedFraction(0.019, 0.005, dc), 0.95, 1e-14
    );
    checks.condition
    (
        "wettedFraction, Dh 5 mm: below 1 at void 0.981, 1 at void 0.979",
        dryoutWallFriction::wettedFraction(0.019, 0.005, dc) < 1
     && dryoutWallFriction::wettedFraction(0.021, 0.005, dc) == 1
    );

    //- filmBreakdown, non-diagonal tensors
    const tensor tp(1.5, 0.2, -0.1, 0.2, 2.5, 0.3, -0.1, 0.3, 4.0);
    const tensor oK(10, 1, 0, 1, 20, -2, 0, -2, 30);
    {
        tensor tot, other;
        dryoutWallFriction::filmBreakdown(0.3, tp, oK, 2.5, tot, other);
        checkTensor
        (
            checks, "filmBreakdown w 0.3, KdTotU", tot,
            tensor(0.45, 0.06, -0.03, 0.06, 0.75, 0.09, -0.03, 0.09, 1.2)
        );
        checkTensor
        (
            checks, "filmBreakdown w 0.3, KdOtherU", other,
            tensor(17.5, 1.75, 0, 1.75, 35, -3.5, 0, -3.5, 52.5)
        );
    }
    {
        tensor tot, other;
        dryoutWallFriction::filmBreakdown(1, tp, oK, 2.5, tot, other);
        checks.condition
        (
            "filmBreakdown w 1: KdTotU = two-phase, KdOtherU = 0",
            tot == tp && other == tensor::zero
        );
        dryoutWallFriction::filmBreakdown(0, tp, oK, 2.5, tot, other);
        checks.condition
        (
            "filmBreakdown w 0: KdTotU = 0, KdOtherU = other fluid",
            tot == tensor::zero && other == oK*2.5
        );
    }

    //- vapourFloor, isotropic tensors: friction of the other fluid alone
    //  10 x 0.9^2 x 2 = 16.2
    {
        tensor tot, other;
        dryoutWallFriction::vapourFloor
        (
            3*tensor::I, 10*tensor::I, 0.9, 2, tot, other
        );
        checks.condition("vapourFloor: KdTotU = two-phase", tot == 3*tensor::I);
        checks.relative
        (
            "vapourFloor, alone above two-phase: KdOtherU xx",
            other.xx(), 13.2, 1e-14
        );
        checks.relative
        (
            "vapourFloor, alone above two-phase: total = alone",
            (tot + other).zz(), 16.2, 1e-14
        );
        checks.absolute
        (
            "vapourFloor, isotropic: KdOtherU xy", other.xy(), 0, 1e-20
        );

        dryoutWallFriction::vapourFloor
        (
            20*tensor::I, 10*tensor::I, 0.9, 2, tot, other
        );
        checks.condition
        (
            "vapourFloor, two-phase above alone: KdOtherU = 0",
            other == tensor::zero
        );

        dryoutWallFriction::vapourFloor
        (
            tensor::zero, 10*tensor::I, 1, 2, tot, other
        );
        checks.relative
        (
            "vapourFloor, no multiplier fluid: KdOtherU = 10 x 2",
            other.yy(), 20, 1e-14
        );

        //- 8 x 0.5^2 x 2 = 4, exact in binary
        dryoutWallFriction::vapourFloor
        (
            4*tensor::I, 8*tensor::I, 0.5, 2, tot, other
        );
        checks.condition
        (
            "vapourFloor, equal norms: KdOtherU = 0", other == tensor::zero
        );
    }

    //- vapourFloor, directional drag: two-phase diag(1, 2, 3), other fluid
    //  diag(40, 5, 1) x 0.6^2 x 1.5 = diag(21.6, 2.7, 0.54); the floor scales
    //  the whole tensor by 1 - |two-phase|/|alone|
    {
        tensor tot, other;
        dryoutWallFriction::vapourFloor
        (
            tensor(1, 0, 0, 0, 2, 0, 0, 0, 3),
            tensor(40, 0, 0, 0, 5, 0, 0, 0, 1),
            0.6, 1.5, tot, other
        );
        checkTensor
        (
            checks, "vapourFloor directional, KdOtherU", other,
            tensor
            (
                17.88837801475182, 0, 0,
                0, 2.236047251843978, 0,
                0, 0, 0.4472094503687956
            )
        );
        //- Compared direction by direction, x would rise to 21.6 and z stay
        //  at 3; with the norms x stays below the friction of the other
        //  fluid alone and z rises above the two-phase friction
        checks.condition
        (
            "vapourFloor directional: norms, not direction by direction",
            (tot + other).xx() < 21.6 && (tot + other).zz() > 3
        );
    }

    return checks.report();
}

// ************************************************************************* //
