/*---------------------------------------------------------------------------*\
License
    This file is part of foamForNuclear, distributed under the GNU General
    Public License, version 2 or later (see the files of the repository).

Application
    Test-SNQuadrature

Description
    Unit test of SNQuadrature on the quadrature set constant/quadratureSet
    of the case and its mesh (Allrun: every set of reactorCases/Godiva_SN,
    on a 3-D mesh and on a 1-D mesh whose sides are empty). Checks:
    - number of directions: 8 per direction of the octant, divided by 2 for
      each folded (empty) component;
    - weights summing to 1, directions of unit length;
    - odd moments sum_d w_d Omega_d,c = 0 for the solved components c;
    - Legendre matrices of l = 0 to 3 equal to P_l(Omega_i . Omega_j)
      computed here, averaged over the mirror images of Omega_j about the
      folded components (the matrix of the class on a folded set).
    The tolerances are round-off. Exit status: the number of failed checks.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "SNQuadrature.H"
#include "unitTest.H"

using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace
{

scalar legendre(const label l, const scalar x)
{
    if (l == 0)
    {
        return 1;
    }
    scalar p0 = 1, p1 = x;
    for (label n = 1; n < l; ++n)
    {
        const scalar p2 = ((2*n + 1)*x*p1 - n*p0)/(n + 1);
        p0 = p1;
        p1 = p2;
    }
    return p1;
}

} // End anonymous namespace


int main(int argc, char *argv[])
{
    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"

    unitTest::checks checks("SNQuadrature");

    const label nMoments = 4;
    const neutronicsModels::SNQuadrature quadrature(mesh, nMoments);

    const IOdictionary set
    (
        IOobject
        (
            "quadratureSet",
            runTime.constant(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE,
            IOobject::NO_REGISTER
        )
    );
    const label nOct = set.get<label>("discreteDirectionsOct");
    const List<direction>& folded = quadrature.foldedComponents();
    const label nImages = 1 << folded.size();

    const vectorField& omega = quadrature.directions();
    const scalarField& w = quadrature.weights();

    checks.condition
    (
        "number of directions = 8 x " + Foam::name(nOct) + "/"
      + Foam::name(nImages),
        quadrature.size() == 8*nOct/nImages && omega.size() == quadrature.size()
    );
    checks.absolute("sum of the weights", sum(w), 1, 1e-14);
    checks.absolute("largest | |Omega| - 1 |", max(mag(mag(omega) - 1)), 0,
        1e-14);

    const Vector<label>& solutionD = mesh.solutionD();
    for (direction c = 0; c < vector::nComponents; ++c)
    {
        if (solutionD[c] != -1)
        {
            checks.absolute
            (
                "odd moment sum w Omega_" + Foam::name(label(c)),
                sum(w*omega.component(c)), 0, 1e-14
            );
        }
    }

    for (label l = 0; l < nMoments; ++l)
    {
        const scalarSquareMatrix& P = quadrature.legendreMatrix(l);
        scalar worst = 0;
        forAll(omega, i)
        {
            forAll(omega, j)
            {
                scalar sum = 0;
                for (label m = 0; m < nImages; ++m)
                {
                    vector image = omega[j];
                    forAll(folded, k)
                    {
                        if (m & (1 << k))
                        {
                            image[folded[k]] = -image[folded[k]];
                        }
                    }
                    sum += legendre(l, omega[i] & image);
                }
                worst = max(worst, mag(P[i][j] - sum/nImages));
            }
        }
        checks.absolute
        (
            "Legendre matrix l = " + Foam::name(l) + ", largest difference",
            worst, 0, 1e-13
        );
    }

    return checks.report();
}


// ************************************************************************* //
