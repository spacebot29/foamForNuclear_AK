/*---------------------------------------------------------------------------*\
License
    This file is part of foamForNuclear, distributed under the GNU General
    Public License, version 2 or later (see the files of the repository).

Application
    Test-albedoSP3FvPatchField

Description
    Unit test of albedoSP3FvPatchField, run on the 4-cell column of case/
    (Alltest: blockMesh, then Test-albedoSP3FvPatchField -case case).

    The fields phi (zeroth moment, forSecondMoment false) and phi2 (second
    moment) of case/0 have the condition on bottom (gamma 0.25) and top
    (gamma 0.5). The fields it reads by name are set here: Dalbedo = 0.2 m,
    and fluxStarAlbedo with the face values 0.3 (bottom) and 0.4 (top).
    Checks, on both patches and both moments:
    - snGrad() = (a phi_P + b)/(1 - a d), with d = 1/deltaCoeffs and
      a = -gamma/D, b = (3/4) (gamma/D) Phi_b (zeroth moment),
      a = -(21/20) gamma/D2, b = (3/20) (gamma/D2) Phi_b, D2 = (27/35) D
      (second moment), Phi_b the face value of fluxStarAlbedo;
    - after evaluate(), the face value phi_P + d snGrad;
    - the matrix of fvm::laplacian(Dalbedo, phi) applied to phi equals
      fvc::laplacian(Dalbedo, phi) (value and gradient coefficients
      consistent with snGrad());
    - the copy constructor (clone()), the copy with another internal field
      (clone(iF)) and the mapping constructor (identity addressing, through
      fvPatchScalarField::New) keep
      gamma, forSecondMoment and the names, and give the same snGrad();
    - what write() writes, read back as a dictionary (a restart), gives
      the same forSecondMoment and names, and the dictionary constructor on
      it the same gamma, face value and snGrad().
    The tolerances are round-off. Exit status: the number of failed checks.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "directFvPatchFieldMapper.H"
#include "OStringStream.H"
#include "IStringStream.H"
#include "unitTest.H"

using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace
{

// Reference normal gradient of the condition on face 0 of a patch
scalar snGradReference
(
    const scalar gamma,
    const bool secondMoment,
    const scalar D,
    const scalar phiP,
    const scalar otherMomentFace,
    const scalar d
)
{
    const scalar Deff = secondMoment ? 27.0/35.0*D : D;
    const scalar a = secondMoment ? -21.0/20.0*gamma/Deff : -gamma/Deff;
    const scalar b =
        secondMoment
      ? 3.0/20.0*gamma/Deff*otherMomentFace
      : 3.0/4.0*gamma/Deff*otherMomentFace;

    return (a*phiP + b)/(1 - a*d);
}

// The dictionary that a patch field writes (gamma, forSecondMoment, names,
// value), read back. The test uses albedoSP3FvPatchField only through
// fvPatchScalarField (selection by type, virtual functions): naming the class
// would instantiate its copy constructors here, which the library does not
// export
dictionary written(const fvPatchScalarField& pf)
{
    OStringStream os;
    pf.write(os);
    IStringStream is(os.str());
    return dictionary(is);
}

} // End anonymous namespace


int main(int argc, char *argv[])
{
    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"

    unitTest::checks checks("albedoSP3FvPatchField");

    const scalar D = 0.2;
    const label bottomI = mesh.boundaryMesh().findPatchID("bottom");
    const label topI = mesh.boundaryMesh().findPatchID("top");
    const labelList patches({bottomI, topI});
    const scalarList gammas({0.25, 0.5});
    const scalarList otherFace({0.3, 0.4});

    // Fields read by name by the condition
    volScalarField Dalbedo
    (
        IOobject
        (
            "Dalbedo",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar(dimLength, D),
        "zeroGradient"
    );
    Dalbedo.correctBoundaryConditions();

    volScalarField fluxStarAlbedo
    (
        IOobject
        (
            "fluxStarAlbedo",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar(dimless/dimArea/dimTime, Zero),
        "calculated"
    );
    forAll(patches, i)
    {
        fluxStarAlbedo.boundaryFieldRef()[patches[i]] == otherFace[i];
    }

    for (const word name : {"phi", "phi2"})
    {
        const bool second = (name == "phi2");
        volScalarField phi
        (
            IOobject
            (
                name,
                runTime.timeName(),
                mesh,
                IOobject::MUST_READ,
                IOobject::NO_WRITE
            ),
            mesh
        );
        phi.correctBoundaryConditions();

        forAll(patches, i)
        {
            const label patchI = patches[i];
            const fvPatch& patch = mesh.boundary()[patchI];
            const label cellI = patch.faceCells()[0];
            const scalar d = 1/patch.deltaCoeffs()[0];
            const scalar phiP = phi[cellI];
            const scalar ref =
                snGradReference
                (
                    gammas[i], second, D, phiP, otherFace[i], d
                );
            const string where = name + " on " + patch.name();

            const fvPatchScalarField& pf = phi.boundaryField()[patchI];
            checks.relative("snGrad, " + where, pf.snGrad()()[0], ref, 1e-13);
            checks.relative
            (
                "face value after evaluate, " + where,
                pf[0], phiP + d*ref, 1e-13
            );

            checks.condition("type albedoSP3, " + where, pf.type() == "albedoSP3");
            checks.relative("gamma read, " + where,
                written(pf).get<scalar>("gamma"), gammas[i], 0);

            // Copy constructor
            tmp<fvPatchScalarField> tcopy(pf.clone());
            checks.relative("clone(): gamma, " + where,
                written(tcopy()).get<scalar>("gamma"), gammas[i], 0);
            checks.relative("clone(): snGrad, " + where,
                tcopy().snGrad()()[0], ref, 1e-13);

            // Copy with an internal field
            tmp<fvPatchScalarField> tcopyIF(pf.clone(phi.internalField()));
            checks.relative("clone(iF): snGrad, " + where,
                tcopyIF().snGrad()()[0], ref, 1e-13);

            // Mapping constructor, identity addressing
            const labelList addressing(identity(patch.size()));
            const directFvPatchFieldMapper mapper(addressing);
            tmp<fvPatchScalarField> tmapped
            (
                fvPatchScalarField::New(pf, patch, phi.internalField(), mapper)
            );
            const fvPatchScalarField& mapped = tmapped();
            checks.relative("mapped: gamma, " + where,
                written(mapped).get<scalar>("gamma"), gammas[i], 0);
            checks.relative("mapped: face value, " + where, mapped[0], pf[0],
                1e-15);
            checks.relative("mapped: snGrad, " + where, mapped.snGrad()()[0],
                ref, 1e-13);

            // write(), then the dictionary constructor on what it wrote (a
            // restart)
            const dictionary dict(written(mapped));
            checks.condition
            (
                "write(): forSecondMoment read back, " + where,
                dict.get<bool>("forSecondMoment") == second
            );
            checks.condition
            (
                "write(): names read back, " + where,
                dict.get<word>("diffCoeffName") == "Dalbedo"
             && dict.get<word>("fluxStarAlbedo") == "fluxStarAlbedo"
            );
            tmp<fvPatchScalarField> trestarted
            (
                fvPatchScalarField::New(patch, phi.internalField(), dict)
            );
            const fvPatchScalarField& restarted = trestarted();
            checks.relative("restarted: gamma, " + where,
                written(restarted).get<scalar>("gamma"), gammas[i], 0);
            checks.relative("restarted: face value, " + where, restarted[0],
                pf[0], 1e-15);
            checks.relative("restarted: snGrad, " + where,
                restarted.snGrad()()[0], ref, 1e-13);
        }

        // Matrix and explicit Laplacian
        const scalarField implicitL
        (
            (fvm::laplacian(Dalbedo, phi) & phi)().primitiveField()
        );
        const scalarField explicitL
        (
            fvc::laplacian(Dalbedo, phi)().primitiveField()
        );
        checks.absolute
        (
            "fvm::laplacian & phi = fvc::laplacian, " + name,
            max(mag(implicitL - explicitL)), 0,
            1e-12*max(mag(explicitL))
        );
    }

    return checks.report();
}


// ************************************************************************* //
