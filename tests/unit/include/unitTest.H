/*---------------------------------------------------------------------------*\
License
    This file is part of foamForNuclear, distributed under the GNU General
    Public License, version 2 or later (see the files of the repository).

Description
    Shared checks of the unit tests (tests/unit/<library>/<class>): a table
    of named comparisons, each with a relative or absolute tolerance or a
    condition, printed as passed or FAILED, and report(), which prints the
    totals and returns 1 if any check failed, for the exit status of the
    test program. tests/Alltest fails when a program returns non-zero.

    Usage:
    \verbatim
        Foam::unitTest::checks checks("albedoSP3FvPatchField");
        checks.relative("snGrad, zeroth moment", value, reference, 1e-12);
        checks.condition("gamma copied", copy.gamma() == 0.5);
        return checks.report();
    \endverbatim

\*---------------------------------------------------------------------------*/

#ifndef unitTest_H
#define unitTest_H

#include "messageStream.H"
#include "scalar.H"
#include "label.H"
#include "string.H"
#include "IOmanip.H"

namespace Foam
{
namespace unitTest
{

class checks
{
    const string title_;
    label nPassed_;
    label nFailed_;

    void line(const string& name, const bool ok, const string& detail)
    {
        Info<< "    " << (ok ? "passed " : "FAILED ") << name;
        if (!detail.empty())
        {
            Info<< "  (" << detail.c_str() << ")";
        }
        Info<< endl;
        ok ? ++nPassed_ : ++nFailed_;
    }

    static string compare(const scalar value, const scalar ref, const scalar tol)
    {
        std::ostringstream os;
        os.precision(15);
        os << "value " << value << ", reference " << ref << ", tolerance "
           << tol;
        return string(os.str());
    }

public:

    explicit checks(const string& title)
    :
        title_(title),
        nPassed_(0),
        nFailed_(0)
    {
        Info<< nl << "Unit test: " << title_.c_str() << endl;
    }

    //- |value - ref| <= tol |ref|
    void relative
    (
        const string& name,
        const scalar value,
        const scalar ref,
        const scalar tol
    )
    {
        line(name, mag(value - ref) <= tol*mag(ref), compare(value, ref, tol));
    }

    //- |value - ref| <= tol
    void absolute
    (
        const string& name,
        const scalar value,
        const scalar ref,
        const scalar tol
    )
    {
        line(name, mag(value - ref) <= tol, compare(value, ref, tol));
    }

    //- A condition that must hold
    void condition(const string& name, const bool ok)
    {
        line(name, ok, string());
    }

    //- Print the totals; return 1 if any check failed, 0 otherwise (an
    //  exit status, which a count could wrap to 0 at 256)
    label report() const
    {
        Info<< "  " << title_.c_str() << ": " << nPassed_ << " passed, "
            << nFailed_ << " failed" << nl << endl;
        return nFailed_ > 0 ? 1 : 0;
    }
};

} // End namespace unitTest
} // End namespace Foam

#endif
