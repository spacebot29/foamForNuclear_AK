/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright held by original author
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

Description
    Implementation of timeDependentLumpedFluidSink, see the .H.

    The approach in a few lines:
    1. OpenFOAM solves the heat equation in the rod. On the cladding outer
       surface it needs a boundary condition: this class provides it.
    2. Once per time step, the class averages the cladding surface
       temperature (aggregate), then advances two lumped "nodes", the fluid
       around the rod and the ceramic crucible, by one implicit Euler step
       (integrateStep).
    3. With the new fluid and crucible temperatures it builds a Robin
       (mixed) condition q = alpha_N (T_wall - T0eff) and hands it to the
       OpenFOAM matrix (updateCoeffs, evaluate, value/gradient...Coeffs).
    4. The heat capacity of the fluid node is computed either for an ideal
       gas mixture or for liquid water at an imposed pressure with IAPWS-IF97
       properties (fluidHeatCapacity).
    5. h_r, h_c and the emissivity are taken, at every time step, from a
       constant, a time table or a correlation (updateHTC, aggregateCC), and
       the same values are used in the lumped step and in the Robin
       condition.

\*---------------------------------------------------------------------------*/

#include "timeDependentLumpedFluidSinkFvPatchScalarField.H"
#include "addToRunTimeSelectionTable.H"
#include "fvPatchFieldMapper.H"
#include "volFields.H"
#include "surfaceFields.H"
#include "mathematicalConstants.H"
// Used to check the (time value) points of emissivitySeries
#include "Tuple2.H"
// timeSequence wrapper: needed only by the shared-mode consistency check,
// to reach a BC of this class nested inside the wrapper.
#include "timeSequenceFvPatchScalarField.H"
// Liquid-water helpers (density, c_p, Tsat), built on OFFBEAT's
// IAPWS-IF97 implementation materials/iapws/IF97.H.
#include "waterLiquid.H"
// Churchill-Chu free-convection coefficient (header-only, plain C++)
#include "churchillChu.H"
#include "rohsenow.H"                 // Rohsenow flux, saturation properties
#include "gasChurchillChu.H"          // Churchill-Chu in the Ar-H2O gas (gasMixture.H)
#include "calculatedFvPatchFields.H"   // patch type of hRodFluid
// std::exception: the IF97 functions report out-of-range inputs by an
// exception, caught to stop with a clear message.
#include <stdexcept>

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// "One-shot" warning flags.
// These variables live for the whole run ("static") and are visible only in
// this file (unnamed "namespace { }"). Each one starts at false and is set to
// true the first time its warning is printed, so that every warning appears
// once per run in log.offbeat instead of once per patch and per time step.
namespace
{
    bool warnedEmissivityLiquid = false;  // emissivity > 0 with a liquid
    bool warnedBulkSaturation   = false;  // fluid temperature >= Tsat(p)
    bool warnedWallSaturation   = false;  // max wall temperature > Tsat(p)
    bool warnedTrange           = false;  // T outside IF97 Region 1 (273.15-623.15 K)
    bool warnedRaLaminar        = false;  // Ra > 1e9 with the laminar form
    bool warnedFilmClamped      = false;   // film temperature limited
    bool warnedBetaClipped      = false;   // beta < 0 set to 0
    bool warnedCHF              = false;   // q_NB above the saturated CHF
    bool warnedBulkSat          = false;   // water within 10 K of Tsat
    bool warnedGasClamped       = false;   // gas property temperature limited
    bool warnedCurvRange        = false;   // curvature parameter xi > 5

    // Validity range of IAPWS-IF97 Region 1 in temperature
    // [IAPWS R7-97(2012), Sec. 4]. Liquid temperatures passed to IF97
    // are limited to this range to avoid an exception or, above
    // 623.15 K, a silent switch to the vapour/supercritical regions.
    const scalar TminIF97R1 = 273.15;   // K
    const scalar TmaxIF97R1 = 623.15;   // K
}


// * * * * * * * * * * * * *  Private Member Functions * * * * * * * * * * * * //

void timeDependentLumpedFluidSinkFvPatchScalarField::deriveConstants()
{
    // Molar gas constant R_u = 8.314462618 J/mol/K (exact value of the
    // 2019 SI, CODATA 2018: E. Tiesinga et al., Rev. Mod. Phys. 93
    // (2021) 025010).
    const scalar Ru = 8.314462618;              // J/mol/K
    // Molar masses: argon 39.948 g/mol (IUPAC/CIAAW standard atomic
    // weight), water 18.01528 g/mol (2 H + O, CIAAW).
    const scalar Mar = 0.039948, Mh2o = 0.01801528;   // kg/mol
    // Molar mass of an ideal-gas mixture = mole-fraction-weighted sum
    // of the component molar masses: M_mix = x_H2O M_H2O + x_Ar M_Ar
    // (Y. A. Cengel, M. A. Boles, "Thermodynamics: An Engineering
    // Approach", McGraw-Hill, chapter "Gas mixtures").
    Mmix_ = xH2O_*Mh2o + (1.0 - xH2O_)*Mar;
    // Specific gas constant R_s = R_u / M_mix (same reference).
    Rs_   = Ru/Mmix_;
    // Ideal gas law p V = m R_s T, solved for the mass:
    // m = p0 V / (R_s T0). Constant because the capsule is sealed.
    mGas_ = P0_*Vgas_/(Rs_*Tg0_);                // sealed: constant

    const scalar pi = constant::mathematical::pi;
    // Lateral area of a cylinder of radius r_in and height H: 2 pi r_in H.
    Ac_   = 2.0*pi*rIn_*hgt_;                     // gas <-> crucible area
    // Heat capacity of a hollow cylinder: rho * volume * c_p, with
    // volume = pi (r_out^2 - r_in^2) H.
    mwcw_ = rhoC_*pi*(rOut_*rOut_ - rIn_*rIn_)*hgt_*cpC_;  // crucible heat capacity

    // ---- Liquid mode: density and mass of the sealed water ---------
    // In gas mode these two numbers are not used; they are set to zero.
    rhoL0_ = 0.0;
    mLiq_  = 0.0;
    if (isLiquid_)
    {
        // Pressure at the start of the run (constant value, or table
        // value at the current time). It fixes the mass below.
        const scalar pStart = fluidPressure();

        // The start state must be liquid: T0 below the saturation
        // temperature at p (IF97 Eq. 31). Otherwise the water would be
        // boiling at t = 0, which this model cannot represent.
        bool supercritical = false;
        const scalar Tsat0 =
            waterLiquid::saturationTemperature(pStart, supercritical);
        if (!supercritical && Tg0_ >= Tsat0)
        {
            FatalErrorInFunction
                << "fluid liquid: initialTemperature " << Tg0_
                << " K is not below Tsat(liquid pressure = " << pStart
                << " Pa) = " << Tsat0 << " K (IAPWS-IF97 Eq. 31)."
                << " The start state must be liquid." << nl
                << exit(FatalError);
        }

        // Density at the start state, IF97 Region 1 (rho = 1/v, Eq. 7),
        // then mass m_l = rho0 * V. The mass stays constant afterwards
        // (sealed capsule); the volume of water follows the thermal
        // expansion and does not enter the energy balance.
        try
        {
            rhoL0_ = waterLiquid::density(Tg0_, pStart);
        }
        catch (const std::exception& e)
        {
            FatalErrorInFunction
                << "fluid liquid: IAPWS-IF97 failed at the start state T0 = "
                << Tg0_ << " K, p = " << pStart << " Pa: " << e.what() << nl
                << exit(FatalError);
        }
        mLiq_ = rhoL0_*Vgas_;
    }
}


Foam::scalar timeDependentLumpedFluidSinkFvPatchScalarField::cvGas(const scalar T) const
{
    const scalar Ru = 8.314462618;
    // NIST-JANAF molar cp of water vapour [J/mol/K] at these T [K]
    // M. W. Chase Jr., "NIST-JANAF Thermochemical Tables", 4th ed.,
    // J. Phys. Chem. Ref. Data, Monograph 9 (1998), table H2O (ideal gas).
    static const scalar Tt[16] =
        {300,400,500,600,700,800,900,1000,1100,1200,1300,1400,1500,1600,1800,2000};
    static const scalar cpH2O[16] =
        {33.60,34.26,35.23,36.33,37.50,38.71,39.91,41.12,42.28,
         43.37,44.38,45.31,46.16,46.93,48.28,49.39};

    // Linear interpolation in the table above, clamped at both ends:
    // cp = cp_i + f (cp_{i+1} - cp_i),  f = (T - T_i)/(T_{i+1} - T_i)
    scalar cph2o;
    if (T <= Tt[0])          cph2o = cpH2O[0];
    else if (T >= Tt[15])    cph2o = cpH2O[15];
    else
    {
        label i = 0;
        while (i < 15 && T > Tt[i+1]) i++;
        const scalar f = (T - Tt[i])/(Tt[i+1] - Tt[i]);
        cph2o = cpH2O[i] + f*(cpH2O[i+1] - cpH2O[i]);
    }

    // Monatomic ideal gas: c_v = 3/2 R, hence c_p = 5/2 R
    // (H. B. Callen, "Thermodynamics and an Introduction to
    // Thermostatistics", 2nd ed., Wiley, 1985, Sec. 3.4).
    const scalar cpAr  = 2.5*Ru;                 // argon monatomic, constant
    // Molar cp of an ideal-gas mixture = sum of x_i cp_i
    // (Gibbs-Dalton law; Cengel & Boles, chapter "Gas mixtures").
    const scalar cpmol = xH2O_*cph2o + (1.0 - xH2O_)*cpAr;
    // Mayer relation for an ideal gas, c_p - c_v = R (molar), divided
    // by M to get a mass-specific value (Callen 1985, Sec. 3.4).
    return (cpmol - Ru)/Mmix_;                    // Mayer: cv = (cp - R)/M
}


// ---------------------------------------------------------------------
//  Heat capacity of the fluid node, C_f [J/K]
// ---------------------------------------------------------------------------
// This is the ONLY place where the nature of the fluid enters the energy
// balance.
Foam::scalar timeDependentLumpedFluidSinkFvPatchScalarField::fluidHeatCapacity
(
    const scalar T
) const
{
    if (!isLiquid_)
    {
        // Gas: ideal Ar/H2O mixture
        return mGas_*cvGas(T);
    }

    // Liquid: C_f = m_l * c_p(T, p).
    //   - Closed system (constant mass m_l) with a free surface at an imposed
    //     pressure p. First law [Callen 1985, Sec. 3.9]:
    //   delta Q = dH - V dp = m c_p dT - T V alpha_p dp
    //     (c_p = (dh/dT) at constant p, alpha_p = isobaric expansion
    //     coefficient). The pressure is constant within each phase of the
    //     experiment (before and after the blowdown), so dp = 0 and the
    //     second term vanishes: delta Q = m c_p dT. When a pressure table
    //     (liquidPressureSeries) is given, this term is NOT included: c_p is
    //     simply evaluated at the current p(t).
    //   - c_p from IAPWS-IF97 Region 1, Table 3 of IAPWS R7-97(2012):
    //   c_p = -R tau^2 g_tautau
    //   - T is limited to the IF97 Region 1 range (see TminIF97R1/TmaxIF97R1),
    //     with a one-time warning.
    if ((T < TminIF97R1 || T > TmaxIF97R1) && !warnedTrange)
    {
        warnedTrange = true;   // remember that this warning has been printed
        WarningInFunction
            << "fluid liquid: fluid temperature " << T << " K is outside the"
            << " IAPWS-IF97 Region 1 range [" << TminIF97R1 << ", "
            << TmaxIF97R1 << "] K. Properties are evaluated at the nearest"
            << " limit. (Printed once per run.)" << endl;
    }
    const scalar Tlim = min(max(T, TminIF97R1), TmaxIF97R1);
    const scalar p    = fluidPressure();
    scalar cp = 0.0;
    try
    {
        cp = waterLiquid::liquidCp(Tlim, p);
    }
    catch (const std::exception& e)
    {
        FatalErrorInFunction
            << "fluid liquid: IAPWS-IF97 c_p failed at T = " << Tlim
            << " K, p = " << p << " Pa: " << e.what() << nl
            << exit(FatalError);
    }
    return mLiq_*cp;
}


// ---------------------------------------------------------------------
//  Liquid mode: build the pressure table from its dictionary
// ---------------------------------------------------------------------------
// The sub-dictionary "liquidPressureSeries { values (...); outOfBounds ...;
// interpolationScheme ...; }" is kept as a copy (liquidPressureDict_) so
// that every copy of the BC can rebuild its own table from it. The table is
// OpenFOAM's Function1Types::Table, the same class (and the same syntax) as
// the ...Series entries of timeDependentRadiativeConvectiveSink.
void timeDependentLumpedFluidSinkFvPatchScalarField::buildPressureSeries()
{
    if (liquidPressureDict_.empty())
    {
        liquidPressureSeries_.reset(nullptr);   // no table: constant pressure
        return;
    }
    liquidPressureSeries_.reset
    (
        new Table("liquidPressureSeries", liquidPressureDict_)
    );
}


// ---------------------------------------------------------------------
//  Liquid pressure at the current time [Pa]
// ---------------------------------------------------------------------------
// Table value p(t) if liquidPressureSeries was given (linear interpolation
// between the (time value) pairs, as set by interpolationScheme), otherwise
// the constant liquidPressure. In gas mode: the fill pressure.
Foam::scalar timeDependentLumpedFluidSinkFvPatchScalarField::fluidPressure() const
{
    if (!isLiquid_) return P0_;
    if (liquidPressureSeries_.get())
    {
        return liquidPressureSeries_->value(this->db().time().value());
    }
    return liquidPressure_;
}


// -------------------------------------------------------------------
//  Gamma heating: build the reactor power table from its dictionary
// ---------------------------------------------------------------------------
// Same pattern as buildPressureSeries() (Function1Types::Table, syntax
// values / outOfBounds / interpolationScheme).
void timeDependentLumpedFluidSinkFvPatchScalarField::buildGammaSeries()
{
    if (gammaPowerDict_.empty())
    {
        gammaPowerSeries_.reset(nullptr);
        return;
    }
    gammaPowerSeries_.reset(new Table("reactorPowerSeries", gammaPowerDict_));
}


// -------------------------------------------------------------------
//  Emissivity from the oxide thickness: table eps(S) and field access
// ---------------------------------------------------------------------------
// Same Table class and syntax as emissivitySeries, with the oxide thickness
// S [m] in place of the time.
void timeDependentLumpedFluidSinkFvPatchScalarField::buildEmissivityOxideTable()
{
    if (emisOxDict_.empty())
    {
        emisOxTable_.reset(nullptr);
        return;
    }
    oxideFieldName_ = emisOxDict_.lookupOrDefault<word>("field", "oxideThickness");
    const List<Tuple2<scalar, scalar>> pts
    (
        emisOxDict_.get<List<Tuple2<scalar, scalar>>>("values")
    );
    if (pts.size() < 1)
    {
        FatalErrorInFunction
            << "emissivityOxide on patch " << patch().name()
            << ": 'values' is empty." << exit(FatalError);
    }
    emisOxSig_ = 0;
    forAll(pts, i)
    {
        if (pts[i].second() < 0 || pts[i].second() > 1 || pts[i].first() < 0
         || (i > 0 && pts[i].first() <= pts[i-1].first()))
        {
            FatalErrorInFunction
                << "emissivityOxide on patch " << patch().name()
                << ": point (" << pts[i].first() << " " << pts[i].second()
                << "): need thickness >= 0, strictly increasing, and"
                << " emissivity in [0, 1]." << exit(FatalError);
        }
        emisOxSig_ += pts[i].first() + pts[i].second();
    }
    emisOxTable_.reset(new Table("emissivityOxide", emisOxDict_));
}


const Foam::scalarField&
timeDependentLumpedFluidSinkFvPatchScalarField::oxideOnPatch
(
    const label patchi
) const
{
    const fvMesh& mesh = patch().boundaryMesh().mesh();
    if (!mesh.foundObject<surfaceScalarField>(oxideFieldName_))
    {
        FatalErrorInFunction
            << "emissivityOxide on patch " << patch().name() << ": the field "
            << oxideFieldName_ << " (surfaceScalarField) does not exist. It"
            << " is created by OFFBEAT's corrosion class: set 'corrosion"
            << " constant;' or 'corrosion byPatch;' in constant/solverDict."
            << exit(FatalError);
    }
    return mesh.lookupObject<surfaceScalarField>(oxideFieldName_)
        .boundaryField()[patchi];
}


// -------------------------------------------------------------------
//  TC rings: classification of a face centre c = (x, y, z), axis of the rod
//  along z, radius r = sqrt(x^2 + y^2) (the wedge lies on the x-z plane).
//  The outer face is tested first; a shoulder face has r strictly between
//  rInner and rOuter in the 2D collar, a bare-cladding face has its centre
//  at mid-height of the face, never at zMin or zMax within the tolerance.
// ---------------------------------------------------------------------------
Foam::label timeDependentLumpedFluidSinkFvPatchScalarField::ringFace
(
    const vector& c, label& kind
) const
{
    kind = 0;
    if (!ringOn_) return -1;
    const scalar r = Foam::sqrt(sqr(c.x()) + sqr(c.y()));
    const scalar t = ringTol_;
    forAll(ringName_, k)
    {
        if (mag(r - ringROut_[k]) <= t
         && c.z() >= ringZLo_[k] - t && c.z() <= ringZHi_[k] + t)
        {
            kind = 1;                                 // outer (vertical) face
            return k;
        }
        if (r >= ringRIn_[k] - t && r <= ringROut_[k] + t)
        {
            if (mag(c.z() - ringZLo_[k]) <= t) { kind = 2; return k; }   // lower shoulder
            if (mag(c.z() - ringZHi_[k]) <= t) { kind = 3; return k; }   // upper shoulder
        }
    }
    return -1;
}


// Churchill-Chu length of a ring face: the collar height for the
// outer face; for the shoulders, the collar width (shoulderLength
// width, option 1) or the collar height (height, option 3).
Foam::scalar timeDependentLumpedFluidSinkFvPatchScalarField::ringLength
(
    const label k, const label kind
) const
{
    const scalar height = ringZHi_[k] - ringZLo_[k];
    if (kind == 1) return height;
    return (ringShoulder_ == "width") ? (ringROut_[k] - ringRIn_[k]) : height;
}


// Length used in the Churchill-Chu coefficient of the face with
// centre c: its ring length, or lengthRod outside the rings
// (always lengthRod without ringCorrection).
Foam::scalar timeDependentLumpedFluidSinkFvPatchScalarField::faceLengthCC
(
    const vector& c, label& k, label& kind
) const
{
    k = ringFace(c, kind);
    return (k >= 0) ? ringLength(k, kind) : ccLengthRod_;
}


// Classification of every boundary face, once. Done on the face
// centres of the first call (start of the run, undeformed mesh);
// kept afterwards so that the rings do not depend on a later
// displacement of the faces (thermal expansion of the cladding,
// a few micrometres radially and up to ~0.2 mm axially, larger
// than the tolerance).
void timeDependentLumpedFluidSinkFvPatchScalarField::buildRingCache()
{
    if (!ringOn_ || ringCached_) return;
    const fvMesh& mesh = patch().boundaryMesh().mesh();
    ringIdxCache_.setSize(mesh.boundary().size());
    ringKindCache_.setSize(mesh.boundary().size());
    forAll(mesh.boundary(), patchi)
    {
        const vectorField& Cfp = mesh.boundary()[patchi].Cf();
        labelList& idx  = ringIdxCache_[patchi];
        labelList& kind = ringKindCache_[patchi];
        idx.setSize(Cfp.size(), -1);
        kind.setSize(Cfp.size(), 0);
        forAll(Cfp, i)
        {
            idx[i] = ringFace(Cfp[i], kind[i]);
        }
    }
    ringCached_ = true;
}


// Length of face i of patch patchi (cached classification).
Foam::scalar timeDependentLumpedFluidSinkFvPatchScalarField::faceLengthAt
(
    const label patchi, const label i, const vector& c, label& k, label& kind
) const
{
    if (!ringCached_
     || patchi >= ringIdxCache_.size() || i >= ringIdxCache_[patchi].size())
    {
        return faceLengthCC(c, k, kind);
    }
    k    = ringIdxCache_[patchi][i];
    kind = ringKindCache_[patchi][i];
    return (k >= 0) ? ringLength(k, kind) : ccLengthRod_;
}


// ------------------------------------------------------------------
//  Time tables of the convective coefficients
// ---------------------------------------------------------------------------
// Same pattern as buildPressureSeries(): every copy of the BC rebuilds its
// own tables from the stored sub-dictionaries. The Table class and the
// syntax (values, outOfBounds, interpolationScheme) are those of the
// ...Series entries of OFFBEAT's timeDependentRadiativeConvectiveSink.
void timeDependentLumpedFluidSinkFvPatchScalarField::buildHTCSeries()
{
    if (hRodDict_.empty())
    {
        hRodSeries_.reset(nullptr);          // h_r constant
    }
    else
    {
        hRodSeries_.reset(new Table("hConvRodFluidSeries", hRodDict_));
    }

    if (hCruDict_.empty())
    {
        hCruSeries_.reset(nullptr);          // h_c constant
    }
    else
    {
        hCruSeries_.reset(new Table("hConvFluidWallSeries", hCruDict_));
    }
}


// -----------------------------------------------------------------
//  Time table of the emissivity
// ---------------------------------------------------------------------------
// Same pattern as buildHTCSeries(). The emissivity of a surface lies between
// 0 and 1 by definition (ratio of the emitted power to that of a black body
// at the same temperature) [Incropera et al. 2007, Sec. 12.4]; every table
// point (and the constant) is checked, and the run stops otherwise. Between
// two points in [0, 1] the linear interpolation stays in [0, 1], and the
// clamp keeps the end values outside the table.
void timeDependentLumpedFluidSinkFvPatchScalarField::buildEmissivitySeries()
{
    if (emis_ < 0 || emis_ > 1)
    {
        FatalErrorInFunction
            << "emissivity " << emis_ << " on patch " << patch().name()
            << " is outside [0, 1]." << exit(FatalError);
    }

    if (emisDict_.empty())
    {
        emisSeries_.reset(nullptr);          // emissivity constant
        return;
    }

    const List<Tuple2<scalar, scalar>> pts
    (
        emisDict_.get<List<Tuple2<scalar, scalar>>>("values")
    );
    forAll(pts, i)
    {
        if (pts[i].second() < 0 || pts[i].second() > 1)
        {
            FatalErrorInFunction
                << "emissivitySeries on patch " << patch().name()
                << ": value " << pts[i].second() << " at t = "
                << pts[i].first() << " s is outside [0, 1]."
                << exit(FatalError);
        }
    }

    emisSeries_.reset(new Table("emissivitySeries", emisDict_));
}


// Current time in user units. For the usual (non-engine) time,
// timeToUserTime returns the time
// value unchanged.
Foam::scalar timeDependentLumpedFluidSinkFvPatchScalarField::userTime() const
{
    return patch().boundaryMesh().mesh().time().timeToUserTime
    (
        this->db().time().value()
    );
}


// h_r and h_c at user time t: table value if a table is given,
// otherwise the constant. Public (see the .H) so that the
// shared-mode check below can ask another patch for its values.
Foam::scalar timeDependentLumpedFluidSinkFvPatchScalarField::hRodFluidAt
(
    const scalar t
) const
{
    return hRodSeries_.get() ? hRodSeries_->value(t) : hRod_;
}


Foam::scalar timeDependentLumpedFluidSinkFvPatchScalarField::hFluidWallAt
(
    const scalar t
) const
{
    return hCruSeries_.get() ? hCruSeries_->value(t) : hCru_;
}


// Emissivity at user time t: table value if a table is given,
// otherwise the constant.
Foam::scalar timeDependentLumpedFluidSinkFvPatchScalarField::emissivityAt
(
    const scalar t
) const
{
    return emisSeries_.get() ? emisSeries_->value(t) : emis_;
}


// Set the coefficients used at this time step. Called at the start
// of updateCoeffs(), before the lumped step, so that the lumped
// step (integrateStep) and the face Robin condition (H_) both use
// h(t) at the END of the step, as required by the implicit Euler
// scheme (Ferziger, Peric, Street 2020, Ch. 6).
void timeDependentLumpedFluidSinkFvPatchScalarField::updateHTC()
{
    const scalar t = userTime();
    // A coefficient given by the correlation is set once per time
    // step in updateCoeffs(), not from the inputs.
    if (!hRodCC_) hRodNow_ = hRodFluidAt(t);
    if (!hCruCC_) hCruNow_ = hFluidWallAt(t);
    // with emissivityOxide, emisNow_ is the area mean set by aggregate()
    if (!emisOxOn_) emisNow_ = emissivityAt(t);   // same time, same rule
}


// ------------------------------------------------------------------
//  Churchill-Chu helpers
// ---------------------------------------------------------------------------
Foam::scalar timeDependentLumpedFluidSinkFvPatchScalarField::TsatNow() const
{
    bool supercritical = false;
    return waterLiquid::saturationTemperature(fluidPressure(), supercritical);
}


// h between a wall at Tw and the water at Tf, length L [W/m2/K]; see
// churchillChu.H for the equations and the sources. The one-shot warnings
// are issued here.
// Gas mode: the same correlation with the properties of the Ar-H2O
// gas at the sealed-capsule pressure (gasChurchillChu.H). rodFace:
// the face is a cladding face, so the optional curvature factor of
// a slender vertical cylinder applies (never to the crucible wall).
Foam::scalar timeDependentLumpedFluidSinkFvPatchScalarField::ccH
(
    const scalar Tw, const scalar Tf, const scalar L, scalar& Ra,
    const bool rodFace
) const
{
    const bool laminar = (ccForm_ == "laminar");
    const scalar D = (rodFace && ccCurv_ == "cebeci") ? ccDiam_ : -1.0;

    // ---- gas -------------------------------------------------------
    if (!isLiquid_)
    {
        const gasChurchillChu::Result g = gasChurchillChu::coefficient
        (
            Tw, Tf, gasPressure(), xH2O_, L, laminar, ccProps_ == "film", D
        );
        Ra = g.Ra;
        if (g.prop.clamped && !warnedGasClamped)
        {
            warnedGasClamped = true;
            WarningInFunction
                << "Churchill-Chu (gas): property temperature limited to "
                << g.prop.T << " K (range " << gasMixture::Tlow << " - "
                << gasMixture::Thigh << " K, gasMixture.H) at t = "
                << this->db().time().value() << " s (T_wall = " << Tw
                << " K, T_gas = " << Tf << " K). (Printed once per run.)" << endl;
        }
        if (g.xi > 5 && !warnedCurvRange)
        {
            warnedCurvRange = true;
            WarningInFunction
                << "Churchill-Chu curvature factor: xi = " << g.xi << " > 5"
                << " (range of the Cebeci/Popiel fit) at t = "
                << this->db().time().value() << " s, L = " << L << " m."
                << " (Printed once per run.)" << endl;
        }
        return g.h;
    }

    // ---- liquid (unchanged) -----------------------------------------------------
    churchillChu::Result r{};   // value-initialised (all members 0, false)
    try
    {
        r = churchillChu::coefficient
        (
            Tw, Tf, fluidPressure(), TsatNow(), L, laminar, ccProps_ == "film"
        );
    }
    catch (const std::exception& e)
    {
        FatalErrorInFunction
            << "IAPWS-IF97 failed in the Churchill-Chu coefficient on patch "
            << patch().name() << " (T_wall = " << Tw << " K, T_fluid = " << Tf
            << " K, p = " << fluidPressure() << " Pa): " << e.what()
            << exit(FatalError);
    }
    Ra = r.Ra;
    if (r.prop.filmClamped && !warnedFilmClamped)
    {
        warnedFilmClamped = true;
        WarningInFunction
            << "Churchill-Chu: film temperature limited to " << r.prop.Tfilm
            << " K (single-phase liquid range: IF97 Region 1 and below"
            << " Tsat(p) = " << TsatNow() << " K) at t = "
            << this->db().time().value() << " s (T_wall = " << Tw
            << " K, T_fluid = " << Tf << " K). (Printed once per run.)" << endl;
    }
    if (r.prop.betaClipped && !warnedBetaClipped)
    {
        warnedBetaClipped = true;
        WarningInFunction
            << "Churchill-Chu: beta < 0 at the film temperature " << r.prop.Tfilm
            << " K (water below about 4 degC), set to 0 (no buoyancy)."
            << " (Printed once per run.)" << endl;
    }
    // optional curvature factor on the cladding faces, liquid too
    // (gasChurchillChu.H: Cebeci 1974 / Popiel 2008, Gr = Ra / Pr)
    if (D > 0)
    {
        scalar xi = 0;
        const scalar f = gasChurchillChu::cebeciFactor(r.Ra/r.prop.Pr, L, D, xi);
        if (xi > 5 && !warnedCurvRange)
        {
            warnedCurvRange = true;
            WarningInFunction
                << "Churchill-Chu curvature factor: xi = " << xi << " > 5"
                << " (range of the Cebeci/Popiel fit) at t = "
                << this->db().time().value() << " s, L = " << L << " m."
                << " (Printed once per run.)" << endl;
        }
        return r.h*f;
    }
    return r.h;
}


// Gas pressure of the sealed capsule at the current gas temperature,
// ideal gas with the constant mass of deriveConstants():
//     p = m_gas R_s T_f / V    [Pa]
// (equal to fillPressure at T_f = initialTemperature).
Foam::scalar timeDependentLumpedFluidSinkFvPatchScalarField::gasPressure() const
{
    return mGas_*Rs_*Tg_/Vgas_;
}


// Pressure used by the correlation: imposed liquid pressure p(t), or
// the sealed-gas pressure.
Foam::scalar timeDependentLumpedFluidSinkFvPatchScalarField::ccPressure() const
{
    return isLiquid_ ? fluidPressure() : gasPressure();
}


// Per-face h_r of this patch from its current face temperatures and the
// current water temperature (no lumped step involved).
void timeDependentLumpedFluidSinkFvPatchScalarField::computeOwnFaceH()
{
    const scalarField& Tb = *this;
    scalar Ra = 0;
    rohsenow::SatProperties S;
    if (boilingNB_) S = satNow();
    buildRingCache();   // once
    forAll(Tb, i)
    {
        // own Churchill-Chu length on the ring faces, then hFactor
        label kR = -1, kindR = 0;
        const scalar Lf = faceLengthAt(patch().index(), i, patch().Cf()[i], kR, kindR);
        hRodFace_[i] = ccH(Tb[i], Tg_, Lf, Ra, true);   // rod face
        if (kR >= 0)
        {
            hRodFace_[i] *= ringHFactor_;
        }
        TbForH_[i]   = Tb[i];
        if (boilingNB_)   // same choice as aggregateCC
        {
            bool nb = false;
            faceNB(Tb[i], Tg_, hRodFace_[i], S, nb, qNBFace_[i], HFace_[i],
                   T0Face_[i], hOutFace_[i]);
            nbFace_[i] = nb ? 1.0 : 0.0;
        }
    }
    TfForH_ = Tg_;
    pForH_  = ccPressure();   // (= fluidPressure() in liquid mode)
    hRodFaceSet_ = true;
}


// ------------------------------------------------------------------
//  Output field hRodFluid
// ---------------------------------------------------------------------------
// Name of the field, fixed (documented in the .H).
static Foam::word hRodFluidFieldName()
{
    return Foam::word("hRodFluid");
}

// Create hRodFluid once in the mesh registry: NO_READ (recomputed, not read
// at a restart), AUTO_WRITE (written with the time directories like T),
// value 0 everywhere, unit W/m2/K = kg s^-3 K^-1, patch type "calculated".
void timeDependentLumpedFluidSinkFvPatchScalarField::createHField() const
{
    const fvMesh& mesh = patch().boundaryMesh().mesh();
    if (mesh.foundObject<volScalarField>(hRodFluidFieldName()))
    {
        return;
    }
    volScalarField* fPtr = new volScalarField
    (
        IOobject
        (
            hRodFluidFieldName(),
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar("zero", dimensionSet(1, 0, -3, -1, 0, 0, 0), 0.0),
        calculatedFvPatchScalarField::typeName
    );
    fPtr->store();
    // regime field (0 free convection, 1 nucleate boiling), created
    // together with hRodFluid when the boiling model is on
    if (boilingNB_ && !mesh.foundObject<volScalarField>("rodFluidRegime"))
    {
        volScalarField* rPtr = new volScalarField
        (
            IOobject
            (
                "rodFluidRegime", mesh.time().timeName(), mesh,
                IOobject::NO_READ, IOobject::AUTO_WRITE
            ),
            mesh,
            dimensionedScalar("zero", dimless, 0.0),
            calculatedFvPatchScalarField::typeName
        );
        rPtr->store();
    }
    Info<< "timeDependentLumpedFluidSink: output field " << hRodFluidFieldName()
        << " created (h_r used on the sink faces [W/m2/K], written with the"
        << " time directories)" << endl;
}

// Copy H_ into the values of hRodFluid on this patch (any BC instance, as
// soon as the field exists). Only the output field is changed, hence const;
// the registry hands out a const reference, cast away here as OpenFOAM's
// own lookupObjectRef does.
void timeDependentLumpedFluidSinkFvPatchScalarField::updateHField() const
{
    const fvMesh& mesh = patch().boundaryMesh().mesh();
    if (!mesh.foundObject<volScalarField>(hRodFluidFieldName()))
    {
        return;
    }
    volScalarField& hF = const_cast<volScalarField&>
    (
        mesh.lookupObject<volScalarField>(hRodFluidFieldName())
    );
    // "==" forces the assignment on a calculated patch field
    // with boiling, the effective h = q/(T_w - T_f) (H_ is then the
    // linearisation slope on the boiling faces, not a heat-transfer
    // coefficient to the water)
    if (boilingNB_)
    {
        hF.boundaryFieldRef()[patch().index()] == hOutFace_;
    }
    else
    {
        hF.boundaryFieldRef()[patch().index()] == H_;
    }
    // regime field, if it exists
    if (mesh.foundObject<volScalarField>("rodFluidRegime"))
    {
        volScalarField& rF = const_cast<volScalarField&>
        (
            mesh.lookupObject<volScalarField>("rodFluidRegime")
        );
        if (boilingNB_)
        {
            rF.boundaryFieldRef()[patch().index()] == nbFace_;
        }
        else
        {
            rF.boundaryFieldRef()[patch().index()] == scalarField(size(), 0.0);
        }
    }
}


// ------------------------------------------------------------------
//  Nucleate boiling, per face
// ---------------------------------------------------------------------------
rohsenow::SatProperties timeDependentLumpedFluidSinkFvPatchScalarField::satNow() const
{
    try
    {
        return rohsenow::satProperties(fluidPressure());
    }
    catch (const std::exception& e)
    {
        FatalErrorInFunction
            << "IAPWS-IF97 failed in the saturation properties on patch "
            << patch().name() << " (p = " << fluidPressure() << " Pa): "
            << e.what() << exit(FatalError);
    }
    return rohsenow::SatProperties();
}

// Free convection or nucleate boiling on one face (see the .H):
//   q_SP = hCC (Tw - Tf),  q_NB = Rohsenow(Tw - Tsat)
//   boiling if q_NB > q_SP and Tw > Tf:
//     Robin  q = q_NB + h_t (T_b - Tw),  h_t = 3 q_NB/(Tw - Tsat),
//     i.e.   H = h_t, T0 = Tw - q_NB/h_t;  effective h = q_NB/(Tw - Tf)
//   otherwise: H = hCC, T0 = Tf (set by the caller), effective h = hCC.
void timeDependentLumpedFluidSinkFvPatchScalarField::faceNB
(
    const scalar Tw, const scalar Tf, const scalar hCC,
    const rohsenow::SatProperties& S,
    bool& nb, scalar& qnb, scalar& Hr, scalar& T0r, scalar& hOut
) const
{
    qnb = rohsenow::qNB(Tw, S, Csf_);
    const scalar qsp = hCC*(Tw - Tf);
    nb = (qnb > qsp && Tw > Tf);
    if (nb)
    {
        Hr   = 3.0*qnb/(Tw - S.Tsat);            // h_t = d q_NB / d T_w
        T0r  = Tw - qnb/Hr;                      // T_ref = T_w - q_NB/h_t
        hOut = qnb/(Tw - Tf);                    // effective h, output only
    }
    else
    {
        Hr   = hCC;
        T0r  = Tf;
        hOut = hCC;
    }
}


// Signature of the models, compared between the patches of a shared group.
Foam::word timeDependentLumpedFluidSinkFvPatchScalarField::modelSignature() const
{
    // sum of the ring geometry, part of the signature
    scalar ringGeom = 0;
    forAll(ringName_, k)
    {
        ringGeom += ringRIn_[k] + ringROut_[k] + ringZLo_[k] + ringZHi_[k];
    }
    return word
    (
        hRodModel_ + "_" + hCruModel_ + "_" + ccForm_ + "_" + ccProps_ + "_"
      + Foam::name(ccLengthRod_) + "_" + Foam::name(ccLengthWall_)
      + (ccCurv_ != "none" ? word("_" + ccCurv_ + "_" + Foam::name(ccDiam_)) : word(""))
      + "_" + boilingModel_ + "_" + Foam::name(Csf_)
      + (gammaOn_ ? word("_gamma_" + Foam::name(pcfFluid_)) : word(""))
      + (emisOxOn_ ? word("_epsOx_" + oxideFieldName_ + "_" + Foam::name(emisOxSig_)) : word(""))
      + (ringOn_ ? word("_ring_" + Foam::name(ringHFactor_) + "_" + ringShoulder_
                        + "_" + Foam::name(ringName_.size()) + "_"
                        + Foam::name(ringGeom))
                 : word(""))
    );
}


// Shared mode: all the patches of the group integrate the SAME
// lumped nodes, each patch with its own copy of the inputs. If two
// patches had different h tables, their copies of the nodes would
// silently drift apart. This check compares, at the current time,
// the h_r and h_c of every patch of the group with those of this
// patch and stops the run if they differ. The patches are selected
// exactly as in aggregate(). A patch whose BC is a timeSequence
// wrapper is checked through its active stage.
void timeDependentLumpedFluidSinkFvPatchScalarField::checkSharedHTC() const
{
    if (gasScope_ == "local") return;

    const fvMesh& mesh = patch().boundaryMesh().mesh();
    const volScalarField& T =
        mesh.lookupObject<volScalarField>(this->internalField().name());
    const scalar t    = userTime();
    const scalar hr   = hRodFluidAt(t);
    const scalar hc   = hFluidWallAt(t);
    const scalar ep   = emissivityAt(t);

    forAll(mesh.boundary(), patchi)
    {
        const fvPatchScalarField& pf = T.boundaryField()[patchi];

        bool use = false;
        if (!sinkPatches_.empty())
        {
            const word& pname = mesh.boundary()[patchi].name();
            forAll(sinkPatches_, k)
            {
                if (sinkPatches_[k].match(pname)) { use = true; break; }
            }
        }
        else
        {
            use = (pf.type() == typeName);
        }
        if (!use) continue;

        // The BC of this class on that patch: direct, or the active stage
        // of a timeSequence wrapper. nullptr if there is none.
        const timeDependentLumpedFluidSinkFvPatchScalarField* other = nullptr;
        if (isA<timeDependentLumpedFluidSinkFvPatchScalarField>(pf))
        {
            other =
                &refCast<const timeDependentLumpedFluidSinkFvPatchScalarField>(pf);
        }
        // timeSequence wrapper: its active stage
        else if (isA<timeSequenceFvPatchScalarField>(pf))
        {
            const timeSequenceFvPatchScalarField& ts =
                refCast<const timeSequenceFvPatchScalarField>(pf);
            const fvPatchScalarField* child = ts.stagePtr(ts.activeIndex());
            if (child && isA<timeDependentLumpedFluidSinkFvPatchScalarField>(*child))
            {
                other = &refCast<const timeDependentLumpedFluidSinkFvPatchScalarField>
                (
                    *child
                );
            }
        }
        if (!other) continue;

        if (other->hRodFluidAt(t) != hr || other->hFluidWallAt(t) != hc)
        {
            FatalErrorInFunction
                << "gasScope shared: patch " << mesh.boundary()[patchi].name()
                << " has h_r = " << other->hRodFluidAt(t) << ", h_c = "
                << other->hFluidWallAt(t) << " W/m2/K at t = " << t
                << " s, but patch " << patch().name() << " has h_r = " << hr
                << ", h_c = " << hc << ". All the patches of a shared group"
                << " must have the same hConvRodFluid[Series] and"
                << " hConvFluidWall[Series]." << nl << exit(FatalError);
        }
        // Same h models on every patch of the group
        if (other->modelSignature() != modelSignature())
        {
            FatalErrorInFunction
                << "gasScope shared: patch " << mesh.boundary()[patchi].name()
                << " has h models " << other->modelSignature()
                << " but patch " << patch().name() << " has "
                << modelSignature() << ". All the patches of a shared group"
                << " must have the same hConvRodFluidModel, hConvFluidWallModel"
                << " and churchillChu settings." << nl << exit(FatalError);
        }
        // The radiation of the crucible node uses the emissivity:
        // different values on two patches of a shared group would
        // also make their copies of the nodes drift apart.
        if (other->emissivityAt(t) != ep)
        {
            FatalErrorInFunction
                << "gasScope shared: patch " << mesh.boundary()[patchi].name()
                << " has emissivity " << other->emissivityAt(t) << " at t = "
                << t << " s, but patch " << patch().name() << " has " << ep
                << ". All the patches of a shared group must have the same"
                << " emissivity[Series]." << nl << exit(FatalError);
        }
    }
}


// ---------------------------------------------------------------------
//  Liquid mode: saturation diagnostics (information only)
// ---------------------------------------------------------------------------
// Two indicators, inspired by OFFBEAT's coolantChannel BC, which compares
// temperatures with IF97::Tsat97(p):
//   1. bulk  : fluid temperature Tg_ >= Tsat(p). For pure water at a known
//        pressure this is equivalent to a thermodynamic quality
//        x = (h - h_l,sat)/(h_v,sat - h_l,sat) >= 0, because the
//        enthalpy increases with temperature at fixed pressure.
//   2. wall  : maximum cladding surface temperature > Tsat(p): the necessary
//        (not sufficient) condition for nucleate boiling at the wall.
// Tsat(p) is IF97 Eq. (31). Above the critical pressure (22.064 MPa) no
// liquid/vapour transition exists and no warning is issued.
void timeDependentLumpedFluidSinkFvPatchScalarField::checkSaturation
(
    const scalar TwallMax
) const
{
    const scalar p = fluidPressure();   // imposed pressure at this time
    bool supercritical = false;
    const scalar Tsat =
        waterLiquid::saturationTemperature(p, supercritical);
    if (supercritical) return;

    if (Tg_ >= Tsat && !warnedBulkSaturation)
    {
        warnedBulkSaturation = true;
        WarningInFunction
            << "fluid liquid: fluid temperature " << Tg_ << " K reached"
            << " Tsat(p = " << p << " Pa) = " << Tsat << " K at t = "
            << this->db().time().value() << " s. Results beyond this point"
            << " are outside the validity of this BC."
            << " (Printed once per run.)" << endl;
    }
    if (TwallMax > Tsat && !warnedWallSaturation)
    {
        warnedWallSaturation = true;
        WarningInFunction
            << "fluid liquid: maximum wall temperature " << TwallMax
            << " K exceeds Tsat(p = " << p << " Pa) = " << Tsat
            << " K at t = " << this->db().time().value() << " s. Boiling may"
            << " start at the wall."
            << " (Printed once per run.)" << endl;
    }
}


// ---------------------------------------------------------------------
//  Saturation temperature at the current liquid pressure (for output)
// ---------------------------------------------------------------------------
// Tsat(p), IAPWS-IF97 Eq. (31). -1 is returned when it is not defined:
// gas mode (no liquid pressure is tracked) or p above the critical pressure.
Foam::scalar timeDependentLumpedFluidSinkFvPatchScalarField::saturationTemperature() const
{
    if (!isLiquid_) return -1.0;
    bool supercritical = false;
    const scalar Tsat =
        waterLiquid::saturationTemperature(fluidPressure(), supercritical);
    return supercritical ? -1.0 : Tsat;
}


// Not const: also records firstSinkPatch_.
void timeDependentLumpedFluidSinkFvPatchScalarField::aggregate
(
    scalar& Ar, scalar& Trod, scalar& Trod4, scalar& TrodMax
)
{
    const fvMesh& mesh = patch().boundaryMesh().mesh();
    const volScalarField& T =
        mesh.lookupObject<volScalarField>(this->internalField().name());

    scalar sA = 0.0, sAT = 0.0, sAT4 = 0.0;
    // sum eps_i a_i, sum eps_i a_i T_i^4, sum S_i a_i, extremes
    scalar sEA = 0.0, sEAT4 = 0.0, sSA = 0.0;
    scalar eMin = GREAT, eMax = -GREAT, sMax = 0.0;
    // Running maximum of the face temperatures
    scalar sTmax = -GREAT;
    // -1 means "no patch found yet".
    firstSinkPatch_ = -1;

    // Loop over every boundary patch of the mesh and keep those
    // that belong to the sink (decided by "use" below).
    forAll(mesh.boundary(), patchi)
    {
        const fvPatchScalarField& pf = T.boundaryField()[patchi];

        bool use = false;
        if (gasScope_ == "local")
        {
            use = (patchi == patch().index());
        }
        else if (!sinkPatches_.empty())          // "shared" by patch name
        {
            const word& pname = mesh.boundary()[patchi].name();
            forAll(sinkPatches_, k)
            {
                if (sinkPatches_[k].match(pname)) { use = true; break; }
            }
        }
        else                                     // "shared" by BC type
        {
            use = (pf.type() == typeName);
        }
        if (!use) continue;

        // Remember the first patch of the group (patches are visited in
        // increasing index order, so the first one found is the lowest).
        if (firstSinkPatch_ < 0) firstSinkPatch_ = patchi;

        const scalarField& Tp  = pf;
        const scalarField& mSf = mesh.boundary()[patchi].magSf();
        forAll(Tp, i)
        {
            const scalar a = mSf[i];
            // Area-weighted averages:  <T> = sum(a_i T_i)/sum(a_i),
            // <T^4> = sum(a_i T_i^4)/sum(a_i).
            sA   += a;
            sAT  += a*Tp[i];
            sAT4 += a*Tp[i]*Tp[i]*Tp[i]*Tp[i];
            sTmax = max(sTmax, Tp[i]);   // largest face temperature
        }
        // emissivity of every face from its oxide thickness
        if (emisOxOn_)
        {
            const scalarField& Sp = oxideOnPatch(patchi);
            forAll(Tp, i)
            {
                const scalar a = mSf[i];
                const scalar e = emissivityOfOxide(Sp[i]);
                sEA   += e*a;
                sEAT4 += e*a*Tp[i]*Tp[i]*Tp[i]*Tp[i];
                sSA   += Sp[i]*a;
                eMin = min(eMin, e);
                eMax = max(eMax, e);
                sMax = max(sMax, Sp[i]);
            }
        }
    }

    // Totals over all processors (parallel run).
    reduce(sA,   sumOp<scalar>());
    reduce(sAT,  sumOp<scalar>());
    reduce(sAT4, sumOp<scalar>());
    reduce(sTmax, maxOp<scalar>());   // global maximum over processors

    const scalar sAsafe = max(sA, VSMALL);
    Trod  = sAT/sAsafe;
    Trod4 = sAT4/sAsafe;
    Ar    = sA*wedge_;                            // scale wedge slice -> full circle
    TrodMax = sTmax;

    // sums for the radiation of the lumped step (full circle) and
    // diagnostics; emisNow_ = area-weighted mean emissivity (log,
    // lumpedFluidSinkState)
    if (emisOxOn_)
    {
        reduce(sEA,   sumOp<scalar>());
        reduce(sEAT4, sumOp<scalar>());
        reduce(sSA,   sumOp<scalar>());
        reduce(eMin,  minOp<scalar>());
        reduce(eMax,  maxOp<scalar>());
        reduce(sMax,  maxOp<scalar>());
        EA_   = sEA*wedge_;
        EAT4_ = sEAT4*wedge_;
        emisNow_   = sEA/sAsafe;
        emisOxMin_ = eMin;
        emisOxMax_ = eMax;
        oxMean_    = sSA/sAsafe;
        oxMax_     = sMax;
    }
}


// ------------------------------------------------------------------
//  Per-face Churchill-Chu h_r over the sink group
// ---------------------------------------------------------------------------
// Same selection of patches as aggregate(). For every face i of the group:
//     h_i = h_CC(T_b,i, T_f)                (churchillChu.H)
//     HRA  = wedge * sum_i h_i a_i          rod-fluid conductance [W/K]
//     HRAT = wedge * sum_i h_i a_i T_b,i    [W]
// so that the heat given to the water, HRA (<T>_h - T_f) = HRAT - HRA T_f,
// is exactly sum_i h_i A_i (T_b,i - T_f), the heat leaving the faces with the
// same h_i. The faces of THIS patch keep their h_i in hRodFace_ (used in the
// Robin condition) and the inputs in TbForH_, TfForH_, pForH_.
// T_f is the water temperature at the start of the step (Tg_ before the
// lumped step). The h values are computed from each patch's own face
// temperatures with the same function and the same inputs, so every patch
// of a shared group obtains the same sums.
void timeDependentLumpedFluidSinkFvPatchScalarField::aggregateCC
(
    scalar& HRA, scalar& HRAT
)
{
    const fvMesh& mesh = patch().boundaryMesh().mesh();
    const volScalarField& T =
        mesh.lookupObject<volScalarField>(this->internalField().name());

    scalar sHA = 0.0, sHAT = 0.0, sA = 0.0;
    scalar RaMin = GREAT, RaMax = -GREAT, hMin = GREAT, hMax = -GREAT;
    label nAbove = 0;
    // boiling faces: sum of q_NB A, effective h, count, max q_NB
    scalar sQNB = 0.0, sHout = 0.0, qMax = 0.0;
    label nNB = 0;
    label nRing = 0;   // ring faces of the group
    labelList nOut(ringName_.size(), 0), nLow(ringName_.size(), 0), nUp(ringName_.size(), 0);
    buildRingCache();   // once
    rohsenow::SatProperties S;
    if (boilingNB_) S = satNow();

    forAll(mesh.boundary(), patchi)
    {
        const fvPatchScalarField& pf = T.boundaryField()[patchi];

        bool use = false;
        if (gasScope_ == "local")
        {
            use = (patchi == patch().index());
        }
        else if (!sinkPatches_.empty())
        {
            const word& pname = mesh.boundary()[patchi].name();
            forAll(sinkPatches_, k)
            {
                if (sinkPatches_[k].match(pname)) { use = true; break; }
            }
        }
        else
        {
            use = (pf.type() == typeName);
        }
        if (!use) continue;

        const bool own = (patchi == patch().index());
        const scalarField& Tp  = pf;
        const scalarField& mSf = mesh.boundary()[patchi].magSf();
        const vectorField& Cfp = mesh.boundary()[patchi].Cf();
        forAll(Tp, i)
        {
            scalar Ra = 0;
            // own Churchill-Chu length on the ring faces, then hFactor
            label kR = -1, kindR = 0;
            const scalar Lf = faceLengthAt(patchi, i, Cfp[i], kR, kindR);
            scalar h = ccH(Tp[i], Tg_, Lf, Ra, true);   // rod face
            if (kR >= 0)
            {
                h *= ringHFactor_;
                ++nRing;
                if (kindR == 1) ++nOut[kR];
                else if (kindR == 2) ++nLow[kR];
                else ++nUp[kR];
            }
            const scalar a = mSf[i];
            sA   += a;
            // free-convection face: implicit in T_f;
            // boiling face: q_NB A goes to the water as a source
            if (boilingNB_)
            {
                bool nb = false; scalar qnb = 0, Hr = 0, T0r = 0, hOut = 0;
                faceNB(Tp[i], Tg_, h, S, nb, qnb, Hr, T0r, hOut);
                if (nb)
                {
                    sQNB += qnb*a;
                    ++nNB;
                    qMax = max(qMax, qnb);
                }
                else
                {
                    sHA  += h*a;
                    sHAT += h*a*Tp[i];
                }
                sHout += hOut*a;
                if (own)
                {
                    nbFace_[i]   = nb ? 1.0 : 0.0;
                    qNBFace_[i]  = qnb;
                    HFace_[i]    = Hr;
                    T0Face_[i]   = T0r;
                    hOutFace_[i] = hOut;
                }
            }
            else
            {
                sHA  += h*a;
                sHAT += h*a*Tp[i];
            }
            RaMin = min(RaMin, Ra);  RaMax = max(RaMax, Ra);
            hMin  = min(hMin, h);    hMax  = max(hMax, h);
            if (Ra > 1e9) ++nAbove;
            if (own)
            {
                hRodFace_[i] = h;
                TbForH_[i]   = Tp[i];
            }
        }
    }

    reduce(sA,   sumOp<scalar>());
    reduce(sHA,  sumOp<scalar>());
    reduce(sHAT, sumOp<scalar>());
    reduce(RaMin, minOp<scalar>());  reduce(RaMax, maxOp<scalar>());
    reduce(hMin,  minOp<scalar>());  reduce(hMax,  maxOp<scalar>());
    reduce(nAbove, sumOp<label>());

    reduce(sQNB, sumOp<scalar>());
    reduce(sHout, sumOp<scalar>());
    reduce(nNB, sumOp<label>());
    reduce(qMax, maxOp<scalar>());
    reduce(nRing, sumOp<label>());
    nRingFaces_ = nRing;
    // faces per ring and kind over the group (same order of the
    // reductions on every processor); a declared ring without an
    // outer face or without one of its shoulders is an input error.
    forAll(ringName_, k)
    {
        reduce(nOut[k], sumOp<label>());
        reduce(nLow[k], sumOp<label>());
        reduce(nUp[k],  sumOp<label>());
        if (nOut[k] == 0 || nLow[k] == 0 || nUp[k] == 0)
        {
            FatalErrorInFunction
                << "ringCorrection: ring " << ringName_[k] << " (rInner "
                << ringRIn_[k] << ", rOuter " << ringROut_[k] << ", zMin "
                << ringZLo_[k] << ", zMax " << ringZHi_[k] << " m) has "
                << nOut[k] << " outer, " << nLow[k] << " lower-shoulder and "
                << nUp[k] << " upper-shoulder faces in the sink patches"
                << " (tolerance " << ringTol_ << " m): every kind must be"
                << " found. Check the radii and heights against the mesh."
                << exit(FatalError);
        }
    }
    ringNOuter_ = nOut;
    ringNLow_   = nLow;
    ringNUp_    = nUp;

    HRA  = sHA*wedge_;                            // wedge slice -> full circle
    // HRAT = wedge (sum_conv h_i A_i T_i + sum_boil q_NB,i A_i):
    // the water receives the free-convection heat implicitly in
    // T_f and the boiling heat as a source (sQNB = 0 without boiling)
    HRAT = (sHAT + sQNB)*wedge_;
    // area-weighted mean effective h_r (output; equal to the former value
    // when no face boils)
    hRodNow_ = (boilingNB_ ? sHout : sHA)/max(sA, VSMALL);
    if (boilingNB_)
    {
        nFacesNB_ = nNB;
        qNBMax_   = qMax;
        qCHFsat_  = rohsenow::qCHFsat(S);
        if (qMax > qCHFsat_ && !warnedCHF)
        {
            warnedCHF = true;
            WarningInFunction
                << "Rohsenow: q_NB up to " << qMax << " W/m2 exceeds the saturated"
                << " critical heat flux " << qCHFsat_ << " W/m2 (Zuber-Lienhard,"
                << " Incropera Eq. 10.7) at t = " << this->db().time().value()
                << " s: beyond the nucleate-boiling regime. (Printed once per run.)"
                << endl;
        }
        if (Tg_ > S.Tsat - 10.0 && !warnedBulkSat)
        {
            warnedBulkSat = true;
            WarningInFunction
                << "Water temperature " << Tg_ << " K within 10 K of Tsat = "
                << S.Tsat << " K: bulk boiling is not modelled. (Printed once"
                << " per run.)" << endl;
        }
    }
    TfForH_  = Tg_;
    pForH_   = ccPressure();   // (= fluidPressure() in liquid mode)
    hRodFaceSet_ = true;
    RaRodMin_ = RaMin; RaRodMax_ = RaMax; hRodMin_ = hMin; hRodMax_ = hMax;
    nFacesRaAbove_ = nAbove;

    if (ccForm_ == "laminar" && nAbove > 0 && !warnedRaLaminar)
    {
        warnedRaLaminar = true;
        WarningInFunction
            << "Churchill-Chu laminar form: Ra up to " << RaMax << " > 1e9 on "
            << nAbove << " face(s) at t = " << this->db().time().value()
            << " s; the laminar form is valid for Ra <= 1e9 (Incropera et"
            << " al. 2007, Eq. 9.27). (Printed once per run.)" << endl;
    }
}


// HRA and HRAT are given by the caller (imposed h: HRA = h_r A_r,
// HRAT = HRA <T_rod>; correlation: the face sums of aggregateCC).
void timeDependentLumpedFluidSinkFvPatchScalarField::integrateStep
(
    const scalar Ar, const scalar HRA, const scalar HRAT,
    const scalar Trod4, const scalar dt
)
{
    // Stefan-Boltzmann constant, exact in the 2019 SI (CODATA 2018,
    // Tiesinga et al. 2021).
    const scalar sig = 5.670374419e-8;
    // Coefficients at the current time, h_r(t) and h_c(t),
    // set by updateHTC() (equal to hRod_, hCru_ when constant).
    // HRA (rod <-> fluid conductance [W/K]) is an argument.
    const scalar HCA = hCruNow_*Ac_;              // fluid <-> crucible conductance [W/K]

    // Implicit (backward) Euler for the two lumped nodes
    // [J. H. Ferziger, M. Peric, R. L. Street, "Computational
    // Methods for Fluid Dynamics", 4th ed., Springer, 2020, Ch. 6]:
    //   fluid   : C_f (Tg_new - Tg)/dt = HRA (Trod - Tg_new) - HCA (Tg_new - Tc_new)
    //   crucible: m_w c_w (Tc_new - Tc)/dt = Qr + HCA (Tg_new - Tc_new)
    //   with the radiation Qr = eps sig A_r (<Trod^4> - Tc^4) taken at the old
    //   Tc (explicit), which makes the system linear in (Tg_new, Tc_new):
    //       [a11 a12] [Tg_new]   [b1]
    //       [a21 a22] [Tc_new] = [b2]
    //   solved by Cramer's rule: Tg_new = (b1 a22 - a12 b2)/det,
    //   Tc_new = (a11 b2 - b1 a21)/det, det = a11 a22 - a12 a21.
    if (crucible_)
    {
        // Heat capacity of the fluid node divided by dt [W/K].
        // fluidHeatCapacity() returns mGas_*cvGas(Tg_) for a gas
        // (unchanged) or mLiq_*c_p(Tg_, p(t)) for a liquid.
        const scalar ag = fluidHeatCapacity(Tg_)/dt;
        const scalar aw = mwcw_/dt;
        // emissivity at the current time, set by updateHTC()
        // with emissivityOxide: Qr = sig sum_i eps_i A_i (T_i^4 - Tc^4)
        // (EA_, EAT4_ from aggregate(), full circle)
        const scalar Tc4 = Tc_*Tc_*Tc_*Tc_;
        const scalar Qr = emisOxOn_
          ? sig*(EAT4_ - EA_*Tc4)
          : emisNow_*sig*Ar*(Trod4 - Tc4);        // explicit Tc^4

        const scalar a11 = ag + HRA + HCA, a12 = -HCA;
        const scalar a21 = -HCA,           a22 = aw + HCA;
        scalar b1 = ag*Tg_ + HRAT;                // HRAT = HRA*Trod if h imposed
        if (gammaOn_) b1 += QgammaStep_;   // gamma heating of the water [W]
        const scalar b2  = aw*Tc_ + Qr;
        const scalar det = a11*a22 - a12*a21;

        const scalar Tgn = (b1*a22 - a12*b2)/det;
        const scalar Tcn = (a11*b2 - b1*a21)/det;
        Tg_ = Tgn;
        Tc_ = Tcn;
    }
    else
    {
        // gas convects to the rod and to a fixed wall (Twall_); no crucible lump
        // Same change as above: fluid heat capacity, gas or liquid.
        //   Implicit Euler, one unknown:
        //   C_f (Tg_new - Tg)/dt = HRA (Trod - Tg_new) + HCA (Twall - Tg_new)
        const scalar ag = fluidHeatCapacity(Tg_)/dt;
        scalar num = ag*Tg_ + HRAT + HCA*Twall_;
        if (gammaOn_) num += QgammaStep_;
        Tg_ = num/(ag + HRA + HCA);
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

// (1) Bare constructor: default values only.
timeDependentLumpedFluidSinkFvPatchScalarField::timeDependentLumpedFluidSinkFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fvPatchField<scalar>(p, iF),
    kappaName_("k"),
    hRod_(13.0), hCru_(13.0), emis_(0.8),
    crucible_(true), gasScope_("shared"), sinkPatches_(), wedge_(14400.0),
    fluid_("gas"), isLiquid_(false), writeLog_(false),
    xH2O_(0.0), Vgas_(5.969e-3), P0_(7.7555389e5), Tg0_(301.15),
    rhoC_(5720.0), cpC_(400.0), rIn_(2.69e-2), rOut_(3.769e-2), hgt_(33.1e-2),
    Twall_(308.0),
    Mmix_(0), Rs_(0), mGas_(0), Ac_(0), mwcw_(0),
    rhoL0_(0), mLiq_(0),
    Tg_(301.15), Tc_(301.15), tPrev_(-GREAT),
    liquidPressure_(7.0e5), liquidPressureDict_(),
    liquidPressureSeries_(),
    hRodDict_(), hCruDict_(), hRodSeries_(), hCruSeries_(),   // constants
    hRodNow_(13.0), hCruNow_(13.0),
    emisDict_(), emisSeries_(), emisNow_(0.8),   // constant
    hRodModel_("input"), hCruModel_("input"),   // imposed h
    hRodCC_(false), hCruCC_(false),
    ccForm_("laminar"), ccProps_("film"), ccLengthRod_(0), ccLengthWall_(0),
    ccCurv_("none"), ccDiam_(0),
    hRodFace_(p.size(), 0.0), TbForH_(p.size(), 0.0),
    TfForH_(0), pForH_(0), hRodFaceSet_(false),
    RaRodMin_(0), RaRodMax_(0), hRodMin_(0), hRodMax_(0), RaWall_(0),
    nFacesRaAbove_(0),
    writeHField_(false),
    boilingModel_("none"), boilingNB_(false), Csf_(0.013),
    nbFace_(p.size(), 0.0), qNBFace_(p.size(), 0.0), HFace_(p.size(), 0.0),
    T0Face_(p.size(), 0.0), hOutFace_(p.size(), 0.0),
    nFacesNB_(0), qNBMax_(0), qCHFsat_(0),
    gammaOn_(false), pcfFluid_(0), gammaPowerDict_(), gammaPowerSeries_(),
    PgammaStep_(0), QgammaStep_(0),
    ringOn_(false), ringHFactor_(1.0), ringShoulder_("width"), ringTol_(1e-6),
    ringName_(), ringRIn_(), ringROut_(), ringZLo_(), ringZHi_(),
    ringNOuter_(), ringNLow_(), ringNUp_(), ringReported_(false),
    ringCached_(false), ringIdxCache_(), ringKindCache_(), nRingFaces_(0),
    emisOxOn_(false), emisOxDict_(), emisOxTable_(), oxideFieldName_("oxideThickness"),
    emisOxSig_(0), EA_(0), EAT4_(0), emisOxMin_(0), emisOxMax_(0),
    oxMean_(0), oxMax_(0), oxFace_(p.size(), 0.0),
    firstSinkPatch_(-1),
    H_(p.size(), 0.0), emissivity_(p.size(), 0.0),
    T0conv_(p.size(), 0.0), T0rad_(p.size(), 0.0),
    T0eff_(p.size(), 0.0), alpha_(p.size(), 0.0)
{
    deriveConstants();
}


// (2) Constructor reading the dictionary of 0/T.
timeDependentLumpedFluidSinkFvPatchScalarField::timeDependentLumpedFluidSinkFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const dictionary& dict
)
:
    fvPatchField<scalar>(p, iF),
    kappaName_(dict.lookupOrDefault<word>("kappa", "k")),
    // Constant coefficients: keywords hConvRodFluid and hConvFluidWall;
    // if absent, the alternative names hConvRodGas and hConvGasCrucible
    // are read (same pattern as fluidVolume / gasVolume), then the
    // default 13 W/m2/K.
    hRod_
    (
        dict.lookupOrDefault<scalar>
        (
            "hConvRodFluid",
            dict.lookupOrDefault<scalar>("hConvRodGas", 13.0)
        )
    ),
    hCru_
    (
        dict.lookupOrDefault<scalar>
        (
            "hConvFluidWall",
            dict.lookupOrDefault<scalar>("hConvGasCrucible", 13.0)
        )
    ),
    emis_(dict.lookupOrDefault<scalar>("emissivity", 0.8)),
    crucible_(dict.lookupOrDefault<Switch>("crucible", Switch(true))),
    gasScope_(dict.lookupOrDefault<word>("gasScope", "shared")),
    sinkPatches_(dict.lookupOrDefault<List<wordRe>>("sinkPatches", List<wordRe>())),
    wedge_(dict.lookupOrDefault<scalar>("wedgeFactor", 14400.0)),
    // fluid: "gas" (default, original behaviour) or "liquid".
    fluid_(dict.lookupOrDefault<word>("fluid", "gas")),
    // true if fluid_ is "liquid". fluid_ is already set at this point
    // because it is declared before isLiquid_ in the .H file.
    isLiquid_(fluid_ == "liquid"),
    // optional per-step log line, off by default.
    writeLog_(dict.lookupOrDefault<Switch>("writeLog", Switch(false))),
    xH2O_(dict.lookupOrDefault<scalar>("xH2O", 0.0)),
    // Volume of the fluid: keyword "fluidVolume"; if it is absent,
    // the alternative name "gasVolume" is read instead.
    Vgas_
    (
        dict.lookupOrDefault<scalar>
        (
            "fluidVolume",
            dict.lookupOrDefault<scalar>("gasVolume", 5.969e-3)
        )
    ),
    P0_(dict.lookupOrDefault<scalar>("fillPressure", 7.7555389e5)),
    Tg0_(dict.lookupOrDefault<scalar>("initialTemperature", 301.15)),
    rhoC_(dict.lookupOrDefault<scalar>("crucibleDensity", 5720.0)),
    cpC_(dict.lookupOrDefault<scalar>("crucibleCp", 400.0)),
    rIn_(dict.lookupOrDefault<scalar>("crucibleInnerRadius", 2.69e-2)),
    rOut_(dict.lookupOrDefault<scalar>("crucibleOuterRadius", 3.769e-2)),
    hgt_(dict.lookupOrDefault<scalar>("crucibleHeight", 33.1e-2)),
    Twall_(dict.lookupOrDefault<scalar>("wallTemperature", 308.0)),
    Mmix_(0), Rs_(0), mGas_(0), Ac_(0), mwcw_(0),
    rhoL0_(0), mLiq_(0),
    Tg_(0), Tc_(0), tPrev_(0),
    liquidPressure_(0), liquidPressureDict_(),   // read below
    liquidPressureSeries_(),
    hRodDict_(), hCruDict_(), hRodSeries_(), hCruSeries_(),   // read below
    hRodNow_(hRod_), hCruNow_(hCru_),
    emisDict_(), emisSeries_(), emisNow_(emis_),   // read below
    // Models: "input" (default, imposed h) or
    // "churchillChu"; checked and completed in the body below.
    hRodModel_(dict.lookupOrDefault<word>("hConvRodFluidModel", "input")),
    hCruModel_(dict.lookupOrDefault<word>("hConvFluidWallModel", "input")),
    hRodCC_(hRodModel_ == "churchillChu"), hCruCC_(hCruModel_ == "churchillChu"),
    ccForm_("laminar"), ccProps_("film"), ccLengthRod_(0), ccLengthWall_(0),   // read below
    ccCurv_("none"), ccDiam_(0),   // read below
    hRodFace_(p.size(), 0.0), TbForH_(p.size(), 0.0),
    TfForH_(0), pForH_(0), hRodFaceSet_(false),
    RaRodMin_(0), RaRodMax_(0), hRodMin_(0), hRodMax_(0), RaWall_(0),
    nFacesRaAbove_(0),
    // default: on when h_r comes from the correlation
    writeHField_(dict.lookupOrDefault<Switch>("writeHField", Switch(hRodCC_))),
    // boiling model, checked in the body below
    boilingModel_(dict.lookupOrDefault<word>("boilingModel", "none")),
    boilingNB_(boilingModel_ == "Rohsenow"),
    Csf_(dict.lookupOrDefault<scalar>("Csf", 0.013)),
    nbFace_(p.size(), 0.0), qNBFace_(p.size(), 0.0), HFace_(p.size(), 0.0),
    T0Face_(p.size(), 0.0), hOutFace_(p.size(), 0.0),
    nFacesNB_(0), qNBMax_(0), qCHFsat_(0),
    gammaOn_(false), pcfFluid_(0), gammaPowerDict_(), gammaPowerSeries_(),
    PgammaStep_(0), QgammaStep_(0),
    ringOn_(false), ringHFactor_(1.0), ringShoulder_("width"), ringTol_(1e-6),
    ringName_(), ringRIn_(), ringROut_(), ringZLo_(), ringZHi_(),
    ringNOuter_(), ringNLow_(), ringNUp_(), ringReported_(false),
    ringCached_(false), ringIdxCache_(), ringKindCache_(), nRingFaces_(0),
    emisOxOn_(false), emisOxDict_(), emisOxTable_(), oxideFieldName_("oxideThickness"),
    emisOxSig_(0), EA_(0), EAT4_(0), emisOxMin_(0), emisOxMax_(0),
    oxMean_(0), oxMax_(0), oxFace_(p.size(), 0.0),
    firstSinkPatch_(-1),
    H_(p.size(), 0.0), emissivity_(p.size(), 0.0),
    T0conv_(p.size(), 0.0), T0rad_(p.size(), 0.0),
    T0eff_(p.size(), 0.0), alpha_(p.size(), 0.0)
{
    // Reject any value of "fluid" other than gas or liquid, with a
    // message pointing at the faulty dictionary (FatalIOError).
    if (fluid_ != "gas" && fluid_ != "liquid")
    {
        FatalIOErrorInFunction(dict)
            << "Unknown fluid '" << fluid_ << "'. Valid entries: gas, liquid."
            << exit(FatalIOError);
    }

    // Liquid mode: read the imposed pressure, EITHER the sub-dictionary
    // liquidPressureSeries (time table) OR the constant liquidPressure.
    // One of the two is required; FatalIOError otherwise.
    // dict.found("key") is true if "key" is present in the dictionary.
    if (isLiquid_)
    {
        if (dict.found("liquidPressureSeries"))
        {
            liquidPressureDict_ = dict.subDict("liquidPressureSeries");
        }
        else if (dict.found("liquidPressure"))
        {
            liquidPressure_ = dict.get<scalar>("liquidPressure");
        }
        else
        {
            FatalIOErrorInFunction(dict)
                << "fluid liquid requires either 'liquidPressure <value>;'"
                << " (constant, Pa) or a 'liquidPressureSeries { ... }'"
                << " time table." << exit(FatalIOError);
        }
    }
    buildPressureSeries();   // builds the table if one was given

    // h models: check the words, liquid mode only, and read the
    // settings of the correlation. No default length: L sets the
    // level of h (h ~ L^(-1/4) in laminar flow) and must be chosen
    // by the user.
    if (hRodModel_ != "input" && hRodModel_ != "churchillChu")
    {
        FatalIOErrorInFunction(dict)
            << "Unknown hConvRodFluidModel '" << hRodModel_
            << "'. Valid entries: input, churchillChu." << exit(FatalIOError);
    }
    if (hCruModel_ != "input" && hCruModel_ != "churchillChu")
    {
        FatalIOErrorInFunction(dict)
            << "Unknown hConvFluidWallModel '" << hCruModel_
            << "'. Valid entries: input, churchillChu." << exit(FatalIOError);
    }
    // Gas mode: the correlation uses the Ar-H2O properties
    // (gasMixture.H), which need 0 <= xH2O <= 1.
    if ((hRodCC_ || hCruCC_) && !isLiquid_ && (xH2O_ < 0 || xH2O_ > 1))
    {
        FatalIOErrorInFunction(dict)
            << "churchillChu in gas mode: xH2O = " << xH2O_ << " must lie in"
            << " [0, 1]." << exit(FatalIOError);
    }
    if (hRodCC_ || hCruCC_)
    {
        if (!dict.found("churchillChu"))
        {
            FatalIOErrorInFunction(dict)
                << "hConv...Model churchillChu requires the sub-dictionary"
                << " 'churchillChu { form laminar; lengthRod <m>; lengthWall"
                << " <m>; }'." << exit(FatalIOError);
        }
        const dictionary& cc = dict.subDict("churchillChu");
        ccForm_ = cc.lookupOrDefault<word>("form", "laminar");
        if (ccForm_ != "laminar" && ccForm_ != "allRa")
        {
            FatalIOErrorInFunction(cc)
                << "Unknown churchillChu form '" << ccForm_
                << "'. Valid entries: laminar (Ra <= 1e9), allRa."
                << exit(FatalIOError);
        }
        ccProps_ = cc.lookupOrDefault<word>("properties", "film");
        if (ccProps_ != "film" && ccProps_ != "bulk")
        {
            FatalIOErrorInFunction(cc)
                << "Unknown churchillChu properties '" << ccProps_
                << "'. Valid entries: film, bulk." << exit(FatalIOError);
        }
        if (hRodCC_)  ccLengthRod_  = cc.get<scalar>("lengthRod");
        if (hCruCC_)  ccLengthWall_ = cc.get<scalar>("lengthWall");
        if ((hRodCC_ && ccLengthRod_ <= 0) || (hCruCC_ && ccLengthWall_ <= 0))
        {
            FatalIOErrorInFunction(cc)
                << "churchillChu: lengthRod and lengthWall must be > 0 (m)."
                << exit(FatalIOError);
        }
        // optional curvature factor of the cladding faces
        ccCurv_ = cc.lookupOrDefault<word>("curvature", "none");
        if (ccCurv_ != "none" && ccCurv_ != "cebeci")
        {
            FatalIOErrorInFunction(cc)
                << "Unknown churchillChu curvature '" << ccCurv_
                << "'. Valid entries: none, cebeci." << exit(FatalIOError);
        }
        if (ccCurv_ == "cebeci")
        {
            if (!hRodCC_)
            {
                FatalIOErrorInFunction(cc)
                    << "churchillChu curvature cebeci applies to the rod"
                    << " coefficient: it requires 'hConvRodFluidModel"
                    << " churchillChu;'." << exit(FatalIOError);
            }
            if (!cc.found("diameter"))
            {
                FatalIOErrorInFunction(cc)
                    << "churchillChu curvature cebeci requires 'diameter <m>;'"
                    << " (outer diameter of the cladding)." << exit(FatalIOError);
            }
            ccDiam_ = cc.get<scalar>("diameter");
            if (ccDiam_ <= 0)
            {
                FatalIOErrorInFunction(cc)
                    << "churchillChu: diameter must be > 0 (m)." << exit(FatalIOError);
            }
        }
    }

    // Boiling model: known word, liquid mode with the Churchill-Chu
    // rod coefficient (the per-face path), C_sf > 0.
    if (boilingModel_ != "none" && boilingModel_ != "Rohsenow")
    {
        FatalIOErrorInFunction(dict)
            << "Unknown boilingModel '" << boilingModel_
            << "'. Valid entries: none, Rohsenow." << exit(FatalIOError);
    }
    if (boilingNB_ && (!isLiquid_ || !hRodCC_))
    {
        FatalIOErrorInFunction(dict)
            << "boilingModel Rohsenow requires 'fluid liquid;' and"
            << " 'hConvRodFluidModel churchillChu;' (per-face coefficients)."
            << exit(FatalIOError);
    }
    if (boilingNB_ && Csf_ <= 0)
    {
        FatalIOErrorInFunction(dict)
            << "Csf must be > 0." << exit(FatalIOError);
    }

    // Optional gamma heating of the water: liquid mode only, PCF >= 0,
    // reactor power table required.
    if (dict.found("gammaHeating"))
    {
        const dictionary& g = dict.subDict("gammaHeating");
        if (!isLiquid_)
        {
            FatalIOErrorInFunction(dict)
                << "gammaHeating requires 'fluid liquid;' (it heats the water"
                << " node)." << exit(FatalIOError);
        }
        pcfFluid_ = g.get<scalar>("pcfFluid");
        if (pcfFluid_ < 0)
        {
            FatalIOErrorInFunction(g)
                << "pcfFluid must be >= 0 (W/(MW cm3))." << exit(FatalIOError);
        }
        if (!g.found("reactorPowerSeries"))
        {
            FatalIOErrorInFunction(g)
                << "gammaHeating requires a 'reactorPowerSeries { values"
                << " ((t P) ...); }' table, reactor power in MW."
                << exit(FatalIOError);
        }
        gammaPowerDict_ = g.subDict("reactorPowerSeries");
        gammaOn_ = true;
    }
    buildGammaSeries();

    // Optional correction of h on the TC-ring faces: liquid mode
    // with the per-face Churchill-Chu coefficient.
    // Rings declared one by one (see the header of the .H).
    if (dict.found("ringCorrection"))
    {
        const dictionary& rc = dict.subDict("ringCorrection");
        // gas or liquid, with the per-face Churchill-Chu coefficient
        if (!hRodCC_)
        {
            FatalIOErrorInFunction(dict)
                << "ringCorrection requires 'hConvRodFluidModel churchillChu;'"
                << " (per-face coefficients)." << exit(FatalIOError);
        }
        // window keys of the former version: refused with a message
        const wordList oldKeys{word("radiusMin"), word("radiusMax"), word("zMin"), word("zMax")};
        forAll(oldKeys, q)
        {
            if (rc.found(oldKeys[q]))
            {
                FatalIOErrorInFunction(rc)
                    << "ringCorrection: '" << oldKeys[q] << "' belongs to the former"
                    << " window syntax (2026-10-22). Declare the rings one by one:"
                    << " rings ( name { rInner; rOuter; zMin; zMax; } ... );"
                    << exit(FatalIOError);
            }
        }
        ringHFactor_  = rc.lookupOrDefault<scalar>("hFactor", 1.0);
        ringShoulder_ = rc.lookupOrDefault<word>("shoulderLength", "width");
        ringTol_      = rc.lookupOrDefault<scalar>("tolerance", 1e-6);
        if (ringHFactor_ <= 0 || ringTol_ <= 0
         || (ringShoulder_ != "width" && ringShoulder_ != "height"))
        {
            FatalIOErrorInFunction(rc)
                << "ringCorrection: hFactor and tolerance must be > 0 and"
                << " shoulderLength must be 'width' or 'height' (got '"
                << ringShoulder_ << "')." << exit(FatalIOError);
        }
        // rings ( name { rInner; rOuter; zMin; zMax; } ... ): read as a
        // list of dictionary entries, in the order given
        const PtrList<entry> rl(rc.lookup("rings"));
        if (rl.empty())
        {
            FatalIOErrorInFunction(rc)
                << "ringCorrection: 'rings' must declare at least one ring."
                << exit(FatalIOError);
        }
        const label nR = rl.size();
        ringName_.setSize(nR); ringRIn_.setSize(nR); ringROut_.setSize(nR);
        ringZLo_.setSize(nR);  ringZHi_.setSize(nR);
        forAll(rl, k)
        {
            if (!rl[k].isDict())
            {
                FatalIOErrorInFunction(rc)
                    << "ringCorrection/rings: entry " << k << " is not"
                    << " 'name { rInner; rOuter; zMin; zMax; }'." << exit(FatalIOError);
            }
            const dictionary& d = rl[k].dict();
            ringName_[k] = rl[k].keyword();
            ringRIn_[k]  = d.get<scalar>("rInner");
            ringROut_[k] = d.get<scalar>("rOuter");
            ringZLo_[k]  = d.get<scalar>("zMin");
            ringZHi_[k]  = d.get<scalar>("zMax");
            if (ringRIn_[k] <= 0 || ringROut_[k] <= ringRIn_[k] + 2*ringTol_
             || ringZHi_[k] <= ringZLo_[k] + 2*ringTol_)
            {
                FatalIOErrorInFunction(d)
                    << "ringCorrection ring " << ringName_[k] << ": need"
                    << " 0 < rInner < rOuter and zMin < zMax (by more than"
                    << " 2 tolerance)." << exit(FatalIOError);
            }
        }
        // two rings must not overlap in height (a face would be ambiguous)
        forAll(ringName_, k)
        {
            for (label q = k + 1; q < nR; ++q)
            {
                if (ringZLo_[k] < ringZHi_[q] + ringTol_ && ringZLo_[q] < ringZHi_[k] + ringTol_)
                {
                    FatalIOErrorInFunction(rc)
                        << "ringCorrection: rings " << ringName_[k] << " and "
                        << ringName_[q] << " overlap in height." << exit(FatalIOError);
                }
            }
        }
        ringNOuter_.setSize(nR, 0); ringNLow_.setSize(nR, 0); ringNUp_.setSize(nR, 0);
        ringOn_ = true;
    }

    // Optional time tables of h_r and h_c. If a sub-dictionary
    // hConvRodFluidSeries / hConvFluidWallSeries is present, it is
    // kept and the table is built from it; the constant read above
    // is then ignored (same precedence as alphaSeries over alpha in
    // timeDependentRadiativeConvectiveSink).
    if (dict.found("hConvRodFluidSeries"))
    {
        hRodDict_ = dict.subDict("hConvRodFluidSeries");
    }
    if (dict.found("hConvFluidWallSeries"))
    {
        hCruDict_ = dict.subDict("hConvFluidWallSeries");
    }
    buildHTCSeries();

    // Optional time table of the emissivity, same precedence rule:
    // if emissivitySeries is present, the constant is ignored.
    if (dict.found("emissivitySeries"))
    {
        emisDict_ = dict.subDict("emissivitySeries");
    }
    buildEmissivitySeries();

    // Optional emissivity from the oxide thickness of each face
    if (dict.found("emissivityOxide"))
    {
        if (dict.found("emissivitySeries"))
        {
            FatalIOErrorInFunction(dict)
                << "Give either emissivitySeries or emissivityOxide, not both."
                << exit(FatalIOError);
        }
        emisOxDict_ = dict.subDict("emissivityOxide");
        emisOxOn_ = true;
    }
    buildEmissivityOxideTable();

    updateHTC();   // values at the construction time
                             // (h_r, h_c and emissivity)

    deriveConstants();

    // evolving state: restart from dict if present, else initial temperature
    Tg_    = dict.lookupOrDefault<scalar>("Tgas",       Tg0_);
    Tc_    = dict.lookupOrDefault<scalar>("Tcrucible",  Tg0_);
    tPrev_ = dict.lookupOrDefault<scalar>("tPrev",      this->db().time().value());

    // Liquid mode, restart: if the field file contains "liquidMass"
    // (written by write()), keep that mass instead of the value just
    // computed by deriveConstants() at the restart time and pressure.
    if (isLiquid_)
    {
        mLiq_ = dict.lookupOrDefault<scalar>("liquidMass", mLiq_);

        // Radiation through liquid water: warning only, the radiative
        // term is kept as specified by the user. Liquid water absorbs
        // thermal infrared within ~1-100 micrometres (G. M. Hale,
        // M. R. Querry, Appl. Opt. 12 (1973) 555).
        // With a table, the largest table value is tested (the
        // constant emis_ is then ignored and may be the default).
        scalar emisMax = emis_;
        if (!emisDict_.empty())
        {
            const List<Tuple2<scalar, scalar>> pts
            (
                emisDict_.get<List<Tuple2<scalar, scalar>>>("values")
            );
            emisMax = 0;
            forAll(pts, i) emisMax = max(emisMax, pts[i].second());
        }
        if (emisMax > 0 && !warnedEmissivityLiquid)
        {
            warnedEmissivityLiquid = true;
            WarningInFunction
                << "fluid liquid with emissivity " << emisMax << " > 0 on patch "
                << p.name() << ": liquid water is opaque to thermal infrared"
                << " radiation (Hale & Querry, Appl. Opt. 12 (1973) 555), so a"
                << " direct rod-to-crucible radiative exchange is unphysical."
                << " The radiative term is kept as specified."
                << " (Printed once per run.)" << endl;
        }
    }

    if (dict.found("value"))
    {
        fvPatchField<scalar>::operator=
        (
            scalarField("value", dict, p.size())
        );
    }
    else
    {
        fvPatchField<scalar>::operator=(patchInternalField());
    }

    // Output field hRodFluid, created here, i.e. while T is read
    // and before the function objects are built, so that a
    // patchProbes / surfaceFieldValue on hRodFluid finds it.
    if (writeHField_)
    {
        createHField();
    }
}


// (3) Mapping constructor: used when the mesh changes; it copies every
// member of an existing BC "ptf".
timeDependentLumpedFluidSinkFvPatchScalarField::timeDependentLumpedFluidSinkFvPatchScalarField
(
    const timeDependentLumpedFluidSinkFvPatchScalarField& ptf,
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const fvPatchFieldMapper& mapper,
    const bool mappingRequired
)
:
    fvPatchField<scalar>(ptf, p, iF, mapper),
    kappaName_(ptf.kappaName_),
    hRod_(ptf.hRod_), hCru_(ptf.hCru_), emis_(ptf.emis_),
    crucible_(ptf.crucible_), gasScope_(ptf.gasScope_), sinkPatches_(ptf.sinkPatches_), wedge_(ptf.wedge_),
    fluid_(ptf.fluid_), isLiquid_(ptf.isLiquid_), writeLog_(ptf.writeLog_),
    xH2O_(ptf.xH2O_), Vgas_(ptf.Vgas_), P0_(ptf.P0_), Tg0_(ptf.Tg0_),
    rhoC_(ptf.rhoC_), cpC_(ptf.cpC_), rIn_(ptf.rIn_), rOut_(ptf.rOut_), hgt_(ptf.hgt_),
    Twall_(ptf.Twall_),
    Mmix_(ptf.Mmix_), Rs_(ptf.Rs_), mGas_(ptf.mGas_), Ac_(ptf.Ac_), mwcw_(ptf.mwcw_),
    rhoL0_(ptf.rhoL0_), mLiq_(ptf.mLiq_),
    Tg_(ptf.Tg_), Tc_(ptf.Tc_), tPrev_(ptf.tPrev_),
    liquidPressure_(ptf.liquidPressure_),
    liquidPressureDict_(ptf.liquidPressureDict_),
    liquidPressureSeries_(),   // rebuilt below
    hRodDict_(ptf.hRodDict_), hCruDict_(ptf.hCruDict_),
    hRodSeries_(), hCruSeries_(),   // rebuilt below
    hRodNow_(ptf.hRodNow_), hCruNow_(ptf.hCruNow_),
    emisDict_(ptf.emisDict_), emisSeries_(), emisNow_(ptf.emisNow_),
    hRodModel_(ptf.hRodModel_), hCruModel_(ptf.hCruModel_),
    hRodCC_(ptf.hRodCC_), hCruCC_(ptf.hCruCC_),
    ccForm_(ptf.ccForm_), ccProps_(ptf.ccProps_), ccLengthRod_(ptf.ccLengthRod_),
    ccLengthWall_(ptf.ccLengthWall_),
    ccCurv_(ptf.ccCurv_), ccDiam_(ptf.ccDiam_),
    hRodFace_(p.size(), 0.0), TbForH_(p.size(), 0.0),   // mapped below
    TfForH_(ptf.TfForH_), pForH_(ptf.pForH_), hRodFaceSet_(false),   // recomputed
    RaRodMin_(ptf.RaRodMin_), RaRodMax_(ptf.RaRodMax_),
    hRodMin_(ptf.hRodMin_), hRodMax_(ptf.hRodMax_), RaWall_(ptf.RaWall_),
    nFacesRaAbove_(ptf.nFacesRaAbove_),
    writeHField_(ptf.writeHField_),
    boilingModel_(ptf.boilingModel_), boilingNB_(ptf.boilingNB_), Csf_(ptf.Csf_),
    nbFace_(p.size(), 0.0), qNBFace_(p.size(), 0.0), HFace_(p.size(), 0.0),   // recomputed
    T0Face_(p.size(), 0.0), hOutFace_(p.size(), 0.0),
    nFacesNB_(ptf.nFacesNB_), qNBMax_(ptf.qNBMax_), qCHFsat_(ptf.qCHFsat_),
    gammaOn_(ptf.gammaOn_), pcfFluid_(ptf.pcfFluid_),
    gammaPowerDict_(ptf.gammaPowerDict_), gammaPowerSeries_(),   // rebuilt below
    PgammaStep_(ptf.PgammaStep_), QgammaStep_(ptf.QgammaStep_),
    ringOn_(ptf.ringOn_), ringHFactor_(ptf.ringHFactor_),
    ringShoulder_(ptf.ringShoulder_), ringTol_(ptf.ringTol_),
    ringName_(ptf.ringName_), ringRIn_(ptf.ringRIn_), ringROut_(ptf.ringROut_),
    ringZLo_(ptf.ringZLo_), ringZHi_(ptf.ringZHi_),
    ringNOuter_(ptf.ringNOuter_), ringNLow_(ptf.ringNLow_), ringNUp_(ptf.ringNUp_),
    ringReported_(ptf.ringReported_),
    ringCached_(ptf.ringCached_), ringIdxCache_(ptf.ringIdxCache_),
    ringKindCache_(ptf.ringKindCache_), nRingFaces_(ptf.nRingFaces_),
    emisOxOn_(ptf.emisOxOn_), emisOxDict_(ptf.emisOxDict_), emisOxTable_(),   // table rebuilt below
    oxideFieldName_(ptf.oxideFieldName_), emisOxSig_(ptf.emisOxSig_),
    EA_(ptf.EA_), EAT4_(ptf.EAT4_), emisOxMin_(ptf.emisOxMin_), emisOxMax_(ptf.emisOxMax_),
    oxMean_(ptf.oxMean_), oxMax_(ptf.oxMax_), oxFace_(p.size(), 0.0),
    firstSinkPatch_(ptf.firstSinkPatch_),
    H_(p.size()), emissivity_(p.size()),
    T0conv_(p.size()), T0rad_(p.size()), T0eff_(p.size()), alpha_(p.size())
{
    buildPressureSeries();   // each copy builds its own pressure table
    buildHTCSeries();   // and its own h tables
    buildEmissivitySeries();   // and its own emissivity table
    buildGammaSeries();   // and its own reactor power table
    buildEmissivityOxideTable();   // and its own eps(S) table

    if (mappingRequired)
    {
        if (mapper.hasUnmapped())
        {
            H_ = 0.0; emissivity_ = 0.0; T0conv_ = 0.0;
            T0rad_ = 0.0; T0eff_ = 0.0; alpha_ = 0.0;
        }
        H_.autoMap(mapper);
        emissivity_.autoMap(mapper);
        // per-face h_r and its inputs: mapped like the other fields;
        // recomputed at the next step anyway
        hRodFace_ = ptf.hRodFace_; hRodFace_.autoMap(mapper);
        TbForH_   = ptf.TbForH_;   TbForH_.autoMap(mapper);
        T0conv_.autoMap(mapper);
        T0rad_.autoMap(mapper);
        T0eff_.autoMap(mapper);
        alpha_.autoMap(mapper);
    }
}


// (4) Copy constructor with a new internal field: used by clone().
timeDependentLumpedFluidSinkFvPatchScalarField::timeDependentLumpedFluidSinkFvPatchScalarField
(
    const timeDependentLumpedFluidSinkFvPatchScalarField& tppsf,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fvPatchField<scalar>(tppsf, iF),
    kappaName_(tppsf.kappaName_),
    hRod_(tppsf.hRod_), hCru_(tppsf.hCru_), emis_(tppsf.emis_),
    crucible_(tppsf.crucible_), gasScope_(tppsf.gasScope_), sinkPatches_(tppsf.sinkPatches_), wedge_(tppsf.wedge_),
    fluid_(tppsf.fluid_), isLiquid_(tppsf.isLiquid_), writeLog_(tppsf.writeLog_),
    xH2O_(tppsf.xH2O_), Vgas_(tppsf.Vgas_), P0_(tppsf.P0_), Tg0_(tppsf.Tg0_),
    rhoC_(tppsf.rhoC_), cpC_(tppsf.cpC_), rIn_(tppsf.rIn_), rOut_(tppsf.rOut_), hgt_(tppsf.hgt_),
    Twall_(tppsf.Twall_),
    Mmix_(tppsf.Mmix_), Rs_(tppsf.Rs_), mGas_(tppsf.mGas_), Ac_(tppsf.Ac_), mwcw_(tppsf.mwcw_),
    rhoL0_(tppsf.rhoL0_), mLiq_(tppsf.mLiq_),
    Tg_(tppsf.Tg_), Tc_(tppsf.Tc_), tPrev_(tppsf.tPrev_),
    liquidPressure_(tppsf.liquidPressure_),
    liquidPressureDict_(tppsf.liquidPressureDict_),
    liquidPressureSeries_(),   // rebuilt below
    hRodDict_(tppsf.hRodDict_), hCruDict_(tppsf.hCruDict_),
    hRodSeries_(), hCruSeries_(),   // rebuilt below
    hRodNow_(tppsf.hRodNow_), hCruNow_(tppsf.hCruNow_),
    emisDict_(tppsf.emisDict_), emisSeries_(), emisNow_(tppsf.emisNow_),
    hRodModel_(tppsf.hRodModel_), hCruModel_(tppsf.hCruModel_),
    hRodCC_(tppsf.hRodCC_), hCruCC_(tppsf.hCruCC_),
    ccForm_(tppsf.ccForm_), ccProps_(tppsf.ccProps_), ccLengthRod_(tppsf.ccLengthRod_),
    ccLengthWall_(tppsf.ccLengthWall_),
    ccCurv_(tppsf.ccCurv_), ccDiam_(tppsf.ccDiam_),
    hRodFace_(tppsf.hRodFace_), TbForH_(tppsf.TbForH_),
    TfForH_(tppsf.TfForH_), pForH_(tppsf.pForH_), hRodFaceSet_(tppsf.hRodFaceSet_),
    RaRodMin_(tppsf.RaRodMin_), RaRodMax_(tppsf.RaRodMax_),
    hRodMin_(tppsf.hRodMin_), hRodMax_(tppsf.hRodMax_), RaWall_(tppsf.RaWall_),
    nFacesRaAbove_(tppsf.nFacesRaAbove_),
    writeHField_(tppsf.writeHField_),
    boilingModel_(tppsf.boilingModel_), boilingNB_(tppsf.boilingNB_), Csf_(tppsf.Csf_),
    nbFace_(tppsf.nbFace_), qNBFace_(tppsf.qNBFace_), HFace_(tppsf.HFace_),
    T0Face_(tppsf.T0Face_), hOutFace_(tppsf.hOutFace_),
    nFacesNB_(tppsf.nFacesNB_), qNBMax_(tppsf.qNBMax_), qCHFsat_(tppsf.qCHFsat_),
    gammaOn_(tppsf.gammaOn_), pcfFluid_(tppsf.pcfFluid_),
    gammaPowerDict_(tppsf.gammaPowerDict_), gammaPowerSeries_(),   // rebuilt below
    PgammaStep_(tppsf.PgammaStep_), QgammaStep_(tppsf.QgammaStep_),
    ringOn_(tppsf.ringOn_), ringHFactor_(tppsf.ringHFactor_),
    ringShoulder_(tppsf.ringShoulder_), ringTol_(tppsf.ringTol_),
    ringName_(tppsf.ringName_), ringRIn_(tppsf.ringRIn_), ringROut_(tppsf.ringROut_),
    ringZLo_(tppsf.ringZLo_), ringZHi_(tppsf.ringZHi_),
    ringNOuter_(tppsf.ringNOuter_), ringNLow_(tppsf.ringNLow_), ringNUp_(tppsf.ringNUp_),
    ringReported_(tppsf.ringReported_),
    ringCached_(tppsf.ringCached_), ringIdxCache_(tppsf.ringIdxCache_),
    ringKindCache_(tppsf.ringKindCache_), nRingFaces_(tppsf.nRingFaces_),
    emisOxOn_(tppsf.emisOxOn_), emisOxDict_(tppsf.emisOxDict_), emisOxTable_(),   // table rebuilt below
    oxideFieldName_(tppsf.oxideFieldName_), emisOxSig_(tppsf.emisOxSig_),
    EA_(tppsf.EA_), EAT4_(tppsf.EAT4_), emisOxMin_(tppsf.emisOxMin_), emisOxMax_(tppsf.emisOxMax_),
    oxMean_(tppsf.oxMean_), oxMax_(tppsf.oxMax_), oxFace_(tppsf.oxFace_),
    firstSinkPatch_(tppsf.firstSinkPatch_),
    H_(tppsf.H_), emissivity_(tppsf.emissivity_),
    T0conv_(tppsf.T0conv_), T0rad_(tppsf.T0rad_),
    T0eff_(tppsf.T0eff_), alpha_(tppsf.alpha_)
{
    buildPressureSeries();   // each copy builds its own pressure table
    buildHTCSeries();   // and its own h tables
    buildEmissivitySeries();   // and its own emissivity table
    buildGammaSeries();   // and its own reactor power table
    buildEmissivityOxideTable();   // and its own eps(S) table
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void timeDependentLumpedFluidSinkFvPatchScalarField::autoMap(const fvPatchFieldMapper& m)
{
    fvPatchField<scalar>::autoMap(m);
    H_.autoMap(m);
    emissivity_.autoMap(m);
    hRodFace_.autoMap(m);
    TbForH_.autoMap(m);
    nbFace_.autoMap(m); qNBFace_.autoMap(m); HFace_.autoMap(m);
    T0Face_.autoMap(m); hOutFace_.autoMap(m);
    T0conv_.autoMap(m);
    T0rad_.autoMap(m);
    T0eff_.autoMap(m);
    alpha_.autoMap(m);
}


void timeDependentLumpedFluidSinkFvPatchScalarField::rmap
(
    const fvPatchScalarField& ptf, const labelList& addr
)
{
    fvPatchField<scalar>::rmap(ptf, addr);

    const timeDependentLumpedFluidSinkFvPatchScalarField& d =
        refCast<const timeDependentLumpedFluidSinkFvPatchScalarField>(ptf);

    H_.rmap(d.H_, addr);
    emissivity_.rmap(d.emissivity_, addr);
    hRodFace_.rmap(d.hRodFace_, addr);
    TbForH_.rmap(d.TbForH_, addr);
    nbFace_.rmap(d.nbFace_, addr); qNBFace_.rmap(d.qNBFace_, addr);
    HFace_.rmap(d.HFace_, addr); T0Face_.rmap(d.T0Face_, addr);
    hOutFace_.rmap(d.hOutFace_, addr);
    T0conv_.rmap(d.T0conv_, addr);
    T0rad_.rmap(d.T0rad_, addr);
    T0eff_.rmap(d.T0eff_, addr);
    alpha_.rmap(d.alpha_, addr);
}


// updateCoeffs() is called by OpenFOAM before each assembly of the
// temperature matrix. It prepares the coefficients of the Robin
// condition used by the four ...Coeffs() functions below.
void timeDependentLumpedFluidSinkFvPatchScalarField::updateCoeffs()
{
    if (this->updated())
    {
        return;
    }

    const fvMesh& mesh = patch().boundaryMesh().mesh();
    const fvPatch& patch = this->patch();
    const scalarField& deltaCoeffs = patch.deltaCoeffs();

    // Convective coefficients at the current time, h_r(t), h_c(t).
    // Set here, before the lumped step and before H_ below, so that
    // both use the same values. updateCoeffs() can be called several
    // times in one time step (outer iterations); the time does not
    // change between these calls, so the values do not either.
    updateHTC();

    // ---- advance the lumped gas/crucible model ONCE per time step ----------
    const scalar tNow = mesh.time().value();
    if (tNow > tPrev_ + SMALL)
    {
        // Shared group: same h tables on every patch (else stop).
        checkSharedHTC();

        // State at the start of the step, kept for the replay line
        // of the log (writeLog on), see below.
        const scalar TgOld = Tg_;
        const scalar TcOld = Tc_;

        // aggregate() also returns the maximum wall temperature.
        scalar Ar, Trod, Trod4, TrodMax;
        aggregate(Ar, Trod, Trod4, TrodMax);
        const scalar dt = mesh.time().deltaTValue();

        // Rod-fluid conductance HRA and term HRAT of the lumped step.
        // Imposed h: HRA = h_r A_r, HRAT = HRA <T_rod>.
        // Correlation: per-face h_i at the start of the step,
        // HRA = sum h_i A_i, HRAT = sum h_i A_i T_i (aggregateCC).
        // pressure of the correlation at the start of the step (log)
        const scalar pCCStart = ccPressure();
        scalar HRA = hRodNow_*Ar;
        scalar HRAT = HRA*Trod;
        if (hRodCC_)
        {
            aggregateCC(HRA, HRAT);
        }
        // Crucible (or fixed wall): h_c from the wall and water
        // temperatures at the start of the step.
        if (hCruCC_)
        {
            const scalar Twall = crucible_ ? Tc_ : Twall_;
            hCruNow_ = ccH(Twall, Tg_, ccLengthWall_, RaWall_);
        }
        const scalar TfStart = Tg_;   // for the log

        // Gamma power deposited in the water over this step:
        //   <P> = (1/dt) integral_{t-dt}^{t} P dt'  (exact for the linear table)
        //   Q   = PCF [W/(MW cm3)] * <P> [MW] * V [m3] * 1e6 [cm3/m3]
        PgammaStep_ = 0;
        QgammaStep_ = 0;
        if (gammaOn_ && dt > 0)
        {
            PgammaStep_ = gammaPowerSeries_->integrate(tNow - dt, tNow)/dt;
            QgammaStep_ = pcfFluid_*PgammaStep_*Vgas_*1.0e6;
        }
        integrateStep(Ar, HRA, HRAT, Trod4, dt);
        tPrev_ = tNow;

        // Liquid mode: compare the new fluid temperature and the
        // maximum wall temperature with Tsat(p(t)) (warnings only).
        if (isLiquid_)
        {
            checkSaturation(TrodMax);
        }

        // Optional log line, printed by the first patch of the group
        // only (in "shared" mode all patches hold the same state).
        // Info writes on the master processor only.
        if (writeLog_ && patch.index() == firstSinkPatch_)
        {
            const scalar pNow = fluidPressure();   // p(t) (liquid)
            bool supercritical = false;
            const scalar Tsat = isLiquid_
              ? waterLiquid::saturationTemperature(pNow, supercritical)
              : 0.0;
            // geometry of the rings, printed once (first log line)
            if (ringOn_ && !ringReported_)
            {
                ringReported_ = true;
                forAll(ringName_, k)
                {
                    Info<< "ringCorrection ring " << ringName_[k]
                        << ": rInner " << ringRIn_[k] << " rOuter " << ringROut_[k]
                        << " zMin " << ringZLo_[k] << " zMax " << ringZHi_[k]
                        << " m; faces outer " << ringNOuter_[k]
                        << " lower " << ringNLow_[k] << " upper " << ringNUp_[k]
                        << "; L outer " << ringLength(k, 1)
                        << " m, L shoulders " << ringLength(k, 2)
                        << " m (" << ringShoulder_ << "), hFactor " << ringHFactor_
                        << endl;
                }
            }
            Info<< "timeDependentLumpedFluidSink[" << fluid_ << "] t = " << tNow
                << " s  Tfluid = " << Tg_ << " K  Tcrucible = " << Tc_
                << " K  TwallMax = " << TrodMax << " K"
                << "  h_r = " << hRodNow_ << "  h_c = " << hCruNow_
                << " W/m2/K"
                << "  eps = " << emisNow_;
            if (isLiquid_)
            {
                Info<< "  p = " << pNow << " Pa  Tsat = " << Tsat << " K"
                    << "  m = " << mLiq_ << " kg";
            }
            // correlation diagnostics
            if (hRodCC_)
            {
                Info<< "  CC rod: h_r " << hRodMin_ << ".." << hRodMax_
                    << " W/m2/K, Ra " << RaRodMin_ << ".." << RaRodMax_
                    << ", faces Ra>1e9: " << nFacesRaAbove_;
            }
            if (hCruCC_)
            {
                Info<< "  CC wall: Ra " << RaWall_;
            }
            // gas pressure used by the correlation
            if (!isLiquid_ && (hRodCC_ || hCruCC_))
            {
                Info<< "  p_gas " << pCCStart << " Pa";
            }
            // boiling diagnostics
            if (boilingNB_)
            {
                Info<< "  NB: faces " << nFacesNB_ << ", q_NB max " << qNBMax_
                    << " W/m2, q_CHF,sat " << qCHFsat_ << " W/m2";
            }
            // ring correction
            if (ringOn_)
            {
                Info<< "  ring: faces " << nRingFaces_ << ", hFactor " << ringHFactor_
                    << ", shoulders " << ringShoulder_;
            }
            // gamma heating of the water
            if (gammaOn_)
            {
                Info<< "  gamma: <P> " << PgammaStep_ << " MW, Q "
                    << QgammaStep_ << " W";
            }
            // emissivity from the oxide thickness
            if (emisOxOn_)
            {
                Info<< "  eps(oxide): mean " << emisNow_ << ", min " << emisOxMin_
                    << ", max " << emisOxMax_ << "; S mean " << oxMean_
                    << " m, max " << oxMax_ << " m";
            }
            Info<< endl;

            // Replay line: every input of the lumped step that has
            //   just been taken, printed with 17 significant digits. 17
            //   digits are enough to recover a double-precision number
            //   exactly [IEEE Std 754-2019, Sec. 5.12.2], so a script can
            //   redo the implicit Euler step from these numbers alone and
            //   check that it obtains the same Tfluid and Tcrucible.
            //   Columns, after the tag "lumpedStep":
            //     t dt TgOld TcOld TgNew TcNew C_f h_r h_c A_r A_c <Trod>
            //     <Trod^4> m_w*c_w emissivity crucible(1/0) wallTemperature
            //   C_f is recomputed here at TgOld with the same function as in
            //   integrateStep(), so it is the value used in the step.
            //   The line is written by the master processor only, on Sout
            //   (the standard output stream, also used by Info), with the
            //   output precision set to 17 for this line and restored
            //   afterwards.
            const scalar CfOld = fluidHeatCapacity(TgOld);
            if (Pstream::master())
            {
                const unsigned oldPrec = Sout.precision(17);
                Sout<< "lumpedStep " << tNow << ' ' << dt << ' '
                    << TgOld << ' ' << TcOld << ' ' << Tg_ << ' ' << Tc_ << ' '
                    << CfOld << ' '
                    << hRodNow_ << ' ' << hCruNow_ << ' '
                    << Ar << ' ' << Ac_ << ' ' << Trod << ' ' << Trod4 << ' '
                    // emisNow_ (was emis_): the emissivity used in
                    // this step, so the replay check also covers eps(t)
                    << mwcw_ << ' ' << emisNow_ << ' ' << (crucible_ ? 1 : 0) << ' '
                    << Twall_ << endl;
                // With the correlation, h_r above is the area mean and
                //   the lumped step used the face sums instead of h_r A_r and
                //   h_r A_r <Trod>. Second replay line, after the tag
                //   "lumpedStepCC":
                //     t HRA HRAT T_f,start p Tsat RaRodMin RaRodMax hRodMin
                //     hRodMax nFacesRa>1e9 RaWall rodCC(1/0) wallCC(1/0)
                if (hRodCC_ || hCruCC_)
                {
                    Sout<< "lumpedStepCC " << tNow << ' ' << HRA << ' ' << HRAT
                        << ' ' << TfStart << ' '
                        << (isLiquid_ ? pNow : pCCStart)   // gas: sealed-capsule p
                        << ' ' << Tsat << ' '
                        << RaRodMin_ << ' ' << RaRodMax_ << ' ' << hRodMin_
                        << ' ' << hRodMax_ << ' ' << nFacesRaAbove_ << ' '
                        << RaWall_ << ' ' << (hRodCC_ ? 1 : 0) << ' '
                        << (hCruCC_ ? 1 : 0) << endl;
                }
                // third replay line, boiling model only:
                //   "lumpedStepNB": t nFacesNB qNBmax qCHFsat Tsat Csf
                if (boilingNB_)
                {
                    Sout<< "lumpedStepNB " << tNow << ' ' << nFacesNB_ << ' '
                        << qNBMax_ << ' ' << qCHFsat_ << ' ' << Tsat << ' '
                        << Csf_ << endl;
                }
                // fourth replay line, gamma heating only:
                //   "lumpedStepG": t <P> Q PCF V
                if (gammaOn_)
                {
                    Sout<< "lumpedStepG " << tNow << ' ' << PgammaStep_ << ' '
                        << QgammaStep_ << ' ' << pcfFluid_ << ' ' << Vgas_ << endl;
                }
                // fifth replay line, emissivityOxide only:
                //   "lumpedStepOX": t sum(eps A) sum(eps A T^4) <eps> <S> S_max
                //   (sums over the group, full circle; Q_r = sig (EAT4 - EA Tc^4))
                if (emisOxOn_)
                {
                    Sout<< "lumpedStepOX " << tNow << ' ' << EA_ << ' ' << EAT4_
                        << ' ' << emisNow_ << ' ' << oxMean_ << ' ' << oxMax_ << endl;
                }
                Sout.precision(oldPrec);
            }
        }
    }

    // ---- assemble the two sinks and apply the surface energy balance -------
    // Correlation: the per-face h_r computed at the start of the
    // step (the same values as in the lumped step). If they have
    // not been computed yet (first call after a restart, before any
    // lumped step), compute them from the current state.
    if (hRodCC_)
    {
        if (!hRodFaceSet_) computeOwnFaceH();
        // boiling faces: linearised Rohsenow flux (HFace_ = h_t);
        // free-convection faces: HFace_ = hRodFace_ (Churchill-Chu)
        H_ = boilingNB_ ? HFace_ : hRodFace_;
    }
    else
    {
        H_ = hRodNow_;   // h_r(t)
    }
    updateHField();   // output field
    emissivity_ = emisNow_;   // eps(t)
    // per-face emissivity from the oxide thickness of the face
    if (emisOxOn_)
    {
        oxFace_ = oxideOnPatch(patch.index());
        forAll(emissivity_, i)
        {
            emissivity_[i] = emissivityOfOxide(oxFace_[i]);
        }
    }
    T0conv_     = Tg_;
    // boiling faces: sink temperature T_ref = T_w - q_NB/h_t
    if (boilingNB_)
    {
        forAll(T0conv_, i)
        {
            if (nbFace_[i] > 0.5) T0conv_[i] = T0Face_[i];
        }
    }
    T0rad_      = crucible_ ? Tc_ : Twall_;

    const scalarField& Tb = *this;
    // Linearised radiation coefficient, exact factorisation of
    // eps sig (Tb^4 - Tr^4) = h_rad (Tb - Tr) with
    // h_rad = eps sig (Tb^2 + Tr^2)(Tb + Tr)
    // [F. P. Incropera et al., "Fundamentals of Heat and Mass
    // Transfer", 6th ed., Wiley, 2007, Eq. (1.9)].
    scalarField hRad =
        5.670374419e-8*emissivity_*(Tb*Tb + T0rad_*T0rad_)*(Tb + T0rad_);
    // Total exchange coefficient and effective sink temperature, so
    // that q = alphaN (Tb - T0eff) = H (Tb - T0conv) + hRad (Tb - T0rad).
    scalarField alphaN = H_ + hRad;
    T0eff_ = (H_*T0conv_ + hRad*T0rad_)/(alphaN + VSMALL);

    // Surface energy balance on a boundary face (conduction from the
    // cell centre = exchange with the sink):
    //     k deltaCoeff (T_P - T_b) = alphaN (T_b - T0eff)
    // gives  T_b = alpha T_P + (1 - alpha) T0eff  with
    //     alpha = alphaP/(alphaP + alphaN),  alphaP = k deltaCoeff
    // [Robin condition in finite volumes, e.g. F. Moukalled,
    // L. Mangani, M. Darwish, "The Finite Volume Method in
    // Computational Fluid Dynamics", Springer, 2016, Ch. 8].
    // With an anisotropic conductivity tensor k, the normal
    // component n.k.n is used.
    if (mesh.foundObject<volTensorField>(kappaName_))
    {
        const fvPatchField<tensor>& k =
            patch.lookupPatchField<volTensorField, tensor>(kappaName_);
        vectorField n = (patch.Sf()/patch.magSf());
        scalarField alphaP = ((n & k) & n)*deltaCoeffs;
        alpha_ = alphaP/(alphaP + alphaN);
    }
    else
    {
        const fvPatchField<scalar>& k =
            patch.lookupPatchField<volScalarField, scalar>(kappaName_);
        scalarField alphaP = k*deltaCoeffs;
        alpha_ = alphaP/(alphaP + alphaN);
    }

    fvPatchField<scalar>::updateCoeffs();
}


void timeDependentLumpedFluidSinkFvPatchScalarField::evaluate(const Pstream::commsTypes)
{
    if (!this->updated())
    {
        this->updateCoeffs();
    }

    // Boundary value T_b = alpha T_P + (1 - alpha) T0eff (see above).
    fvPatchField<scalar>::operator=
    (
        alpha_*patchInternalField() + (1 - alpha_)*T0eff_
    );

    fvPatchField<scalar>::evaluate();
}


// The four functions below give OpenFOAM the boundary value and the
// boundary gradient as linear functions of the cell value T_P:
//     T_b      = alpha T_P + (1 - alpha) T0eff
//     dT/dn|_b = deltaCoeff (T_b - T_P)
//              = (alpha - 1) deltaCoeff T_P + (1 - alpha) deltaCoeff T0eff
// "InternalCoeffs" multiply T_P, "BoundaryCoeffs" are the constants.
tmp<Field<scalar>>
timeDependentLumpedFluidSinkFvPatchScalarField::valueInternalCoeffs(const tmp<scalarField>&) const
{
    return tmp<scalarField>(new scalarField(alpha_));
}


tmp<Field<scalar>>
timeDependentLumpedFluidSinkFvPatchScalarField::valueBoundaryCoeffs(const tmp<scalarField>&) const
{
    return (1 - alpha_)*T0eff_;
}


tmp<Field<scalar>>
timeDependentLumpedFluidSinkFvPatchScalarField::gradientInternalCoeffs() const
{
    return (alpha_ - 1)*patch().deltaCoeffs();
}


tmp<Field<scalar>>
timeDependentLumpedFluidSinkFvPatchScalarField::gradientBoundaryCoeffs() const
{
    return (1 - alpha_)*patch().deltaCoeffs()*T0eff_;
}


// write() prints the BC into the time directories (e.g. 29/T), so
// that a restart rebuilds exactly the same BC and state.
void timeDependentLumpedFluidSinkFvPatchScalarField::write(Ostream& os) const
{
    fvPatchScalarField::write(os);

    os.writeEntryIfDifferent<word>("kappa", "k", kappaName_);
    os.writeEntry("fluid", fluid_);
    // New keywords; each coefficient is written as its table
    // (sub-dictionary) if one was given, otherwise as the
    // constant, so that a restart rebuilds the same inputs.
    if (!hRodDict_.empty())
    {
        os.beginBlock("hConvRodFluidSeries");
        hRodDict_.write(os, false);   // false: no extra braces
        os.endBlock();
    }
    else
    {
        os.writeEntry("hConvRodFluid", hRod_);
    }
    if (!hCruDict_.empty())
    {
        os.beginBlock("hConvFluidWallSeries");
        hCruDict_.write(os, false);
        os.endBlock();
    }
    else
    {
        os.writeEntry("hConvFluidWall", hCru_);
    }
    // Models and correlation settings (only when used), and the
    // per-face h_r with the inputs it was computed from, for
    // verification (not read back: recomputed at the next step).
    if (hRodCC_ || hCruCC_)
    {
        os.writeEntry("hConvRodFluidModel", hRodModel_);
        os.writeEntry("hConvFluidWallModel", hCruModel_);
        os.beginBlock("churchillChu");
        os.writeEntry("form", ccForm_);
        os.writeEntry("properties", ccProps_);
        if (hRodCC_) os.writeEntry("lengthRod", ccLengthRod_);
        if (hCruCC_) os.writeEntry("lengthWall", ccLengthWall_);
        if (ccCurv_ != "none")
        {
            os.writeEntry("curvature", ccCurv_);
            os.writeEntry("diameter", ccDiam_);
        }
        os.endBlock();
        if (hRodCC_)
        {
            hRodFace_.writeEntry("hRodFaceCC", os);
            TbForH_.writeEntry("TwallForHCC", os);
            // boiling model settings and per-face values
            if (boilingNB_)
            {
                os.writeEntry("boilingModel", boilingModel_);
                os.writeEntry("Csf", Csf_);
                nbFace_.writeEntry("boilingFaceNB", os);
                qNBFace_.writeEntry("qNBFaceNB", os);
                HFace_.writeEntry("HFaceNB", os);
                T0Face_.writeEntry("T0FaceNB", os);
                hOutFace_.writeEntry("hEffFaceNB", os);
            }
            os.writeEntry("TfluidForHCC", TfForH_);
            os.writeEntry("pForHCC", pForH_);
        }
    }
    // only when on, so that the time directories of the cases
    // without the field are unchanged
    if (writeHField_)
    {
        os.writeEntry("writeHField", writeHField_);
    }
    // The emissivity table if one was given, otherwise the constant.
    if (!emisDict_.empty())
    {
        os.beginBlock("emissivitySeries");
        emisDict_.write(os, false);
        os.endBlock();
    }
    else
    {
        os.writeEntry("emissivity", emis_);
    }
    // the eps(S) table and, per face, the emissivity and the oxide
    // thickness used at the last evaluation
    if (emisOxOn_)
    {
        os.beginBlock("emissivityOxide");
        emisOxDict_.write(os, false);
        os.endBlock();
        oxFace_.writeEntry("oxideThicknessOX", os);
        scalarField eF(oxFace_.size());
        forAll(eF, i) eF[i] = emissivityOfOxide(oxFace_[i]);
        eF.writeEntry("emissivityOX", os);
    }
    os.writeEntry("crucible", crucible_);
    os.writeEntry("gasScope", gasScope_);
    if (!sinkPatches_.empty()) os.writeEntry("sinkPatches", sinkPatches_);
    os.writeEntry("wedgeFactor", wedge_);
    // xH2O is meaningful only for a gas: written in gas mode only.
    if (!isLiquid_) os.writeEntry("xH2O", xH2O_);
    os.writeEntry("fluidVolume", Vgas_);   // new keyword
    os.writeEntry("fillPressure", P0_);
    os.writeEntry("initialTemperature", Tg0_);
    os.writeEntry("crucibleDensity", rhoC_);
    os.writeEntry("crucibleCp", cpC_);
    os.writeEntry("crucibleInnerRadius", rIn_);
    os.writeEntry("crucibleOuterRadius", rOut_);
    os.writeEntry("crucibleHeight", hgt_);
    os.writeEntry("wallTemperature", Twall_);
    os.writeEntry("writeLog", writeLog_);
    // Liquid pressure: the table (as a sub-dictionary) or the constant.
    if (isLiquid_)
    {
        if (!liquidPressureDict_.empty())
        {
            // writes  liquidPressureSeries { values (...); ... }
            os.beginBlock("liquidPressureSeries");
            liquidPressureDict_.write(os, false);   // false: no extra braces
            os.endBlock();
        }
        else
        {
            os.writeEntry("liquidPressure", liquidPressure_);
        }
    }
    // ring correction and ring mask of this patch, only when given
    if (ringOn_)
    {
        // inputs written back (restart) and the classification
        os.beginBlock("ringCorrection");
        os.writeEntry("hFactor", ringHFactor_);
        os.writeEntry("shoulderLength", ringShoulder_);
        os.writeEntry("tolerance", ringTol_);
        os.writeKeyword("rings") << nl << indent << token::BEGIN_LIST << incrIndent << nl;
        forAll(ringName_, k)
        {
            os.beginBlock(ringName_[k]);
            os.writeEntry("rInner", ringRIn_[k]);
            os.writeEntry("rOuter", ringROut_[k]);
            os.writeEntry("zMin", ringZLo_[k]);
            os.writeEntry("zMax", ringZHi_[k]);
            os.endBlock();
        }
        os << decrIndent << indent << token::END_LIST << token::END_STATEMENT << nl;
        os.endBlock();
        scalarField mask(patch().size(), 0.0), kindF(patch().size(), 0.0),
            lenF(patch().size(), 0.0);
        forAll(mask, i)
        {
            label k = -1, kind = 0;
            lenF[i]  = faceLengthAt(patch().index(), i, patch().Cf()[i], k, kind);
            mask[i]  = scalar(k + 1);
            kindF[i] = scalar(kind);
        }
        mask.writeEntry("ringFaceRC", os);      // ring index + 1, 0 outside the rings
        kindF.writeEntry("ringKindRL", os);     // 1 outer, 2 lower shoulder, 3 upper shoulder
        lenF.writeEntry("ringLengthRL", os);    // Churchill-Chu length of every face [m]
    }
    // gamma heating, only when given (restart rebuilds the same input)
    if (gammaOn_)
    {
        os.beginBlock("gammaHeating");
        os.writeEntry("pcfFluid", pcfFluid_);
        os.beginBlock("reactorPowerSeries");
        gammaPowerDict_.write(os, false);
        os.endBlock();
        os.endBlock();
    }

    // evolving state (for restart)
    os.writeEntry("Tgas", Tg_);
    os.writeEntry("Tcrucible", Tc_);
    os.writeEntry("tPrev", tPrev_);
    // Liquid mass, read back on a restart (never recomputed).
    if (isLiquid_) os.writeEntry("liquidMass", mLiq_);

    this->writeEntry("value", os);
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

makePatchTypeField
(
    fvPatchScalarField,
    timeDependentLumpedFluidSinkFvPatchScalarField
);

} // End namespace Foam

// ************************************************************************* //
