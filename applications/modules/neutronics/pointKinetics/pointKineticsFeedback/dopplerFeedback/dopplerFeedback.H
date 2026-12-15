/*--------------------------------------------------------------------------*\
|       ______ ______ _   __    |                                            |
|      / ____// ____// | / /    | foamForNuclear                             |
|     / /_   / /_   /  |/ /     | Website: https://gitlab.com/foamForNuclear |
|    / __/  / __/  / /|  /      |                                            |
|   /_/    /_/    /_/ |_/       |                                            |
|  Copyright (C) 2015 - 2022 EPFL                                            |
|                                                                            |
|  Built on OpenFOAM v2512                                                   |
|  Copyright 2011-2016 OpenFOAM Foundation, 2017-2025 OpenCFD Ltd.           |
------------------------------------------------------------------------------
License
    This file is part of foamForNuclear.

    foamForNuclear is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 2 of the License, or (at your
    option) any later version.

    foamForNuclear is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    This offering is not approved or endorsed by the OpenFOAM Foundation nor
    OpenCFD Limited, producer and distributor of the OpenFOAM(R)software via
    www.openfoam.com, and owner of the OPENFOAM(R) and OpenCFD(R) trademarks.

    This particular snippet of code is developed according to the developer's
    knowledge and experience in OpenFOAM. The users should be aware that
    there is a chance of bugs in the code, though we've thoroughly test it.
    The source code may not be in the OpenFOAM coding style, and it might not
    be making use of inheritance of classes to full extent.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.


Class
    Foam::neutronicsModels::dopplerFeedback

Description
    Doppler reactivity term of point kinetics, from the average fuel
    temperature \f$\bar{T}\f$ (fieldAverageFeedback) and its reference:

    \f[
        \rho_D = -\alpha_D \ln\left(\frac{\bar{T}}{\bar{T}_{ref}}\right)
        \quad \text{(law log)} ,
        \qquad
        \rho_D = \alpha_D \left(\sqrt{\bar{T}} - \sqrt{\bar{T}_{ref}}\right)
        \quad \text{(law sqrt)}
    \f]

    with the Doppler constant \f$\alpha_D\f$ (coefficient); the log law,
    for fast spectra, limits both temperatures to SMALL. With a non-zero
    coefficient, a reference temperature of 0 K or less (a field that no
    mapping fills before the first solve, or a wrong entry of reactorState)
    stops the run with an error naming the entry, whatever the law.

    Dictionary entries, besides those of fieldAverageFeedback:
    \table
        Property    | Description                 | Required | Default
        coefficient | Doppler constant [-]        | yes      |
        law         | log (fast spectrum) or sqrt | yes      |
    \endtable

\mainauthor
    Stefan Radman <stefanradman92@gmail.com; stefan.radman@epfl.ch;>;
    Carlo Fiorina <carlo.fiorina@outlook.com; carlo.fiorina@epfl.ch;>,
    EPFL (Switzerland); Thomas Guilbaud <thomas.guilbaud@epfl.ch>,
    EPFL/Transmutex SA (Switzerland): authors of the point-kinetics
    solver, from which the code was moved

\contribution
    Carlo Fiorina <carlo.fiorina@tamu.edu>, Texas A&M University (USA):
    class for the Doppler term

SourceFiles
    dopplerFeedback.C

\par Documentation
    dopplerFeedback.yaml

\*---------------------------------------------------------------------------*/

#ifndef dopplerFeedback_H
#define dopplerFeedback_H

#include "fieldAverageFeedback.H"
#include "Enum.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace neutronicsModels
{

/*---------------------------------------------------------------------------*\
                       Class dopplerFeedback Declaration
\*---------------------------------------------------------------------------*/

class dopplerFeedback
:
    public fieldAverageFeedback
{
public:

    // Public Data Types

        //- Doppler laws
        enum class dopplerLaw
        {
            log,        //!< -coefficient ln(T/Tref), fast spectrum
            sqrt        //!< coefficient (sqrt(T) - sqrt(Tref)), thermal
        };

        //- Names of the Doppler laws
        static const Enum<dopplerLaw> lawNames;


private:

    // Private Data

        //- Doppler constant [-]
        const scalar coefficient_;

        //- Doppler law
        const dopplerLaw law_;


protected:

    // Protected Member Functions

        //- Doppler reactivity [-]
        virtual scalar calcReactivity() override;


public:

    //- Runtime type information
    TypeName("dopplerFeedback");


    // Constructors

        //- Construct from the name of the term, its dictionary and the
        //  container
        dopplerFeedback
        (
            const word& name,
            const dictionary& dict,
            pointKineticsFeedback& feedback
        );


    //- Destructor
    virtual ~dopplerFeedback() = default;


    // Member Functions

        //- Reference of fieldAverageFeedback; FatalIOError when the
        //  coefficient is not 0 and the reference temperature is not
        //  positive, for both laws (the log law divides by it, the sqrt
        //  law would give coefficient sqrt(T) without a message)
        virtual void readReference(const dictionary& reactorState) override;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace neutronicsModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
