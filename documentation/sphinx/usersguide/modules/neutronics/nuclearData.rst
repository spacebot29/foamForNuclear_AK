.. _userguide_neutronics_nuclearData:

The *nuclearData* dictionary
============================

``constant/<region>/nuclearData`` is required by every neutronics solver. The
four spatial solvers (diffusion, SP3, SN, adjoint) read the cross-section
format described on this page, through the class :ref:`XS <XS>`. The
point-kinetics solver reads a different set of entries from the same file,
among them the block ``reactivityFeedback`` of its reactivity terms: see
:ref:`Keywords of nuclearData <userguide_neutronics_pointKinetics>` on the
point-kinetics page. A file can hold both sets, as in the tutorials that run a
spatial solver and then point kinetics; each solver ignores the entries of
the other. All values are in SI units: cross-sections in 1/m, not 1/cm.

-------------------------------------------------------------------------------

Structure
---------

.. code-block:: cpp

   energyGroups    2;          // G, default 1
   precGroups      6;          // K, default 1

   xsVariables                 // fields used for the parametrisation, with their law
   {
       TFuel       log;
       rhoCool     lin;
   }

   states
   (
       reference               // first state, must be called reference
       {
           TFuel   900;        // a value for every variable of xsVariables
           rhoCool 4125;

           zones
           (
               fuel
               {
                   fuelFraction    0.5;
                   IV              nonuniform List<scalar> 2 (5.1e-8 2.8e-6);
                   ...
               }
               reflector
               {
                   ...
               }
           );
       }

       TFuel1200               // any name
       {
           TFuel   1200;       // rhoCool takes the reference value
           #include "XS_TFuel1200"     // inserts the zones of this state
       }
   );

* ``energyGroups`` and ``precGroups`` set :math:`G` and :math:`K` for all
  zones.
* ``xsVariables`` lists the fields on which the cross-sections depend, each
  with its law (see `Parametrisation`_). It is required; give
  ``xsVariables {}`` for cross-sections without dependence.
* ``states`` is a list of dictionaries. The first state must be called
  ``reference``, otherwise the run stops with
  ``First XS state must be 'reference'``. The reference state must give a value
  for each variable of ``xsVariables``; another state that omits a variable
  takes the reference value. A state gives only ``zones`` and values of the
  variables of ``xsVariables``: another key (for example ``Tfuel`` for
  ``TFuel``, which would otherwise leave the state at the reference value of
  that variable) stops the run with an error naming the state and the key.
* Each state contains a list ``zones`` with one dictionary per cellZone; a
  zone listed twice in a state stops the run with an error. A perturbed state
  may list only some of the zones; a zone absent from the reference state is
  ignored there with a warning. An empty ``states`` list stops the run with an
  error.
* A top-level ``zones`` list (format of old versions) stops the run with a
  message showing the ``states`` format.
* ``fluidRegionName`` (optional, liquid fuel): the fluid region whose
  ``alphaPhi`` gives the precursor face flux; without it the entry of
  *neutronicsProperties* is used, else ``fluidRegion``
  (:ref:`userguide_neutronics_formulation`).

**Cell zones.** Every cellZone of the neutronics mesh must appear in the
reference state; otherwise the run stops with
``Zone <name> of the mesh has no entry in nuclearData``. Every cell must
belong to a zone listed in the reference state; otherwise the run stops with
an error that gives the number of such cells (their cross-sections would keep
the value 1 in SI units). A zone of the reference state that is not in the
mesh gives the warning ``mesh zone: <name> does not exists`` once at
start-up, which is expected for a fully withdrawn control rod.

-------------------------------------------------------------------------------

Zone entries
------------

Vectors over groups are ``nonuniform List<scalar> G (...)`` or
``uniform <value>``. Entries marked "every state" are interpolated between the
states; entries marked "reference" are read from the reference state only
(values in other states are ignored).

.. list-table::
   :widths: 27 13 14 14 32
   :header-rows: 1

   * - Keyword
     - Size
     - Unit
     - Read from
     - Notes
   * - ``IV``
     - G
     - s/m
     - reference
     - inverse neutron velocity
   * - ``D``
     - G
     - m
     - every state
     - diffusion coefficient
   * - ``nuSigmaEff``
     - G
     - 1/m
     - every state
     - neutron production cross-section
   * - ``sigmaPow``
     - G
     - J/m
     - every state
     - energy per fission times fission cross-section
   * - ``sigmaRemoval``
     - G
     - 1/m
     - every state
     - total minus within-group scattering
   * - ``scatteringMatrixP0`` ... ``scatteringMatrixP<L>``
     - G x G
     - 1/m
     - every state
     - row = departure group, column = arrival group; orders 0 to
       ``legendreMoments``
   * - ``chiPrompt``, ``chiDelayed``
     - G
     - \-
     - every state (reference value used)
     - prompt and delayed fission spectra; must be present in every state
       listed, but only the reference value is used
   * - ``discFactor``
     - G
     - \-
     - reference
     - discontinuity factors; give 1 when not used
   * - ``integralFlux``
     - G
     - any (ratios only)
     - reference
     - zone-integrated flux of the reference calculation, for the adjustment
       of discontinuity factors; required even when not used; with
       ``adjustDiscFactors true`` it must be positive in the zones with
       ``dfAdjust true`` (groups of ``groupsWoDF`` excepted), the run stops
       otherwise
   * - ``Beta``
     - K
     - \-
     - reference
     - delayed neutron fractions; the total is computed
   * - ``lambda``
     - K
     - 1/s
     - reference
     - precursor decay constants
   * - ``fuelFraction``
     - scalar
     - \-
     - reference
     - fuel volume per zone volume, default 1 (see :ref:`power density
       <userguide_neutronics_formulation>`)
   * - ``secondaryPowerVolumeFraction``
     - scalar
     - \-
     - reference
     - volume fraction of the material that receives the secondary power,
       default 1
   * - ``fractionToSecondaryPower``
     - scalar
     - \-
     - reference
     - fraction of the power deposited in that material, default 0
   * - ``dfAdjust``
     - bool
     - \-
     - reference
     - include this zone in the adjustment of discontinuity factors, default
       ``true``

A scattering matrix is written as a square matrix, for two groups

.. code-block:: cpp

   scatteringMatrixP0  2 2 ( ( 2.40e+01  1.71e+00 )
                             ( 0.00e+00  3.19e+01 ) );

where row 0, column 1 is the scattering from group 0 to group 1; a matrix of
another size than :math:`G \times G` stops the run at start-up with an error
naming the zone, the state and the keyword. The diffusion
solver uses only the off-diagonal terms. SP3 and SN use the diagonal through
:math:`\Sigma_t = \Sigma_r + \Sigma^{(0)}_{g \to g}`, so ``sigmaRemoval`` and
the diagonal of ``scatteringMatrixP0`` must be consistent. The matrices of
order 1 to ``legendreMoments`` (*neutronicsProperties*, default 0) are read by
every spatial solver but used only by SN.

``fractionToSecondaryPower`` sends part of the power to a second material, for
example the graphite of a liquid-fuel reactor or the coolant of a solid-fuel
reactor. The field ``secondaryPowerDensity`` is then non-zero and is mapped to
the thermal-hydraulics like ``powerDensity``, which carries the rest of the
power (formulas in :ref:`userguide_neutronics_formulation`).

-------------------------------------------------------------------------------

Parametrisation
---------------

At every call of the solver the cross-sections of each cell are interpolated
between the states, using the values of the ``xsVariables`` fields in that
cell. The entries ``IV``, ``discFactor``, ``integralFlux``, ``Beta``,
``lambda``, the fractions and the spectra are not interpolated.

**Variables.** Each key of ``xsVariables`` is the name of a field of the
neutronics region, usually a field mapped from another region: ``TFuel``,
``TClad``, ``TCool``, ``TStruct``, ``TStructMech`` [K], ``rhoCool``
[kg/m\ :sup:`3`] (see :ref:`userguide_neutronics_coupling`). A name that is
not a field of the region creates a new dimensionless field, read from
``<startTime>/<region>/<name>`` if present and 0 otherwise, which can then be
mapped from another region. A misspelled name (``Tfuel`` for ``TFuel``)
therefore gives a field of zeros, without an error, and the cross-sections are
extrapolated to the value 0 of that variable (0.01 with the ``log`` law). Two
names are computed from the displacement field ``disp`` [m] (mapped from the
thermo-mechanics, see :ref:`userguide_neutronics_coupling`), with
:math:`\mathbf{a}` the unit vector of ``axialOrientation``
(*neutronicsProperties*, default (0 0 1), divided by its length):

* ``axExp``: axial strain,
  :math:`\nabla(\mathbf{d}\cdot\mathbf{a})\cdot\mathbf{a}`;
* ``radExp``: radial strain, half the divergence of the displacement with its
  axial component removed,
  :math:`\nabla\cdot\left(\mathbf{d} - (\mathbf{d}\cdot\mathbf{a})\,\mathbf{a}\right)/2`.

State values of ``axExp`` and ``radExp`` are strains (0.01 = 1 %). Known
defect: on a patch of ``disp`` that computes its value at each evaluation from
a prescribed value or gradient (``uniformFixedValue``, ``fixedGradient``),
``radExp`` keeps the axial component of that value or gradient (see
:ref:`userguide_neutronics_limitations`).

**Laws.** The law of each variable transforms both the field values and the
state values before the interpolation:

* ``lin``: no transformation;
* ``log``: natural logarithm, with the field limited to at least 0.01 (in its
  unit) before the logarithm; usual for the fuel temperature (Doppler);
* ``sqrt``: square root, with the field limited to at least 0.

The law must be written exactly ``lin``, ``log`` or ``sqrt``; another word
stops the run at start-up with an error naming the variable. The value of a
variable in a state (the reference value where the state gives none) must be
above 0 for the ``log`` law and 0 or above for the ``sqrt`` law; otherwise the
run stops with an error naming the state and the variable.

**Interpolation.** The interpolation uses polyharmonic-spline radial basis
functions, :math:`\phi(r)` with :math:`r` the distance between the current
point and a state in the space of the transformed variables. The kernel is set
by ``polyharmonicSplineMode`` in *neutronicsProperties*:

:``1`` (default): :math:`\phi(r) = r`; with one variable the interpolation is
                  piecewise linear between the states, and outside their
                  range it follows the straight line through the two extreme
                  states, not the end segment, in the variable transformed
                  by its law. With the law ``lin``, values 5.5675, 5.6 and
                  5.7 at 900, 1200 and 1500 K give 5.76625 at 1800 K, where
                  the last segment gives 5.8; with the law ``log``, 5.7473
                  and 5.7817.
:``2``: :math:`\phi(r) = r^2 \ln r`
:``3``: :math:`\phi(r) = r^3`

Another value stops the run at start-up with an error. Mode 4,
:math:`\phi(r) = r^4 \ln r`, is refused as well: it needs a quadratic
polynomial part, which the interpolation does not have, and for some spacings
of the states its system is singular (with the ``log`` law and three states in
the ratio 1.487, the interpolated value was :math:`-5 \times 10^{12}`).

.. figure:: ../../../images/fig_RBF_interpolationOrders.png
    :width: 500
    :alt: Effect of the polyharmonic-spline order on the interpolation of an arbitrary set of cross-section points.

    Effect of the polyharmonic-spline order on the interpolation of an
    arbitrary set of cross-section points.

A variable is used for an entry only if its value differs between the states
that give that entry; with a single state the reference values are used.
With several variables the distance combines the transformed values in their
own units, without normalisation: the result depends on the units and laws
chosen (for example K and kg/m\ :sup:`3`). States that vary one variable at a
time around the reference, plus states that vary several variables together
where cross-effects matter, are the usual choice.

The states that give a zone must be distinct points in the transformed
variables and must vary the varied variables independently: for :math:`n`
varied variables, :math:`n+1` states or more that do not lie on one line
(one plane, ...) of that space. Two states of a zone with the same values,
or states that change several variables only together (for example the
reference and one state that changes both ``TFuel`` and ``rhoCool``), make
the interpolation singular; the run then stops at start-up with an error
naming the zone, the states and the variables. States close to one line pass
this check, and the interpolation can then give values far from those of the
states: with the law ``lin`` for both variables and ``nuSigmaEff`` 5.5675,
5.6 and 5.7 1/m at three states of the ``TFuel``-``rhoCool`` plane, the third
0.05 kg/m\ :sup:`3` off the line through the other two, the value at a point
6.7 kg/m\ :sup:`3` off that line was 14.58 1/m, and :math:`k_\mathrm{eff}`
2.57.

**Exclusions.** ``doNotParametrize`` (*neutronicsProperties*, list of group
indices starting from 0) keeps the reference cross-sections for the listed
groups: for a listed group :math:`g`, ``D``, ``nuSigmaEff``, ``sigmaPow``,
``sigmaRemoval`` of :math:`g` and the scattering from :math:`g` (row
:math:`g` of the matrices, the reactions of the neutrons of :math:`g`); the
scattering into :math:`g` from another group is interpolated. An index outside
0 to ``energyGroups`` - 1 stops the run at start-up with an error that names
the keyword, the index and ``energyGroups``.

``isReadXS true`` (*neutronicsProperties*) uses cross-section fields read from
the start time instead of the interpolation: ``D<g>``, ``nuSigmaEff<g>``,
``sigmaPow<g>``, ``sigmaRemoval<g>``, ``chiPrompt<g>``, ``chiDelayed<g>`` and
``sigmaFromToP<l>_<g'>_<g>`` must be in ``<startTime>/<region>`` (for example
written by an earlier run with ``isWriteXS true``); otherwise the run stops at
start-up with an error that lists the missing files. These fields keep the
values read for the whole run: they are not interpolated, and the cells of a
moving control rod do not take the cross-sections of the other zone
(*CRmove*). ``IV``, ``Beta``, ``lambda``, the fractions and the discontinuity
factors still come from *nuclearData*, and a moving control rod swaps them.
``isReadXS true`` together with ``isLowMemory true`` stops with an error.

``isWriteXS true`` writes the interpolated fields at every write time:
``D<g>``, ``nuSigmaEff<g>``, ``sigmaPow<g>``, ``sigmaRemoval<g>``,
``chiPrompt<g>``, ``chiDelayed<g>`` and ``sigmaFromToP<l>_<g'>_<g>``
(scattering of order :math:`l` from :math:`g'` to :math:`g`; not with
``isLowMemory true``).

-------------------------------------------------------------------------------

Discontinuity factors
---------------------

The spatial solvers (except SN) solve for :math:`\phi^*_g = f_g \phi_g`, which
is continuous across zones, and the discontinuity factor :math:`f_g` of each
zone comes from ``discFactor`` (:ref:`Fiorina et al., 2016 <FIORINA2016212>`).
Boundary conditions apply to :math:`\phi^*_g` (fields ``fluxStar<g>``).

With ``adjustDiscFactors true`` (*neutronicsProperties*) the factors are
recomputed after each eigenvalue iteration (diffusion, SP3 and adjoint) so that
the zone-integrated fluxes reproduce the ratios of ``integralFlux``:

.. math::

   f_{z,g} = \frac{\int_{z} \phi^*_g\,dV \,\Big/ \sum_{z' \in A} \int_{z'} \phi^*_g\,dV}
                  {I_{z,g} \,\Big/ \sum_{z' \in A} I_{z',g}}

where :math:`I_{z,g}` is ``integralFlux`` of zone :math:`z` and :math:`A` the
set of zones with ``dfAdjust true`` (default). In SP3, :math:`\phi^*_g` is
:math:`f_g \phi_g = \Phi_0 - 2\Phi_2` (``fluxStar<g>`` minus twice
``fluxStar2<g>``), so that the zone integrals of the scalar flux reproduce the
ratios of ``integralFlux``. Zones with ``dfAdjust false`` keep their
``discFactor``; ``adjustDiscFactors true`` with no zone with ``dfAdjust true``
stops the run at start-up. Groups listed in ``groupsWoDF`` (indices starting
from 0) are not adjusted; an index outside 0 to ``energyGroups`` - 1 stops
the run at start-up, also with ``adjustDiscFactors false``. The log prints
``discFactorList: zone <z>, energy <g>: <f>`` for each zone and group. The
ratios of ``integralFlux`` must be within reach of the model: a ratio that the
solver cannot produce drives a factor towards 0 or infinity while the flux
solves stop iterating, so that keff and the ratio look converged. A warning
names the zone and the group, once per run, when an adjusted factor falls
below 0.01, rises above 100 or takes the other sign than at the start. The
adjustment is not supported with moving control rods (*CRmove*): it
integrates each zone over its own cells, while the rod and follower cells
beyond the tip take the factor of the other zone.

With ``adjustDiscFactors true`` the factors of the zones are written at each
write time to ``<time>/uniform/discontinuityFactors`` (one list per zone, with
``writePrecision`` digits, after the adjustment of that time step), and the
fields ``discFactor<g>`` (the factors used in the solve of that time step) are
written for inspection. A run that starts from a time with this file takes
the factors of its zones (``Discontinuity factors read from <file>`` in the
log), so that a restart continues from the adjusted factors; with
``adjustDiscFactors false`` it then keeps them fixed, and it writes them again
at each write time. A zone that the file does not list takes its
``discFactor`` with a warning. With ``useGivenDiscFactors true``
(*neutronicsProperties*) the run takes the ``discFactor`` of *nuclearData* and
ignores the file. This file and *reactorState* are in ``<time>/uniform`` of
the case folder, which ``decomposePar`` puts into the processor folders only
when it decomposes several regions in one call (``-allRegions``): after
``decomposePar -region <region>``, a parallel run from that time (for example
a restart from a serial run) starts from the ``discFactor`` of *nuclearData*
without a message, unless ``<time>/uniform`` is copied into each
``processor<N>/<time>``.

-------------------------------------------------------------------------------

Preparing the data
------------------

Few-group constants can be generated with any lattice or Monte Carlo code, for
example `Serpent <https://serpent.vtt.fi/docs/>`_ or
`OpenMC <https://docs.openmc.org/en/stable/>`_. The repository provides:

:``tools/serpentToFoam``: Octave scripts (``serpent2.1.23``) and a Python
    converter (``SerpentToFoamXS/SerpentToFoamXS.py``) that convert Serpent
    output into *nuclearData* files
    (`serpentToFoam <https://gitlab.com/foamForNuclear/foamForNuclear/-/tree/develop/tools/serpentToFoam>`_).
:``tools/openmcToFoam``: a Python package that converts OpenMC multigroup
    output
    (`openmcToFoam <https://gitlab.com/foamForNuclear/foamForNuclear/-/tree/develop/tools/openmcToFoam>`_).

The same conversions are available in the Python API
(:ref:`its nuclear data section <pythonapi_base>`). Example with Serpent:

.. code-block:: python

   import foamForNuclear as ffn

   reference = ffn.nuclearData.NuclearDataState(
       "reference",
       parameters={"TFuel": 900, "rhoCool": 4125},
   )
   reference.read_from_serpent(
       outputFilename="path/to/serpent/main_res.m",
       universes=[
           # (Serpent universe, cellZone, fuel volume fraction)
           ("uFuel",  "fuel",      1),
           ("uClad",  "cladding",  0),
           ("uWater", "water",     0),
       ],
   )
   neutronicsSolver.nuclearData.add_state(reference)

The keys of ``parameters`` become the variables of ``xsVariables`` and must be
exact field names of the neutronics region (for example ``TFuel``). An existing
file is read with
``neutronicsSolver.nuclearData.import_from_openfoam("path/to/nuclearData")``.
The tutorial ``pythonapi/tutorials/developmentCases/test_fuelPin_monteCarlo``
shows the extraction from both codes.

Complete files: tutorials ``reactorCases/3D_SmallESFR`` (diffusion, with
``axExp`` and ``radExp``), ``reactorCases/2D_MSFR`` (liquid fuel),
``reactorCases/3D_KIWI-B-4E`` (SP3) and ``reactorCases/Godiva_SN`` (SN, P3
scattering).
