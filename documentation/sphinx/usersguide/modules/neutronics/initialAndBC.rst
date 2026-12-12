.. _userguide_neutronics_initialAndBC:

Fields, initial and boundary conditions
=======================================

The neutronics fields are read from ``<startTime>/<region>/`` and written to
``<time>/<region>/``. Group indices start from 0: ``fluxStar0``,
``fluxStar1``, ... for :math:`G` energy groups and ``prec0``, ... for
:math:`K` precursor groups. For each family a ``default*`` field gives the
initial value and the boundary conditions of every member that has no file of
its own; a member file, when present, takes precedence.

-------------------------------------------------------------------------------

Fields per solver
-----------------

"Required" fields must be present in the start time. Optional fields take the
value of their ``default*`` field, or the default value given.

.. list-table:: Flux and precursor fields
   :widths: 26 14 22 38
   :header-rows: 1

   * - Field
     - Unit
     - Solver
     - Read, written, role
   * - ``defaultFlux``
     - 1/(m\ :sup:`2` s)
     - diffusion, SP3, SN
     - required; template of ``fluxStar<g>``, ``flux<g>`` (and SN
       ``angularFlux_<g>_d<d>``); written
   * - ``fluxStar<g>``
     - 1/(m\ :sup:`2` s)
     - diffusion, SP3
     - optional; solved variable :math:`\phi^*_g = f_g \phi_g` (SP3:
       :math:`\Phi_0`); carries the boundary conditions; written
   * - ``defaultFlux2``, ``fluxStar2<g>``
     - 1/(m\ :sup:`2` s)
     - SP3
     - ``defaultFlux2`` required; second moment :math:`\Phi_2`; written.
       With 21 or more groups ``fluxStar2nd<g>`` (``fluxStar2nd0``,
       ``fluxStar2nd1``, ...), since ``fluxStar2<g>`` would be the name of
       ``fluxStar<g+20>``; a warning at start-up gives the names
   * - ``angularFlux_<g>_d<d>``
     - 1/(m\ :sup:`2` s)
     - SN
     - optional; angular flux of group :math:`g`, direction :math:`d`
       (:math:`d = 0 \dots 8N-1`, :math:`N` = ``discreteDirectionsOct``);
       written. Named ``angularFlux_<g>_<d>`` in earlier versions: a start
       time with files of those names and none of the new names stops with
       an error. Rename them in the time directory of the region (of each
       processor directory if decomposed), for example with
       ``for f in $(ls | grep -E '^angularFlux_[0-9]+_[0-9]+'); do mv $f
       $(echo $f | sed -E 's/^(angularFlux_[0-9]+)_/\1_d/'); done``
   * - ``flux<g>``
     - 1/(m\ :sup:`2` s)
     - spatial solvers
     - computed from the solved variable (the file content is overwritten);
       written
   * - ``flux<g>``
     - 1/(m\ :sup:`2` s)
     - PK
     - read if present and rescaled; otherwise created from
       ``oneGroupFlux`` (see :ref:`userguide_neutronics_pointKinetics`)
   * - ``oneGroupFlux``
     - 1/(m\ :sup:`2` s)
     - all
     - sum of ``flux<g>``; PK flux shape and feedback weight; default 1;
       written
   * - ``defaultPrec``
     - 1/m\ :sup:`3`
     - diffusion, SP3, SN, PK
     - optional, default 0; template of ``prec<k>``, ``precStar<k>`` and,
       for PK, ``precPK<k>``, ``precPKStar<k>``; written
   * - ``prec<k>``
     - 1/m\ :sup:`3`
     - diffusion, SP3, SN
     - optional; precursor density; solved variable for solid fuel,
       :math:`\alpha \tilde{C}_k` for liquid fuel; written
   * - ``precStar<k>``
     - 1/m\ :sup:`3`
     - diffusion, SP3, SN
     - optional; liquid fuel: solved variable :math:`\tilde{C}_k` (per unit
       fuel volume), carries the boundary conditions; written
   * - ``prec<k>``
     - 1/m\ :sup:`3`
     - PK
     - read if present and rescaled with the PK precursor powers
   * - ``precPKStar<k>``, ``precPK<k>``
     - W/m\ :sup:`3`
     - PK, liquid fuel
     - optional; precursor power density per unit fuel volume (solved) and
       per unit volume; written
   * - ``initOneGroupFlux``
     - 1/(m\ :sup:`2` s)
     - PK, liquid fuel
     - flux shape of the precursor source; read on restart; written
   * - ``defaultExternalSourceFlux``, ``externalSourceFlux<g>``
     - 1/(m\ :sup:`3` s)
     - diffusion
     - optional, default 0; external source of group :math:`g`; written when
       the source is active
   * - ``adjointDefaultFlux``
     - 1/(m\ :sup:`2` s)
     - adjoint
     - required; template of ``adjointFluxStar<g>``, ``adjointFlux<g>``
   * - ``adjointDefaultPrec``
     - 1/(m\ :sup:`2` s)
     - adjoint
     - optional, default 0; template of ``adjointPrecStar<k>``,
       ``adjointPrec<k>`` (unit of the importance)
   * - ``adjointFluxStar<g>``, ``adjointFlux<g>``, ``adjointPrecStar<k>``,
       ``adjointPrec<k>``
     - as above
     - adjoint
     - optional; solved and derived adjoint fields; written

.. list-table:: Other fields
   :widths: 26 14 22 38
   :header-rows: 1

   * - Field
     - Unit
     - Solver
     - Read, written, role
   * - ``powerDensity``, ``secondaryPowerDensity``
     - W/m\ :sup:`3`
     - all
     - output of the spatial solvers (see
       :ref:`userguide_neutronics_formulation`); for PK read or mapped in, then
       rescaled; default 0; written
   * - ``TFuel``, ``TClad``, ``TCool``, ``TStruct``, ``TStructMech``
     - K
     - all
     - coupling fields, normally mapped from other regions; default 0;
       written
   * - ``rhoCool``
     - kg/m\ :sup:`3`
     - all
     - coolant density, mapped; default :math:`10^{-15}`; written
   * - ``disp``
     - m
     - spatial solvers
     - displacement, mapped from the thermo-mechanics; default 0; written
   * - ``U``
     - m/s
     - liquid fuel
     - fuel velocity, mapped; default 0
   * - ``alpha``, ``nut``, ``mu``
     - \-, m\ :sup:`2`/s, kg/(m s)
     - liquid fuel
     - fuel volume fraction (default 1); turbulent kinematic viscosity
       :math:`\nu_t` of the precursor diffusion coefficient (default 0;
       ``2D_MSFR`` and ``1D_MSR_pointKinetics`` map into it the fluid field
       ``nut``, the laminar ``1D_thermalMSR_pointKinetics`` maps nothing; PK
       writes it); dynamic viscosity (default 0; PK: the value of ``mu`` in
       *nuclearData*, replaced by the mapped field when ``regionsDict`` maps
       ``mu``). Mapped; the spatial solvers do not read them from the start
       time. Earlier versions had a field ``alphat`` [kg/(m s)] in place of
       ``nut``; a mapping into it stops the run at start-up
   * - ``<xsVariable>``
     - \-
     - spatial solvers
     - field created for a name of ``xsVariables`` that is not a field of the
       region; read if present, default 0; written
   * - ``neutroSource``, ``delayedNeutroSource``
     - 1/(m\ :sup:`3` s)
     - SN
     - fission and delayed sources; written

SN writes :math:`8 N G` angular-flux files per written time and per processor
(``Godiva_SN``, :math:`N = 4`, :math:`G = 23`: 736 files). On clusters with a
file-count quota, write seldom or reconstruct and delete the processor
directories.

-------------------------------------------------------------------------------

Initial conditions
------------------

* Eigenvalue mode: any positive initial flux (``internalField uniform 1``) is
  normalised to the target power at the first time step.
* SP3: the scalar flux is :math:`(\Phi_0 - 2\Phi_2)/f`, so ``defaultFlux2``
  should start at 0. With ``defaultFlux`` and ``defaultFlux2`` both 1 the
  initial scalar flux is -1.
* Transient mode: restart from the time written by the eigenvalue run, which
  contains the converged fluxes, precursors and *reactorState*.
* Solid-fuel precursors need no input for an eigenvalue run.
* Liquid fuel (spatial solvers): the initial values and boundary conditions of
  the precursors come from ``precStar<k>`` or ``defaultPrec``. The ``prec<k>``
  files are not used as initial condition, because ``prec<k>`` is recomputed
  from ``precStar<k>``.

-------------------------------------------------------------------------------

Boundary conditions
-------------------

Boundary conditions apply to the solved variables: ``fluxStar<g>`` (or
``defaultFlux``), ``fluxStar2<g>`` (or ``defaultFlux2``), the angular fluxes
through ``defaultFlux``, ``adjointFluxStar<g>`` (or ``adjointDefaultFlux``),
and for liquid fuel ``precStar<k>``, ``precPKStar<k>`` (or ``defaultPrec``).
``fluxStar<g>`` and ``flux<g>`` differ only where discontinuity factors are
not 1 (:ref:`Fiorina et al., 2016 <FIORINA2016212>`).

**Diffusion, SP3 and adjoint: vacuum and albedo.** Use the condition
:ref:`albedoSP3 <albedoSP3FvPatchField>`. On the zeroth moment (diffusion, SP3
:math:`\Phi_0`, adjoint) it imposes the Marshak condition

.. math::

   -D\,\frac{\partial \phi^*}{\partial n} = \gamma\,\big(\phi^* - c\,\Phi_2\big),
   \qquad
   \gamma = \frac{1-a}{2\,(1+a)}

with :math:`a` the albedo (ratio of the returning to the outgoing partial
current), :math:`\gamma = 0.5` for vacuum, and :math:`c = 3/4` for SP3 (0 for
diffusion and adjoint). With ``forSecondMoment true`` it applies the
Marshak condition of the second SP3 moment (from the half-range moments of the
P3 angular flux)

.. math::

   -\frac{9}{35\,\Sigma_t}\,\frac{\partial \Phi_2}{\partial n}
   = \gamma\,\Big(\frac{21}{20}\,\Phi_2 - \frac{3}{20}\,\phi^*\Big)

with :math:`\Phi_2` the second moment and :math:`\phi^*` the zeroth moment
(:math:`\Phi_0` in :ref:`the SP3 equations <userguide_neutronics_formulation>`;
:math:`9/(35\,\Sigma_t)` is the diffusion coefficient of the second-moment
equation written there divided by 5/3). For :math:`\gamma = 0.5` the two
conditions give the outward currents :math:`\phi^*/2 - 3\Phi_2/8` and
:math:`21\Phi_2/40 - 3\phi^*/40`. In SP3 the condition of each
moment takes the other moment of the latest inner iteration. The face value
(written in the time folders, and read by the condition of the other moment)
is the value of the boundary cell extrapolated to the face with the normal
gradient that the condition gives: on the zeroth moment
:math:`\phi^*_b = \phi^*_P - (\gamma d/D)(\phi^*_P - c\,\Phi_{2,b})`, with
:math:`d` the distance between the cell centre and the face.

By default the condition is applied with the value :math:`\phi^*_P` of the
boundary cell instead of the face value, as written above, which makes the
boundary current larger by the factor :math:`1 + \gamma\,d/D` (first order
in :math:`d`). With ``faceConsistent true`` it is applied with the face value,
:math:`-D\,(\phi^*_b - \phi^*_P)/d = \gamma\,(\phi^*_b - c\,\Phi_{2,b})`, so that

.. math::

   \phi^*_b = \frac{\phi^*_P + (\gamma d/D)\,c\,\Phi_{2,b}}{1 + \gamma d/D},

and likewise on the second moment, where the factor is
:math:`1 + (21/20)\,\gamma\,d\,/\,(9/(35\,\Sigma_t))`. On a bare slab
(one group, 1.5 m, :math:`\gamma = 0.5` at both ends, :math:`D` = 0.1275 m)
with 15 cells (:math:`\gamma d/D` = 0.20) keff differs from the analytical
value by -556 pcm in diffusion and -457 pcm in SP3 by default, and by +18 and
+26 pcm with ``faceConsistent true``; the difference decreases as :math:`d`
by default and as :math:`d^2` with ``faceConsistent true`` (-5.3 and +0.002
pcm in diffusion with 1500 cells).

.. list-table::
   :widths: 22 18 60
   :header-rows: 1

   * - Keyword
     - Default
     - Meaning
   * - ``gamma``
     - 0.5
     - :math:`\gamma`; 0.5 is vacuum, 0 is reflection
   * - ``diffCoeffName``
     - ``Dalbedo``
     - name of the diffusion-coefficient field; keep the default (earlier
       versions had the default ``diffCoeffName``, which names no field and
       stopped the run)
   * - ``fluxStarAlbedo``
     - ``fluxStarAlbedo``
     - name of the field of the other SP3 moment; keep the default
   * - ``forSecondMoment``
     - ``false``
     - ``true`` on ``fluxStar2<g>`` and ``defaultFlux2`` (SP3)
   * - ``faceConsistent``
     - ``false``
     - ``true`` applies the condition with the face value instead of the
       value of the boundary cell; set it on both moments in SP3. Written to
       the time folders only when ``true``
   * - ``value``
     - required
     - face values when the field is read: a run started from a written
       time continues with the written face values (in SP3 the condition of
       each moment uses the face values of the other). The face values of
       ``defaultFlux`` and ``defaultFlux2`` are computed from their internal
       values when they are read. Earlier versions recomputed the face
       values of every field when it was read, so that SP3 with the
       condition on both moments changed at the first iteration after a
       restart

.. code-block:: cpp

   outerWall
   {
       type            albedoSP3;
       gamma           0.5;            // vacuum
       diffCoeffName   Dalbedo;
       fluxStarAlbedo  fluxStarAlbedo;
       forSecondMoment false;          // true in defaultFlux2 (SP3)
       value           uniform 1;
   }

The fields ``Dalbedo`` and ``fluxStarAlbedo`` are created by the diffusion,
SP3, adjoint and point-kinetics solvers (point kinetics creates them so that
``flux<g>`` files with this condition can be read). SN does not create them, so
``albedoSP3`` cannot be used with SN.

**Reflection and symmetry (diffusion, SP3, adjoint).** ``zeroGradient``, or
the geometric patch types (``symmetryPlane``, ``wedge``, ``empty``,
``cyclic``) of the mesh. SN has no reflective or albedo condition:
``zeroGradient`` or ``symmetryPlane`` on an angular flux gives each direction
its own cell value at the face, where reflection would require the value of
the mirrored direction. The tutorial ``Godiva_SN`` uses vacuum on all
boundaries.

**SN vacuum.** Zero incoming angular flux, with the face flux ``facePhi`` of
each direction:

.. code-block:: cpp

   ".*"
   {
       type        inletOutlet;
       phi         facePhi;
       inletValue  uniform 0;
       value       uniform 0;
   }

**Liquid-fuel precursors.** Use conditions consistent with the flow, for
example ``zeroGradient`` at walls and outlets.

.. note::

   Known defects of ``albedoSP3``, with :math:`P` the boundary cell and
   :math:`d` the distance between its centre and the face:

   * With ``faceConsistent false`` (the default) the condition is imposed at
     the cell centre instead of the face, which multiplies the boundary
     current by about :math:`1 + \gamma\,d/D`. This effect decreases with
     the size of the boundary cells. Where :math:`\gamma\,d/D > 1` the face
     value is negative. ``faceConsistent true`` removes it.
