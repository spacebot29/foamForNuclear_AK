.. _usersguide_MHD_formulation:

Formulation
===========

This page gives the equations solved by the MHD module, in the form in which
they are implemented. Vectors are in bold. :math:`\hat{\mathbf{n}}` is the
unit normal of a boundary face, pointing out of the fluid (into the wall).
Face values are marked with the subscript :math:`f`, cell-centre values with
:math:`c`. :math:`\mathbf{S}_f` is the face-area vector and :math:`V_c` the
cell volume.

-------------------------------------------------------------------------------

.. rubric:: Inductionless approximation

When the magnetic Reynolds number :math:`\mathrm{Rm} = \mu_0\sigma u_0 L` is
small, the field induced by the currents in the liquid is negligible compared
with the imposed field, and :math:`\mathbf{B} = \mathbf{B}_0` in the momentum
equation. :math:`\mathbf{B}_0` is read from ``0/<region>/B0`` and is constant
in time. It may vary in space; it should satisfy
:math:`\nabla\cdot\mathbf{B}_0 = 0` and, in the fluid,
:math:`\nabla\times\mathbf{B}_0 = 0` (field of external coils).

Ohm's law for a moving conductor and charge conservation,

.. math::

   \mathbf{j} = \sigma\left(-\nabla\phi + \mathbf{u}\times\mathbf{B}_0\right),
   \qquad \nabla\cdot\mathbf{j} = 0,

give a Poisson equation for the electric potential :math:`\phi` (field
``Pot``):

.. math::

   \nabla\cdot\left(\sigma\nabla\phi\right) = \nabla\cdot\left[\sigma\left(\mathbf{u}\times\mathbf{B}_0\right)\right].

-------------------------------------------------------------------------------

.. rubric:: Fluid region (onePhaseMHD)

The fluid solver follows the :math:`p_{rgh}` formulation of
``buoyantPimpleFoam``:

.. math::

   p = p_{rgh} + \rho\,gh, \qquad gh = \mathbf{g}\cdot\mathbf{r} + |\mathbf{g}|\,h_{ref}.

Mass, momentum and energy are

.. math::

   \frac{\partial\rho}{\partial t} + \nabla\cdot(\rho\mathbf{u}) = 0,
   \qquad \rho = \rho(p, T),

.. math::

   \frac{\partial(\rho\mathbf{u})}{\partial t} + \nabla\cdot(\rho\mathbf{u}\mathbf{u})
   - \nabla\cdot\boldsymbol{\tau}_{\mathrm{eff}}
   + \sigma|\mathbf{B}_0|^2\,\mathbf{u}
   = -\nabla p_{rgh} - gh\,\nabla\rho + \mathbf{F}_L
   + \sigma|\mathbf{B}_0|^2\,\mathbf{u}^{*} + \mathbf{S}_U,

.. math::

   \frac{\partial(\rho h)}{\partial t} + \nabla\cdot(\rho\mathbf{u}h)
   + \frac{\partial(\rho K)}{\partial t} + \nabla\cdot(\rho\mathbf{u}K)
   - \frac{\partial p}{\partial t} - \nabla\cdot\left(\alpha_{\mathrm{eff}}\nabla h\right)
   = \frac{\mathbf{j}_c\cdot\mathbf{j}_c}{\sigma} + S_h,

with :math:`K = |\mathbf{u}|^2/2`, :math:`\mathbf{F}_L` the Lorentz force
(below), :math:`\mathbf{S}_U` and :math:`S_h` the fvOptions sources. The
thermophysical model gives :math:`\rho`, :math:`h` and :math:`T`; the
turbulence model gives :math:`\boldsymbol{\tau}_{\mathrm{eff}}` and
:math:`\alpha_{\mathrm{eff}}`. If the energy variable is the internal energy,
the pressure-work term is :math:`\nabla\cdot(p\,\mathbf{u})`.

**Semi-implicit damping.** The term :math:`\sigma|\mathbf{B}_0|^2\mathbf{u}`
appears implicitly on the left-hand side and explicitly, with the latest
iterate :math:`\mathbf{u}^{*}`, on the right-hand side. The two cancel at
convergence. The implicit part adds the order of magnitude of the Lorentz
damping to the diagonal of the momentum matrix and stabilises the coupling
between velocity and Lorentz force. It is isotropic: it also acts on the
velocity component parallel to :math:`\mathbf{B}_0`, on which the physical
Lorentz force does not act, and it enters the pressure-velocity coupling
through the diagonal of the momentum matrix.

**Joule heating.** :math:`\mathbf{j}_c\cdot\mathbf{j}_c/\sigma` uses the
cell-centre current reconstructed from the face currents (below).

**Work of the Lorentz force and of gravity.** The energy equation has the
kinetic energy :math:`K` on its left-hand side, but not the work of the
Lorentz force, :math:`\mathbf{u}\cdot\mathbf{F}_L=-\mathbf{j}\cdot(\mathbf{u}\times\mathbf{B}_0)`,
or of gravity, :math:`\rho\,\mathbf{u}\cdot\mathbf{g}`, on its right-hand
side. In a total-energy equation these terms come with the flow work
:math:`\nabla\cdot(p\,\mathbf{u})`, and the kinetic-energy equation,

.. math::

   \rho\frac{\mathrm{D}K}{\mathrm{D}t} = -\mathbf{u}\cdot\nabla p
   + \mathbf{u}\cdot\nabla\cdot\boldsymbol{\tau}_{\mathrm{eff}}
   + \rho\,\mathbf{u}\cdot\mathbf{g} + \mathbf{u}\cdot\mathbf{F}_L,

removes them from the internal energy. With the thermophysical models of
OpenFOAM for liquids, an enthalpy-based thermo (``hConst``, ``hPolynomial``,
``hTabulated``) with the ``rhoConst``, ``icoPolynomial``, ``rPolynomial``,
``linear`` or ``perfectFluid`` equation of state, the enthalpy :math:`h(T)`
does not include :math:`p/\rho`, and the internal energy is
:math:`e=h-p/\rho`. In either variable the equation above is then the same,
and it lacks the flow work. Moving the kinetic-energy terms to the right-hand
side gives

.. math::

   \rho\frac{\mathrm{D}h}{\mathrm{D}t} - \nabla\cdot\left(\alpha_{\mathrm{eff}}\nabla h\right)
   = \frac{\mathbf{j}_c\cdot\mathbf{j}_c}{\sigma} + S_h
   + \frac{\partial p}{\partial t} - \rho\frac{\mathrm{D}K}{\mathrm{D}t},

i.e. the internal-energy equation of the liquid, without viscous dissipation
and compression work, in which the Joule heating is the only electromagnetic
source, plus :math:`\partial p/\partial t-\rho\,\mathrm{D}K/\mathrm{D}t`. These
terms are small in liquid-metal flows: in a breeding unit of a water-cooled
lead--lithium blanket, :math:`\rho\,\mathbf{u}\cdot\nabla K` was at most
:math:`1.1\cdot10^{-5}` of the local nuclear heating. Adding the two work
terms would add an error of their own size. ``buoyantPimpleFoam`` adds
:math:`\rho\,\mathbf{u}\cdot\mathbf{g}` also with these models;
``onePhaseMHD`` does not.

-------------------------------------------------------------------------------

.. rubric:: Current-conservative discretisation

The electromagnetic equations use the scheme of Ni et al.
(:ref:`2007 <NI2007205>`) in the arrangement of Siriano et al.
(:ref:`2024 <SIRIANO2024114216>`). The current density is computed on the
faces, which conserves charge at the discrete level, and the Lorentz force is
rebuilt at the cell centres from the face currents.

1. **Potential.** With the face interpolates :math:`\sigma_f`,
   :math:`\mathbf{u}_f` and :math:`\mathbf{B}_{0,f}` (interpolation schemes
   of ``fvSchemes``; ``linear`` in the verification cases):

   .. math::

      \sum_f \sigma_f\left(\nabla_n\phi\right)_f|\mathbf{S}_f|
      = \sum_f \sigma_f\left(\mathbf{u}_f\times\mathbf{B}_{0,f}\right)\cdot\mathbf{S}_f .

   The left-hand side is discretised with the Laplacian scheme
   ``laplacian(interpolate(sigma),Pot)``, non-orthogonal correction
   included. The same :math:`\sigma_f` is used on both sides and in the face
   current below, so that the scheme stays conservative when :math:`\sigma`
   depends on temperature.

2. **Face current.**

   .. math::

      (j_n)_f = \sigma_f\left[-\left(\nabla_n\phi\right)_f + \left(\mathbf{u}_f\times\mathbf{B}_{0,f}\right)\cdot\hat{\mathbf{n}}_f\right],

   with :math:`\sigma_f(\nabla_n\phi)_f|\mathbf{S}_f|` taken from the flux
   of the potential equation in its last non-orthogonal corrector,
   non-orthogonal correction included. The sum
   :math:`\sum_f (j_n)_f|\mathbf{S}_f|` of a cell is then the residual of the
   potential solution in that cell, whatever the Laplacian scheme and the
   non-orthogonality of the mesh: it vanishes to the solver tolerance,
   except where a term of the matrix is not part of the flux.

   * **Reference cell.** If no potential patch fixes a value, the level of
     :math:`\phi` is fixed in ``PotRefCell``. The reference cell then
     collects any net current through the boundary.
   * **Thin walls.** The conductances that the thin-wall conditions add
     between wall cells are part of the matrix; their current is moved from
     the faces between wall cells to the wall faces, where it is the current
     into the wall. The balance of each cell is unchanged, and the Lorentz
     force sees the fluid current only.
   * **Relaxation.** None: the potential equation is not under-relaxed, and
     matching relaxation factors are ignored
     (:ref:`usersguide_MHD_numerics`).

   The divergence :math:`\frac{1}{V_c}\sum_f (j_n)_f|\mathbf{S}_f|` is
   written as ``divJ``.

3. **Lorentz force.** The identity
   :math:`\mathbf{j}\times\mathbf{B} = \nabla\cdot\left[\mathbf{j}\,(\mathbf{r}\times\mathbf{B})\right] - \mathbf{r}\times\nabla\cdot(\mathbf{j}\,\mathbf{B})`,
   integrated over a cell, gives

   .. math::

      \mathbf{F}_{L} = \frac{1}{V_c}\sum_f (j_n)_f\,|\mathbf{S}_f|\,\left(\mathbf{r}_f-\mathbf{r}_c\right)\times\mathbf{B}_{0,f},

   where :math:`\mathbf{r}_f` is the linear interpolate of the cell centres
   (the face centre on boundary faces and on non-skewed meshes). The force is
   written as ``lorentz``.

4. **Cell-centre current.** :math:`\mathbf{j}_c` (field ``Jc``) is
   reconstructed from the face currents with ``fvc::reconstruct``:

   .. math::

      \mathbf{j}_c = \Big(\sum_f \hat{\mathbf{n}}_f\otimes\mathbf{S}_f\Big)^{-1}\cdot\sum_f \hat{\mathbf{n}}_f\,(j_n)_f\,|\mathbf{S}_f| .

The thesis (:ref:`Morozov, 2026 <MOROZOV2026>`, eqs. 3.8-3.9) prints the
Lorentz force with :math:`\mathbf{r}_c` in place of :math:`\mathbf{r}_f` in
the first sum, and a conservative formula for :math:`\mathbf{j}_c`. The
equations above are those of the code.

-------------------------------------------------------------------------------

.. rubric:: Solid walls (electricalConduction and extendedThermoMechanics)

The solid is at rest. Its potential, solved by ``electricalConduction``,
obeys

.. math::

   \nabla\cdot\left(\sigma(T)\nabla\phi\right) = 0,

with :math:`\sigma(T)` a polynomial of temperature. The temperature of a
heated wall is solved in a second region on the same mesh by
``extendedThermoMechanics`` (OFFBEAT),

.. math::

   \rho c_p\,\frac{\partial T}{\partial t} = \nabla\cdot\left(k\nabla T\right) + Q,

and mapped to the electrical wall if :math:`\sigma` depends on it
(:ref:`usersguide_MHD_multiRegion`). The Joule heating
:math:`|\mathbf{j}|^2/\sigma` of the wall is not added to :math:`Q`; it can be
computed by ``electricalConduction`` and mapped.

-------------------------------------------------------------------------------

.. rubric:: Interface between fluid and solid

At a fluid-solid interface (subscripts :math:`f` for fluid and :math:`w` for
wall) the potential, the normal current, the temperature and the heat flux are
continuous:

.. math::

   \phi_f = \phi_w, \qquad
   \sigma_f\left.\frac{\partial\phi}{\partial n}\right|_f = \sigma_w\left.\frac{\partial\phi}{\partial n}\right|_w, \qquad
   T_f = T_w, \qquad
   k_f\left.\frac{\partial T}{\partial n}\right|_f = k_w\left.\frac{\partial T}{\partial n}\right|_w .

The current condition holds at a no-slip wall, where
:math:`\mathbf{u}\times\mathbf{B}_0 = 0`. The potential conditions are
imposed by :ref:`electricallyCoupledMixed <electricallyCoupledMixedFvPatchScalarField>`,
the thermal ones by OpenFOAM's
``compressible::turbulentTemperatureCoupledBaffleMixed``. Within a time step
the fluid side can relax the wall potential that it receives from sweep to
sweep (option ``relaxation``, :ref:`usersguide_MHD_multiRegion`); the
converged interface conditions are the same.

-------------------------------------------------------------------------------

.. rubric:: Thin walls and Hartmann layers as boundary conditions

A thin wall of conductance :math:`\Sigma_w = \sigma_w t_w` with an insulating
exterior carries the current that enters it along the wall:

.. math::

   j_n = -\nabla_t\cdot\left(\Sigma_w\nabla_t\phi\right).

:ref:`thinConductiveWall <thinConductiveWallFvPatchField>` discretises the
wall on the faces of its patch, with the potential of each wall face taken
from its wall cell, and adds the wall conductances between neighbouring wall
cells to the potential matrix, so that the wall current is implicit.
:ref:`integralHartmann <integralHartmannFvPatchField>` adds the conductance
:math:`\sigma\,\delta_{Ha}` of an unresolved Hartmann layer, with
:math:`\delta_{Ha} = \sqrt{\mu/\sigma}\,/\,|\mathbf{B}_0\cdot\hat{\mathbf{n}}|`
(:ref:`Bühler, 1995 <BUHLER1995>`; :ref:`Leboucher, 1999 <LEBOUCHER1999181>`).
The discrete forms are given on the class pages.

-------------------------------------------------------------------------------

.. rubric:: Solution sequence

In each time step, ``onePhaseMHD`` runs ``nOuterCorrectors`` outer
iterations. Each outer iteration:

#. solves the potential equation inside the non-orthogonal corrector loop
   (``nNonOrthogonalCorrectors``), with the wall conductances of the
   thin-wall conditions in its matrix. After each solution the thin-wall
   conditions set their wall-normal gradient from the wall balance, and the
   boundary values of the potential are updated; in the last corrector it
   takes :math:`(j_n)_f` from the flux. Then it computes ``divJ`` and
   :math:`\mathbf{j}_c`;
#. computes the Lorentz force, solves the momentum predictor (if
   ``momentumPredictor`` is on) and ``nCorrectors`` pressure correctors, then
   updates :math:`\mathbf{u}_f\times\mathbf{B}_{0,f}` and the density;
#. solves the energy equation and updates the thermophysical model and
   :math:`\sigma(T)`, if ``solveEnergy`` is on.

``electricalConduction`` updates :math:`\sigma(T)` and solves the potential;
``extendedThermoMechanics`` solves the temperature (and the mechanics).

In the further sweeps of a region-coupling loop (``picardLoopNoFluid``),
``onePhaseMHD`` solves the potential equation (with the ``PotFinal`` solver
settings) and computes :math:`(j_n)_f`, ``divJ`` and :math:`\mathbf{j}_c`
only if ``tightPotentialCoupling`` is on, then the energy equation if
``solveEnergy`` is on; the flow is not solved again.
``extendedThermoMechanics`` solves the temperature, and
``electricalConduction`` the potential if ``tightPotentialCoupling`` is on in
its region. How the regions are iterated within a time step is
described in :ref:`usersguide_MHD_multiRegion`.

-------------------------------------------------------------------------------

.. rubric:: Non-dimensional groups

:math:`L` is a characteristic length, usually the half-width of the duct
along :math:`\mathbf{B}_0`; :math:`u_0` is the mean velocity and
:math:`\nu = \mu/\rho`.

.. list-table::
   :widths: 30 35 35
   :header-rows: 1

   * - Quantity
     - Definition
     - Meaning
   * - Hartmann number
     - :math:`\mathrm{Ha} = B_0 L\sqrt{\sigma/\mu}`
     - Lorentz over viscous forces (square root). Blankets:
       :math:`10^3` to :math:`10^5`.
   * - Reynolds number
     - :math:`\mathrm{Re} = u_0 L/\nu`
     - Inertial over viscous forces
   * - Interaction parameter
     - :math:`N = \mathrm{Ha}^2/\mathrm{Re} = \sigma B_0^2 L/(\rho u_0)`
     - Lorentz over inertial forces. Blankets: :math:`10^3` to
       :math:`10^5`.
   * - Magnetic Reynolds number
     - :math:`\mathrm{Rm} = \mu_0\sigma u_0 L`
     - Induced over imposed field; must be :math:`\ll 1`
   * - Grashof number
     - :math:`\mathrm{Gr} = g\beta\Delta T L^3/\nu^2`
     - Buoyancy over viscous forces. :math:`\mathrm{Gr}/\mathrm{Ha}^2`
       compares buoyancy with the Lorentz force.
   * - Wall conductance ratio
     - :math:`c = \sigma_w t_w/(\sigma L)`
     - Conductance of the wall relative to the fluid. The thin-wall
       conditions take the dimensional :math:`\Sigma_w = c\,\sigma L` [S].
   * - Hartmann-layer thickness
     - :math:`\delta_{Ha} \approx L/\mathrm{Ha}`
     - Layer on walls normal to :math:`\mathbf{B}_0`
   * - Side-layer thickness
     - :math:`\delta_S \approx L/\sqrt{\mathrm{Ha}}`
     - Layer on walls parallel to :math:`\mathbf{B}_0`; jets form there
       next to conducting walls
   * - Pressure-drop coefficient
     - :math:`K = -\dfrac{L^2}{\mu u_0}\dfrac{\mathrm{d}p}{\mathrm{d}z}`
     - Used for the duct verification
   * - Magnetic damping time
     - :math:`\tau_m = \rho/(\sigma B_0^2)`
     - Time scale of the Lorentz damping; relevant for the time step
       (``maxMagneticDampingNumber`` limits :math:`\Delta t/\tau_m`)
