Solution control (``fvSolution``)
=================================

The ``fvSolution`` file defines how OFFBEAT handles the linear and nonlinear
solution of its governing equations. Although OFFBEAT builds on the standard
OpenFOAM infrastructure, this document provides an integrated description that
does not assume full familiarity with OpenFOAM.

The goal is to give enough background to understand the structure of the file,
the purpose of each entry, and the practical considerations behind typical
parameter choices.

.. note::

   Users who need exhaustive details on solver algorithms, preconditioners,
   or advanced linear-algebra options may refer to the official OpenFOAM
   documentation.

-------------------------------------------------------------------------------

Overview of the file structure
---------------------------------

A typical ``fvSolution`` file for OFFBEAT contains three main sections.

``solvers { … }``
^^^^^^^^^^^^^^^^^

This block defines how the linear system arising from the discretised equation
should be solved for each field.

Each entry specifies:

* the solver type (e.g. ``PCG``, ``PBiCGStab``, ``GAMG``)
* the preconditioner
* the linear convergence criteria

In a multiphysics simulation, each field (temperature, displacement, fluxes,
etc.) produces its own linear system and therefore has its own solver entry.

Nonlinear solution controls (``stressAnalysis { … }``)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

While the ``solvers`` block governs how *linear* systems are solved,
the physics block defines how the *nonlinear* system is handled.

OFFBEAT uses a segregated Picard-type strategy:

* fields are solved sequentially
* the procedure repeats until convergence criteria are satisfied.

This block controls:

* number of correctors
* maximum number of outer loops
* nonlinear convergence criteria.

``relaxationFactors { … }``
^^^^^^^^^^^^^^^^^^^^^^^^^^^

Under-relaxation is a standard technique for stabilising segregated nonlinear
algorithms.

Relaxation may be applied to:

* **fields** (solution values)
* **equations** (system matrix)

Mechanically coupled problems may require additional damping, whereas
purely transient thermal simulations may require little or no relaxation.

Together these blocks determine both the numerical robustness and the
computational performance of a simulation.

-------------------------------------------------------------------------------

``solvers {}`` — linear algebra settings
-------------------------------------------

Every discretised equation in OFFBEAT results in a linear system

.. math::

   A x = b

The ``solvers`` dictionary specifies how this system is solved.

Each field has its own entry (e.g. ``D``, ``T``).

What each entry contains
^^^^^^^^^^^^^^^^^^^^^^^^

``solver``

The iterative method used to solve the linear system.

* ``PCG`` – appropriate for symmetric positive-definite systems
* ``PBiCGStab`` – suitable for general non-symmetric systems
* ``GAMG`` – algebraic multigrid solver for large or stiff problems

``preconditioner``

An approximation to :math:`A^{-1}` used to accelerate convergence.

* ``DIC`` / ``FDIC`` – incomplete Cholesky for symmetric systems
* ``DILU`` – incomplete LU for general systems
* ``GAMG`` uses internal smoothers instead.

``tolerance``

Absolute residual threshold for stopping the linear solver.

``relTol``

Relative stopping criterion based on reduction of the residual.

Setting ``relTol 0;`` disables this criterion.

``minIter`` / ``maxIter``

Minimum and maximum number of solver iterations.

.. note::

   The residual reported by the linear solver is **not** the same as the
   nonlinear residual used in the ``stressAnalysis`` block.

   * Linear residual → accuracy of the linear solve
   * Nonlinear residual → consistency between Picard iterations

Typical parameter ranges
^^^^^^^^^^^^^^^^^^^^^^^^

.. list-table::
   :header-rows: 1

   * - System type
     - Solver
     - Preconditioner
     - ``tolerance``
     - ``relTol``
     - Comments
   * - Symmetric diffusion / elasticity
     - ``PCG``
     - ``DIC`` / ``FDIC``
     - ``1e-8 – 1e-10``
     - ``0`` or ``1e-3``
     - Common in thermo-mechanics
   * - Non-symmetric systems
     - ``PBiCGStab``
     - ``DILU``
     - ``1e-8 – 1e-10``
     - ``0 – 1e-3``
     - More robust for mixed systems
   * - Very large systems
     - ``GAMG``
     - internal
     - ``1e-8 – 1e-10``
     - ``0 – 1e-3``
     - Best performance when applicable

-------------------------------------------------------------------------------

``stressAnalysis {}`` — nonlinear solution controls
------------------------------------------------------

The nonlinear coupling between fields is handled by a Picard
(segregated) loop.

At each outer iteration:

1. each field is solved sequentially
2. the most recent values of other fields are used
3. residuals are evaluated.

-------------------------------------------------------------------------------

How nonlinear residuals work
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

After each corrector, OFFBEAT evaluates nonlinear residuals.

* **absolute residual**

  Standard OpenFOAM residual measuring equation imbalance.

* **relative residual**

  Change between successive iterations relative to the previous
  time-step.

In addition, optional **absolute error criteria** may be used:

* ``absErrD``
* ``absErrT``

These measure the difference between two successive iterations.

Convergence logic
"""""""""""""""""

By default, the outer loop terminates when both:

* absolute residual criteria
* relative residual criteria

are satisfied for all monitored fields.

-------------------------------------------------------------------------------

Reference constraints
^^^^^^^^^^^^^^^^^^^^^^^^^

In some cases it is useful to fix the value of a variable at selected
cells.

OFFBEAT provides:

* ``referencePairs`` – fixes **displacement**
* ``referencePairsThermal`` – fixes **temperature**

Each list contains tuples:

* ``(cellID, vector)`` for displacement
* ``(cellID, scalar)`` for temperature

Example

.. code-block:: c

   stressAnalysis
   {
       referencePairs          ( (12345 (0 0 0)) (67890 (0 0 0)) );
       referencePairsThermal   ( (13579 600) );
   }

Free rigid-body modes (``rigidModes``)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

A full 360 degrees body that is held only by sliding supports or by contact
(a pellet on a ``fixedDisplacementZeroShear`` or ``unilateralContact`` bottom,
a pellet kept in place only by an open pellet-pellet interface) is free to
translate laterally and to twist about the pin axis. The segregated solver
does not fail: the displacement drifts by a constant increment at each outer
iteration and the time step runs to ``maxOuterIter``.

The optional ``rigidModes`` sub-dictionary of ``stressAnalysis`` treats these
modes separately for every body (set of connected cells; the faces of
``regionCoupledOFFBEAT`` patches do not connect bodies). Strains and stresses
are unchanged. With ``type spring`` a weak spring acts only on the rigid part of
the displacement: at convergence it carries no deformation and the free mode is
held where it is. With ``type perBody`` the rigid part is subtracted from the
displacement after each solve; it leaves a small oscillation of the removed mode
and needs an ``absErrD`` criterion to converge, so it is a diagnostic. Once per
outer iteration the treated twist and translation and the net boundary force and
torque of each body are printed: if the force or torque is not negligible the
treated mode was carrying real load. Modes blocked by a symmetry plane of a body
(e.g. the twist and the translation normal to the plane of a half pellet) are
not treated for that body. Each mode can have its own spring factor
(``twistFactor``, ``lateralFactor``, ``axialFactor``). Available
with ``smallStrain`` and ``smallStrainIncUpdated``.

.. code-block:: c

   stressAnalysis
   {
       rigidModes
       {
           type         spring;   // none (default) | spring | perBody
           springFactor 0.01;     // spring, relative to the matrix diagonal (default 0.01)
           // twistFactor 0.01; lateralFactor 1e-5; axialFactor 0.01;  per mode (default springFactor)
           // lateralAnchor oldTime;  lateral spring towards the start of the step (default zero)
           twist        true;     // rotation about axis through the body centroid
           lateral      true;     // translation normal to axis (default false)
           axial        false;    // translation along axis (default false)
           axis         (0 0 1);
           // patches ( FUEL_BOTTOM_1 );  only bodies owning these patches
       }
   }

-------------------------------------------------------------------------------

``nCorrectors``
^^^^^^^^^^^^^^^^^^^

Controls the number of Picard correctors per outer iteration.

Scalar form:

.. code-block:: c

   nCorrectors 3;

Dictionary form:

.. code-block:: c

   nCorrectors
   {
       default 1;
       D       6;
       T       2;
   }

Typical values range from **3–10**, with larger values improving
coupling at the cost of additional linear solves.

-------------------------------------------------------------------------------

``maxOuterCorrectors``
^^^^^^^^^^^^^^^^^^^^^^^^^

Some sub-solvers (currently the neutronics and burnup solvers) skip their
own ``correct()`` call on an outer iteration once their inputs have stopped
meaningfully changing, or once they have already converged — this avoids
re-running expensive solves for no benefit. ``maxOuterCorrectors`` adds a
hard, user-set cap on top of that: the affected field's solver will not be
corrected more than this many times within a single time step, regardless
of whether it has actually converged yet.

Dictionary form only, keyed by field name:

.. code-block:: c

   maxOuterCorrectors
   {
       Bu           1;
       neutronFlux0 1;
   }

If a field is omitted, it defaults to unlimited (today's behaviour without
this key). This is distinct from ``nCorrectors``, which caps the *inner*
sub-iterations performed within a single ``correct()`` call rather than how
many times ``correct()`` itself is invoked across outer iterations.

-------------------------------------------------------------------------------

Summary of keys in ``stressAnalysis``
-------------------------------------

.. list-table::
   :header-rows: 1

   * - Key
     - Meaning
   * - ``nCorrectors``
     - Number of Picard correctors per outer iteration
   * - ``maxOuterIter``
     - Maximum number of outer iterations
   * - ``maxOuterCorrectors``
     - Per-field hard cap on ``correct()`` calls per time step (neutronics/burnup)
   * - ``<field>``
     - Absolute nonlinear residual target
   * - ``rel<field>``
     - Relative nonlinear residual
   * - ``useRelRes<field>``
     - Enables or disables relative residual criterion
   * - ``absErr<field>``
     - Absolute error threshold
   * - ``referencePairs``
     - Fixed displacement locations
   * - ``referencePairsThermal``
     - Fixed temperature locations
   * - ``rigidModes``
     - Spring on (or removal of) the free twist and translation of each body (sub-dictionary)

-------------------------------------------------------------------------------

``relaxationFactors {}`` — stabilisation mechanisms
------------------------------------------------------

Segregated algorithms may exhibit oscillations during nonlinear iterations.

Under-relaxation helps stabilise the solution.

Field relaxation
^^^^^^^^^^^^^^^^

After solving the linear system, the solution is blended:

.. math::

   x^{n+1} = \alpha x_\text{new} + (1-\alpha)x^n

Lower values of :math:`\alpha` increase stability but slow convergence.

Equation relaxation
^^^^^^^^^^^^^^^^^^^

This relaxes the assembled matrix coefficients before the linear solve.

It is useful when the system is nearly singular, for example in:

* poorly constrained mechanical problems
* pellet stacks
* 2D disc simulations.

Typical values: **0.9–0.99**.

-------------------------------------------------------------------------------

Annotated example
--------------------

.. code-block:: c

   solvers
   {
       "D|DD"
       {
           solver          PCG;
           preconditioner  FDIC;
           tolerance       1e-10;
           relTol          1e-3;
       }

       T
       {
           solver          PCG;
           preconditioner  FDIC;
           tolerance       1e-10;
           relTol          1e-3;
       }
   }

   stressAnalysis
   {
       nCorrectors
       {
           default 1;
           D       6;
       }

       maxOuterIter 1000;

       referencePairs        ();
       referencePairsThermal ();

       D  (1e-5 1 1e-5);
       T  1e-5;
   }

   relaxationFactors
   {
       fields
       {
           D 0.9;
       }

       equations
       {
           // D 0.99;
       }
   }