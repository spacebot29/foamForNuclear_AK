.. _userguide_neutronics_quadratureSet:

The *quadratureSet* dictionary
==============================

``constant/<region>/quadratureSet`` gives the directions and weights of the
discrete-ordinates (SN) solver. It is required by ``SNNeutronics`` and not
read by the other solvers.

.. list-table::
   :widths: 25 20 15 40
   :header-rows: 1

   * - Keyword
     - Type
     - Default
     - Meaning
   * - ``discreteDirectionsOct``
     - integer
     - 1
     - number :math:`N` of directions per octant
   * - ``directionUxOct``, ``directionUyOct``, ``directionUzOct``
     - list of :math:`N` scalars
     - required
     - direction cosines of the directions of the first octant
       (all components positive)
   * - ``directionWeightsOct``
     - list of :math:`N` scalars
     - required
     - weights of these directions

The lists are written ``nonuniform List<scalar> N (...)`` (or
``uniform <value>``). The solver builds the other octants by changing the
signs of the components, in the order (+ + +), (- + +), (- - +), (+ - +),
(+ + -), (- + -), (- - -), (+ - -); direction :math:`i` of octant :math:`o`
has the index :math:`d = i + o\,N` in the field names
``angularFlux_<g>_d<d>``. The weights are then normalised to a sum of 1 over the
:math:`8N` directions, and each direction to unit length, so any consistent
normalisation of the input is accepted (for example weights that sum to
:math:`4\pi`). The log prints ``totalDirectionsWeight`` and the largest and
smallest direction length after the normalisation, which must be 1.

Example (tutorial ``reactorCases/Godiva_SN``, :math:`N = 4`):

.. code-block:: cpp

   discreteDirectionsOct 4;
   directionUxOct nonuniform List<scalar> 4
   ( 2.09769106510711e-01 9.54983687770317e-01 2.09769106510711e-01 5.77350269189625e-01 );
   directionUyOct nonuniform List<scalar> 4
   ( 2.09769106510711e-01 2.09769106510711e-01 9.54983687770317e-01 5.77350269189625e-01 );
   directionUzOct nonuniform List<scalar> 4
   ( 9.54983687770317e-01 2.09769106510711e-01 2.09769106510711e-01 5.77350269189625e-01 );
   directionWeightsOct nonuniform List<scalar> 4
   ( 3.39836909454130e-01 3.39836909454103e-01 3.39836909454103e-01 5.51285598432481e-01 );

Available sets:

* ``tutorials/reactorCases/Godiva_SN/constant/neutroRegion/quadratureSet``
  (4 directions per octant) and the folder ``extraQuadratureSets`` next to it
  (sets with 1 and 16 directions per octant, and Chebyshev-Legendre sets);
* ``tools/chebichevLegendreQuadratureSets``: Chebyshev-Legendre S4 and S8
  sets.

On a mesh with empty directions (``empty`` patches normal to one direction in
2-D, to two in 1-D) the faces that carry a flux have no area component along
them, so a direction and its mirror about an empty direction have the same
angular flux. The solver then keeps only the octants with a positive component
along every empty direction (4 in 2-D, 2 in 1-D), multiplies their weights
by 2 for each empty direction and averages the Legendre matrices over the
mirror directions, so that every sum over the kept directions equals the
sum over the :math:`8N` directions. The kept directions keep their index
:math:`d` in the field names (2-D in x-y: :math:`d = 0 \dots 4N-1`), so a run
reads the files of a run with the 8 octants. The log prints one line after
the table of the Legendre integrals, ``SN directions: the mesh is empty in
z, ...``, with the octants solved. The fold needs every internal and
non-``empty`` boundary face to have an area component below
:math:`10^{-10}` of its area along the empty directions; otherwise the line
says so and the 8 octants are solved. A ``wedge`` mesh is solved with the 8
octants. The results differ from those with the 8 octants at round-off once
the iterations converge; before that, by less than their iteration error:
the in-group anisotropic source of a direction takes the angular fluxes of
the directions solved before it in the same sweep, and the fold changes that
order (2-D Godiva box, 20 x 20 cells: :math:`k_\mathrm{eff}` within
:math:`2 \times 10^{-16}`, fields within :math:`2 \times 10^{-14}` after 60
converged iterations, solver time 6.2 s to 2.8 s; with the tutorial's
tolerances, 20 iterations, :math:`k_\mathrm{eff}` within
:math:`3 \times 10^{-8}` against an iteration error of
:math:`1.6 \times 10^{-7}`).

The cost and the number of written files grow with :math:`8 N G`: each
direction of each group is one field (see
:ref:`userguide_neutronics_initialAndBC`), :math:`4 N G` on a 2-D mesh and
:math:`2 N G` on a 1-D mesh. The scattering anisotropy is
limited to Legendre order 7: a ``legendreMoments`` above 7 stops the run with
an error at start-up.
