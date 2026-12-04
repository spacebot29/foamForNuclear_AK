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

The cost and the number of written files grow with :math:`8 N G`: each
direction of each group is one field (see
:ref:`userguide_neutronics_initialAndBC`). The scattering anisotropy is
limited to Legendre order 7: a ``legendreMoments`` above 7 stops the run with
an error at start-up.
