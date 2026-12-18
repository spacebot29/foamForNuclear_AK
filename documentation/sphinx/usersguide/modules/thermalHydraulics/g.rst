.. _userguide_thermalhydraulics_g:

The *g* dictionary
------------------

The *g* dictionary can be found under *constant/(nameOfFluidRegion)/*. It is a standard
OpenFOAM dictionary that allows specifying the gravitational acceleration
[m/s\ :sup:`2`]. It is required by the :ref:`onePhase <onePhase>` and
:ref:`twoPhase <twoPhase>` solvers, which solve for ``p_rgh`` = ``p`` -
:math:`\rho\, \mathbf{g} \cdot \mathbf{x}`. The optional file *hRef*
(reference height [m], default 0) in the same folder shifts the hydrostatic
term to :math:`\mathbf{g} \cdot \mathbf{x} + |\mathbf{g}|\, h_\mathrm{ref}`.
The :ref:`rhoPimpleFoam <rhoPimpleFoam>` solver has no gravity term and does
not read *g*.

Example:

.. code :: cpp

   dimensions      [0 1 -2 0 0 0 0];
   value          (0 0 -9.81);
