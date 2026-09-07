.. _actinideRedistribution:

Actinide Redistribution
=======================

Actinide redistribution in MOX fuel involves the migration of heavy-metal atoms (plutonium,
americium, and neptunium) up the temperature gradient toward hotter regions of the fuel
pellet. This migration is driven by two concurrent phenomena: **thermodiffusion** and
**vapor transport**.

Thermodiffusion (the **Soret effect**) occurs in the presence of a temperature gradient and
causes heavier particles to migrate toward colder regions. The mass flux is:

.. math::

   \vec{J}_{\text{Diff}} = -D\!\left(\vec{\nabla c} + c\left(1-c\right)\frac{Q}{RT^2}\vec{\nabla T}\right)
   \tag{1}

where :math:`c` is the mass fraction of a generic actinide, :math:`D` is the thermal
diffusion coefficient, :math:`Q` is the molar heat of transport, :math:`R` is the universal
gas constant, and :math:`T` is the temperature.

**Vapor transport** is significant during the initial irradiation phase, when fuel
restructuring occurs. Over long-term irradiation, however, thermodiffusion becomes the
dominant mechanism. The mass flux due to pore migration is:

.. math::

   \vec{J}_{\text{vapor}} =
   -D \cdot A\,p\,\frac{l}{d}\,\vec{\nabla T}
   \exp\!\left(-\frac{D}{l\,v_p}\right) \cdot c
   \tag{2}

where :math:`A` is a constant, :math:`p` is the porosity, :math:`l` and :math:`d` are the
characteristic pore diameter and thickness, and :math:`v_p` is the pore velocity. Further
details on these mechanisms are provided by Olander (1976) and Di Marcello et al. (2014).

The spatial distribution of the actinide mass concentration :math:`c` is calculated at each
time step by solving:

.. math::

   \frac{\partial c}{\partial t}
   + \nabla \cdot\!\left(\vec{J}_{\text{Diff}} + \vec{J}_{\text{vapor}}\right) = 0
   \tag{3}

To ensure conservation of actinide mass, a zero-flux boundary condition is applied at the
domain boundaries. For **Soret diffusion**, a **zero-current constraint** must also be
enforced at the outer fuel surface. The
``zeroCurrentActinidesRedistributionFvPatchScalarField`` boundary condition achieves this
by imposing the surface-normal concentration gradient:

.. math::

   \vec{\nabla c} \cdot \vec{n} =
   c\,(c - 1)\,\frac{Q}{RT^2}\,\vec{\nabla T} \cdot \vec{n}
   \tag{4}

-------------------------------------------------------------------------------

Configuration
-------------

The actinide redistribution solvers are enabled in ``constant/solverDict``:

.. code-block:: cpp

   elementTransport
   {
       type byList;
       solvers ( AmRedistribution PuRedistribution );
       "AmRedistributionOptions|PuRedistributionOptions"
       {
           poreMigration off;
       }
   }

-------------------------------------------------------------------------------

Class Reference
---------------

.. toctree::
   :maxdepth: 1
   :glob:

   ../../../../../../cppapi/generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/actinideRedistribution/*

-------------------------------------------------------------------------------

References
----------

- Meyer, R. O. (1974). *Analysis of plutonium segregation and central-void formation in
  mixed-oxide fuels*. Journal of Nuclear Materials, **50**\(1), 11–24.
  https://doi.org/10.1016/0022-3115(74)90055-5

- Olander, D. R. (1976). *Fundamental Aspects of Nuclear Reactor Fuel Elements*. Technical
  Information Center. ISBN: 0-87079-031-5.

- Di Marcello, V., Rondinella, V., Schubert, A., Van De Laar, J., & Van Uffelen, P. (2014).
  *Modelling actinide redistribution in mixed oxide fuel for sodium fast reactors*. Progress
  in Nuclear Energy, **72**, 83–90.

- Di Marcello, V., Schubert, A., Van De Laar, J., & Van Uffelen, P. (2012). *Extension of
  the TRANSURANUS plutonium redistribution model for fast reactor performance analysis*.
  Nuclear Engineering and Design, **248**, 149–155.
  https://doi.org/10.1016/J.NUCENGDES.2012.03.037