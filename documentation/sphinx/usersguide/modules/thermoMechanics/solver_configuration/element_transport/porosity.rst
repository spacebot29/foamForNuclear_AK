.. _porosityTransport:

Porosity Migration
==================

The radial redistribution of porosity in fast-MOX fuels is responsible for an early
restructuring of the pellets, taking place already from the first hours of irradiation. In
particular, porosity migration induces the formation and growth of a central void, surrounded
by a region where the trails left by the migrating pores cause the formation of a columnar
grain region. As fuel restructuring determines local changes in thermo-mechanical properties,
an accurate assessment of the extent of these zones is crucial for fuel behaviour analyses.

The governing equation for porosity migration implemented in OFFBEAT is:

.. math::

   \frac{\partial p}{\partial t}
   + \nabla \cdot \!\left(p\left(1-p\right)\vec{v_p}\right)
   - \nu\nabla^2 p = 0
   \tag{1}

The fuel fractional porosity :math:`p` is transported through the domain by an advective
contribution (the divergence term) and a diffusive contribution (the Laplacian term). The
advective term models the pores' evaporation-condensation effect through the pore velocity
:math:`\vec{v_p}`, which is provided by specific correlations — for example the Sens (1972)
correlation for :math:`\text{UO}_2` fuels:

.. math::

   \vec{v_p} = a
   \left(b + c\,T + d\,T^2 + e\,T^3\right)
   T^{-2.5}\,\Delta H\,p_0\,\exp\!\left(-\frac{\Delta H}{RT}\right)
   \,\vec{\nabla T}
   \tag{2}

where :math:`a, b, c, d` and :math:`e` are model constants, :math:`R` is the universal gas
constant, and :math:`p_0` and :math:`\Delta H` are the vapor pressure and enthalpy of
vaporization. Besides the Sens model, other pore velocity correlations implemented in OFFBEAT
include the Lackey (1972) and Clément-Finnis (1978) models for MOX fuels, and the more
advanced approach by Ikusawa (2014), where MOX pore velocity is determined by accounting for
the vapor pressures of different fuel constituents.

With local modifications to fuel thermal properties (thermal conductivity and volumetric heat
source) due to porosity evolution, the pore velocity locally tends to zero in zones where the
porosity fraction approaches 1. Despite this null-velocity bound ensuring a physical limit, it
is further enforced by the :math:`(1-p)` factor in the divergence term of Eq. (1), which
limits the maximum porosity to 100% and reduces numerical oscillations. The
:math:`-\nu\nabla^2 p` term is added with diffusivities :math:`\nu` typically in the range
:math:`10^{-12}`–:math:`10^{-10}` m²/s to account for surface and bulk diffusion, following
Novascone et al. (2018).

To facilitate convergence and avoid numerical oscillations, OFFBEAT employs a time-stepping
criterion based on the Courant-Friedrichs-Lewy (CFL) condition. The condition

.. math::

   \frac{v_p \,\Delta t}{\Delta x} \leq C_{\mathrm{max}}
   \tag{3}

ensures that within a time step :math:`\Delta t`, the scalar :math:`p` carried by velocity
:math:`\vec{v_p}` does not travel farther than the grid cell size :math:`\Delta x`. A limit
of :math:`C_{\mathrm{max}} \approx 0.5` is typically used. OFFBEAT computes the maximum
allowable :math:`\Delta t` by inverting Eq. (3).

-------------------------------------------------------------------------------

Configuration
-------------

The porosity migration solver is enabled in ``constant/solverDict``:

.. code-block:: cpp

   elementTransport
   {
       type byList;
       solvers ( porosityTransport );
       porosityOptions
       {
           diffusiveTerm        off;  // default: off
           boundedAdvectionTerm off;  // default: off
       }
   }

The maximum Courant number for porosity transport is set in ``system/controlDict``:

.. code-block:: cpp

   maxCourantNoPorosity  0.5;

-------------------------------------------------------------------------------

Class Reference
---------------

.. toctree::
   :maxdepth: 1
   :glob:

   ../../../../../../cppapi/generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/porosityTransport/*
   ../../../../../../cppapi/generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/porosityTransport/poreVelocityModel/*

-------------------------------------------------------------------------------

References
----------

- Sens, P. F. (1972). *The kinetics of pore movement in UO₂ fuel rods*. Journal of Nuclear
  Materials, **43**\(3), 293–307. https://doi.org/10.1016/0022-3115(72)90061-X

- Lackey, W. J., Homan, F. J., & Olsen, A. R. (1972). *Porosity and actinide redistribution
  during irradiation of (U,Pu)O₂*. Oak Ridge National Laboratory (ORNL).
  https://doi.org/10.2172/4654410

- Clément, C. F., & Finnis, M. W. (1978). *The movement of lenticular pores in mixed oxide
  (U, Pu)O₂ nuclear fuel elements*. Journal of Nuclear Materials, **75**\(1), 115–124.
  https://doi.org/10.1016/0022-3115(78)90035-1

- Ikusawa, Y., Ozawa, T., Hirooka, S., Maeda, K., Kato, M., & Maeda, S. (2014).
  *Development and verification of the thermal behavior analysis code for MA containing MOX
  fuels*. Proc. ICONE22. https://doi.org/10.1115/ICONE22-30005

- Novascone, S., Medvedev, P., Peterson, J. W., Zhang, Y., & Hales, J. (2018). *Modeling
  porosity migration in LWR and fast reactor MOX fuel using the finite element method*.
  Journal of Nuclear Materials, **508**, 226–236.
  https://doi.org/10.1016/J.JNUCMAT.2018.05.041
