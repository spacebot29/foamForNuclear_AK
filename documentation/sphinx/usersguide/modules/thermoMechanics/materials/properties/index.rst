Thermo-mechanical properties
============================

This section documents the **thermo-mechanical material properties**
available in OFFBEAT and in the thermo-mechanics module used within
multi-physics GeN-Foam simulations.

These properties are used by the thermal and mechanical solvers and are
defined **per material** inside the ``materials`` dictionary of
``solverDict``.

Thermo-mechanical properties represent intrinsic material quantities or
correlations such as:

* thermal conductivity,
* heat capacity,
* density,
* emissivity,
* thermal expansion,
* elastic constants.

Each property is configured through a dedicated property subdictionary
inside the material definition. The model used to evaluate the property
is selected via the ``type`` keyword.

.. code-block:: cpp

   materials
   {
       fuel
       {
           type UO2;

           conductivity
           {
               type UO2Nfir;
           }

           Cp
           {
               type UO2Cp;
           }
       }
   }

The selected model may depend on temperature, burnup, porosity,
composition, or other state variables depending on the specific
correlation.

-------------------------------------------------------------------------------

.. rubric:: Polynomial properties

For a material without a dedicated correlation, such as a structural steel,
the conductivity, heat capacity, density, emissivity, Young's modulus and
Poisson's ratio can be given as polynomials of the temperature with the
model ``polynomial``: :math:`f(T) = \sum_i a_i (T - T_0)^i`, with the
coefficients in SI units and :math:`T` in K. With ``T0 273.15`` a
correlation written in degrees Celsius is entered as it is.

.. code-block:: cpp

   conductivity
   {
       type    polynomial;
       coeffs  (22 0.0105);    // k = 22 + 0.0105 T [W/m/K]
   }

The thermal expansion has no polynomial model: its models return the
expansion strain relative to a reference temperature.

-------------------------------------------------------------------------------

The following pages describe the available thermo-mechanical
property models.

.. toctree::
   :maxdepth: 1
   :caption: Contents

   thermal_conductivity
   heat_capacity
   density
   emissivity
   thermal_expansion
   young_modulus
   poisson_ratio