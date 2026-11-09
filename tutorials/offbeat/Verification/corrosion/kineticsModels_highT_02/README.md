# Verification of high temperature oxidation models (2/2)

A 1 cm cubic specimen is held at a constant temperature of 800 &deg;C.
The time-dependent oxide layer thickness is compared against the reference 
analytical solutions for multiple high temperature oxidation models.

<div style="text-align: center;"><figure>
<img src="layout.svg" alt="run test to generate figure" width="100%">
<figcaption>Layout of the cubic specimen at constant temperature and the models compared</figcaption>
</figure></div>

This case is essentially equivalent to that shown in Figure F.2 of the FRAPTRAN
code description report[^1].

The comparison of results is shown in the figure below.

<div style="text-align: center;"><figure>
<img src="dOxide.png" alt="run test to generate figure" width="80%">
<figcaption>Verification of high temperature oxidation models (2/2)</figcaption>
</figure></div>

The largest relative error against the rate laws is 2.3e-5 (Baker-Just),
3.5e-6 (Cathcart-Pawel) and 3.4e-6 (Leistikow), tolerance 1e-3 (`test.py`).

[^1]: FRAPTRAN-2.0: A Computer Code for the Transient Analysis of Oxide Fuel
      Rods, Technical Report PNNL-19400, Vol.1 Rev. 2, Pacific Northwest 
      National Laboratory, May 2016
