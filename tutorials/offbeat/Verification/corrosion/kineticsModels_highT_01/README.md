# Verification of high temperature oxidation models (1/2)

A 10 mm long insulator has a linear temperature variation from 700 to 2300 K and a conductivity of zero.
The resulting oxide layer thickness after 1000 s is compared against the reference analytical solutions
for multiple high temperature oxidation models.
Close to 700 K, where the low temperature model (`MatproCorrosPwr`, evaluated
at its upper limit of 673.15 K) gives a thicker oxide, the reference follows
the code and keeps the larger of the two models at each time step.

<div style="text-align: center;"><figure>
<img src="layout.svg" alt="run test to generate figure" width="100%">
<figcaption>Layout of the cladding wedge with the linear temperature profile and the models compared</figcaption>
</figure></div>

The comparison of results is shown in the figure below.

<div style="text-align: center;"><figure>
<img src="dOxide.png" alt="run test to generate figure" width="80%">
<figcaption>Verification of high temperature oxidation models (1/2)</figcaption>
</figure></div>

The largest relative error against the rate laws is 2.7e-5 (Baker-Just),
3.1e-6 (Cathcart-Pawel) and 3.4e-6 (Leistikow), tolerance 1e-3 (`test.py`).
