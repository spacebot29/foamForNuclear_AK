# Force conservation

We consider the traditional Hertz contact problem of a cylinder with a radius of 5 cm pressing downward
on a flat surface[^1], as illustrated below. The purpose of this case is not to verify the Hertz solution,
but rather to assess force conservation when the surfaces are not aligned.

The mechanical properties of the flat base are \(E=50\) GPa and \(\nu=0.3\), while those of the cylinder
are \(E=200\) GPa and \(\nu=0.3\).

For the OFFBEAT analysis, we deliberately choose mismatched nodalisations at the contact point so that
corrections are required to ensure force conservation on the contact surfaces. The top, bottom, and
contact surfaces should all have resultant forces with a magnitude equal to the top pressure multiplied
by the area of the top surface. These forces should act in the vertical direction.

<div style="text-align: center;"><figure>
<img src="layout.svg" alt="run test to generate figure">
<figcaption>Case geometry and configuration</figcaption>
</figure></div>

[^1]: R. G. Budynas and J. N. Nisbett, "Shigley's Mechanical Engineering Design, 11th edition," McGraw-Hill, Jan 2019.