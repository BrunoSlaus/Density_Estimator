# Density_Estimator
A short code that uses cuts in redshift ad 2D Voronoi tesselation for estimating the spatial density of sources within a catalogue.
The units of the density are not physical but instead come from the angles. Care must be taken to transform them to parsecs.

Te code requires the user to create folders called "Input", "Output", "Output_Plot" and "log" in the same folder where the code
is located.

There are 2 versions of the code.
1) Density_Estimator.py creates the density estimation for the complete catalogue.
2) Density_Estimator_Specific.py creates the density estimation for a subsample.
