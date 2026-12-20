
-------------- Project overview --------------

This project simulates the motion of charged particles in magnetic and electric fields using Fortran. It is based on a simplified accelerator mass spectrometer, where particles are guided through a magnetic analyzer and an electrostatic filter.

The simulator calculates particle trajectories by applying the Lorentz force and numerically integrating the equations of motion using the Euler method.

Python scripts are used to visualize trajectories and investigate how changing physical parameters affects particle motion.


-------------- Project contents and how to compile--------------

main.f90 - Main Fortran source code. Reads simulation parameters, calculates particle motion and writes trajectory data.
compile: gfortran main.f90 -o main
execute: ./main
output should be
Magnetic field: 0.414693 T

Mass comparison
A     Speed (m/s)     Radius (m)     Outcome
10    1.5217e+07      1.26773        Inner wall
11    1.4509e+07      1.32961        Inner wall
12    1.3891e+07      1.38873        Inner wall
13    1.3346e+07      1.44544        Inner wall
14    1.2861e+07      1.50000        Reached exit
15    1.2425e+07      1.55265        Outer wall
16    1.2030e+07      1.60357        Outer wall
17    1.1671e+07      1.65292        Outer wall
18    1.1342e+07      1.70084        Outer wall

main.exe - Compiled executable of the Fortran program

input.txt - Input file containing particle properties, field strengths, initial conditions and simulation parameters.

output.txt - Python script for processing or plotting simulation output.

magnetic_field.py - Python script for visualizing particle trajectories.
compile: python -u "C:filepath\Ruusuvuori_Reetta_sc2_project2\mass-spectrometer-simulation\src\magnetic_field.py

electric_field.py - Python script for electric-field calculations or visualization.
compile: python -u "C:filepath\Ruusuvuori_Reetta_sc2_project2\mass-spectrometer-simulation\src\electric_field.py

mass_test.py - Python script for comparing trajectories of particles with different masses while keeping charge state and kinetic energy fixed.
compile: python -u "C:filepath\Ruusuvuori_Reetta_sc2_project2\mass-spectrometer-simulation\src\mass_test.py

magnet_low.txt - Saved trajectory data for the low magnetic-field test.

magnet_correct.txt - Saved trajectory data for the calculated magnetic-field test.

magnet_high.txt - Saved trajectory data for the high magnetic-field test.

filter_low.txt - Saved trajectory data for the low electric-field test.

filter_correct.txt - Saved trajectory data for the calculated electric-field test.

filter_high.txt - Saved trajectory data for the high electric-field test.


