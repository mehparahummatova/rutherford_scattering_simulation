# Rutherford Scattering Simulation

C++ simulation of the Geiger-Marsden experiment (1909), which led to the discovery of the atomic nucleus.

Built as a self study project to practice random number generation, Monte Carlo methods, histogram binning, and file I/O in C++


## What it does

Fires alpha particles (He-4, Z=2) at gold (Au-197, Z=79) and computes the scattering angle for each particle based on Coulomb repulsion.

The key formula is:

tan(theta/2) = d/(2b)

where b is the impact parameter and d is the distance of closest approach


d = k * Z1 * Z2 * e^2 / kE

For 4.78 MeV alphas from Ra-226 (the historically accurate source Geiger and Marsden used), d = 47.6 fm

The simulation has three parts:
1. Scattering angle table for a range of impact parameters
2. Monte Carlo simulation of 100,000 particles with random impact parameters
3. Rutherford differential cross section dσ/dΩ saved to CSV


## Running it

Firsly run the rutherford1.cpp with any C++ compiler to generate the output .csv file, then run rutherford_plot.py to visualize the results.


## Output

Alpha energy: 4.780 MeV
Closest approach d = 47.598 fm

b (fm)         theta (degrees)
-------------------------------
0.1            179.5
1.0            175.2
5.0            156.3
20.0           99.9
100.0          26.8

Particles deflected > 90 deg: 0.62%   (varies slightly in each run due to Monte Carlo)


The 0.62% backscatter is small but should be zero under Thomson's model.This is what led Rutherford to conclude that the positive charge in an atom is concentrated in a tiny nucleus, not spread out. 

## Dependencies

- C++11 or later
- Python 3 with matplotlib and pandas (for plotting)

## References
H. Geiger and E. Marsden - The Laws of Deflexion of α Particles Through Large Angles (1913)
Krane, K.S. - Introductory Nuclear Physics (1988)

