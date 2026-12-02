# Time-to-Space Ghost Imaging Simulation

This Python script simulates the reconstruction of a temporal object using spatio-temporal correlated light, which is obtained by rotating the intensity profile of the light pulse. This program is a simulation of the optical system described in the research article: "Time-to-space ghost imaging with classical light".

The temporal object represents the transmission of an optical modulator controlled by a terahertz pulse. For each random illumination pattern, the simulation calculates a spatially resolved camera signal and an integrated bucket-detector signal. Their correlation produces a spatial image of the temporal object.

The spatial coordinate is then converted into an equivalent time coordinate to compare the reconstructed image with the original object.

## Output

The script plots the terahertz electric field, transmission of the modulator, and the reconstructed ghost images for different numbers of illumination patterns (1k and 10k) and initial pulse durations (50fs and 500fs).

## Requirements

- Python 3
- NumPy
- SciPy
- Matplotlib

Install the required packages:

```bash
pip install numpy scipy matplotlib
