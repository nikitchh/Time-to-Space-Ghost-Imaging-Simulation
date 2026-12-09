# Time-to-Space Ghost Imaging Simulation

This Python script simulates the reconstruction of a temporal object using spatio-temporal correlated light, which is obtained by rotating the intensity profile of the light pulse. This program is a simulation of the optical system described in the research article: "Time-to-space ghost imaging with classical light".

The temporal object represents the transmission of an optical modulator controlled by a terahertz pulse. For each random illumination pattern, the simulation calculates a spatially resolved camera signal and an integrated bucket-detector signal. Their correlation produces a spatial image of the temporal object.

The spatial coordinate is then converted into an equivalent time coordinate to compare the reconstructed image with the original object.

## Usage

To run this program, install the required Python packages with `pip install numpy scipy matplotlib`, then run the script with `python script_name.py`, replacing `script_name.py` with the actual filename. The script simulates time-to-space ghost imaging for pulse durations of 50 fs and 250 fs using 1,000 and 15,000 random intensity patterns. It displays the THz field, the temporal object transmittance, and the normalized reconstructed images, and saves the image data to `results.csv` in the current working directory. The grid size, pulse parameters, and number of patterns can be adjusted in the script, calling function GI_evaluation() with different values.

## Output

The script plots the terahertz electric field, transmission of the modulator, and the reconstructed ghost images for different numbers of illumination patterns (1k and 15k) and initial pulse durations (50fs and 250fs).

## Requirements

- Python 3
- NumPy
- SciPy
- Matplotlib

Install the required packages:

```bash
pip install numpy scipy matplotlib
