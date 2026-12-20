# Time-to-Space Ghost Imaging Simulation

This Python script simulates the reconstruction of a temporal object using spatio-temporal correlated light, which is obtained by rotating the intensity profile of the light pulse. This program is a simulation of the optical system described in the research article: "Time-to-space ghost imaging with classical light".

The temporal object represents the transmission of an optical modulator controlled by a terahertz pulse. For each random illumination pattern, the simulation calculates a spatially resolved camera signal and an integrated bucket-detector signal. Their correlation produces a spatial image of the temporal object.

The spatial coordinate is then converted into an equivalent time coordinate to compare the reconstructed image with the original object.

## Usage

To run this program, install the required Python packages with `pip install numpy scipy matplotlib`, then run the script with `python script_name.py`, replacing `script_name.py` with the actual filename. The script simulates time-to-space ghost imaging for pulse durations of 50 fs and 250 fs using 1,000 and 15,000 random intensity patterns. It displays the THz field, the temporal object transmittance, and the normalized reconstructed images, and saves the image data to `results.csv` in the current working directory. The grid size, pulse parameters, and number of patterns can be adjusted in the script, calling function GI_evaluation() with different values.

The results.csv file contains five columns: the image time coordinate in picoseconds, followed by the normalized ghost images calculated using 1,000 frames with a 50 fs pulse, 1,000 frames with a 250 fs pulse, 15,000 frames with a 50 fs pulse, and 15,000 frames with a 250 fs pulse. Each row corresponds to one sampled time coordinate. Each reconstructed image is normalized to its own maximum. The first row contains the column headers.

The current directory contains two files with calculation data for two temporal objects — terahertz pulses with frequencies of 0.1 and 1 THz.

## Requirements

- Python 3
- NumPy
- SciPy
- Matplotlib

Install the required packages:

```bash
pip install numpy scipy matplotlib
```

## Random seeds

Random seeds are fixed so that users can reproduce the plots presented in the article. The following seeds were used for the two objects:

| Reconstruction | First object | Second object |
| --- | --- | --- |
| 1,000 patterns, 50 fs | 5 | 1 |
| 1,000 patterns, 250 fs | 6 | 2 |
| 15,000 patterns, 50 fs | 7 | 3 |
| 15,000 patterns, 250 fs | 8 | 4 |

The supplied script uses seeds 1, 2, 3, and 4. For the first object, use seeds 5, 6, 7, and 8 in the corresponding calls and select the appropriate object parameters. Changing the seeds alone does not change the object.

## CSV data

`results.csv` contains a header row and 600 data rows. Each data row corresponds to one sampled image time coordinate.

| Column | Description |
| --- | --- |
| `time_ps` | Temporal coordinate in picoseconds |
| `Ghost_image_1k_fr_50fs` | Reconstruction with 1,000 patterns and a 50 fs pulse |
| `Ghost_image_1k_fr_250fs` | Reconstruction with 1,000 patterns and a 250 fs pulse |
| `Ghost_image_15k_fr_50fs` | Reconstruction with 15,000 patterns and a 50 fs pulse |
| `Ghost_image_15k_fr_250fs` | Reconstruction with 15,000 patterns and a 250 fs pulse |

Each reconstructed image is normalized to its own maximum. The CSV contains the reconstructed curves; the electric field and object transmittance are not included.
