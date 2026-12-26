# Ammonia Dispersion Model

A Python model of ammonia gas dispersion based on the Gaussian plume equation. I wrote the code between September and December 2023, during an internship.

## Method

The model uses the steady-state Gaussian plume equation with Pasquill-Gifford dispersion coefficients. It calculates ground-level concentration on a 5 km x 5 km grid from two emission sources.

## Coefficient fitting

Two constants in the dispersion coefficients for stability class B (rural) are fitted with `scipy.optimize.least_squares`:

- `sigma_y = a * x * (1 + 0.0001x)^(-1/2)`, initial value a = 0.16
- `sigma_z = b * x`, initial value b = 0.12

## Limitations

- In the original study, the model could not fit every measurement because the validation data were limited and atmospheric conditions fluctuated.
- The model assumes steady state, while real gas concentrations and atmospheric conditions change over time.

## Data

All input data in this repository are made-up example values, not plant data. The original script was cleaned up before publishing: the data were replaced and unused code was removed.

## How to run

    pip install -r requirements.txt
    python ammonia_dispersion_fitting.py

The script takes about one minute and saves the plot as `hasil_simulasi.png`.

![Simulation result](hasil_simulasi.png)
