# Known Problems for the Radio Signatures Project

## Plasma-frequency marker

In `exoplanet_predictions.py`, the local plasma-frequency marker in the
per-target distribution plots uses the wind density in m^-3 as though it were
in cm^-3, then divides the frequency by one million. The plotted frequency is
therefore 1,000 times too small. For a density of 10^6 m^-3, the plotted value
is 8.98e-6 MHz instead of 0.00898 MHz. The frequency escape test separately
converts the density before calculating the plasma frequency.

The prediction source is recorded in the provenance of a saved Schmidt
Observatory System presentation. The marker has not been corrected or its
historical figures regenerated; existing distribution plots need reassessment.