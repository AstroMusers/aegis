# Known problems

## Fresh runs do not reproduce the published population counts

The archived predictions in `results/kaya_daylan_2025/` reproduce every number
in Kaya & Daylan (2025). A fresh Monte Carlo (`aegis reproduce --full`) does not:
about 1,567 of the 1,579 planets have escaping emission, against the published
1,111, and about 580 rather than 532 exceed the 10 MHz ionospheric cutoff.

This difference was already present before the code was packaged; the
pre-package scripts give the same counts. It follows from fixes made after
publication. A planet now enters the results when any draw escapes, whereas
earlier runs could drop it when its last eligible draw failed. Negative
stellar-mass draws are now redrawn from the stellar-mass distribution rather
than the planet-mass one. The ground-based candidate list (16 planets) and
the tau Boo b prediction are unchanged within Monte Carlo noise.

## Archived wind table predates the wind-solver fixes

`stellar_wind_predictions_3004.tsv` in the archive was written before the
Parker-wind solver checked convergence, residuals and branches per planet.
Recomputing it changes the orbital wind speed of 33 planets, including AF Lep b
(previously unconverged) and PDS 70 b (previously a large residual). Coronal
temperatures are unchanged. The archived radio predictions use the old table.

## Archived per-planet values

The converted `predictions.csv` in the archive carries three limitations of the
original output files:

* the kinetic-only flux percentiles are empty, because the original `all.npz`
  stored the magnetic-only uncertainties in the kinetic fields;
* `field_gauss` and `semi_major_axis_au` hold each planet's final Monte Carlo
  draw rather than the median field and the catalog semi-major axis (new runs
  store the median field and catalog value). This affects the colours of the
  archived Figure 7 and the field histogram only slightly;
* plasma frequencies were not stored.

## Plasma-frequency marker in the archived distribution plots

The original per-target distribution plots placed the local plasma-frequency
marker 1,000 times too low: the wind density in m^-3 was used as though it were
in cm^-3. New runs draw the marker correctly; the archived PDFs in
`results/kaya_daylan_2025/distributions/` were not regenerated because their
draws were not stored. The escape condition itself was always correct.

The same plots drew the 10 MHz ionospheric-cutoff line only when a draw fell
below 1 MHz; new plots draw it when a draw falls below 10 MHz.

## Coordinates of five planets in the archived tables

The archived `tables/*.csv` round 59.5-59.99 seconds of right ascension up to
the next minute for 42 Dra b, TOI-1266 b and d, and Kepler-113 b and c; the
current formatter does not. Regenerated tables differ from the archive only in
those strings.

## NenuFAR candidate rule

When a planet's median frequency lies outside a NenuFAR sensitivity segment,
the published selection still counts it as an out-of-band NenuFAR detection
if more than 30% of its draws fall in the NenuFAR range and its combined flux
exceeds two thirds of the lowest-frequency noise. Because this is tested for
every segment, it can also mark a planet detectable when its median lies in a
segment whose interpolated sensitivity it does not reach. The rule is kept so
that results match the paper; see `NENUFAR_FALLBACK` in
`src/aegis/detectability.py`.
