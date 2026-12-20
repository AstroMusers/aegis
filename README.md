# Aegis
Aegis predicts exoplanet radio emission from the cyclotron maser instability, in
which energetic electrons amplify radio waves in a planet's magnetosphere. It
propagates uncertainty in stellar winds, planetary spin, and magnetic fields to
predict emission frequencies and fluxes, then compares those distributions with
telescope sensitivities.

## Installation
From a clone of this repository,

```bash
python -m pip install -r requirements.txt -e .
```

`requirements.txt` pins the direct dependencies to the versions that the tests run with on Python 3.12
and 3.13, including the commits of [TDpy](https://github.com/tansudaylan/tdpy) and
[PCAT](https://github.com/tansudaylan/pcat). `pip install -e .` alone installs
compatible, unpinned versions; PCAT is then optional (`pip install -e ".[inference]"`).
With conda, `conda env create -f environment.yml` does both steps.

## Repository layout

| Path | Contents |
| --- | --- |
| `src/aegis/` | The package (see [Code](#code)) |
| `data/` | Model inputs: the April 30, 2025 NASA Exoplanet Archive sample (`NASA3004.csv`), Solar System spins (`rotation.csv`), and telescope sensitivities (`sensitivities.csv`, `nenufar.npz`) |
| `results/kaya_daylan_2025/` | The archived predictions and tables of the paper |
| `examples/` | Paper reproduction and magnetic-field inference, as scripts and notebooks |
| `docs/` | The searchable radio-catalog website |
| `tests/` | The test suite (`python -m pytest`; set `AEGIS_LIVE_ARCHIVE=1` to include the tests that query the archive) |

Commands write into `output/`, which Git ignores. `AEGIS_PATH` may point to
another checkout that contains `data/` and `results/`.

## Quick start

```bash
aegis reproduce                                   # paper tables and figures from the archive (about 30 s)
aegis reproduce --full --seed 2025 --output output/fresh   # rerun winds and Monte Carlo (about 40 s)
aegis predict --seed 1 --output output/run        # Monte Carlo predictions and candidate tables
```

Each command refuses to overwrite an existing output directory. `aegis --help`
and `aegis <command> --help` list the options.

From Python:

```python
from aegis import pipeline, plotting
from aegis.montecarlo import MonteCarloConfig
from aegis.telescopes import load_telescopes

results = pipeline.predict(config=MonteCarloConfig(samples=10_000, seed=1), output="output/run")
print(results.summary)
plotting.scatter_plot(results, load_telescopes(), return_figure=True).savefig("population.pdf")
```

### Latest NASA Exoplanet Archive parameters
Aegis can query the archive's [TAP service](https://exoplanetarchive.ipac.caltech.edu/docs/TAP/usingTAP.html)
directly, using the Planetary Systems Composite Parameters table (`pscomppars`).
This needs network access to `exoplanetarchive.ipac.caltech.edu`.

```bash
aegis planets "tau Boo b" "55 Cnc e" "AU Mic c"   # model named planets with today's parameters
aegis fetch                                         # save today's sample as data/NASA[DDMM].csv
aegis predict --latest --output output/latest       # run the whole model on today's sample
```

`aegis planets` prints each planet's maximum frequency, flux density, surface
field, and the telescopes that could detect it; add `--output DIR` to keep the
full results and `--figures` for the distribution plots. Names are matched
exactly as the archive writes them, and a near miss such as `"Tau Boo b"` is
answered with a suggestion. Named planets are not filtered by the paper's
selection, but a planet missing a parameter the model needs (for example the
stellar age) stops the run with an explanation, unless `--skip-incomplete` is
given. The stellar wind is solved afresh for each host star.

`aegis fetch` and `aegis predict --latest` apply the paper's selection, as recorded
in the header of `data/NASA3004.csv`: uncontroversial planets below 13 Jupiter
masses with a measured density, around stars cooler than 7,000 K with a known
age, radius, and mass, within 300 pc. `aegis fetch --no-cuts` keeps every
confirmed planet. Saved tables record the query and the time of the download.

From Python:

```python
from aegis import archive, pipeline

results = pipeline.predict_planets(["tau Boo b", "55 Cnc e"])
results.predictions        # one row per planet with escaping emission
results.draws["tau Boo b"] # every escaping Monte Carlo draw

catalog = archive.fetch_catalog()                    # today's sample as a DataFrame
archive.fetch_catalog(["tau Boo b"])                 # named planets, all columns
```

### Using another sample
Any NASA Exoplanet Archive table with the columns of `data/NASA3004.csv` can be
used. Save it as `NASA[sample].csv`, where `[sample]` is usually the download
date in DDMM format. Then

```bash
aegis wind --catalog NASA0112.csv --output output/wind_0112
aegis predict --catalog NASA0112.csv --winds output/wind_0112/stellar_wind_predictions_0112.tsv --output output/run_0112
```

Measurements and their `err1` and `err2` uncertainties are selected by column
name. Measurements, distances, wind temperatures, and wind speeds must be
finite and positive; upper errors must be nonnegative and lower errors
nonpositive. A missing error is replaced by 20% of the value. Wind predictions
are matched to planets by name.

## Kaya and Daylan 2025
`aegis reproduce` (or [`examples/reproduce_kaya_daylan_2025.py`](examples/reproduce_kaya_daylan_2025.py),
shown with its figures in the [paper figures notebook](examples/reproduce_kaya_daylan_2025.ipynb))
produces the tables and numbered figures of [Kaya & Daylan (2025), *Radio prospects of
extrasolar aurorae polaris as a probe of planetary magnetism*](https://doi.org/10.3847/1538-4357/adde5c)
([arXiv:2506.04604v1](https://arxiv.org/abs/2506.04604v1)).

The default run uses the archived Monte Carlo predictions. It first checks the
paper's 1,579 input planets, 1,111 escaping-emission predictions, 16
ground-based candidates, and the tau Boo b prediction of $51^{+36}_{-22}$ mJy at
a maximum frequency of 48 MHz. It recomputes the stellar wind profiles and sky
coverage and rebuilds every table from the archived predictions. Figures are
PNG files at 300 dpi by default, or PDF files with `--typefileplot pdf`.

| Paper figure | Output stem | Calculation |
| --- | --- | --- |
| 1 | `figure_01_magnetosphere` | Magnetosphere and emission-cone sketch |
| 2 | `figure_02_stellar_winds` | Isothermal Parker wind profiles |
| 3 | `figure_03_imf_geometry` | Redrawn schematic of wind, orbital velocity, and perpendicular magnetic field |
| 4 | `figure_04_parker_spiral` | Perpendicular interplanetary field around tau Boo b |
| 5 | `figure_05_sample` | Six parameter distributions of the archived sample |
| 6 | `figure_06_tau_boo_distribution` | tau Boo b Monte Carlo distribution (archived PDF by default) |
| 7 | `figure_07_population` | Frequency and flux density for all escaping planets |
| 8 | `figure_08_candidates` | Candidate predictions and telescope sensitivities |
| 9 | `figure_09_sky_coverage` | Maximum elevation and time above 20 degrees |
| 10 | `figure_10_radius_valley` | Shorter-period planets cluster at stronger fields, while radius distributions vary across irradiation groups |

Figure 3 uses illustrative vector lengths. These are regenerated scientific
plots and a redrawn schematic, rather than pixel-identical copies of the
typeset figures. Figure 6 is copied from the archive in the default run because
its individual draws were not stored. `final-table.csv` contains Table 1 and
`table_2_space_candidates.csv` the five brightest 0.1-10 MHz targets of
Table 2. `reproduction.json` records SHA-256 hashes of the inputs and of the
Aegis source, package versions, the checked results, and whether each figure
was regenerated; it is not written if the source changes during the run.

With `--full`, the stellar winds and the Monte Carlo (10,000 draws per planet
by default) are rerun from the catalog, and Figure 6 is drawn from the new
draws. The seed fixes every random draw. Fresh results differ from the archive
by more than Monte Carlo noise because of fixes made after publication; see
[`known_problems.md`](known_problems.md). Add `--samples 32` for a quick check.

## Outputs of a prediction run

| File | Contents |
| --- | --- |
| `predictions.csv` | One row per planet with escaping emission: median and 16th/84th percentiles of the maximum frequency [MHz] and of the magnetic, kinetic and combined flux densities [Jy]; median surface field [G] and plasma frequency [MHz]; detectability flags and the telescopes that could detect it |
| `summary.json` | Population counts and the typical relative uncertainties |
| `tables/all.csv` | Combined flux density and maximum frequency with uncertainties and coordinates, sorted by flux; `tables/*MHz.csv` split it by frequency |
| `detectables_{mag,kin,both}.csv` | Planets detectable from the ground for each power source |
| `obs_table.csv`, `final-table.csv` | Ground-based candidates with system properties (Table 1) |
| `append_table.csv`, `table_2_space_candidates.csv` | Brightest 0.1-10 MHz targets (Table 2 and the radio catalog) |
| `distributions/*.npz` | Escaping draws of tau Boo b, AU Mic c, and V1298 Tau b-e |

The archive in `results/kaya_daylan_2025/` has the same layout. Its
`predictions.csv` was converted from the original output files; see
`known_problems.md` for what those files did not record.

## Calculations

### Planetary spin
`aegis.spin` samples spin angular momenta from a kernel density estimate of the
Solar System distribution in `data/rotation.csv`.

### Stellar wind
`aegis.wind` fits each host star's coronal temperature to the 1 AU wind speed
for its age and solves the isothermal Parker wind (Parker 1958) at each
planet's orbit. The solver checks convergence, the equation residual, and the
intended subsonic or supersonic branch, using a bracketed root when needed.

### Radio emission
`aegis.physics` holds the forward model: planetary magnetic field from the
convective core, interplanetary magnetic field and wind density at the orbit,
magnetopause distance, and the radio power from the magnetic and kinetic power
supplied by the wind (the three radiometric Bode-law cases). `aegis.montecarlo`
draws all catalog measurements, the empirical exponents, and the spin for each
planet, evaluates every draw at once, and keeps the draws whose maximum
frequency exceeds the local plasma frequency. A planet enters the results when
at least one draw escapes; five young, highly variable targets bypass this
condition. The full sample of 1,579 planets with 10,000 draws each takes about
15 seconds.

### Detectability
`aegis.detectability` compares each planet's frequency draws and median flux
densities with the LOFAR, NenuFAR, MWA, and uGMRT sensitivities in
`aegis.telescopes`. Planets whose median frequency is below the 10 MHz
ionospheric cutoff, or whose frequency interval is wider than 0.7 dex, are not
considered. Planets detectable only outside a telescope's frequency range are
flagged as outliers.

### Magnetic-field inference
For a detected cyclotron-maser cutoff, `aegis.inference.infer_surface_field()`
estimates the surface field from the cutoff-frequency relation and a Gaussian
measurement likelihood with a uniform prior, sampled with
[PCAT](https://github.com/tansudaylan/pcat). Run the explicitly synthetic
example with `python examples/infer_magnetic_field.py`. The
[cutoff-inference notebook](examples/magnetic_field_cutoff.ipynb) passes two
seeded synthetic measurements through it; its short chains illustrate the
method but are too brief to assess convergence.

![Posterior field distributions for two explicitly synthetic radio-cutoff measurements](examples/visuals/aegis_synthetic_cutoff_field_posterior_20261023_143616.png)

### Monte Carlo sensitivity
`aegis.sensitivity.compare_with_nominal()` compares the Monte Carlo medians
with predictions from the nominal catalog values for close-in planets.

### Figures
`aegis.plotting` draws every paper figure from explicit inputs; importing it
draws nothing. `scatter_plot()` and `outcome_dist_hists()` accept
`typeplotback='dark'` and inherit an enclosing TDpy `plot_style()` theme
without changing later plots. With Bokeh installed, `scatter_plot_bokeh()`
returns an interactive version of Figure 7:

```python
from bokeh.io import output_file, save
from aegis.plotting import scatter_plot_bokeh
from aegis.results import Results
from aegis.telescopes import load_telescopes

output_file("output/aegis_radio_predictions.html")
save(scatter_plot_bokeh(Results.load(), load_telescopes()))
```

The [saved interactive prediction plot](examples/visuals/aegis_radio_predictions_bokeh_20261026_004515.html)
contains the 1,111 archived predictions and can be opened offline.

## Code

| Module | Role |
| --- | --- |
| `aegis.physics` | Forward model (array-safe; inputs are never modified) |
| `aegis.catalog` | Reading and validating the catalog and wind table |
| `aegis.spin`, `aegis.wind`, `aegis.telescopes` | Model ingredients |
| `aegis.montecarlo` | Uncertainty propagation (`MonteCarloConfig`, `run_monte_carlo`) |
| `aegis.detectability` | Ground-based candidate selection |
| `aegis.results` | `Results`: saving, loading, and the paper tables |
| `aegis.tables`, `aegis.visibility` | Candidate tables and observing windows |
| `aegis.pipeline` | The workflow stages |
| `aegis.plotting` | Figures |
| `aegis.reproduce`, `aegis.cli` | Paper reproduction and the `aegis` command |
| `aegis.archive` | Queries of the live NASA Exoplanet Archive |
| `aegis.inference`, `aegis.sensitivity`, `aegis.site` | Field inference, nominal comparison, radio catalog |

## Radio catalog
The searchable [radio catalog page](docs/index.html) lists the five brightest
0.1-10 MHz targets. It sorts by target, coordinates, maximum frequency, or
predicted flux and filters by name and frequency. Rebuild its data from the
archived `append_table.csv` with

```bash
aegis publish-catalog --check-physicality
```

The intended public URL is <https://astromusers.github.io/aegis/>. It returned
404 on 2026-11-27. A repository maintainer can enable GitHub Pages with GitHub
Actions as the publishing source in Settings > Pages, then rerun the
**Publish Aegis radio catalog** workflow.

## Known limitations
See [`known_problems.md`](known_problems.md).

# Acknowledgements

The development of aegis has been supported by the McDonnell Center for Space Sciences at Washington University.
