"""The Aegis workflow: stellar winds, Monte Carlo predictions and candidate tables.

Each stage reads its inputs explicitly and writes into an output directory, so
stages can be run separately or chained::

    profiles = compute_winds(catalog_file, output)
    results = predict(catalog_file, wind_file, output, config)
    write_candidate_tables(results, catalog, output)
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd
from tdpy.verbosity import print

from aegis import paths
from aegis.catalog import read_catalog, read_wind_table
from aegis.montecarlo import MonteCarloConfig, run_monte_carlo
from aegis.results import Results
from aegis.spin import load_spin_distribution
from aegis.tables import ground_candidate_table, space_candidate_table
from aegis.telescopes import load_telescopes
from aegis.visibility import final_table
from aegis.wind import WindProfiles, compute_wind_profiles, write_wind_outputs


def compute_winds(catalog_file: str | Path | None = None, output: str | Path | None = None) -> WindProfiles:
    """Solve the Parker wind for each host star; write ``stellar_wind_predictions_[sample].tsv``."""
    catalog_file = Path(catalog_file) if catalog_file is not None else paths.catalog_path()
    profiles = compute_wind_profiles(read_catalog(catalog_file))
    if output is not None:
        output = Path(output)
        write_wind_outputs(profiles, paths.wind_table_path(catalog_file, output),
                           tau_boo_path=output / "taub_wind.npz")
    return profiles


def predict(catalog_file: str | Path | None = None, wind_file: str | Path | None = None,
            output: str | Path | None = None, config: MonteCarloConfig = MonteCarloConfig()) -> Results:
    """Run the Monte Carlo and, with ``output``, write results and all derived tables.

    ``wind_file`` defaults to the archived wind table for the paper sample.
    """
    catalog_file = Path(catalog_file) if catalog_file is not None else paths.catalog_path()
    wind_file = Path(wind_file) if wind_file is not None else paths.wind_table_path(catalog_file, paths.archive_dir())
    catalog = read_catalog(catalog_file)
    run = run_monte_carlo(catalog, read_wind_table(wind_file), load_spin_distribution(),
                          load_telescopes(), config)
    results = Results.from_run(run)
    if output is not None:
        output = Path(output)
        results.save(output, catalog)
        write_candidate_tables(results, catalog, output)
    return results


def write_candidate_tables(results: Results, catalog: pd.DataFrame, output: str | Path) -> dict[str, pd.DataFrame]:
    """Write the ground-candidate (Table 1) and space-candidate tables.

    * ``obs_table.csv`` - ground-based candidates with system properties;
    * ``final-table.csv`` - Table 1, with telescopes and time above 20 degrees;
    * ``append_table.csv`` - five brightest 0.1-10 MHz targets for the radio catalog;
    * ``table_2_space_candidates.csv`` - the same targets with their uncertainties (Table 2).
    """
    output = Path(output)
    detectables_path = output / "detectables_both.csv"
    print(f"Reading from {detectables_path}...")
    detectables = pd.read_csv(detectables_path)  # rounded values, as published
    ground = ground_candidate_table(catalog, detectables)
    paper_table = results.paper_table(catalog)
    frequency = paper_table["Max. Frequency [MHz]"]
    tables = {
        "obs_table.csv": ground,
        "final-table.csv": final_table(ground, results.observers()),
        "append_table.csv": space_candidate_table(catalog, paper_table),
        "table_2_space_candidates.csv": paper_table[(frequency > 0.1) & (frequency < 10)]
        .nlargest(5, "Max. Flux Density [Jy]"),
    }
    for name, table in tables.items():
        path = output / name
        print(f"Writing to {path}...")
        table.to_csv(path, index=False)
    return tables
