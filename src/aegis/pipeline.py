"""The Aegis workflow: stellar winds, Monte Carlo predictions and candidate tables.

Each stage reads its inputs explicitly and writes into an output directory, so
stages can be run separately or chained::

    profiles = compute_winds(catalog_file, output)
    results = predict(catalog_file, wind_file, output, config)
    write_candidate_tables(results, catalog, output)

or, with the latest NASA Exoplanet Archive parameters::

    results = predict_planets(["tau Boo b", "55 Cnc e"])   # named planets
    results = predict_latest(output="output/latest")      # the paper's selection, today
"""

from __future__ import annotations

from dataclasses import replace
from pathlib import Path

import pandas as pd
from tdpy.verbosity import print

from aegis import paths
from aegis.catalog import read_catalog, read_wind_table
from aegis.montecarlo import PAPER_DISTRIBUTION_TARGETS, MonteCarloConfig, run_monte_carlo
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


def _run(catalog: pd.DataFrame, config: MonteCarloConfig, output: Path | None, *,
         label: str, query: str | None, skipped: dict[str, list[str]]) -> Results:
    """Winds, Monte Carlo and outputs for a catalog that is not on disk yet."""
    from aegis import archive

    if output is not None:
        output = Path(output)
        output.mkdir(parents=True, exist_ok=False)
        archive.save_catalog(catalog, output, label=label, query=query)
    profiles = compute_wind_profiles(catalog)
    winds = profiles.table()
    run = run_monte_carlo(catalog, winds, load_spin_distribution(), load_telescopes(), config)
    results = Results.from_run(run)
    escaping = set(results.predictions["name"])
    results.summary["planets_without_escaping_emission"] = [
        name for name in catalog["pl_name"] if name not in escaping]
    results.summary["skipped"] = skipped
    if output is not None:
        write_wind_outputs(profiles, output / f"stellar_wind_predictions_{label}.tsv",
                           tau_boo_path=output / "taub_wind.npz" if "tau Boo b" in escaping else None)
        results.save(output, catalog)
        write_candidate_tables(results, catalog, output)
    return results


def predict_planets(names, *, catalog: str | Path | pd.DataFrame | None = None, config: MonteCarloConfig | None = None,
                    output: str | Path | None = None, skip_incomplete: bool = False) -> Results:
    """Run the model on planets given by name, with the latest archive parameters by default.

    ``names`` is one name or a list, written as in the archive (``"tau Boo b"``).
    ``catalog`` may instead be a ``NASA[sample].csv`` path or a table. The stellar
    wind is solved for each host star. Every planet's draws are kept in
    ``results.draws``; planets none of whose draws escape the stellar wind are
    listed in ``results.summary["planets_without_escaping_emission"]``. Planets
    missing a parameter the model needs raise ``ValueError`` unless
    ``skip_incomplete`` is set, in which case they are left out and listed in
    ``results.summary["skipped"]``.
    """
    from aegis import archive

    names = [names] if isinstance(names, str) else list(names)
    source = None
    if isinstance(catalog, pd.DataFrame):
        table, query, source = catalog, None, "the given catalog"
    elif catalog is not None:
        table, query, source = read_catalog(catalog), None, str(catalog)
    else:
        table = archive.fetch_catalog(names)
        query = archive.build_query(names, criteria=None, order=None)
    table = table.copy()
    missing = [name for name in names if name not in set(table["pl_name"])]
    if missing:
        raise LookupError(f"Not in {source}: {', '.join(map(repr, missing))}")
    table = table.set_index("pl_name", drop=False).loc[names].reset_index(drop=True)

    incomplete = archive.incomplete_planets(table)
    if incomplete and not skip_incomplete:
        details = "; ".join(f"{name} lacks {', '.join(columns)}" for name, columns in incomplete.items())
        raise ValueError(f"The model needs every parameter: {details}. Pass skip_incomplete=True to leave them out.")
    table = table[~table["pl_name"].isin(incomplete)].reset_index(drop=True)
    if table.empty:
        raise ValueError("None of the requested planets has every parameter the model needs")

    config = replace(config or MonteCarloConfig(), keep_draws_for=tuple(table["pl_name"]))
    return _run(table, config, output, label=archive.sample_label() if query else "planets", query=query,
                skipped=incomplete)


def predict_latest(*, config: MonteCarloConfig = MonteCarloConfig(), output: str | Path | None = None,
                   criteria: str | None = "paper") -> Results:
    """Run the full model on today's archive sample, selected like the paper's by default."""
    from aegis import archive

    selection = archive.PAPER_CRITERIA if criteria == "paper" else criteria
    catalog = archive.fetch_catalog(criteria=selection)
    incomplete = archive.incomplete_planets(catalog)
    if incomplete:
        print(f"Leaving out {len(incomplete)} planet(s) the model cannot use; see summary['skipped']")
        catalog = catalog[~catalog["pl_name"].isin(incomplete)].reset_index(drop=True)
    targets = tuple(name for name in PAPER_DISTRIBUTION_TARGETS if name in set(catalog["pl_name"]))
    return _run(catalog, replace(config, keep_draws_for=targets), output, label=archive.sample_label(),
                query=archive.build_query(criteria=selection), skipped=incomplete)
