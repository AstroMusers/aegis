import filecmp

import numpy as np
import pandas as pd
import pytest

from aegis import paths, pipeline
from aegis.montecarlo import MonteCarloConfig
from aegis.reproduce import check_published, headline
from aegis.results import Results


def test_archive_reproduces_the_published_numbers(archived):
    summary = headline(archived)
    check_published(summary)
    assert archived.summary["above_ionosphere"] == 532
    assert archived.outliers == {"GJ 674 b", "HD 213885 b", "HD 80653 b", "HS Psc b", "TOI-1444 b"}


@pytest.fixture(scope="module")
def regenerated(archived, catalog, tmp_path_factory):
    output = tmp_path_factory.mktemp("archive")
    archived.save(output, catalog)
    pipeline.write_candidate_tables(archived, catalog, output)
    return output


@pytest.mark.parametrize("name", [
    "detectables_both.csv", "detectables_mag.csv", "detectables_kin.csv", "tables/100-1000MHz.csv",
    "obs_table.csv", "final-table.csv", "append_table.csv",
])
def test_archived_tables_are_regenerated_exactly(regenerated, name):
    assert filecmp.cmp(regenerated / name, paths.archive_dir() / name, shallow=False)


def test_population_table_numbers_are_regenerated_exactly(regenerated):
    """Coordinates of five planets differ because the archive predates the current formatter."""
    new = pd.read_csv(regenerated / "tables" / "all.csv")
    old = pd.read_csv(paths.archive_dir() / "tables" / "all.csv")
    pd.testing.assert_frame_equal(new.drop(columns=["RA (J2000)", "DEC (J2000)"]),
                                  old.drop(columns=["RA (J2000)", "DEC (J2000)"]), check_exact=True)
    assert (new["RA (J2000)"] != old["RA (J2000)"]).sum() <= 5


def test_saved_results_round_trip(catalog, winds, tmp_path):
    subset = catalog[catalog["pl_name"].isin(["tau Boo b", "HD 2685 b", "AU Mic c"])]
    from aegis.montecarlo import run_monte_carlo
    from aegis.spin import load_spin_distribution
    from aegis.telescopes import load_telescopes
    run = run_monte_carlo(subset, winds, load_spin_distribution(), load_telescopes(),
                          MonteCarloConfig(samples=300, seed=1))
    results = Results.from_run(run)
    results.save(tmp_path, catalog)
    loaded = Results.load(tmp_path)
    pd.testing.assert_frame_equal(results.predictions, loaded.predictions, check_dtype=False)
    assert loaded.summary == results.summary
    assert set(loaded.draws) == {"tau Boo b", "AU Mic c"}
    np.testing.assert_array_equal(loaded.draws["tau Boo b"].flux_jy["both"], results.draws["tau Boo b"].flux_jy["both"])


def test_predict_writes_every_output(tmp_path):
    catalog_file = tmp_path / "NASA3004.csv"
    full = pd.read_csv(paths.catalog_path(), comment="#")
    full[full["pl_name"].isin(["tau Boo b", "55 Cnc e", "TOI-2109 b", "HD 36384 b", "AU Mic c", "AU Mic b",
                               "HD 62509 b", "bet Cnc b"])].to_csv(catalog_file, index=False)
    results = pipeline.predict(catalog_file, None, tmp_path / "run", MonteCarloConfig(samples=500, seed=3))
    for name in ("predictions.csv", "summary.json", "tables/all.csv", "detectables_both.csv", "obs_table.csv",
                 "final-table.csv", "append_table.csv", "table_2_space_candidates.csv",
                 "distributions/tau_Boo_b.npz"):
        assert (tmp_path / "run" / name).is_file(), name
    assert results.summary["input_planets"] == 8
