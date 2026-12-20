import os

os.environ.setdefault("TDPY_VERBOSITY", "0")
os.environ.setdefault("MPLBACKEND", "Agg")

import matplotlib
import pytest

matplotlib.use("Agg")


@pytest.fixture(scope="session")
def catalog():
    from aegis import paths
    from aegis.catalog import read_catalog

    return read_catalog(paths.catalog_path())


@pytest.fixture(scope="session")
def telescopes():
    from aegis.telescopes import load_telescopes

    return load_telescopes()


@pytest.fixture(scope="session")
def spin():
    from aegis.spin import load_spin_distribution

    return load_spin_distribution()


@pytest.fixture(scope="session")
def winds():
    from aegis import paths
    from aegis.catalog import read_wind_table

    return read_wind_table(paths.wind_table_path(paths.catalog_path(), paths.archive_dir()))


@pytest.fixture(scope="session")
def archived():
    from aegis.results import Results

    return Results.load()


@pytest.fixture(autouse=True)
def close_figures():
    yield
    import matplotlib.pyplot as plt

    plt.close("all")
