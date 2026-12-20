"""Archive access, tested against a fake TAP service built from the paper sample.

Set AEGIS_LIVE_ARCHIVE=1 to also run the tests that query the real archive.
"""

import io
import os
import re
import urllib.error
import urllib.parse

import numpy as np
import pandas as pd
import pytest

from aegis import archive, paths, pipeline
from aegis.catalog import read_catalog, validate_catalog
from aegis.montecarlo import MonteCarloConfig

live = pytest.mark.skipif(os.environ.get("AEGIS_LIVE_ARCHIVE") != "1", reason="set AEGIS_LIVE_ARCHIVE=1")


class FakeResponse(io.BytesIO):
    def __enter__(self):
        return self

    def __exit__(self, *args):
        self.close()


@pytest.fixture
def fake_archive(monkeypatch):
    """Serve the paper sample (plus a planet without an age) as the archive would."""
    table = pd.read_csv(paths.catalog_path(), comment="#")
    ageless = table[table["pl_name"] == "HD 2685 b"].copy()
    ageless["pl_name"] = "Ageless b"
    ageless["st_age"] = np.nan
    table = pd.concat([table, ageless], ignore_index=True)
    queries = []

    def urlopen(request, timeout):
        query = urllib.parse.parse_qs(urllib.parse.urlparse(request.full_url).query)["query"][0]
        queries.append(query)
        assert request.get_header("User-agent").startswith("aegis/")
        if "upper(pl_name) like" in query:
            pattern = re.search(r"like upper\('(.*)'\)", query).group(1)
            regex = "^" + ".*".join(re.escape(part) for part in pattern.split("%")) + "$"
            rows = table[table["pl_name"].str.upper().str.match(regex.upper())][["pl_name"]]
        elif "pl_name in (" in query:
            names = [name.replace("''", "'") for name in re.findall(r"'((?:[^']|'')*)'", query.split("pl_name in")[1])]
            rows = table[table["pl_name"].isin(names)].iloc[::-1]  # archive order differs from the request
        else:
            rows = table
        columns = re.match(r"select (.*?) from", query).group(1).split(", ")
        return FakeResponse(rows[columns].to_csv(index=False).encode())

    monkeypatch.setattr(archive.urllib.request, "urlopen", urlopen)
    return queries


def test_paper_query_matches_the_recorded_selection():
    query = archive.build_query()
    assert query.startswith("select pl_name, pl_controv_flag, pl_orbper,")
    for condition in ("pl_controv_flag = 0", "pl_bmassj < 13", "st_teff < 7000", "sy_dist < 300",
                      "st_age is not null", "pl_dens is not null"):
        assert condition in query
    assert query.endswith("order by st_spectype asc, st_teff desc")
    assert archive.COLUMNS == tuple(pd.read_csv(paths.catalog_path(), comment="#", nrows=0).columns)


def test_names_are_quoted_for_adql():
    query = archive.build_query(["tau Boo b", "Kepler-1'b"], criteria=None, order=None)
    assert query.endswith("where pl_name in ('tau Boo b', 'Kepler-1''b')")
    with pytest.raises(ValueError):
        archive.build_query([])


def test_fetch_catalog_returns_the_paper_layout(fake_archive):
    catalog = archive.fetch_catalog()
    assert list(catalog.columns) == list(archive.COLUMNS)
    assert len(catalog) == 1580


def test_fetch_named_planets_keeps_the_requested_order(fake_archive):
    catalog = archive.fetch_catalog(["tau Boo b", "55 Cnc e", "tau Boo b"])
    assert list(catalog["pl_name"]) == ["tau Boo b", "55 Cnc e"]
    assert "st_teff < 7000" not in fake_archive[-1]  # named planets are not filtered


def test_unknown_names_are_reported_with_suggestions(fake_archive):
    with pytest.raises(archive.UnknownPlanetError) as caught:
        archive.fetch_catalog(["tau boo b", "Nowhere-9 b"])
    assert caught.value.missing == ["tau boo b", "Nowhere-9 b"]
    assert caught.value.suggestions["tau boo b"] == ["tau Boo b"]
    assert "did you mean 'tau Boo b'" in str(caught.value)


def test_archive_errors_are_explained(monkeypatch):
    def votable_error(request, timeout):
        return FakeResponse(b'<?xml version="1.0"?><VOTABLE><RESOURCE><INFO name="QUERY_STATUS" '
                            b'value="ERROR">Column xyz not found</INFO></RESOURCE></VOTABLE>')

    monkeypatch.setattr(archive.urllib.request, "urlopen", votable_error)
    with pytest.raises(archive.ArchiveError, match="Column xyz not found"):
        archive.fetch_catalog()

    def offline(request, timeout):
        raise urllib.error.URLError("network unreachable")

    monkeypatch.setattr(archive.urllib.request, "urlopen", offline)
    with pytest.raises(archive.ArchiveError, match="Could not reach"):
        archive.fetch_catalog(["tau Boo b"])


def test_incomplete_planets_lists_the_reasons():
    catalog = read_catalog(paths.catalog_path()).head(3).copy()
    catalog.loc[0, "st_age"] = np.nan
    catalog.loc[1, "pl_radjerr1"] = -0.1
    problems = archive.incomplete_planets(catalog)
    assert problems == {catalog.loc[0, "pl_name"]: ["st_age is missing"],
                        catalog.loc[1, "pl_name"]: ["pl_radj has invalid errors"]}


def test_saved_catalog_reads_back_with_provenance(fake_archive, tmp_path):
    path = archive.download_latest_catalog(tmp_path, label="1912")
    assert path.name == "NASA1912.csv"
    header = [line for line in path.read_text().splitlines() if line.startswith("#")]
    assert any(line.startswith("# Fetched: ") for line in header)
    assert any("pl_controv_flag = 0" in line for line in header)
    catalog = read_catalog(path)
    assert len(catalog) == 1580
    with pytest.raises(FileExistsError):
        archive.download_latest_catalog(tmp_path, label="1912")


def test_predict_planets_from_the_archive(fake_archive, tmp_path):
    results = pipeline.predict_planets(["tau Boo b", "55 Cnc e", "AU Mic c"],
                                       config=MonteCarloConfig(samples=2000, seed=1), output=tmp_path / "run")
    table = results.predictions.set_index("name")
    assert list(table.index) == ["tau Boo b", "55 Cnc e", "AU Mic c"]
    assert 40 < table.loc["tau Boo b", "frequency_mhz"] < 56
    assert set(results.draws) == {"tau Boo b", "55 Cnc e", "AU Mic c"}
    for name in ("predictions.csv", "summary.json", "tables/all.csv", "final-table.csv", "taub_wind.npz",
                 "distributions/55_Cnc_e.npz"):
        assert (tmp_path / "run" / name).is_file(), name
    saved = list((tmp_path / "run").glob("NASA*.csv"))
    assert len(saved) == 1 and "pl_name in ('tau Boo b', '55 Cnc e', 'AU Mic c')" in saved[0].read_text()
    assert len(list((tmp_path / "run").glob("stellar_wind_predictions_*.tsv"))) == 1


def test_incomplete_and_non_escaping_planets_are_reported(fake_archive):
    with pytest.raises(ValueError, match="Ageless b lacks st_age is missing"):
        pipeline.predict_planets(["tau Boo b", "Ageless b"], config=MonteCarloConfig(samples=100, seed=1))
    results = pipeline.predict_planets(["tau Boo b", "Ageless b"], skip_incomplete=True,
                                       config=MonteCarloConfig(samples=100, seed=1))
    assert results.summary["skipped"] == {"Ageless b": ["st_age is missing"]}
    assert list(results.predictions["name"]) == ["tau Boo b"]


def test_planets_without_escaping_draws_are_listed(catalog, spin, telescopes, monkeypatch):
    from aegis import physics

    monkeypatch.setattr(physics, "plasma_frequency_mhz", lambda density: np.full(np.shape(density), np.inf))
    results = pipeline.predict_planets(["tau Boo b"], catalog=catalog, config=MonteCarloConfig(samples=50, seed=1))
    assert results.predictions.empty
    assert results.summary["planets_without_escaping_emission"] == ["tau Boo b"]


def test_catalog_argument_skips_the_archive(fake_archive, catalog):
    pipeline.predict_planets("tau Boo b", catalog=catalog, config=MonteCarloConfig(samples=100, seed=1))
    assert fake_archive == []
    with pytest.raises(LookupError, match="Not in the given catalog: 'tau Boo z'"):
        pipeline.predict_planets("tau Boo z", catalog=catalog)


def test_predict_latest(fake_archive, tmp_path):
    results = pipeline.predict_latest(config=MonteCarloConfig(samples=100, seed=1), output=tmp_path / "latest")
    assert results.summary["input_planets"] == 1579  # the ageless planet is left out
    assert results.summary["skipped"] == {"Ageless b": ["st_age is missing"]}
    validate_catalog(read_catalog(next((tmp_path / "latest").glob("NASA*.csv"))).query("pl_name != 'Ageless b'"))


def test_command_line(fake_archive, tmp_path, capsys):
    from aegis.cli import main

    assert main(["planets", "tau Boo b", "55 Cnc e", "--samples", "500", "--seed", "2"]) == 0
    output = capsys.readouterr().out
    assert "tau Boo b" in output and "55 Cnc e" in output and "MWA" in output
    assert main(["fetch", "--output", str(tmp_path), "--label", "0101"]) == 0
    assert (tmp_path / "NASA0101.csv").is_file()
    with pytest.raises(SystemExit, match="did you mean 'tau Boo b'"):
        main(["planets", "Tau Boo b"])


@live
def test_live_archive_has_the_paper_planets():
    catalog = archive.fetch_catalog(["tau Boo b", "55 Cnc e"])
    assert list(catalog["pl_name"]) == ["tau Boo b", "55 Cnc e"]
    assert not archive.incomplete_planets(catalog)


@live
def test_live_paper_selection():
    catalog = archive.fetch_catalog()
    assert list(catalog.columns) == list(archive.COLUMNS)
    assert len(catalog) >= 1500
    assert len(archive.incomplete_planets(catalog)) < len(catalog) / 10
