import importlib
import os
from pathlib import Path

from packaging.requirements import Requirement
import pytest
from tdpy.verbosity import print

import repository_paths


def test_repository_path_defaults_to_aegis_checkout(monkeypatch):
    monkeypatch.delenv("AEGIS_PATH", raising=False)
    module = importlib.reload(repository_paths)

    expected_path = Path(module.__file__).resolve().parent
    assert os.environ["AEGIS_PATH"] == str(expected_path)
    assert module.get_repository_path() == expected_path
    assert module.get_data_path() == expected_path / "data"
    assert module.get_visuals_path() == expected_path / "visuals"


def test_repository_path_honors_configured_override(tmp_path, monkeypatch):
    monkeypatch.setenv("AEGIS_PATH", str(tmp_path))

    assert repository_paths.get_repository_path() == tmp_path.resolve()


@pytest.mark.parametrize('catalog_name', ['NASA3004.csv', 'NASA1234.csv', 'x.csv', 'NASA.foo.csv'])
@pytest.mark.parametrize('as_string', [False, True])
@pytest.mark.parametrize('override_directory', [False, True])
def test_wind_prediction_path_preserves_catalog_and_output_locations(tmp_path, catalog_name, as_string, override_directory):
    catalog = tmp_path / 'catalogs' / catalog_name
    output_directory = tmp_path / 'output' if override_directory else catalog.parent
    argument = str(catalog) if as_string else catalog
    kwargs = {'directory': str(output_directory)} if override_directory else {}

    assert repository_paths.wind_prediction_path(argument, **kwargs) == (
        output_directory / f'stellar_wind_predictions_{catalog.stem[4:]}.tsv'
    )


def test_requirements_are_valid_and_use_no_local_file_urls():
    requirements_path = Path(__file__).resolve().parent / "requirements.txt"
    print(f"Reading from {requirements_path}...")
    requirements = [
        Requirement(line)
        for line in requirements_path.read_text().splitlines()
        if line.strip() and not line.lstrip().startswith("#")
    ]

    assert requirements
    assert all(
        requirement.url is None or not requirement.url.startswith("file:")
        for requirement in requirements
    )
