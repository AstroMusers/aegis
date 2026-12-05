import os
import subprocess
import sys
from pathlib import Path

import pytest


def test_lofar_loader_preserves_original_table_and_narration(monkeypatch, capsys):
    import pandas as pd
    from coordinate_formatting import convert_numeric_column
    from radio_module import load_lofar_sensitivities

    path = Path(__file__).resolve().parent / "sensitivities.csv"
    original = pd.read_csv(path)
    original.columns = original.iloc[0]
    original = original[1:].drop([1, 2, 3, 11, 12, 13]).reset_index(drop=True)
    original = original.apply(convert_numeric_column)
    original["NL Core"] = original["NL Core"].multiply(10 ** (-3)) * 5
    original["Full EU"] = original["Full EU"].multiply(10 ** (-3)) * 5
    monkeypatch.setenv("TDPY_VERBOSITY", "1")

    result = load_lofar_sensitivities(path)

    pd.testing.assert_frame_equal(result, original, check_exact=True)
    assert capsys.readouterr().out == f"Reading from {path}...\n"


def test_radio_sensitivity_tables_preserve_original_values():
    import numpy as np
    from radio_module import build_radio_sensitivity_tables

    d, ugmrt, integration_time, bandwidth, d_mwa, mwa = build_radio_sensitivity_tables()
    assert integration_time == 8 * 60 and bandwidth == 100
    assert d["Bands"] == ["Band 1", "Band 2", "Band 3", "Band 4"]
    assert ugmrt["Frequencies"].tolist() == [[120, 250], [250, 500], [550, 850], [1050, 1450]]
    assert mwa["Frequencies"].tolist() == [[72.30, 103.04], [103.04, 133.76], [138.88, 169.60],
                                           [169.60, 200.32], [200.32, 231.04]]
    ugmrt_noise = [np.array([value, value]) for value in (190, 50, 40, 45)]
    mwa_noise = [np.array([value, value]) for value in (24, 14, 7, 5, 5)]
    for actual, original in zip(d["RMS Noise"], ugmrt_noise):
        np.testing.assert_array_equal(actual, original)
    for actual, original in zip(d_mwa["RMS Noise"], mwa_noise):
        np.testing.assert_array_equal(actual, original)
    for actual, original in zip(ugmrt["RMS Noise"], ugmrt_noise):
        np.testing.assert_array_equal(actual, original * np.sqrt((100 * 10) / (100 * (8 * 60))) * 10 ** (-6) * 5)
    for actual, original in zip(mwa["RMS Noise"], mwa_noise):
        np.testing.assert_array_equal(actual, original * (np.sqrt((2 / (8 * 60))) * 10 ** (-3) * 5))


def test_nenufar_loader_preserves_original_arrays_and_narration(monkeypatch, capsys):
    import numpy as np
    from radio_module import load_nenufar_sensitivities

    path = Path(__file__).resolve().parent / "nenufar.npz"
    monkeypatch.setenv("TDPY_VERBOSITY", "1")
    archive, frequency, noise = load_nenufar_sensitivities(path)
    try:
        np.testing.assert_array_equal(frequency, archive["nenu_freqs"])
        np.testing.assert_array_equal(noise, archive["nenu_noise"] * 5)
        assert capsys.readouterr().out == f"Reading from {path}...\n"
    finally:
        archive.close()


@pytest.mark.parametrize("verbosity", ["0", "1"])
def test_plotter_import_narrates_input_files(verbosity):
    repository_path = Path(__file__).resolve().parent
    environment = os.environ.copy()
    python_paths = [str(repository_path)]
    if environment.get("PYTHONPATH"):
        python_paths.append(environment["PYTHONPATH"])
    environment.update(
        {
            "AEGIS_PATH": str(repository_path),
            "PYTHONPATH": os.pathsep.join(python_paths),
            "TDPY_VERBOSITY": verbosity,
        }
    )
    import_code = (
        "import pandas as pd; import plotter; from coordinate_formatting import convert_numeric_column; "
        "assert convert_numeric_column(pd.Series(['1', '2'])).tolist() == [1, 2]; "
        "assert convert_numeric_column(pd.Series(['x', '2'])).tolist() == ['x', '2']"
    )
    result = subprocess.run(
        [sys.executable, "-c", import_code],
        cwd=repository_path,
        env=environment,
        capture_output=True,
        check=False,
        text=True,
    )
    assert result.returncode == 0, result.stderr

    if verbosity == "0":
        assert result.stdout == ""
    else:
        assert result.stdout.splitlines() == [
            f"Reading from {repository_path / 'rotation.csv'}...",
            f"Reading from {repository_path / 'rotation.csv'}...",
            f"Reading from {repository_path / 'sensitivities.csv'}...",
            f"Reading from {repository_path / 'nenufar.npz'}...",
            f"Reading from {repository_path / 'df1.csv'}...",
            f"Reading from {repository_path / 'all.npz'}...",
        ]