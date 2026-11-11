import ast
import os
import shutil
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest
from tdpy.verbosity import print


@pytest.mark.parametrize("verbosity", ["0", "1"])
def test_radio_analysis_import_narrates_input_files(verbosity):
    repository_path = Path(__file__).resolve().parent
    environment = os.environ.copy()
    python_paths = [str(repository_path)]
    python_paths.extend(
        path for path in environment.get("PYTHONPATH", "").split(os.pathsep) if path
    )
    environment.update(
        {
            "AEGIS_PATH": str(repository_path),
            "PYTHONPATH": os.pathsep.join(python_paths),
            "TDPY_VERBOSITY": verbosity,
        }
    )
    result = subprocess.run(
        [sys.executable, "-c", "import does_it_make_a_difference"],
        cwd=repository_path,
        env=environment,
        capture_output=True,
        check=True,
        text=True,
    )

    if verbosity == "0":
        assert result.stdout == ""
    else:
        assert result.stdout.splitlines() == [
            f"Reading from {repository_path / 'rotation.csv'}...",
            f"Reading from {repository_path / 'rotation.csv'}...",
            f"Reading from {repository_path / 'NASA3004.csv'}...",
            f"Reading from {repository_path / 'stellar_wind_predictions_3004.tsv'}...",
        ]


@pytest.mark.parametrize("wind_mode", ["ordered", "reversed", "missing", "duplicate"])
def test_custom_catalog_uses_matching_wind_by_name(tmp_path, monkeypatch, wind_mode):
    import does_it_make_a_difference as analysis

    monkeypatch.setenv("TDPY_VERBOSITY", "0")
    sample_calls = []

    def sample_moment():
        sample_calls.append(True)
        return 1.0

    monkeypatch.setattr(analysis, "moment_sampler", sample_moment)
    source_path = Path(__file__).parent / "NASA3004.csv"
    print(f"Reading from {source_path}...")
    source = pd.read_csv(source_path, comment="#")
    names = ["tau Boo b", "HD 2685 b"]
    catalog = source.set_index("pl_name").loc[names].reset_index()
    catalog_path = tmp_path / "NASA1234.csv"
    print(f"Writing to {catalog_path}...")
    catalog.to_csv(catalog_path, index=False)
    winds = pd.DataFrame({
        "Name": names,
        "Corona Temp. (K)": [1000000.0, 5000000.0],
        "Wind Speed (km/s)": [500.0, 800.0],
    })
    if wind_mode == "reversed":
        winds = winds.iloc[::-1]
    elif wind_mode == "missing":
        winds = winds.iloc[1:]
    elif wind_mode == "duplicate":
        winds = pd.concat([winds, winds.iloc[:1]], ignore_index=True)
    wind_path = tmp_path / "stellar_wind_predictions_1234.tsv"
    print(f"Writing to {wind_path}...")
    winds.to_csv(wind_path, sep="\t", index=False)

    original_rm = analysis.Rm
    used_winds = []

    def capture_wind(*args, **kwargs):
        used_winds.append((args[3], args[4]))
        return original_rm(*args, **kwargs)

    monkeypatch.setattr(analysis, "Rm", capture_wind)
    if wind_mode in {"missing", "duplicate"}:
        with pytest.raises(ValueError, match="Expected one wind prediction"):
            analysis.default_calculate("tau Boo b", filename=catalog_path)
        assert not sample_calls and not used_winds
        return

    frequency, flux = analysis.default_calculate("tau Boo b", filename=catalog_path)

    assert frequency > 0.0 and flux > 0.0
    assert sample_calls == [True]
    assert used_winds == [(1000000.0, 500.0)]


def test_default_wind_table_preserves_legacy_values_and_alignment():
    import does_it_make_a_difference as analysis

    print(f"Reading from {analysis.windfile}...")
    temperatures, speeds = np.genfromtxt(
        analysis.windfile, usecols=(1, 2), skip_header=1, delimiter="\t", unpack=True
    )
    np.testing.assert_array_equal(analysis.wind_temperatures, temperatures)
    np.testing.assert_array_equal(analysis.wind_speeds, speeds)
    assert analysis.wind_table["Name"].tolist() == analysis.df["pl_name"].tolist()


@pytest.mark.parametrize("draws", [[1.2], [-0.4, 1.2], [-0.4, -0.1, 1.2]])
def test_stellar_mass_redraw_uses_stellar_distribution(draws):
    script_path = Path(__file__).parent / "exoplanet_predictions.py"
    print(f"Reading from {script_path}...")
    tree = ast.parse(script_path.read_text(encoding="utf-8"))
    redraw = next(
        node for node in ast.walk(tree)
        if isinstance(node, ast.While) and isinstance(node.test, ast.Compare)
        and isinstance(node.test.left, ast.Name) and node.test.left.id == "M_s"
    )

    class Draws:
        def __init__(self):
            self.values = iter(draws)
            self.calls = []

        def normal(self, mean, scale):
            self.calls.append((mean, scale))
            return next(self.values)

    generator = Draws()
    namespace = {"rng": generator, "M_s": -0.5, "M_i": 0.03, "M_s_i": 1.1, "M_s_s": 0.2}
    exec(compile(ast.Module(body=[redraw], type_ignores=[]), str(script_path), "exec"), namespace)

    assert namespace["M_s"] == 1.2
    assert generator.calls == [(1.1, 0.2)] * len(draws)


@pytest.mark.parametrize(('parameter', 'mean_name', 'scale_name'), [
    ('T', 'T_i', 'T_s'), ('a', 'a_i', 'a_s'), ('R', 'R_i', 'R_s'),
    ('M', 'M_i', 'M_ss'), ('p', 'p_i', 'p_s'), ('M_s', 'M_s_i', 'M_s_s'),
    ('t', 't_i', 't_s'), ('Rs', 'Rs_i', 'Rs_s'),
])
def test_zero_draw_is_resampled(parameter, mean_name, scale_name):
    script_path = Path(__file__).parent / 'exoplanet_predictions.py'
    print(f'Reading from {script_path}...')
    tree = ast.parse(script_path.read_text(encoding='utf-8'))
    redraw = next(
        node for node in ast.walk(tree)
        if isinstance(node, ast.While) and isinstance(node.test, ast.Compare)
        and isinstance(node.test.left, ast.Name) and node.test.left.id == parameter
    )
    calls = []

    def normal(mean, scale):
        calls.append((mean, scale))
        return 2.0

    namespace = {'rng': SimpleNamespace(normal=normal), parameter: 0.0, mean_name: 1.0, scale_name: 0.2}
    exec(compile(ast.Module(body=[redraw], type_ignores=[]), str(script_path), 'exec'), namespace)

    assert namespace[parameter] == 2.0
    assert calls == [(1.0, 0.2)]


@pytest.mark.parametrize(("reordered", "catalog_mode"), [
    (False, "original"), (True, "original"), (False, "reordered"),
    (True, "reordered"), (False, "missing"), (True, "missing"), (False, "redraw"),
    (False, "invalid_zero"), (False, "invalid_negative"), (False, "invalid_nan"),
    (False, "invalid_infinite_error"), (False, "invalid_scale"),
    (False, "invalid_distance"), (False, "invalid_wind"), (False, "invalid_sign"),
    (False, "missing_error"), (False, "zero_error"),
])
def test_monte_carlo_validates_winds_before_sampling(tmp_path, reordered, catalog_mode):
    repository_path = Path(__file__).resolve().parent
    for name in ("sensitivities.csv", "nenufar.npz", "rotation.csv"):
        source = repository_path / name
        destination = tmp_path / name
        print(f"Reading from {source}...")
        print(f"Writing to {destination}...")
        shutil.copyfile(source, destination)
    catalog_source = repository_path / "NASA3004.csv"
    print(f"Reading from {catalog_source}...")
    catalog = pd.read_csv(catalog_source, comment="#").iloc[:2].copy()
    if catalog_mode == "reordered":
        catalog = catalog.iloc[:, ::-1]
    elif catalog_mode == "missing":
        catalog = catalog.drop(columns="st_ageerr2")
    elif catalog_mode == "invalid_zero":
        catalog.loc[catalog.index[0], "pl_orbper"] = 0.0
    elif catalog_mode == "invalid_negative":
        catalog.loc[catalog.index[0], ["st_mass", "st_masserr1", "st_masserr2"]] = [-1.0, 0.0, 0.0]
    elif catalog_mode == "invalid_nan":
        catalog.loc[catalog.index[0], "st_age"] = np.nan
    elif catalog_mode == "invalid_infinite_error":
        catalog.loc[catalog.index[0], "pl_orbpererr1"] = np.inf
    elif catalog_mode == "invalid_scale":
        catalog.loc[catalog.index[0], ["st_masserr1", "st_masserr2"]] = [-1.0, 0.0]
    elif catalog_mode == "invalid_distance":
        catalog.loc[catalog.index[0], "sy_dist"] = np.nan
    elif catalog_mode == "invalid_sign":
        catalog.loc[catalog.index[0], ["st_masserr1", "st_masserr2"]] = [0.3, 0.1]
    elif catalog_mode == "missing_error":
        catalog.loc[catalog.index[0], "st_masserr1"] = np.nan
    elif catalog_mode == "zero_error":
        catalog.loc[catalog.index[0], ["st_masserr1", "st_masserr2"]] = [0.0, 0.0]
    catalog_path = tmp_path / "NASA3004.csv"
    print(f"Writing to {catalog_path}...")
    catalog.to_csv(catalog_path, index=False)
    wind_source = repository_path / "stellar_wind_predictions_3004.tsv"
    print(f"Reading from {wind_source}...")
    winds = pd.read_csv(wind_source, sep="\t").iloc[:2]
    if reordered:
        winds = winds.iloc[::-1]
    if catalog_mode == "invalid_wind":
        winds.loc[winds.index[0], "Wind Speed (km/s)"] = 0.0
    wind_path = tmp_path / wind_source.name
    print(f"Writing to {wind_path}...")
    winds.to_csv(wind_path, sep="\t", index=False)

    environment = dict(os.environ, AEGIS_PATH=str(tmp_path), AEGIS_MC_SAMPLES="1",
                       TDPY_VERBOSITY="0", MPLBACKEND="Agg")
    environment["PYTHONPATH"] = os.pathsep.join(
        [str(repository_path), environment.get("PYTHONPATH", "")]
    )
    probe = '''
import json
import linecache
import sys

mode = __CATALOG_MODE__

class ControlledRng:
    def __init__(self):
        self.calls = []

    def normal(self, mean, scale):
        self.calls.append([float(mean), float(scale)])
        return -1.0 if len(self.calls) == 6 else mean

def trace(frame, event, arg):
    if event == "line" and frame.f_code.co_filename.endswith("exoplanet_predictions.py"):
        line = linecache.getline(frame.f_code.co_filename, frame.f_lineno)
        if "T = rng.normal(T_i, T_s)" in line:
            if mode == "redraw":
                frame.f_globals["rng"] = ControlledRng()
            else:
                names = ("T_i", "T_s", "a_i", "a_s", "R_i", "R_s", "M_i", "M_ss",
                         "p_i", "p_s", "M_s_i", "M_s_s", "t_i", "t_s", "Rs_i", "Rs_s")
                raise RuntimeError("Reached planet sampling " + json.dumps({name: frame.f_locals[name] for name in names}))
        elif mode == "redraw" and "t = rng.normal(t_i, t_s)" in line:
            raise RuntimeError("Stellar draws " + json.dumps(frame.f_globals["rng"].calls))
    return trace

sys.settrace(trace)
import exoplanet_predictions
'''
    probe = probe.replace("__CATALOG_MODE__", repr(catalog_mode))
    result = subprocess.run(
        [sys.executable, "-c", probe], cwd=tmp_path,
        env=environment, capture_output=True, text=True, timeout=60,
    )

    assert result.returncode != 0
    if catalog_mode.startswith("invalid_"):
        assert "must be finite and positive" in result.stderr or "uncertainties must" in result.stderr
        assert not (tmp_path / "dist.pdf").exists()
    elif catalog_mode == "missing":
        assert "Catalog is missing required columns: st_ageerr2" in result.stderr
        assert not (tmp_path / "dist.pdf").exists()
    elif reordered:
        assert "Wind table target names must match catalog order" in result.stderr
        assert not (tmp_path / "dist.pdf").exists()
    elif catalog_mode == "redraw":
        import json

        calls = json.loads(result.stderr.split("Stellar draws ")[-1].splitlines()[0])
        assert len(calls) == 7
        assert calls[-1] == calls[-2]
        assert calls[-1][0] == catalog.iloc[0]["st_mass"]
    else:
        assert "Reached planet sampling" in result.stderr
        assert (tmp_path / "dist.pdf").is_file()
        import json

        observed = json.loads(result.stderr.split("Reached planet sampling ")[-1].splitlines()[0])
        catalog_row = catalog.iloc[0]
        for column, value_name, uncertainty_name in (
            ("pl_orbper", "T_i", "T_s"), ("pl_orbsmax", "a_i", "a_s"),
            ("pl_radj", "R_i", "R_s"), ("pl_bmassj", "M_i", "M_ss"),
            ("pl_dens", "p_i", "p_s"), ("st_mass", "M_s_i", "M_s_s"),
            ("st_age", "t_i", "t_s"), ("st_rad", "Rs_i", "Rs_s"),
        ):
            value = catalog_row[column]
            if column == "pl_bmassj" and catalog_row["pl_bmassprov"] not in {"Mass", "Msin(i)/sin(i)"}:
                value *= 1.15
            uncertainty = (catalog_row[column + "err1"] - catalog_row[column + "err2"]) / 2
            if np.isnan(uncertainty):
                uncertainty = value / 5
            np.testing.assert_allclose([observed[value_name], observed[uncertainty_name]],
                                       [value, uncertainty], equal_nan=True)