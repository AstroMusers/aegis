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


@pytest.mark.parametrize('script_name', ['exoplanet_predictions.py', 'does_it_make_a_difference.py'])
@pytest.mark.parametrize('dtype', [np.float32, np.float64])
@pytest.mark.parametrize('provenance', ['Mass', 'Msin(i)/sin(i)', 'Msini', 'unknown', np.nan])
def test_catalog_planet_mass_preserves_both_callers(script_name, dtype, provenance):
    from unittest.mock import Mock
    from radio_module import catalog_planet_mass

    script_path = Path(__file__).parent / script_name
    print(f'Reading from {script_path}...')
    tree = ast.parse(script_path.read_text(encoding='utf-8'))
    assignments = [node for node in ast.walk(tree) if isinstance(node, ast.Assign)
                   and isinstance(node.value, ast.Call) and isinstance(node.value.func, ast.Name)
                   and node.value.func.id == 'catalog_planet_mass']
    assert len(assignments) == 1
    mass = dtype(2.3)
    shared = Mock(wraps=catalog_planet_mass)
    namespace = {'row': {'pl_bmassj': mass, 'pl_bmassprov': provenance},
                 'df': pd.DataFrame({'pl_bmassj': [mass], 'pl_bmassprov': [provenance]}),
                 'ind': 0, 'catalog_planet_mass': shared}
    exec(compile(ast.Module(body=assignments, type_ignores=[]), str(script_path), 'exec'), namespace)
    expected = mass if provenance == 'Mass' or provenance == 'Msin(i)/sin(i)' else mass * 1.15
    actual = namespace['M_i' if script_name == 'exoplanet_predictions.py' else 'M']
    np.testing.assert_equal(actual, expected)
    assert type(actual) is type(expected)
    shared.assert_called_once()


@pytest.mark.parametrize('scalar', [float, np.float32, np.float64])
@pytest.mark.parametrize(('upper', 'lower'), [(0.4, -0.2), (0.0, 0.0), (np.nan, -0.2), (0.4, np.nan)])
def test_catalog_uncertainty_preserves_original_scalar_arithmetic(scalar, upper, lower):
    from radio_module import catalog_uncertainty

    value, upper, lower = scalar(2.3), scalar(upper), scalar(lower)
    expected = (upper - lower) / 2
    if np.isnan(expected):
        expected = value / 5
    actual = catalog_uncertainty(value, upper, lower)
    assert type(actual) is type(expected)
    assert actual == expected


@pytest.mark.parametrize('band', [1, 2])
@pytest.mark.parametrize('dtype', [np.float32, np.float64])
@pytest.mark.parametrize('nu', [5.0, 20.0, 40.0, 60.0, 70.0, 80.0])
@pytest.mark.parametrize('frac_lim', [0.3, 0.9])
@pytest.mark.parametrize('intensities', [(0.0, 0.6, 1.4), (0.6, 1.4, 0.0), (0.8, 0.8, 0.8)])
def test_lofar_threshold_preserves_original_classifications(band, dtype, nu, frac_lim, intensities):
    from unittest.mock import Mock
    from tdpy.numerics import arithmetic_midpoint

    script_path = Path(__file__).parent / 'exoplanet_predictions.py'
    print(f'Reading from {script_path}...')
    tree = ast.parse(script_path.read_text(encoding='utf-8'))
    iterator = 'range(3)' if band == 1 else 'range(4, 6)'
    branch = next(node for node in ast.walk(tree) if isinstance(node, ast.For)
                  and isinstance(node.target, ast.Name) and node.target.id == 'm'
                  and ast.unparse(node.iter) == iterator)
    reference = f'''
for m in {iterator}:
    x = freqs[(Freq_{band}[m] <= freqs) & (freqs <= Freq_{band}[m + 1])]
    frac = len(x) / len(freqs)
    if frac > frac_lim:
        if I_mag >= (L_EU_{band}[m] + L_EU_{band}[m + 1]) / 2:
            obs_mag = str(EXO.name)
            observable_mag = True
        if I_kin >= (L_EU_{band}[m] + L_EU_{band}[m + 1]) / 2:
            obs_kin = str(EXO.name)
            observable_kin = True
        if I_both >= (L_EU_{band}[m] + L_EU_{band}[m + 1]) / 2:
            obs_both = str(EXO.name)
            observable_both = True
            lofar_obs.append(obs_both)
            if not Freq_{band}[{0 if band == 1 else 4}] <= nu <= Freq_{band}[{3 if band == 1 else 6}]:
                out = str(EXO.name)
                outliers.add(obs_both)
            else:
                insiders.add(obs_both)
        observable_flag = observable_both or observable_mag or observable_kin
'''
    def run(code):
        shared = Mock(wraps=arithmetic_midpoint)
        indices = range(4) if band == 1 else range(4, 7)
        namespace = {
            f'Freq_{band}': pd.Series([10., 20., 30., 40.] if band == 1 else [50., 60., 70.], index=indices, dtype=dtype),
            f'L_EU_{band}': pd.Series([0.4, 0.8, 1.2, 1.6] if band == 1 else [0.4, 0.8, 1.2], index=indices, dtype=dtype),
            'freqs': np.array([10., 15., 20., 25., 30.] if band == 1 else [50., 55., 60., 65., 70.], dtype=dtype),
            'nu': dtype(nu), 'frac_lim': frac_lim, 'I_mag': dtype(intensities[0]),
            'I_kin': dtype(intensities[1]), 'I_both': dtype(intensities[2]), 'arithmetic_midpoint': shared,
            'EXO': SimpleNamespace(name='target'), 'observable_mag': False, 'observable_kin': False,
            'observable_both': False, 'observable_flag': False, 'lofar_obs': [], 'insiders': set(), 'outliers': set(),
        }
        exec(code, namespace)
        result = {key: namespace.get(key) for key in ('obs_mag', 'obs_kin', 'obs_both', 'out',
                  'observable_mag', 'observable_kin', 'observable_both', 'observable_flag', 'lofar_obs', 'insiders', 'outliers')}
        return result, shared

    actual = compile(ast.Module(body=[branch], type_ignores=[]), str(script_path), 'exec')
    result, shared = run(actual)
    expected, _ = run(compile(reference, '<original LOFAR branch>', 'exec'))
    assert result == expected
    assert shared.call_count == (2 if frac_lim == 0.3 else 0)
    assert all(call.kwargs == {'divide': True} for call in shared.call_args_list)


@pytest.mark.parametrize('dtype', [np.float32, np.float64])
@pytest.mark.parametrize('nu', [5.0, 10.0, 15.0, 20.0, 30.0, 35.0, np.nan])
@pytest.mark.parametrize('frac', [0.3, 0.6])
@pytest.mark.parametrize('intensities', [(0.0, 0.6, 1.4), (0.6, 1.4, 0.0), (0.8, 0.8, 0.8)])
def test_nenufar_threshold_preserves_original_classifications(dtype, nu, frac, intensities):
    script_path = Path(__file__).parent / 'exoplanet_predictions.py'
    print(f'Reading from {script_path}...')
    tree = ast.parse(script_path.read_text(encoding='utf-8'))
    branch = next(node for node in ast.walk(tree) if isinstance(node, ast.For)
                  and isinstance(node.target, ast.Name) and node.target.id == 'i'
                  and ast.unparse(node.iter) == 'range(len(NenuFreq) - 1)')
    reference = '''
for i in range(len(NenuFreq) - 1):
    if NenuFreq[i] <= nu <= NenuFreq[i + 1]:
        if I_mag >= NenuNoise[i] + (NenuNoise[i + 1] - NenuNoise[i]) / (NenuFreq[i + 1] - NenuFreq[i]) * (nu - NenuFreq[i]):
            obs_mag = str(EXO.name)
            observable_mag = True
        if I_kin >= NenuNoise[i] + (NenuNoise[i + 1] - NenuNoise[i]) / (NenuFreq[i + 1] - NenuFreq[i]) * (nu - NenuFreq[i]):
            obs_kin = str(EXO.name)
            observable_kin = True
        if I_both >= NenuNoise[i] + (NenuNoise[i + 1] - NenuNoise[i]) / (NenuFreq[i + 1] - NenuFreq[i]) * (nu - NenuFreq[i]):
            obs_both = str(EXO.name)
            observable_both = True
            nenufar_obs.append(obs_both)
            insiders.add(obs_both)
    elif frac > frac_lim and I_both > NenuNoise[0] * 2 / 3:
        obs_both = str(EXO.name)
        observable_both = True
        nenufar_obs.append(obs_both)
        out = str(EXO.name)
        outliers.add(obs_both)
'''
    def run(code):
        namespace = {
            'NenuFreq': np.array([10., 20., 30.], dtype=dtype),
            'NenuNoise': np.array([0.4, 0.8, 1.2], dtype=dtype),
            'nu': dtype(nu), 'frac': frac, 'frac_lim': 0.3,
            'I_mag': dtype(intensities[0]), 'I_kin': dtype(intensities[1]), 'I_both': dtype(intensities[2]),
            'EXO': SimpleNamespace(name='target'), 'observable_mag': False, 'observable_kin': False,
            'observable_both': False, 'nenufar_obs': [], 'insiders': set(), 'outliers': set(),
        }
        exec(code, namespace)
        return {key: namespace.get(key) for key in ('obs_mag', 'obs_kin', 'obs_both', 'out',
                'observable_mag', 'observable_kin', 'observable_both', 'nenufar_obs', 'insiders', 'outliers')}

    actual = compile(ast.Module(body=[branch], type_ignores=[]), str(script_path), 'exec')
    assert run(actual) == run(compile(reference, '<original NenuFAR branch>', 'exec'))


@pytest.mark.parametrize(('time_string', 'total_seconds'), [
    ('9h 55m 29s 710ms', 9 * 3600 + 55 * 60 + 29),
    ('0h 0m 0s 0ms', 0), ('24h 0m 0s 0ms', 24 * 3600), ('1h 2m 3s 999ms', 3723),
])
def test_rotation_period_parser_uses_shared_day_length(time_string, total_seconds, monkeypatch):
    from unittest.mock import Mock
    import rotation_script
    from tdpy.astro import seconds_per_day

    assert rotation_script.seconds_per_day is seconds_per_day
    shared = Mock(wraps=seconds_per_day)
    monkeypatch.setattr(rotation_script, 'seconds_per_day', shared)
    result = rotation_script.time_string_to_days(time_string)
    assert result == round(total_seconds / (24 * 3600), 3)
    assert type(result) is float
    shared.assert_called_once_with()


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


def test_rotation_catalog_reuses_angular_frequency(monkeypatch):
    import importlib
    from unittest.mock import Mock
    import rotation_script
    import tdpy.dynamics as dynamics

    original_function = dynamics.angular_frequency_from_period
    shared = Mock(wraps=original_function)
    try:
        with monkeypatch.context() as patch:
            patch.setattr(dynamics, 'angular_frequency_from_period', shared)
            module = importlib.reload(rotation_script)
            expected = 2 * np.pi / module.periods
            expected /= expected[np.where(module.names == 'Jupiter')][0]
            np.testing.assert_array_equal(module.omega, expected)
            shared.assert_called_once()
            np.testing.assert_array_equal(shared.call_args.args[0], module.periods)
    finally:
        importlib.reload(rotation_script)


def test_moment_sampler_reproduces_a_generator_sequence():
    import rotation_script

    first = np.random.default_rng(42)
    second = np.random.default_rng(42)
    other = np.random.default_rng(43)
    draws = [rotation_script.moment_sampler(rng=first) for _ in range(5)]
    np.testing.assert_array_equal(draws, [rotation_script.moment_sampler(rng=second) for _ in range(5)])
    assert not np.array_equal(draws, [rotation_script.moment_sampler(rng=other) for _ in range(5)])


@pytest.mark.parametrize("wind_mode", ["ordered", "reversed", "missing", "duplicate"])
def test_custom_catalog_uses_matching_wind_by_name(tmp_path, monkeypatch, wind_mode):
    import does_it_make_a_difference as analysis
    from unittest.mock import Mock

    monkeypatch.setenv("TDPY_VERBOSITY", "0")
    plasma_frequency = Mock(wraps=analysis.plasma_frequency_mhz)
    monkeypatch.setattr(analysis, "plasma_frequency_mhz", plasma_frequency)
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
    plasma_frequency.assert_called_once()


@pytest.mark.parametrize("catalog_mode", ["missing", "duplicate"])
def test_custom_catalog_requires_one_planet_row(tmp_path, monkeypatch, catalog_mode):
    import does_it_make_a_difference as analysis
    from unittest.mock import Mock

    monkeypatch.setenv("TDPY_VERBOSITY", "0")
    source_path = Path(__file__).parent / "NASA3004.csv"
    print(f"Reading from {source_path}...")
    source = pd.read_csv(source_path, comment="#")
    catalog = source.loc[source["pl_name"] == "tau Boo b"]
    if catalog_mode == "missing":
        catalog = catalog.iloc[:0]
    else:
        catalog = pd.concat([catalog, catalog], ignore_index=True)
    catalog_path = tmp_path / "NASA1234.csv"
    print(f"Writing to {catalog_path}...")
    catalog.to_csv(catalog_path, index=False)
    sampler = Mock()
    monkeypatch.setattr(analysis, "moment_sampler", sampler)

    with pytest.raises(ValueError, match="Expected one catalog entry"):
        analysis.default_calculate("tau Boo b", filename=catalog_path)
    sampler.assert_not_called()


@pytest.mark.parametrize(('outcomes', 'first_retained'), [
    ([True, False], True), ([False, True], True),
    ([True, True], True), ([False, False], False),
])
def test_population_prediction_retains_any_escaping_draw(tmp_path, monkeypatch, outcomes, first_retained):
    import runpy
    from unittest.mock import Mock
    import radio_module
    import rotation_script

    repository = Path(__file__).parent
    catalog = pd.read_csv(repository / 'NASA3004.csv', comment='#').iloc[:2]
    winds = pd.read_csv(repository / 'stellar_wind_predictions_3004.tsv', sep='\t').iloc[:2]
    catalog.to_csv(tmp_path / 'NASA3004.csv', index=False)
    winds.to_csv(tmp_path / 'stellar_wind_predictions_3004.tsv', sep='\t', index=False)
    for name in ('sensitivities.csv', 'nenufar.npz'):
        shutil.copy2(repository / name, tmp_path / name)
    for name in ('Old Result Tables', 'Output Tables', 'Distribution Plots'):
        (tmp_path / name).mkdir()
    monkeypatch.setenv('AEGIS_PATH', str(tmp_path))
    monkeypatch.setenv('AEGIS_MC_SAMPLES', '2')
    monkeypatch.setenv('AEGIS_SEED', '7')
    monkeypatch.setenv('TDPY_VERBOSITY', '0')
    monkeypatch.chdir(tmp_path)
    condition = Mock(side_effect=outcomes + [True, True])
    monkeypatch.setattr(radio_module, 'freq_condition', condition)
    monkeypatch.setattr(rotation_script, 'moment_sampler', lambda *, rng=None: 1.0)
    namespace = runpy.run_path(str(repository / 'exoplanet_predictions.py'))
    result = pd.read_csv(tmp_path / 'df1.csv')
    assert condition.call_count == 4
    expected_names = catalog['pl_name'].tolist() if first_retained else catalog['pl_name'].tolist()[1:]
    assert result['Names'].tolist() == expected_names
    with np.load(tmp_path / 'all.npz') as saved:
        for key in ('y_mag_minerr', 'y_mag_maxerr', 'y_kin_minerr', 'y_kin_maxerr'):
            np.testing.assert_array_equal(saved[key], namespace[key])


def test_population_prediction_seed_controls_spin_draws(tmp_path, monkeypatch):
    import runpy
    import radio_module
    import rotation_script
    from matplotlib import pyplot as plt

    repository = Path(__file__).parent
    catalog = pd.read_csv(repository / 'NASA3004.csv', comment='#').iloc[:2]
    winds = pd.read_csv(repository / 'stellar_wind_predictions_3004.tsv', sep='\t').iloc[:2]
    original_sampler = rotation_script.moment_sampler
    spin_draws = []

    def capture_moment(*, rng=None):
        value = original_sampler(rng=rng)
        spin_draws.append(value)
        return value

    monkeypatch.setattr(rotation_script, 'moment_sampler', capture_moment)
    monkeypatch.setattr(radio_module, 'freq_condition', lambda *args: True)
    monkeypatch.setenv('AEGIS_MC_SAMPLES', '4')
    monkeypatch.setenv('TDPY_VERBOSITY', '0')
    monkeypatch.chdir(tmp_path)
    saved_state = np.random.get_state()
    results = []
    try:
        for index, (seed, global_seed) in enumerate(((7, 11), (7, 99), (8, 11))):
            directory = tmp_path / f'run_{index}'
            directory.mkdir()
            catalog.to_csv(directory / 'NASA3004.csv', index=False)
            winds.to_csv(directory / 'stellar_wind_predictions_3004.tsv', sep='\t', index=False)
            for name in ('sensitivities.csv', 'nenufar.npz'):
                shutil.copy2(repository / name, directory / name)
            for name in ('Old Result Tables', 'Output Tables', 'Distribution Plots'):
                (directory / name).mkdir()
            monkeypatch.setenv('AEGIS_PATH', str(directory))
            monkeypatch.setenv('AEGIS_SEED', str(seed))
            np.random.seed(global_seed)
            spin_draws.clear()
            runpy.run_path(str(repository / 'exoplanet_predictions.py'))
            with np.load(directory / 'all.npz') as saved:
                values = {key: saved[key].copy() for key in saved.files}
            results.append((spin_draws.copy(), pd.read_csv(directory / 'df1.csv'), values))
            plt.close('all')
    finally:
        np.random.set_state(saved_state)
        plt.close('all')

    assert len(results[0][0]) == 8
    np.testing.assert_array_equal(results[0][0], results[1][0])
    assert not np.array_equal(results[0][0], results[2][0])
    pd.testing.assert_frame_equal(results[0][1], results[1][1])
    for key in results[0][2]:
        np.testing.assert_array_equal(results[0][2][key], results[1][2][key])


@pytest.mark.parametrize('dtype', [np.float32, np.float64])
@pytest.mark.parametrize('values', [[1., 2., 4., 8., 16.], [1., 1., 1., 1., 1.], [0., 0., 1., 2., 3.]])
def test_radio_log_uncertainties_use_shared_interval_error(dtype, values):
    from unittest.mock import Mock
    from tdpy.numerics import mean_log10_interval_error

    script_path = Path(__file__).parent / 'exoplanet_predictions.py'
    print(f'Reading from {script_path}...')
    tree = ast.parse(script_path.read_text(encoding='utf-8'))
    assignments = [node for node in ast.walk(tree) if isinstance(node, ast.Assign)
                   and any(isinstance(target, ast.Name) and target.id in ('x_err_avg', 'y_err_avg')
                           for target in node.targets)]
    assert len(assignments) == 2
    samples = np.asarray(values, dtype=dtype)
    intensities = samples * dtype(2.)
    nu, flux = np.percentile(samples, 50), np.percentile(intensities, 50)
    shared = Mock(wraps=mean_log10_interval_error)
    namespace = {'freq_p16': np.percentile(samples, 16), 'freq_p84': np.percentile(samples, 84),
                 'both_p16': np.percentile(intensities, 16), 'both_p84': np.percentile(intensities, 84),
                 'nu': nu, 'I_both': flux, 'mean_log10_interval_error': shared}
    with np.errstate(divide='ignore', invalid='ignore'):
        expected_x = (-np.log10(np.percentile(samples, 16) / nu)
                      + np.log10(np.percentile(samples, 84) / nu)) / 2
        expected_y = (-np.log10(np.percentile(intensities, 16) / flux)
                      + np.log10(np.percentile(intensities, 84) / flux)) / 2
        exec(compile(ast.Module(body=assignments, type_ignores=[]), str(script_path), 'exec'), namespace)
    np.testing.assert_equal(namespace['x_err_avg'], expected_x)
    np.testing.assert_equal(namespace['y_err_avg'], expected_y)
    assert type(namespace['x_err_avg']) is type(expected_x)
    assert type(namespace['y_err_avg']) is type(expected_y)
    assert (namespace['x_err_avg'] < .7) == (expected_x < .7)
    assert shared.call_count == 2


@pytest.mark.parametrize('dtype', [np.float32, np.float64])
@pytest.mark.parametrize('values', [[0.43, 0.96], [1., 2., 4., 8., 16.], [1., 1., 1.], [0., 0., 1., 2., 3.]])
def test_radio_percentile_summary_reuses_exact_scalar_results(dtype, values):
    from unittest.mock import Mock
    from tdpy.numerics import mean_log10_interval_error
    from tdpy.statistics import percentile_triplet

    script_path = Path(__file__).parent / 'exoplanet_predictions.py'
    print(f'Reading from {script_path}...')
    tree = ast.parse(script_path.read_text(encoding='utf-8'))
    loop = next(node for node in ast.walk(tree) if isinstance(node, ast.For)
                and any(isinstance(item, ast.Assign) and any(isinstance(target, ast.Name) and target.id == 'x_err_avg'
                        for target in item.targets) for item in node.body))
    start = next(index for index, item in enumerate(loop.body) if isinstance(item, ast.Assign)
             and any(isinstance(target, ast.Name) and target.id == 'freqs' for target in item.targets)
             and isinstance(item.value, ast.Call) and isinstance(item.value.func, ast.Attribute)
             and item.value.func.attr == 'array')
    end = next(index for index, item in enumerate(loop.body[start:], start) if isinstance(item, ast.Assign)
               and any(isinstance(target, ast.Name) and target.id == 'obs_mag' for target in item.targets))
    sample = np.asarray(values, dtype=dtype)
    intensities = [sample * dtype(scale) for scale in (2., 3., 4.)]
    names = ('y_mag_maxerr', 'y_mag_minerr', 'y_kin_maxerr', 'y_kin_minerr',
             'y_both_maxerr', 'y_both_minerr', 'x_maxerr', 'x_minerr', 'x_low', 'x_up', 'y_low', 'y_up')
    percentile = Mock(wraps=np.percentile)
    shared = Mock(wraps=percentile_triplet)
    namespace = {'np': SimpleNamespace(array=np.array, percentile=percentile), 'freqs': sample,
                 'n_ps': sample, 'intens_mag': intensities[0], 'intens_kin': intensities[1],
                 'intens_both': intensities[2], 'mean_log10_interval_error': mean_log10_interval_error,
                 'percentile_triplet': shared,
                 **{name: [] for name in names}}
    with np.errstate(divide='ignore', invalid='ignore'):
        exec(compile(ast.Module(body=loop.body[start:end], type_ignores=[]), str(script_path), 'exec'), namespace)
        median = np.percentile(sample, 50)
        p16, p84 = np.percentile(sample, 16), np.percentile(sample, 84)
        expected = {'x_maxerr': p84 - median, 'x_minerr': median - p16,
                    'x_low': p16 / median, 'x_up': p84 / median}
        for label, intensity in zip(('mag', 'kin', 'both'), intensities):
            mid = np.percentile(intensity, 50)
            lower, upper = np.percentile(intensity, 16), np.percentile(intensity, 84)
            expected[f'y_{label}_maxerr'] = upper - mid
            expected[f'y_{label}_minerr'] = mid - lower
        expected['y_low'], expected['y_up'] = lower / mid, upper / mid
        np.testing.assert_equal(namespace['x_err_avg'], mean_log10_interval_error(p16, median, p84))
        np.testing.assert_equal(namespace['y_err_avg'], mean_log10_interval_error(lower, mid, upper))
    for name in names:
        np.testing.assert_equal(namespace[name], [expected[name]])
        assert type(namespace[name][0]) is type(expected[name])
    assert percentile.call_count == 1
    assert shared.call_count == 4
    assert all(call.kwargs == {'separate': True} for call in shared.call_args_list)


@pytest.mark.parametrize('dtype', [np.float32, np.float64])
def test_radio_percentile_plot_markers_reuse_summary(dtype):
    from unittest.mock import Mock

    script_path = Path(__file__).parent / 'exoplanet_predictions.py'
    print(f'Reading from {script_path}...')
    tree = ast.parse(script_path.read_text(encoding='utf-8'))
    markers = {'both_p16', 'both_p84', 'freq_p16', 'freq_p84'}
    statements = [node for node in ast.walk(tree) if isinstance(node, ast.Expr)
                  and isinstance(node.value, ast.Call) and getattr(node.value.func, 'attr', None) == 'axvline'
                  and node.value.args and isinstance(node.value.args[0], ast.Call)
                  and len(node.value.args[0].args) == 1
                  and isinstance(node.value.args[0].args[0], ast.Name)
                  and node.value.args[0].args[0].id in markers]
    assert len(statements) == 4
    frequencies = np.array([.43, .96], dtype=dtype)
    intensities = frequencies * dtype(2.)
    namespace = {'np': np, 'ax1': Mock(), 'ax2': Mock(),
                 'freq_p16': np.percentile(frequencies, 16), 'freq_p84': np.percentile(frequencies, 84),
                 'both_p16': np.percentile(intensities, 16), 'both_p84': np.percentile(intensities, 84)}
    for statement in statements:
        exec(compile(ast.Module(body=[statement], type_ignores=[]), str(script_path), 'exec'), namespace)
    for axis, values in ((namespace['ax1'], intensities), (namespace['ax2'], frequencies)):
        assert axis.axvline.call_count == 2
        for call, percentile in zip(axis.axvline.call_args_list, (16, 84)):
            np.testing.assert_equal(call.args[0], np.log10(np.percentile(values, percentile)))
            assert call.kwargs['color'] == 'xkcd:deep green'
            assert call.kwargs['linestyle'] == '--'


@pytest.mark.parametrize("script_name", ["exoplanet_predictions.py", "does_it_make_a_difference.py"])
@pytest.mark.parametrize("dtype", [np.float32, np.float64])
@pytest.mark.parametrize("distance", [0., 0.1, 123.456, 1e20])
def test_analysis_magnetopause_scaling_preserves_original_order(script_name, dtype, distance):
    from unittest.mock import Mock
    from radio_module import magnetopause_to_meters

    script_path = Path(__file__).parent / script_name
    print(f"Reading from {script_path}...")
    tree = ast.parse(script_path.read_text(encoding="utf-8"))
    calls = [node for node in ast.walk(tree) if isinstance(node, ast.Call)
             and isinstance(node.func, ast.Name) and node.func.id in {"P_input_mag", "P_input_kin"}]
    assert len(calls) == 2
    radius = dtype(distance)
    shared = Mock(wraps=magnetopause_to_meters)
    for call in calls:
        power = Mock()
        namespace = {call.func.id: power, "B_perp": 0.5, "veff": 20., "R_m": radius, "n": 3.,
                     "magnetopause_to_meters": shared}
        eval(compile(ast.Expression(call), str(script_path), "eval"), namespace)
        actual = power.call_args.args[2]
        expected = radius * 7 * 10 ** 8
        np.testing.assert_equal(actual, expected)
        assert type(actual) is type(expected)
        assert power.call_args.args[:2] == (0.5, 20. * 10 ** 3)
        assert power.call_args.args[3] == 3.
    assert shared.call_count == 2


@pytest.mark.parametrize("script_name", ["exoplanet_predictions.py", "does_it_make_a_difference.py"])
@pytest.mark.parametrize("dtype", [np.float32, np.float64])
@pytest.mark.parametrize("distance", [0., 0.1, 123.456, 1e20])
def test_analysis_distance_conversions_preserve_original_order(script_name, dtype, distance):
    from unittest.mock import Mock
    from radio_module import light_years_to_meters, parsecs_to_light_years

    script_path = Path(__file__).parent / script_name
    print(f"Reading from {script_path}...")
    tree = ast.parse(script_path.read_text(encoding="utf-8"))
    assignments = [node for node in ast.walk(tree) if isinstance(node, ast.Assign)
                   and isinstance(node.value, ast.Call) and isinstance(node.value.func, ast.Name)
                   and node.value.func.id in {"parsecs_to_light_years", "light_years_to_meters"}]
    assert len(assignments) == 2
    parsecs = dtype(distance)  # [pc]
    shared_light_years = Mock(wraps=parsecs_to_light_years)
    shared_meters = Mock(wraps=light_years_to_meters)
    namespace = {"row": {"sy_dist": parsecs}, "df": pd.DataFrame({"sy_dist": [parsecs]}), "ind": 0,
                 "parsecs_to_light_years": shared_light_years, "light_years_to_meters": shared_meters}
    exec(compile(ast.Module(body=assignments, type_ignores=[]), str(script_path), "exec"), namespace)
    expected_light_years = parsecs
    if script_name == "exoplanet_predictions.py":
        expected_light_years *= 3.261561
    else:
        expected_light_years = expected_light_years * 3.261561
    expected_meters = expected_light_years * 9.46 * 10 ** 15
    np.testing.assert_equal(namespace["d"], expected_light_years)
    np.testing.assert_equal(namespace["D"], expected_meters)
    assert type(namespace["d"]) is type(expected_light_years)
    assert type(namespace["D"]) is type(expected_meters)
    shared_light_years.assert_called_once()
    shared_meters.assert_called_once()


@pytest.mark.parametrize("script_name", ["exoplanet_predictions.py", "does_it_make_a_difference.py"])
@pytest.mark.parametrize("dtype", [np.float32, np.float64])
def test_analysis_plasma_scaling_preserves_original_order(script_name, dtype):
    from unittest.mock import Mock
    from radio_module import plasma_frequency_mhz

    script_path = Path(__file__).parent / script_name
    print(f"Reading from {script_path}...")
    tree = ast.parse(script_path.read_text(encoding="utf-8"))
    assignment = next(node for node in ast.walk(tree) if isinstance(node, ast.Assign)
                      and any(isinstance(target, ast.Name) and target.id == "n_p" for target in node.targets)
                      and isinstance(node.value, ast.Call) and isinstance(node.value.func, ast.Name)
                      and node.value.func.id == "plasma_frequency_mhz")
    scale = next(node for node in ast.walk(tree) if isinstance(node, ast.AugAssign)
                 and isinstance(node.target, ast.Name) and node.target.id == "n_p")
    density = dtype(3.14159e6)  # [m^-3]
    shared = Mock(wraps=plasma_frequency_mhz)
    namespace = {"n": density, "plasma_frequency_mhz": shared}
    exec(compile(ast.Module(body=[assignment, scale], type_ignores=[]), str(script_path), "exec"), namespace)
    expected = 8.98 * np.sqrt(density) * 10 ** (-3)
    expected /= 10 ** 6
    np.testing.assert_equal(namespace["n_p"], expected)
    assert type(namespace["n_p"]) is type(expected)
    shared.assert_called_once_with(density)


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
    from tdpy.statistics import sample_positive_normal

    script_path = Path(__file__).parent / "exoplanet_predictions.py"
    print(f"Reading from {script_path}...")
    tree = ast.parse(script_path.read_text(encoding="utf-8"))
    redraw = next(node for node in ast.walk(tree) if isinstance(node, ast.Assign)
                  and isinstance(node.targets[0], ast.Name) and node.targets[0].id == "M_s"
                  and isinstance(node.value, ast.Call) and isinstance(node.value.func, ast.Name)
                  and node.value.func.id == "sample_positive_normal")

    class Draws:
        def __init__(self):
            self.values = iter(draws)
            self.calls = []

        def normal(self, mean, scale):
            self.calls.append((mean, scale))
            return next(self.values)

    generator = Draws()
    namespace = {"rng": generator, "M_s": -0.5, "M_i": 0.03, "M_s_i": 1.1, "M_s_s": 0.2,
                 "sample_positive_normal": sample_positive_normal}
    exec(compile(ast.Module(body=[redraw], type_ignores=[]), str(script_path), "exec"), namespace)

    assert namespace["M_s"] == 1.2
    assert generator.calls == [(1.1, 0.2)] * len(draws)


@pytest.mark.parametrize(('parameter', 'mean_name', 'scale_name'), [
    ('T', 'T_i', 'T_s'), ('a', 'a_i', 'a_s'), ('R', 'R_i', 'R_s'),
    ('M', 'M_i', 'M_ss'), ('p', 'p_i', 'p_s'), ('M_s', 'M_s_i', 'M_s_s'),
    ('t', 't_i', 't_s'), ('Rs', 'Rs_i', 'Rs_s'),
])
def test_zero_draw_is_resampled(parameter, mean_name, scale_name):
    from tdpy.statistics import sample_positive_normal

    script_path = Path(__file__).parent / 'exoplanet_predictions.py'
    print(f'Reading from {script_path}...')
    tree = ast.parse(script_path.read_text(encoding='utf-8'))
    redraw = next(node for node in ast.walk(tree) if isinstance(node, ast.Assign)
                  and isinstance(node.targets[0], ast.Name) and node.targets[0].id == parameter
                  and isinstance(node.value, ast.Call) and isinstance(node.value.func, ast.Name)
                  and node.value.func.id == 'sample_positive_normal')
    calls = []

    def normal(mean, scale):
        calls.append((mean, scale))
        return 0.0 if len(calls) == 1 else 2.0

    namespace = {'rng': SimpleNamespace(normal=normal), parameter: 0.0, mean_name: 1.0, scale_name: 0.2,
                 'sample_positive_normal': sample_positive_normal}
    exec(compile(ast.Module(body=[redraw], type_ignores=[]), str(script_path), 'exec'), namespace)

    assert namespace[parameter] == 2.0
    assert calls == [(1.0, 0.2), (1.0, 0.2)]


@pytest.mark.parametrize(("reordered", "catalog_mode"), [
    (False, "original"), (True, "original"), (False, "reordered"),
    (True, "reordered"), (False, "missing"), (True, "missing"), (False, "redraw"),
    (False, "invalid_zero"), (False, "invalid_negative"), (False, "invalid_nan"),
    (False, "invalid_infinite_error"), (False, "invalid_scale"),
    (False, "invalid_distance"), (False, "invalid_wind"), (False, "invalid_sign"),
    (False, "missing_error"), (False, "zero_error"),
    (False, "projected_mass_missing_lower"), (False, "projected_mass_measured"),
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
    elif catalog_mode.startswith("projected_mass_"):
        catalog.loc[catalog.index[0], ["pl_bmassprov", "pl_bmassj", "pl_bmassjerr1", "pl_bmassjerr2"]] = [
            "Msini", 2.0, 0.4, np.nan if catalog_mode.endswith("missing_lower") else -0.2,
        ]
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
        if "T = sample_positive_normal(rng, T_i, T_s)" in line:
            if mode == "redraw":
                frame.f_globals["rng"] = ControlledRng()
            else:
                names = ("T_i", "T_s", "a_i", "a_s", "R_i", "R_s", "M_i", "M_ss",
                         "p_i", "p_s", "M_s_i", "M_s_s", "t_i", "t_s", "Rs_i", "Rs_s")
                raise RuntimeError("Reached planet sampling " + json.dumps({name: frame.f_locals[name] for name in names}))
        elif mode == "redraw" and "t = sample_positive_normal(rng, t_i, t_s)" in line:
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