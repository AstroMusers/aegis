import importlib
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
import pytest
from tdpy.verbosity import print

import wind


@pytest.mark.parametrize('values', [[], [1.], [1., 1., 2.], [2., 1., 3.], [1., np.nan, 3.]])
@pytest.mark.parametrize('masked', [False, True])
def test_wind_non_decreasing_reuses_adjacent_order_check(values, masked, monkeypatch):
    from unittest.mock import Mock
    import radio_module
    from tdpy.statistics import all_adjacent_increasing

    samples = np.asarray(values, dtype=float)
    if masked:
        mask = np.zeros(samples.shape, dtype=bool)
        if mask.size:
            mask[0] = True
        samples = np.ma.array(samples, mask=mask)
    original = samples.copy()
    expected = np.all(np.diff(samples) >= 0)
    assert radio_module.all_adjacent_increasing is all_adjacent_increasing
    shared = Mock(wraps=all_adjacent_increasing)
    monkeypatch.setattr(radio_module, 'all_adjacent_increasing', shared)
    actual = radio_module.non_decreasing(samples)
    np.testing.assert_equal(actual, expected)
    assert type(actual) is type(expected)
    np.testing.assert_equal(samples, original)
    shared.assert_called_once_with(samples)


@pytest.mark.parametrize('temperature_fit', [False, True])
@pytest.mark.parametrize('dtype', [np.float32, np.float64])
@pytest.mark.parametrize('scalar', [False, True])
def test_parker_wind_residual_preserves_original_formulas(temperature_fit, dtype, scalar):
    speed = np.array([100., 400., 800.], dtype=dtype)  # [km / s]
    temperature = np.array([1e5, 1e6, 2e6], dtype=dtype)  # [K]
    radius = np.array([0.1, 1., 5.], dtype=dtype)  # [AU]
    mass = dtype(1.0)  # [M_sun]
    if scalar:
        speed, temperature, radius = speed[1], temperature[1], radius[1]
    gravity = wind.m_p * wind.G * mass if temperature_fit else 4 * (wind.m_p * wind.G * mass)
    expected = ((speed**2 * wind.m_p / (wind.k_b * temperature))
                - np.log(speed**2 * wind.m_p / (wind.k_b * temperature))
                - 4 * np.log((4 * wind.k_b * temperature * radius) / (wind.m_p * wind.G * mass))
                - gravity / (4 * wind.k_b * temperature * radius) + 3)

    actual = wind.parker_wind_residual(speed, temperature, mass, radius, temperature_fit=temperature_fit)

    np.testing.assert_array_equal(actual, expected)
    assert type(actual) is type(expected)
    assert np.asarray(actual).dtype == np.asarray(expected).dtype


def test_parker_wind_solver_matches_original_roots():
    speed = wind.v_at_1_au(5.0)  # [km / s]
    mass = 1.0  # [M_sun]

    def original_temperature(log_temperature):
        temperature = 10**log_temperature
        return (speed**2 * wind.m_p / (wind.k_b * temperature)) - np.log((speed**2 * wind.m_p / (wind.k_b * temperature))) - 4 * np.log((4 * wind.k_b * temperature * 1) / (wind.m_p * wind.G * mass)) - (wind.m_p * wind.G * mass) / (4 * wind.k_b * temperature * 1) + 3

    def shared_temperature(log_temperature):
        return wind.parker_wind_residual(speed, 10**log_temperature, mass, 1, temperature_fit=True)

    original, original_info, original_status, _ = wind.fsolve(original_temperature, [6.74], full_output=True)
    actual, actual_info, actual_status, _ = wind.fsolve(shared_temperature, [6.74], full_output=True)
    np.testing.assert_array_equal(actual, original)
    np.testing.assert_array_equal(actual_info['fvec'], original_info['fvec'])
    assert actual_status == original_status == 1 and actual_info['nfev'] == original_info['nfev']
    temperature = 10**original[0]  # [K]
    critical_radius = wind.critical_radius(mass, temperature)  # [AU]

    for radius in (0.1 * critical_radius, 3 * critical_radius, 1.0):
        def original_speed(log_speed):
            value = 10**log_speed
            return (value**2 * wind.m_p / (wind.k_b * temperature)) - np.log((value**2 * wind.m_p / (wind.k_b * temperature))) - 4 * np.log((4 * wind.k_b * temperature * radius) / (wind.m_p * wind.G * mass)) - 4 * (wind.m_p * wind.G * mass) / (4 * wind.k_b * temperature * radius) + 3

        def shared_speed(log_speed):
            return wind.parker_wind_residual(10**log_speed, temperature, mass, radius)

        guess = [0 if radius < critical_radius else 3]
        original, original_info, original_status, _ = wind.fsolve(original_speed, guess, full_output=True)
        actual, actual_info, actual_status, _ = wind.fsolve(shared_speed, guess, full_output=True)
        np.testing.assert_array_equal(actual, original)
        np.testing.assert_array_equal(actual_info['fvec'], original_info['fvec'])
        assert actual_status == original_status and actual_info['nfev'] == original_info['nfev']


@pytest.mark.parametrize('name', ['AF Lep b', 'PDS 70 b'])
def test_wind_speed_retries_invalid_real_orbital_roots(name):
    index = np.flatnonzero(wind.names == name).item()
    mass = wind.masses[index]
    radius = wind.semis[index]
    speed_at_one_au = wind.v_at_1_au(wind.ages[index])
    solution, _, status, _ = wind.fsolve(
        lambda value: wind.parker_wind_residual(speed_at_one_au, 10**value, mass, 1, temperature_fit=True),
        [6.74], full_output=True,
    )
    assert status == 1
    temperature = 10**solution[0]
    critical = wind.critical_radius(mass, temperature)
    assert radius > critical
    speed = wind._solve_wind_speed(radius, temperature, mass, critical, name)
    assert speed > wind.sound_speed(temperature)
    assert abs(wind.parker_wind_residual(speed, temperature, mass, radius)) < 1e-6


@pytest.mark.parametrize('radius_factor', [.5, 3.])
@pytest.mark.parametrize('solver_result', ['failed', 'large_residual', 'wrong_branch'])
def test_wind_speed_fallback_checks_status_residual_and_branch(radius_factor, solver_result, monkeypatch):
    temperature = 2e6
    mass = 1.
    critical = wind.critical_radius(mass, temperature)
    radius = radius_factor * critical
    sonic_speed = wind.sound_speed(temperature)
    wrong_speed = sonic_speed * (2 if radius_factor < 1 else .5)

    def fake_solver(function, guess, *, full_output):
        assert full_output
        if solver_result == 'failed':
            return np.array([np.log10(wrong_speed)]), {'fvec': np.array([0.])}, 5, 'failed'
        if solver_result == 'large_residual':
            correct_speed = sonic_speed * (.5 if radius_factor < 1 else 2)
            return np.array([np.log10(correct_speed)]), {'fvec': np.array([1.])}, 1, 'converged'
        return np.array([np.log10(wrong_speed)]), {'fvec': np.array([0.])}, 1, 'converged'

    monkeypatch.setattr(wind, 'fsolve', fake_solver)
    speed = wind._solve_wind_speed(radius, temperature, mass, critical, 'test target')
    assert (speed < sonic_speed) == (radius_factor < 1)
    assert abs(wind.parker_wind_residual(speed, temperature, mass, radius)) < 1e-6


@pytest.mark.parametrize('position', range(4))
@pytest.mark.parametrize('invalid', [0., -1., np.nan, np.inf])
def test_wind_speed_rejects_nonphysical_inputs(position, invalid):
    values = [1., 2e6, 1., .01]
    values[position] = invalid
    with pytest.raises(ValueError, match='finite and positive'):
        wind._solve_wind_speed(*values, 'test target')


@pytest.mark.parametrize('target_name', ['IRAS 04125+2902 b', 'CI Tau c'])
def test_named_wind_targets_keep_historical_initial_guess(target_name, monkeypatch):
    original_solver = wind.fsolve
    guesses = []

    def record_solver(function, guess, *, full_output):
        guesses.append(float(guess[0]))
        return original_solver(function, guess, full_output=full_output)

    monkeypatch.setattr(wind, 'fsolve', record_solver)
    temperature = 2e6
    mass = 1.
    critical = wind.critical_radius(mass, temperature)
    speed = wind._solve_wind_speed(3 * critical, temperature, mass, critical, target_name)
    assert guesses == [3.5]
    assert speed > wind.sound_speed(temperature)


def test_profile_plot_uses_nearest_radius_for_critical_markers():
    radii = [np.array([1., 9., 11.]), np.array([2., 19., 20., 21.])]
    speeds = [np.array([100., 200., 300.]), np.array([400., 500., 600., 700.])]
    profiles = {"G": SimpleNamespace(rs=radii, ws=speeds)}

    with patch.object(wind, "find_nearest_index", wraps=wind.find_nearest_index) as nearest:
        figure = wind.profile_plot(profiles)

    markers = [line for line in figure.axes[0].lines if line.get_marker() == "*" and len(line.get_xdata())]
    assert nearest.call_count == len(radii)
    for radius, speed, marker in zip(radii, speeds, markers, strict=True):
        index = np.argmin(abs(radius - radius[0] * 10))
        np.testing.assert_array_equal(marker.get_xdata(), [radius[index]])
        np.testing.assert_array_equal(marker.get_ydata(), [speed[index]])
    assert markers[0].get_xdata()[0] == 9.


@pytest.mark.parametrize('fast_target', ['IRAS 04125+2902 b', 'CI Tau c'])
def test_wind_planet_speeds_use_each_target_radius_and_name(tmp_path, monkeypatch, fast_target):
    import pandas as pd

    monkeypatch.setattr(wind, 'DATA_DIR', tmp_path)
    monkeypatch.setattr(wind, 'filename', str(tmp_path / 'NASA3004.csv'))
    monkeypatch.setattr(wind, 'names', np.array(['ordinary b', fast_target, 'tau Boo b']))
    monkeypatch.setattr(wind, 'semis', np.array([1., 1., 1.]))
    monkeypatch.setattr(wind, 'masses', np.array([1., 2., 3.]))
    monkeypatch.setattr(wind, 'ages', np.array([5., 5., 5.]))
    monkeypatch.setattr(wind, 'specs', np.array(['G', 'K', 'G']))
    monkeypatch.setattr(wind, 'v_at_1_au', lambda age: 1.)
    monkeypatch.setattr(wind, 'critical_radius', lambda mass, temperature: {1.: 2., 2.: .5, 3.: 5.}[mass])
    guesses = []

    def solver(function, guess):
        return np.asarray(guess)

    def checked_speed(radius, temperature, mass, critical, target_name):
        guess = 0 if radius < critical else 3.5 if target_name == fast_target else 3
        guesses.append(guess)
        return 10**guess

    monkeypatch.setattr(wind, 'fsolve', solver)
    monkeypatch.setattr(wind, '_solve_wind_speed', checked_speed)
    monkeypatch.setattr(wind, 'non_decreasing', lambda profile: True)
    monkeypatch.setattr(wind, 'profile_plot', lambda *args, **kwargs: None)
    wind.run_wind_simulation(save=False, show=False)
    assert guesses[-3:] == [0., 3.5, 0.]
    table = pd.read_csv(tmp_path / 'stellar_wind_predictions_3004.tsv', sep='\t')
    np.testing.assert_array_equal(table['Wind Speed (km/s)'], [1., 3162., 1.])


def test_real_wind_solver_preserves_subcritical_branch(tmp_path, monkeypatch):
    import pandas as pd

    targets = wind.data.set_index('pl_name').loc[['WASP-173 A b', 'tau Boo b']]
    monkeypatch.setattr(wind, 'DATA_DIR', tmp_path)
    monkeypatch.setattr(wind, 'filename', str(tmp_path / 'NASA3004.csv'))
    monkeypatch.setattr(wind, 'names', targets.index.to_numpy())
    monkeypatch.setattr(wind, 'semis', targets['pl_orbsmax'].to_numpy())
    monkeypatch.setattr(wind, 'masses', targets['st_mass'].to_numpy())
    monkeypatch.setattr(wind, 'ages', targets['st_age'].to_numpy())
    monkeypatch.setattr(wind, 'specs', np.array(['G', 'F']))
    monkeypatch.setattr(wind, 'profile_plot', lambda *args, **kwargs: None)

    wind.run_wind_simulation(save=False, show=False)
    table = pd.read_csv(tmp_path / 'stellar_wind_predictions_3004.tsv', sep='\t')
    for index, (_, target) in enumerate(targets.iterrows()):
        mass = target['st_mass']
        radius = target['pl_orbsmax']
        speed_at_one_au = wind.v_at_1_au(target['st_age'])
        temperature_solution, _, temperature_status, _ = wind.fsolve(
            lambda value: wind.parker_wind_residual(speed_at_one_au, 10**value, mass, 1, temperature_fit=True),
            [6.74], full_output=True,
        )
        assert temperature_status == 1
        temperature = 10**temperature_solution[0]
        critical = wind.critical_radius(mass, temperature)
        guess = 0 if radius < critical else 3
        speed_solution, _, speed_status, _ = wind.fsolve(
            lambda value: wind.parker_wind_residual(10**value, temperature, mass, radius),
            [guess], full_output=True,
        )
        assert speed_status == 1
        assert table['Wind Speed (km/s)'][index] == np.round(10**speed_solution[0])
        assert (10**speed_solution[0] < np.sqrt(wind.k_b * temperature / wind.m_p)) == (radius < critical)
    assert targets.iloc[0]['pl_orbsmax'] > wind.critical_radius(targets.iloc[1]['st_mass'], temperature)


@pytest.mark.parametrize("verbosity", ["0", "1"])
def test_wind_pipeline_file_narration_respects_verbosity(
    tmp_path, monkeypatch, capsys, verbosity
):
    repository_path = Path(__file__).resolve().parent
    monkeypatch.setenv("AEGIS_PATH", str(repository_path))
    monkeypatch.setenv("TDPY_VERBOSITY", verbosity)
    module = importlib.reload(wind)
    import_output = capsys.readouterr().out

    monkeypatch.setattr(module, "DATA_DIR", tmp_path)
    monkeypatch.setattr(module, "filename", str(tmp_path / "NASA3004.csv"))
    monkeypatch.setattr(module, "names", np.array(["tau Boo b"]))
    monkeypatch.setattr(module, "semis", np.array([0.1]))
    monkeypatch.setattr(module, "masses", np.array([1.0]))
    monkeypatch.setattr(module, "ages", np.array([5.0]))
    monkeypatch.setattr(module, "specs", np.array(["G"]))
    monkeypatch.setattr(module, "v_at_1_au", lambda age: 1.0)
    monkeypatch.setattr(module, "critical_radius", lambda mass, temperature: 1.0)
    residual_calls = []
    original_residual = module.parker_wind_residual

    def checked_residual(speed, temperature, mass, radius, *, temperature_fit=False):
        gravity = module.m_p * module.G * mass if temperature_fit else 4 * (module.m_p * module.G * mass)
        expected = ((speed**2 * module.m_p / (module.k_b * temperature))
                    - np.log(speed**2 * module.m_p / (module.k_b * temperature))
                    - 4 * np.log((4 * module.k_b * temperature * radius) / (module.m_p * module.G * mass))
                    - gravity / (4 * module.k_b * temperature * radius) + 3)
        actual = original_residual(speed, temperature, mass, radius, temperature_fit=temperature_fit)
        np.testing.assert_array_equal(actual, expected)
        residual_calls.append(temperature_fit)
        return actual

    def evaluate_solver(function, guess):
        function(np.asarray(guess))
        return np.asarray(guess)

    def evaluate_speed(radius, temperature, mass, critical, target_name):
        guess = 0 if radius < critical else 3
        checked_residual(10**guess, temperature, mass, radius)
        return 10**guess

    monkeypatch.setattr(module, "parker_wind_residual", checked_residual)
    monkeypatch.setattr(module, "fsolve", evaluate_solver)
    monkeypatch.setattr(module, "_solve_wind_speed", evaluate_speed)
    monkeypatch.setattr(module, "non_decreasing", lambda profile: True)

    module.run_wind_simulation(save=True, show=False)
    run_output = capsys.readouterr().out

    assert residual_calls == [True] + [False] * 101
    assert (tmp_path / "winds.pdf").is_file()
    assert (tmp_path / "stellar_wind_predictions_3004.tsv").is_file()
    assert (tmp_path / "taub_wind.npz").is_file()
    if verbosity == "0":
        assert import_output == run_output == ""
    else:
        assert import_output.splitlines() == [
            f"Reading from {repository_path / 'NASA3004.csv'}..."
        ]
        assert run_output.splitlines() == [
            f"Writing to {tmp_path / 'winds.pdf'}...",
            "All good, fantastic work!",
            f"Writing to {tmp_path / 'stellar_wind_predictions_3004.tsv'}...",
            f"Writing to {tmp_path / 'taub_wind.npz'}...",
        ]