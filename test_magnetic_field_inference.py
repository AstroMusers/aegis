import importlib.util
import json
from pathlib import Path
import sys
from types import ModuleType, SimpleNamespace

import numpy as np
import pytest
from tdpy.verbosity import print

from magnetic_field_inference import _cutoff_log_likelihood, infer_surface_field


@pytest.mark.parametrize('dtype', [np.float32, np.float64])
@pytest.mark.parametrize('missing', [False, True])
def test_field_interval_reuses_batched_percentiles(dtype, missing, monkeypatch):
    from unittest.mock import Mock
    import magnetic_field_inference as inference
    from tdpy.statistics import percentile_triplet

    chain = np.array([[10., 20., 30.], [12., 22., 32.]], dtype=dtype)
    if missing:
        chain[0, 0] = np.nan
    original = chain.copy()
    posterior = inference.MagneticFieldPosterior(chain, np.zeros_like(chain), 12., 1., (0.1, 200.))
    expected = tuple(float(value) for value in np.percentile(chain, [16., 50., 84.]))
    shared = Mock(wraps=percentile_triplet)
    monkeypatch.setattr(inference, 'percentile_triplet', shared)
    actual = posterior.field_interval_gauss

    np.testing.assert_equal(actual, expected)
    assert all(type(value) is float for value in actual)
    shared.assert_called_once_with(chain)
    np.testing.assert_equal(chain, original)


def test_cutoff_notebook_uses_pcat_inference_and_keeps_paths_private():
    path = Path(__file__).parent / "examples" / "magnetic_field_cutoff.ipynb"
    print("Reading from examples/magnetic_field_cutoff.ipynb...")
    notebook = json.loads(path.read_text(encoding="utf-8"))
    code = "\n".join(
        "".join(cell["source"])
        for cell in notebook["cells"]
        if cell["cell_type"] == "code"
    )
    document = json.dumps(notebook)

    assert "from magnetic_field_inference import infer_surface_field" in code
    assert "infer_surface_field(" in code
    assert "PCAT" in document
    assert "not telescope measurements" in document
    assert "/" + "Users/" not in document
    assert 'repository_root / "examples" / "visuals"' in code
    figure_path = Path(__file__).parent / "examples" / "visuals" / "aegis_synthetic_cutoff_field_posterior_20261023_143616.png"
    assert figure_path.is_file() and figure_path.stat().st_size > 0


def test_cutoff_example_narration_respects_verbosity(tmp_path, monkeypatch, capsys):
    example_path = Path(__file__).parent / "examples" / "infer_magnetic_field.py"
    print(f"Reading from {example_path.relative_to(Path(__file__).parent)}...")
    example_spec = importlib.util.spec_from_file_location(
        "aegis_infer_magnetic_field_example", example_path
    )
    assert example_spec is not None and example_spec.loader is not None
    example = importlib.util.module_from_spec(example_spec)
    example_spec.loader.exec_module(example)
    monkeypatch.setattr(
        example,
        "infer_surface_field",
        lambda *args, **kwargs: SimpleNamespace(
            field_interval_gauss=(20.0, 24.0, 28.0),
            chain_gauss=np.array([[22.0, 24.0]]),
        ),
    )
    output_path = tmp_path / "posterior.png"
    monkeypatch.setattr(
        sys,
        "argv",
        [str(example_path), "--output", str(output_path), "--seed", "0"],
    )

    monkeypatch.setenv("TDPY_VERBOSITY", "0")
    example.main()
    assert capsys.readouterr().out == ""

    monkeypatch.setenv("TDPY_VERBOSITY", "1")
    example.main()
    output = capsys.readouterr().out.splitlines()
    assert output[-1] == f"Writing to {output_path}..."
    assert len(output) == 2


@pytest.mark.parametrize('dtype', [np.float32, np.float64])
@pytest.mark.parametrize('scalar', [False, True])
def test_plasma_frequency_preserves_original_arithmetic(dtype, scalar, monkeypatch):
    from unittest.mock import Mock
    import radio_module
    from tdpy.astro import plasma_frequency_coefficient_hz_cm_3_2

    assert radio_module.plasma_frequency_coefficient_hz_cm_3_2 is plasma_frequency_coefficient_hz_cm_3_2
    coefficient = Mock(wraps=plasma_frequency_coefficient_hz_cm_3_2)
    monkeypatch.setattr(radio_module, 'plasma_frequency_coefficient_hz_cm_3_2', coefficient)

    density = np.array([0.0, 3.0, 1e6], dtype=dtype)  # [cm^-3]
    if scalar:
        density = density[1]
    expected = 8.98 * np.sqrt(density) * 10 ** (-3)
    actual = radio_module.plasma_frequency_mhz(density)
    np.testing.assert_array_equal(actual, expected)
    assert type(actual) is type(expected)
    coefficient.assert_called_once_with()


def test_plasma_frequency_imports_shared_constant():
    import subprocess

    code = '''
import numpy as np
import radio_module
for dtype in (np.float32, np.float64):
    density = np.array([0., 3., 1e6], dtype=dtype)
    expected = 8.98 * np.sqrt(density) * 10 ** (-3)
    actual = radio_module.plasma_frequency_mhz(density)
    np.testing.assert_array_equal(actual, expected)
    assert actual.dtype == expected.dtype
assert radio_module.plasma_frequency_coefficient_hz_cm_3_2() == 8.98e3
'''
    result = subprocess.run([sys.executable, '-c', code], capture_output=True, text=True)
    assert result.returncode == 0, result.stderr


@pytest.mark.parametrize('dtype', [np.float32, np.float64])
def test_frequency_condition_preserves_conversion_and_array_mutation(dtype, monkeypatch):
    from unittest.mock import Mock
    import radio_module

    density = np.array([0.0, 1e6, 9e6], dtype=dtype)  # [m^-3]
    original = density.copy()
    shared = Mock(wraps=radio_module.plasma_frequency_mhz)
    monkeypatch.setattr(radio_module, 'plasma_frequency_mhz', shared)
    actual = radio_module.freq_condition(0.01, density)
    converted = original.copy()
    converted /= 10 ** 6
    expected = 0.01 > 8.98 * np.sqrt(converted) * 10 ** (-3)
    np.testing.assert_array_equal(actual, expected)
    np.testing.assert_array_equal(density, converted)
    shared.assert_called_once()
    np.testing.assert_array_equal(shared.call_args.args[0], converted)


@pytest.mark.parametrize('dtype', [np.float32, np.float64])
@pytest.mark.parametrize('scalar', [False, True])
def test_azimuthal_field_uses_shared_time_and_distance_units(dtype, scalar, monkeypatch):
    from unittest.mock import Mock
    import radio_module
    from tdpy.astro import rounded_astronomical_unit_m, seconds_per_day
    from tdpy.dynamics import angular_frequency_from_period

    period = np.array([3., 12., 50.], dtype=dtype)  # [day]
    distance = np.array([.03, .2, 1.], dtype=dtype)  # [AU]
    if scalar:
        period, distance = period[1], distance[1]
    expected_period, expected_distance = period.copy(), distance.copy()
    expected_period *= 8.64 * 10**4
    expected_distance *= 1.496 * 10**8
    expected = 2. * (2 * np.pi / expected_period) * expected_distance / 400.
    assert radio_module.seconds_per_day is seconds_per_day
    assert radio_module.rounded_astronomical_unit_m is rounded_astronomical_unit_m
    assert radio_module.angular_frequency_from_period is angular_frequency_from_period
    shared_time = Mock(wraps=seconds_per_day)
    shared_distance = Mock(wraps=rounded_astronomical_unit_m)
    shared_frequency = Mock(wraps=angular_frequency_from_period)
    monkeypatch.setattr(radio_module, 'seconds_per_day', shared_time)
    monkeypatch.setattr(radio_module, 'rounded_astronomical_unit_m', shared_distance)
    monkeypatch.setattr(radio_module, 'angular_frequency_from_period', shared_frequency)
    actual = radio_module.B_phi(2., period, distance, 400.)
    np.testing.assert_array_equal(actual, expected)
    assert type(actual) is type(expected)
    if not scalar:
        np.testing.assert_array_equal(period, expected_period)
        np.testing.assert_array_equal(distance, expected_distance)
    shared_time.assert_called_once_with()
    shared_distance.assert_called_once_with()
    shared_frequency.assert_called_once()
    np.testing.assert_array_equal(shared_frequency.call_args.args[0], expected_period)


@pytest.mark.parametrize('dtype', [np.float32, np.float64])
@pytest.mark.parametrize('container', ['scalar', 'array', 'masked'])
def test_radial_field_reuses_rounded_solar_radius_factor(dtype, container, monkeypatch):
    from unittest.mock import Mock
    import radio_module
    from tdpy.util import retr_factconv

    radius = np.array([1., 1.5, 2.], dtype=dtype)  # [R_sun]
    distance = np.array([.1, .2, .3], dtype=dtype)  # [AU]
    if container == 'scalar':
        radius, distance = radius[0], distance[0]
    elif container == 'masked':
        radius = np.ma.array(radius, mask=[False, True, False])
    reference_radius = radius.copy()
    reference_radius /= 215
    expected = 3.0 * (reference_radius / distance) ** 2
    assert radio_module.retr_factconv is retr_factconv
    shared = Mock(wraps=retr_factconv)
    monkeypatch.setattr(radio_module, 'retr_factconv', shared)
    actual = radio_module.B_r(3.0, radius, distance)
    np.testing.assert_equal(actual, expected)
    assert type(actual) is type(expected)
    assert np.asarray(actual).dtype == np.asarray(expected).dtype
    np.testing.assert_array_equal(np.ma.getmaskarray(actual), np.ma.getmaskarray(expected))
    if container != 'scalar':
        np.testing.assert_equal(radius, reference_radius)
    shared.assert_called_once_with()


@pytest.mark.parametrize('function_name', ['v_eff', 'imf'])
@pytest.mark.parametrize('dtype', [np.float32, np.float64])
@pytest.mark.parametrize('container', ['scalar', 'array', 'masked'])
def test_radio_quadrature_uses_shared_pair(function_name, dtype, container, monkeypatch):
    from unittest.mock import Mock
    import radio_module
    from tdpy.numerics import quadrature_pair

    first = np.array([1., -2., 4.], dtype=dtype)
    second = np.array([3., 1., -2.], dtype=dtype)
    if container == 'scalar':
        first, second = first[0], second[0]
    elif container == 'masked':
        first = np.ma.array(first, mask=[True, False, False])
    original_first, original_second = first.copy(), second.copy()
    expected = np.sqrt(first**2 + second**2)
    assert radio_module.quadrature_pair is quadrature_pair
    shared = Mock(wraps=quadrature_pair)
    monkeypatch.setattr(radio_module, 'quadrature_pair', shared)
    actual = getattr(radio_module, function_name)(first, second)
    np.testing.assert_array_equal(np.ma.getdata(actual), np.ma.getdata(expected))
    np.testing.assert_array_equal(np.ma.getmaskarray(actual), np.ma.getmaskarray(expected))
    assert type(actual) is type(expected)
    assert np.asarray(actual).dtype == np.asarray(expected).dtype
    np.testing.assert_array_equal(first, original_first)
    np.testing.assert_array_equal(second, original_second)
    shared.assert_called_once_with(first, second)


@pytest.mark.parametrize('dtype', [np.float32, np.float64])
@pytest.mark.parametrize('scalar', [False, True])
def test_radio_brightness_reuses_inverse_square_with_beaming(dtype, scalar, monkeypatch):
    from unittest.mock import Mock
    import radio_module
    from tdpy.astro import isotropic_flux_from_luminosity

    luminosity = np.array([1., 2., 4.], dtype=dtype)
    distance = np.array([2., 3., 5.], dtype=dtype)
    if scalar:
        luminosity, distance = luminosity[0], distance[0]
    original_luminosity, original_distance = luminosity.copy(), distance.copy()
    expected = 10.5 * luminosity / (4 * np.pi * distance**2) * 10**26
    assert radio_module.isotropic_flux_from_luminosity is isotropic_flux_from_luminosity
    shared = Mock(wraps=isotropic_flux_from_luminosity)
    monkeypatch.setattr(radio_module, 'isotropic_flux_from_luminosity', shared)
    actual = radio_module.radio_brightness(luminosity, 42., distance)
    np.testing.assert_array_equal(actual, expected)
    assert type(actual) is type(expected)
    assert np.asarray(actual).dtype == np.asarray(expected).dtype
    np.testing.assert_array_equal(luminosity, original_luminosity)
    np.testing.assert_array_equal(distance, original_distance)
    shared.assert_called_once()
    np.testing.assert_array_equal(shared.call_args.args[0], 10.5 * luminosity)
    np.testing.assert_array_equal(shared.call_args.args[1], distance)


@pytest.mark.parametrize('dtype', [np.float32, np.float64])
@pytest.mark.parametrize('scalar', [False, True])
def test_radio_wind_density_reuses_shared_equation_with_legacy_constants(dtype, scalar, monkeypatch):
    from unittest.mock import Mock
    import radio_module
    from tdpy.astro import spherical_wind_number_density

    mass_loss = np.array([.5, 1., 2.], dtype=dtype)
    speed = np.array([300., 400., 600.], dtype=dtype)
    distance = np.array([.05, .1, .2], dtype=dtype)
    if scalar:
        mass_loss, speed, distance = mass_loss[1], speed[1], distance[1]
    expected_rate, expected_speed, expected_distance = mass_loss.copy(), speed.copy(), distance.copy()
    expected_rate *= 2 * 10**16 / (3.15 * 10**7)
    expected_speed *= 10**3
    expected_distance *= 1.49 * 10**11
    expected = expected_rate / (4 * np.pi * (1.76 * 10**-27) * expected_speed * expected_distance**2)
    assert radio_module.spherical_wind_number_density is spherical_wind_number_density
    shared = Mock(wraps=spherical_wind_number_density)
    monkeypatch.setattr(radio_module, 'spherical_wind_number_density', shared)
    actual = radio_module.number_density(mass_loss, speed, distance)
    np.testing.assert_array_equal(actual, expected)
    assert type(actual) is type(expected)
    assert np.asarray(actual).dtype == np.asarray(expected).dtype
    if not scalar:
        np.testing.assert_array_equal(mass_loss, expected_rate)
        np.testing.assert_array_equal(speed, expected_speed)
        np.testing.assert_array_equal(distance, expected_distance)
    shared.assert_called_once()
    assert shared.call_args.args[1] == 1.76 * 10**-27


@pytest.mark.parametrize('function_name', ['imf_complete', 'imf_perp_complete'])
@pytest.mark.parametrize('dtype', [np.float32, np.float64])
@pytest.mark.parametrize('container', ['scalar', 'array', 'masked'])
def test_complete_wind_fields_share_components_without_changing_results(function_name, dtype, container, monkeypatch):
    from unittest.mock import Mock
    import radio_module

    def inputs():
        values = [np.array(value, dtype=dtype) for value in (
            [1., 1.1, 0.9], [0.1, 0.2, 0.3], [300., 400., 500.],
            [1., 2., 3.], [1., 1.2, 0.8], [-0.655, -0.655, -0.655],
        )]
        if container == 'scalar':
            return [value[0] for value in values]
        if container == 'masked':
            values[4] = np.ma.array(values[4], mask=[False, True, False])
        return values

    expected_inputs = inputs()
    mass, axis, wind, age, radius, exponent = expected_inputs
    orbital_speed = radio_module.keplerian(mass, axis)
    effective_speed = radio_module.v_eff(wind, orbital_speed)
    surface_field = radio_module.star_surface_b(age, exponent)
    period = radio_module.star_period(age)
    radial_field = radio_module.B_r(surface_field, radius, axis)
    azimuthal_field = radio_module.B_phi(radial_field, period, axis, effective_speed)
    if function_name == 'imf_complete':
        expected = radio_module.imf(radial_field, azimuthal_field)
    else:
        expected = radio_module.imf_perp(radial_field, azimuthal_field, orbital_speed, wind)

    actual_inputs = inputs()
    mass, axis, wind, age, radius, exponent = actual_inputs
    shared = Mock(wraps=radio_module._imf_components)
    monkeypatch.setattr(radio_module, '_imf_components', shared)
    if function_name == 'imf_complete':
        actual = radio_module.imf_complete(mass, axis, wind, age, radius, exponent)
    else:
        actual = radio_module.imf_perp_complete(mass, axis, radius, age, wind, exponent)
    np.testing.assert_equal(actual, expected)
    np.testing.assert_array_equal(np.ma.getmaskarray(actual), np.ma.getmaskarray(expected))
    assert type(actual) is type(expected) and np.asarray(actual).dtype == np.asarray(expected).dtype
    for actual_input, expected_input in zip(actual_inputs, expected_inputs):
        np.testing.assert_equal(actual_input, expected_input)
    shared.assert_called_once()


@pytest.mark.parametrize('dtype', [np.float32, np.float64])
@pytest.mark.parametrize('container', ['scalar', 'array', 'masked'])
def test_perpendicular_field_reuses_magnitude_without_changing_results(dtype, container, monkeypatch):
    from unittest.mock import Mock
    import radio_module

    radial = np.array([1., -2., 4.], dtype=dtype)  # [G]
    azimuthal = np.array([3., 1., -2.], dtype=dtype)  # [G]
    kepler = np.array([30., 50., 70.], dtype=dtype)  # [km s^-1]
    wind = np.array([100., 200., 300.], dtype=dtype)  # [km s^-1]
    if container == 'scalar':
        radial, azimuthal, kepler, wind = (values[0] for values in (radial, azimuthal, kepler, wind))
    elif container == 'masked':
        radial = np.ma.array(radial, mask=[False, True, False])
    original = [value.copy() for value in (radial, azimuthal, kepler, wind)]
    expected = np.sqrt(radial**2 + azimuthal**2) * abs(
        np.sin(np.arctan(azimuthal / radial) - np.arctan(kepler / wind))
    )
    shared = Mock(wraps=radio_module.imf)
    monkeypatch.setattr(radio_module, 'imf', shared)
    actual = radio_module.imf_perp(radial, azimuthal, kepler, wind)
    np.testing.assert_array_equal(np.ma.getdata(actual), np.ma.getdata(expected))
    np.testing.assert_array_equal(np.ma.getmaskarray(actual), np.ma.getmaskarray(expected))
    assert type(actual) is type(expected)
    assert np.asarray(actual).dtype == np.asarray(expected).dtype
    for value, snapshot in zip((radial, azimuthal, kepler, wind), original):
        np.testing.assert_array_equal(value, snapshot)
    shared.assert_called_once_with(radial, azimuthal)


@pytest.mark.parametrize('dtype', [np.float32, np.float64])
@pytest.mark.parametrize('scalar', [False, True])
def test_radio_scalings_share_original_jupiter_reference(dtype, scalar, monkeypatch):
    from unittest.mock import Mock
    import radio_module

    field = np.array([3., 14., 30.], dtype=dtype)  # [G]
    moment = np.array([0.5, 1., 2.], dtype=dtype)
    radius = np.array([0.7, 1., 1.5], dtype=dtype)  # [R_jup]
    originals = [value.copy() for value in (field, moment, radius)]
    if scalar:
        field, moment, radius = field[0], moment[0], radius[0]
    reference = Mock(wraps=radio_module.jupiter_reference_field_gauss)
    monkeypatch.setattr(radio_module, 'jupiter_reference_field_gauss', reference)
    frequency = radio_module.max_freq(field)
    magnetic_field = radio_module.magnetic_field(moment, radius)
    expected_frequency = (40 * 10**6) * field / 14
    expected_field = moment / radius**3 * 14
    np.testing.assert_array_equal(frequency, expected_frequency)
    np.testing.assert_array_equal(magnetic_field, expected_field)
    assert type(frequency) is type(expected_frequency)
    assert type(magnetic_field) is type(expected_field)
    assert reference.call_count == 2
    assert type(reference()) is int
    if not scalar:
        for value, original in zip((field, moment, radius), originals, strict=True):
            np.testing.assert_array_equal(value, original)


@pytest.mark.parametrize('dtype', [np.float32, np.float64])
@pytest.mark.parametrize('scalar', [False, True])
def test_radio_scalings_share_original_jupiter_orbit(dtype, scalar, monkeypatch):
    from unittest.mock import Mock
    import radio_module

    field = np.array([3., 14., 30.], dtype=dtype)  # [G]
    orbit = np.array([0.05, 0.1, 0.4], dtype=dtype)  # [AU]
    mass = np.array([0.5, 1., 1.5], dtype=dtype)  # [M_sun]
    mass_loss = np.array([10., 68., 100.], dtype=dtype)
    original = [value.copy() for value in (field, orbit, mass, mass_loss)]
    if scalar:
        field, orbit, mass, mass_loss = field[0], orbit[0], mass[0], mass_loss[0]
    shared = Mock(wraps=radio_module.jupiter_reference_orbit_au)
    monkeypatch.setattr(radio_module, 'jupiter_reference_orbit_au', shared)
    radius = radio_module.magnetopause(field, orbit)
    luminosity = radio_module.radio_lum(radius, orbit, mass, mass_loss)
    expected_radius = 56 * 1 * ((field / 4.17) / (5.204 / orbit))**(1 / 3)
    expected_luminosity = (expected_radius / 60)**2 * (5.204 / orbit)**2 * (mass / 1) * (mass_loss / 68) * (2.1 * 10**11)
    np.testing.assert_array_equal(radius, expected_radius)
    np.testing.assert_array_equal(luminosity, expected_luminosity)
    assert type(radius) is type(expected_radius)
    assert type(luminosity) is type(expected_luminosity)
    assert shared.call_count == 2
    if not scalar:
        for value, reference in zip((field, orbit, mass, mass_loss), original, strict=True):
            np.testing.assert_array_equal(value, reference)


@pytest.mark.parametrize('dtype', [np.float32, np.float64])
@pytest.mark.parametrize('kind', ['scalar', 'array', 'masked'])
def test_magnetic_input_power_preserves_original_values(dtype, kind):
    import radio_module

    field = np.array([0.1, 0.3, 0.8], dtype=dtype)
    speed = np.array([200., 400., 600.], dtype=dtype)
    radius = np.array([1., 2., 3.], dtype=dtype)
    if kind == 'scalar':
        field, speed, radius = field[0], speed[0], radius[0]
    elif kind == 'masked':
        field = np.ma.array(field, mask=[False, True, False])
    expected = field**2 / (80 * np.pi) * speed * radius**2

    actual = radio_module.P_input_mag(field, speed, radius, 1e6)

    np.testing.assert_array_equal(actual, expected)
    assert type(actual) is type(expected)
    assert np.asarray(actual).dtype == np.asarray(expected).dtype
    if kind == 'masked':
        np.testing.assert_array_equal(np.ma.getmaskarray(actual), np.ma.getmaskarray(expected))


@pytest.mark.parametrize('dtype', [np.float32, np.float64])
@pytest.mark.parametrize(('mass', 'density', 'radius'), [
    (0.2, 2.0, 0.01), (0.2, 2.0, 2.0), (0.4, 2.0, 2.0),
    (0.2, 1.6, 2.0), (1.0, 1.0, 1.0),
])
def test_convective_radius_preserves_reference_scaling(dtype, mass, density, radius, monkeypatch):
    from unittest.mock import Mock
    import radio_module

    mass, density, radius = (dtype(value) for value in (mass, density, radius))
    if density > 1.6 and mass < 0.4:
        core_radius = 0.830 * mass ** 0.44
    else:
        core_radius = 0.830 * mass ** 0.75 * radius ** (-0.96)
    expected = min(core_radius, radius) / 0.830
    reference = Mock(wraps=radio_module.jupiter_reference_convective_radius)
    monkeypatch.setattr(radio_module, 'jupiter_reference_convective_radius', reference)
    actual = radio_module.convective_radius(mass, density, radius)
    np.testing.assert_equal(actual, expected)
    assert type(actual) is type(expected)
    reference.assert_called_once_with()


@pytest.mark.parametrize('field', [0.01, 200.0])
@pytest.mark.parametrize('dtype', [np.float32, np.float64])
def test_radio_proton_mass_preserves_magnetopause_and_kinetic_power(field, dtype, monkeypatch):
    from unittest.mock import Mock
    import radio_module

    reference = Mock(wraps=radio_module.radio_proton_mass_kg)
    monkeypatch.setattr(radio_module, 'radio_proton_mass_kg', reference)
    field, radius, density, temperature, speed, stellar_field = (
        dtype(value) for value in (field, 2., 1e6, 1e5, 400., 0.1)
    )
    proton_mass = 1.67 * 10**(-27)  # [kg]
    boltzmann = 1.38 * 10**(-23)  # [J K^-1]
    magnetopause = 2.44**(1 / 3) * ((field**2 / (
        80 * np.pi * (2 * density * boltzmann * temperature + proton_mass * density * 10**6 * speed**2
                      + stellar_field**2 / (80 * np.pi))))**(1 / 6)) * radius
    expected_radius = magnetopause if magnetopause > radius else radius
    assert bool(magnetopause > radius) == bool(field > 1.)
    actual_radius = radio_module.Rm(field, radius, density, temperature, speed, stellar_field)
    actual_power = radio_module.P_input_kin(stellar_field, speed, actual_radius, density)
    expected_power = proton_mass * density * speed**3 * np.pi * expected_radius**2
    np.testing.assert_equal(actual_radius, expected_radius)
    np.testing.assert_equal(actual_power, expected_power)
    assert type(actual_radius) is type(expected_radius)
    assert type(actual_power) is type(expected_power)
    assert reference.call_count == 2


def test_cutoff_likelihood_peaks_at_aegis_field_relation():
    observed_frequency_mhz = 40.0 * 24.0 / 14.0
    state = {"observed_frequency_mhz": observed_frequency_mhz, "uncertainty_mhz": 1.0}

    at_truth = _cutoff_log_likelihood([24.0], state)
    away_from_truth = _cutoff_log_likelihood([48.0], state)

    assert at_truth > away_from_truth
    assert np.isfinite(at_truth)


@pytest.mark.parametrize("field_gauss", [12.0, 24.0, 48.0])
@pytest.mark.parametrize("uncertainty_mhz", [0.02, 1.0, 9.0])
def test_cutoff_likelihood_preserves_normalized_measurement_density(field_gauss, uncertainty_mhz):
    from radio_module import max_freq

    observed = 40.0 * 24.0 / 14.0  # [MHz]
    predicted = max_freq(field_gauss) / 1.0e6  # [MHz]
    residual = (observed - predicted) / uncertainty_mhz
    expected = -0.5 * (residual**2 + np.log(2.0 * np.pi * uncertainty_mhz**2))
    state = {"observed_frequency_mhz": observed, "uncertainty_mhz": uncertainty_mhz}
    assert _cutoff_log_likelihood([field_gauss], state) == pytest.approx(expected, rel=1e-14)


@pytest.mark.parametrize("field_gauss", [0.0, -1.0, np.nan, np.inf])
def test_cutoff_likelihood_retains_invalid_field_rejection(field_gauss):
    assert _cutoff_log_likelihood([field_gauss], {}) == -np.inf


def test_infer_surface_field_delegates_to_pcat(monkeypatch):
    captured = {}
    fake_pcat = ModuleType("pcat")
    fake_pcat.__path__ = []
    fake_fixed = ModuleType("pcat.fixed")

    def sample_fixed_chains(*args, **kwargs):
        captured["args"] = args
        captured["kwargs"] = kwargs
        return np.full((2, 5, 1), 24.0), np.zeros((2, 5))

    fake_fixed.sample_fixed_chains = sample_fixed_chains
    monkeypatch.setitem(sys.modules, "pcat", fake_pcat)
    monkeypatch.setitem(sys.modules, "pcat.fixed", fake_fixed)

    posterior = infer_surface_field(
        40.0 * 24.0 / 14.0,
        1.0,
        field_bounds_gauss=(1.0, 100.0),
        chain_count=2,
        sample_count=10,
        burn_count=5,
    )

    assert captured["args"][3] == ("surface_field_gauss",)
    assert captured["kwargs"]["typeseed"] == 0
    assert posterior.chain_gauss.shape == (2, 5)
    assert posterior.field_interval_gauss == pytest.approx((24.0, 24.0, 24.0))


def test_infer_surface_field_rejects_invalid_measurement():
    with pytest.raises(ValueError, match="uncertainty_mhz"):
        infer_surface_field(50.0, 0.0)