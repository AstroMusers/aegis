"""The forward model against values from the original scalar implementation."""

import numpy as np
import pytest

from aegis import physics, wind


@pytest.mark.parametrize(("function", "arguments", "expected"), [
    (physics.max_freq, (14.0,), 40e6),
    (physics.rotation, (3.3, 0.05, 1, 1, 1), 0.12545454545454546),  # tidally locked
    (physics.rotation, (300, 1.0, 2.0, 0.5, 1.2), 6.944444444444445),  # free spin
    (physics.convective_radius, (0.3, 2.0, 1.0), 0.5887532968609233),  # Curtis & Ness
    (physics.convective_radius, (2.0, 1.0, 1.1), 1.3253012048192774),  # Griessmeier, capped at radius
    (physics.imf_perp_complete, (1.3, 0.05, 1.4, 2.0, 400.0, -0.655), 0.015031899570188703),
    (physics.imf_complete, (1.3, 0.05, 400.0, 2.0, 1.4, -0.655), 0.05553231406322723),
    (physics.number_density, (3.0, 450.0, 0.05), 3448205224.1253023),
    (physics.Rm, (10.0, 1.1, 1e10, 2e6, 400.0, 0.01), 10.248496585341412),
    (physics.mass_loss, (2.0, -1.74, 0.79), 3.14499740944013),
    (physics.plasma_frequency_mhz, (1e6,), 8.98),
    (wind.critical_radius, (1.0, 1.5e6), 0.017912245270976186),
    (wind.sound_speed, (1.5e6,), 111.27263662915105),
    (wind.v_at_1_au, (4.6,), 425.0311892181137),
])
def test_reference_values(function, arguments, expected):
    assert function(*arguments) == pytest.approx(expected, rel=1e-12)


def test_radio_power_averages_magnetic_and_kinetic():
    assert physics.radio_power(1e15, 1e17, 4e7, 4e17, both=True) == pytest.approx(1.0336914062500002e-06, rel=1e-12)
    single = physics.radio_power(1e15, 1e17, 4e7, 4e17)
    assert physics.radio_power(1e15, 1e17, 4e7, 4e17, both=True) == pytest.approx(single / 2)


def test_field_and_frequency_relations_invert():
    assert physics.field_from_max_freq(physics.max_freq(23.0)) == pytest.approx(23.0)


def test_escape_condition_uses_cm3_plasma_frequency():
    density_m3 = 1e12  # 1e6 cm^-3 -> 8.98 MHz
    assert physics.freq_condition(9.0, density_m3)
    assert not physics.freq_condition(8.9, density_m3)


def test_functions_are_vectorized_and_do_not_modify_inputs():
    rng = np.random.default_rng(0)
    arrays = {name: rng.uniform(0.5, 2.0, 50) for name in "abcdef"}
    copies = {name: value.copy() for name, value in arrays.items()}
    a, b, c, d, e, f = arrays.values()
    vectorized = [
        physics.rotation(a * 3, b * 0.1, c, d, e),
        physics.convective_radius(a, b, c),
        physics.imf_perp_complete(a, b * 0.05, c, d, e * 400, -0.655),
        physics.number_density(a, b * 400, c * 0.05),
        physics.Rm(a * 10, b, c * 1e10, d * 1e6, e * 400, f * 0.01),
    ]
    scalar = [
        [physics.rotation(*(x[i] * s for x, s in zip((a, b, c, d, e), (3, 0.1, 1, 1, 1)))) for i in range(50)],
        [physics.convective_radius(a[i], b[i], c[i]) for i in range(50)],
        [physics.imf_perp_complete(a[i], b[i] * 0.05, c[i], d[i], e[i] * 400, -0.655) for i in range(50)],
        [physics.number_density(a[i], b[i] * 400, c[i] * 0.05) for i in range(50)],
        [physics.Rm(a[i] * 10, b[i], c[i] * 1e10, d[i] * 1e6, e[i] * 400, f[i] * 0.01) for i in range(50)],
    ]
    for array_result, scalar_result in zip(vectorized, scalar):
        np.testing.assert_allclose(array_result, scalar_result, rtol=1e-14)
    for name, value in arrays.items():
        np.testing.assert_array_equal(value, copies[name])


@pytest.mark.parametrize(("provenance", "factor"), [("Mass", 1), ("Msin(i)/sin(i)", 1), ("Msini", 1.15), (np.nan, 1.15)])
def test_projected_masses_are_corrected(provenance, factor):
    assert physics.catalog_planet_mass(2.0, provenance) == pytest.approx(2.0 * factor)
