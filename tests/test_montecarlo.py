import numpy as np
import pandas as pd
import pytest

from aegis import physics
from aegis.montecarlo import MonteCarloConfig, run_monte_carlo, sample_positive_normal, simulate_planet

PLANETS = ["tau Boo b", "HD 2685 b", "AU Mic c", "55 Cnc e", "TOI-2109 b", "GJ 674 b"]


@pytest.fixture(scope="module")
def subset(catalog):
    return catalog[catalog["pl_name"].isin(PLANETS)].reset_index(drop=True)


def test_positive_normal_redraws_only_nonpositive_values():
    rng = np.random.default_rng(0)
    values = sample_positive_normal(rng, 0.1, 1.0, 10_000)
    assert values.min() > 0 and values.size == 10_000
    np.testing.assert_array_equal(sample_positive_normal(rng, 2.0, 0.0, 5), np.full(5, 2.0))


def test_seed_fixes_every_random_draw(subset, winds, spin, telescopes):
    config = MonteCarloConfig(samples=200, seed=123)
    first = run_monte_carlo(subset, winds, spin, telescopes, config).predictions
    second = run_monte_carlo(subset, winds, spin, telescopes, config).predictions
    pd.testing.assert_frame_equal(first, second)
    other = run_monte_carlo(subset, winds, spin, telescopes, MonteCarloConfig(samples=200, seed=124)).predictions
    assert not np.array_equal(first["flux_both_jy"], other["flux_both_jy"])


def _wind(winds, name):
    row = winds.set_index("Name").loc[name]
    return float(row["Corona Temp. (K)"]), float(row["Wind Speed (km/s)"])


def test_vectorized_draws_equal_the_scalar_model(subset, winds, spin):
    """Each draw must equal the scalar forward model evaluated with that draw's inputs."""
    planet = subset.set_index("pl_name").loc["tau Boo b"].copy()
    planet["pl_name"] = "tau Boo b"
    temperature, speed = _wind(winds, "tau Boo b")
    config = MonteCarloConfig(samples=50, seed=5, high_variability=("tau Boo b",))
    draws = simulate_planet(planet, temperature, speed, spin, np.random.default_rng(5), config)
    assert len(draws) == 50
    # Replay the random stream to recover each draw's inputs.
    rng = np.random.default_rng(5)
    inputs = {}
    from aegis.catalog import MEASUREMENTS, catalog_uncertainty
    for column, name in MEASUREMENTS.items():
        value = physics.catalog_planet_mass(planet[column], planet["pl_bmassprov"]) if column == "pl_bmassj" \
            else planet[column]
        scale = float(catalog_uncertainty(value, planet[column + "err1"], planet[column + "err2"]))
        inputs[name] = sample_positive_normal(rng, value, scale, 50)
    b0, flux_exp, loss_exp = (rng.normal(*pair, 50) for pair in (config.b0_exponent, config.flux_exponent,
                                                                   config.loss_exponent))
    spins = spin.sample(50, rng)
    distance = physics.light_years_to_meters(physics.parsecs_to_light_years(planet["sy_dist"]))
    for i in range(0, 50, 7):
        T, a, R, M, rho, M_s, t, R_s = (inputs[k][i] for k in MEASUREMENTS.values())
        rho_c = physics.density(rho)
        B = physics.magnetic_field(physics.magnetic_moment(
            rho_c, physics.rotation(T, a, spins[i], M, R), physics.convective_radius(M, rho_c, R), 1), R)
        v_eff = physics.v_eff(speed, physics.keplerian(M_s, a))
        n = physics.number_density(physics.mass_loss(t, flux_exp[i], loss_exp[i]), v_eff, a)
        R_m = physics.magnetopause_to_meters(physics.Rm(B, R, n, temperature, speed,
                                                         physics.imf_complete(M_s, a, speed, t, R_s, b0[i])))
        B_perp = physics.imf_perp_complete(M_s, a, R_s, t, speed, b0[i])
        flux = physics.radio_power(physics.P_input_mag(B_perp, v_eff * 1e3, R_m, n),
                                   physics.P_input_kin(B_perp, v_eff * 1e3, R_m, n),
                                   physics.max_freq(B), distance, both=True) * 10
        assert draws.field_gauss[i] == pytest.approx(B, rel=1e-12)
        assert draws.flux_jy["both"][i] == pytest.approx(flux, rel=1e-12)
        assert draws.plasma_frequency_mhz[i] == pytest.approx(physics.plasma_frequency_mhz(n / 1e6), rel=1e-12)


def test_non_escaping_draws_are_dropped_unless_highly_variable(subset, winds, spin):
    planet = subset.set_index("pl_name").loc["AU Mic c"].copy()
    planet["pl_name"] = "AU Mic c"
    temperature, speed = _wind(winds, "AU Mic c")
    rng_seed = 3
    kept = simulate_planet(planet, temperature, speed, spin, np.random.default_rng(rng_seed),
                           MonteCarloConfig(samples=500))
    filtered = simulate_planet(planet, temperature, speed, spin, np.random.default_rng(rng_seed),
                               MonteCarloConfig(samples=500, high_variability=()))
    assert len(kept) == 500
    assert np.all(filtered.frequency_mhz > filtered.plasma_frequency_mhz)
    assert len(filtered) < 500


def test_tau_boo_matches_the_paper(catalog, winds, spin, telescopes):
    """A fresh 10,000-draw run lands within the paper's uncertainties for tau Boo b."""
    planet = catalog[catalog["pl_name"] == "tau Boo b"]
    row = run_monte_carlo(planet, winds, spin, telescopes, MonteCarloConfig(samples=10_000, seed=2025)) \
        .predictions.iloc[0]
    assert 40 < row["frequency_mhz"] < 56
    assert 29e-3 < row["flux_both_jy"] < 87e-3
    assert row["detectable_both"]
