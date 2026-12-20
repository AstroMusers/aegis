"""Monte Carlo propagation of catalog uncertainties through the radio-emission model.

For each planet, all draws are evaluated at once with NumPy. Draws whose maximum
frequency does not exceed the local plasma frequency cannot escape and are
discarded; a planet enters the results when at least one draw escapes, and its
percentiles are computed from the escaping draws.
"""

from __future__ import annotations

from dataclasses import dataclass, field
import numpy as np
import pandas as pd
from tdpy.numerics import mean_log10_interval_error
from tdpy.verbosity import print, tqdm

from aegis import physics
from aegis.catalog import (
    MEASUREMENTS,
    WIND_SPEED,
    WIND_TEMPERATURE,
    align_wind_table,
    catalog_uncertainty,
    validate_catalog,
)
from aegis.detectability import assess
from aegis.spin import SpinDistribution
from aegis.telescopes import Telescopes

PAPER_DISTRIBUTION_TARGETS = ("tau Boo b", "AU Mic c", "V1298 Tau d", "V1298 Tau b", "V1298 Tau e", "V1298 Tau c")
# Young, highly variable systems reported whether or not their emission escapes.
HIGH_VARIABILITY_TARGETS = ("AU Mic c", "V1298 Tau d", "V1298 Tau b", "V1298 Tau e", "V1298 Tau c")


@dataclass(frozen=True)
class MonteCarloConfig:
    samples: int = 10_000
    seed: int | None = None
    burst_factor: float = 10.0  # burst over quiescent emission (Ashtari et al. 2022 give 10**1.53)
    core_conductivity: float = 1.0  # [Jupiter units]
    high_variability: tuple[str, ...] = HIGH_VARIABILITY_TARGETS
    keep_draws_for: tuple[str, ...] = PAPER_DISTRIBUTION_TARGETS
    # Empirical exponents drawn per sample: (mean, standard deviation).
    b0_exponent: tuple[float, float] = (-0.655, 0.045)  # Vidotto et al. (2014)
    flux_exponent: tuple[float, float] = (-1.74, 0.34)  # Ayres (1997) in Lynch et al. (2018)
    loss_exponent: tuple[float, float] = (0.79, 0.17)  # Alvarado-Gomez et al. (2016) in Lynch et al. (2018)

    def __post_init__(self):
        if self.samples < 1:
            raise ValueError("samples must be positive")


@dataclass
class PlanetDraws:
    """Escaping draws for one planet."""

    frequency_mhz: np.ndarray
    flux_jy: dict[str, np.ndarray]  # keys: mag, kin, both
    field_gauss: np.ndarray
    plasma_frequency_mhz: np.ndarray

    def __len__(self) -> int:
        return self.frequency_mhz.size


def sample_positive_normal(rng: np.random.Generator, mean: float, scale: float, size: int) -> np.ndarray:
    """Normal draws, redrawing any nonpositive value from the same distribution."""
    values = rng.normal(mean, scale, size)
    bad = values <= 0
    while bad.any():
        values[bad] = rng.normal(mean, scale, bad.sum())
        bad = values <= 0
    return values


def simulate_planet(planet: pd.Series, wind_temperature: float, wind_speed: float,
                    spin: SpinDistribution, rng: np.random.Generator,
                    config: MonteCarloConfig) -> PlanetDraws:
    """Evaluate ``config.samples`` draws for one catalog row and keep those that escape."""
    n = config.samples
    draws = {}
    for column, name in MEASUREMENTS.items():
        value = float(planet[column])
        if column == "pl_bmassj":
            value = physics.catalog_planet_mass(value, planet["pl_bmassprov"])
        scale = float(catalog_uncertainty(value, float(planet[column + "err1"]), float(planet[column + "err2"])))
        draws[name] = sample_positive_normal(rng, value, scale, n)

    b0_exponent = rng.normal(*config.b0_exponent, n)
    flux_exponent = rng.normal(*config.flux_exponent, n)
    loss_exponent = rng.normal(*config.loss_exponent, n)
    spin_momentum = spin.sample(n, rng)

    T, a = draws["orbital_period"], draws["semi_major_axis"]
    R, M, rho = draws["planet_radius"], draws["planet_mass"], draws["planet_density"]
    M_s, age, R_s = draws["star_mass"], draws["star_age"], draws["star_radius"]

    mass_loss = physics.mass_loss(age, flux_exponent, loss_exponent)
    core_density = physics.density(rho)
    rotation = physics.rotation(T, a, spin_momentum, M, R)
    core_radius = physics.convective_radius(M, core_density, R)
    moment = physics.magnetic_moment(core_density, rotation, core_radius, config.core_conductivity)
    field_gauss = physics.magnetic_field(moment, R)

    distance_m = physics.light_years_to_meters(physics.parsecs_to_light_years(float(planet["sy_dist"])))
    b_perp = physics.imf_perp_complete(M_s, a, R_s, age, wind_speed, b0_exponent)
    v_eff = physics.v_eff(wind_speed, physics.keplerian(M_s, a))  # [km/s]
    b_star = physics.imf_complete(M_s, a, wind_speed, age, R_s, b0_exponent)
    density_m3 = physics.number_density(mass_loss, v_eff, a)
    magnetopause_m = physics.magnetopause_to_meters(
        physics.Rm(field_gauss, R, density_m3, wind_temperature, wind_speed, b_star))

    frequency_hz = physics.max_freq(field_gauss)
    if np.any(frequency_hz[field_gauss != 0] <= 0):
        raise ArithmeticError(f"Nonpositive maximum frequency for {planet['pl_name']}")
    frequency_mhz = frequency_hz / 1e6
    plasma_mhz = physics.plasma_frequency_mhz(density_m3 / 1e6)

    keep = field_gauss != 0
    if planet["pl_name"] not in config.high_variability:
        keep &= frequency_mhz > plasma_mhz

    p_mag = physics.P_input_mag(b_perp, v_eff * 1e3, magnetopause_m, density_m3)
    p_kin = physics.P_input_kin(b_perp, v_eff * 1e3, magnetopause_m, density_m3)
    flux = {
        "mag": physics.radio_power(p_mag, 0, frequency_hz, distance_m),
        "kin": physics.radio_power(0, p_kin, frequency_hz, distance_m),
        "both": physics.radio_power(p_mag, p_kin, frequency_hz, distance_m, both=True),
    }
    return PlanetDraws(
        frequency_mhz=frequency_mhz[keep],
        flux_jy={mode: values[keep] * config.burst_factor for mode, values in flux.items()},
        field_gauss=field_gauss[keep],
        plasma_frequency_mhz=plasma_mhz[keep],
    )


def _percentiles(values: np.ndarray) -> tuple[float, float, float]:
    p16, p50, p84 = np.percentile(values, [16, 50, 84])
    return float(p16), float(p50), float(p84)


def summarize_planet(planet: pd.Series, draws: PlanetDraws, telescopes: Telescopes) -> dict:
    """Percentiles and detectability for one planet's escaping draws."""
    row = {"name": planet["pl_name"]}
    freq_p16, freq, freq_p84 = _percentiles(draws.frequency_mhz)
    row.update(frequency_mhz=freq, frequency_p16_mhz=freq_p16, frequency_p84_mhz=freq_p84)
    fluxes = {}
    for mode in ("mag", "kin", "both"):
        p16, p50, p84 = _percentiles(draws.flux_jy[mode])
        fluxes[mode] = p50
        row.update({f"flux_{mode}_jy": p50, f"flux_{mode}_p16_jy": p16, f"flux_{mode}_p84_jy": p84})
    row["field_gauss"] = float(np.median(draws.field_gauss))
    row["plasma_frequency_mhz"] = float(np.median(draws.plasma_frequency_mhz))
    row["semi_major_axis_au"] = float(planet["pl_orbsmax"])
    row["distance_pc"] = float(planet["sy_dist"])

    detection = assess(draws.frequency_mhz, freq, fluxes,
                       mean_log10_interval_error(freq_p16, freq, freq_p84), telescopes)
    for mode in ("mag", "kin", "both"):
        row[f"detectable_{mode}"] = mode in detection.modes
    row["telescopes"] = ";".join(detection.telescopes)
    row["outside_band"] = detection.outside_band
    row["inside_band"] = detection.inside_band
    return row


@dataclass
class MonteCarloRun:
    predictions: pd.DataFrame
    input_planets: int
    draws: dict[str, PlanetDraws] = field(default_factory=dict)


def run_monte_carlo(catalog: pd.DataFrame, winds: pd.DataFrame, spin: SpinDistribution,
                    telescopes: Telescopes, config: MonteCarloConfig = MonteCarloConfig()) -> MonteCarloRun:
    """Propagate uncertainties for every catalog planet."""
    validate_catalog(catalog)
    winds = align_wind_table(catalog, winds)
    rng = np.random.default_rng(config.seed)
    rows, kept = [], {}
    temperatures = winds[WIND_TEMPERATURE].to_numpy(dtype=float)
    speeds = winds[WIND_SPEED].to_numpy(dtype=float)
    print(f"Propagating {config.samples} draws for each of {len(catalog)} planets...")
    for index, (_, planet) in enumerate(tqdm(catalog.iterrows(), total=len(catalog))):
        draws = simulate_planet(planet, temperatures[index], speeds[index], spin, rng, config)
        if len(draws) == 0:
            continue
        rows.append(summarize_planet(planet, draws, telescopes))
        if planet["pl_name"] in config.keep_draws_for:
            kept[planet["pl_name"]] = draws
    return MonteCarloRun(pd.DataFrame(rows), len(catalog), kept)

