"""How much Monte Carlo propagation changes predictions relative to nominal inputs."""

from __future__ import annotations

import numpy as np
import pandas as pd

from aegis import physics
from aegis.catalog import WIND_SPEED, WIND_TEMPERATURE
from aegis.spin import SpinDistribution


def nominal_prediction(planet: pd.Series, winds: pd.DataFrame, spin: SpinDistribution,
                       rng: np.random.Generator, *, burst_factor: float = 10.0) -> tuple[float, float]:
    """Maximum frequency [MHz] and combined flux density [Jy] from catalog values.

    Empirical exponents take their mean values; only the spin is drawn.
    """
    name = planet["pl_name"]
    matching = winds.loc[winds["Name"] == name]
    if len(matching) != 1:
        raise ValueError(f"Expected one wind prediction for {name!r}, found {len(matching)}")
    wind_temperature = float(matching[WIND_TEMPERATURE].iloc[0])
    wind_speed = float(matching[WIND_SPEED].iloc[0])

    T, a, R, rho = (float(planet[c]) for c in ("pl_orbper", "pl_orbsmax", "pl_radj", "pl_dens"))
    M_s, age, R_s = (float(planet[c]) for c in ("st_mass", "st_age", "st_rad"))
    M = physics.catalog_planet_mass(float(planet["pl_bmassj"]), planet["pl_bmassprov"])
    b0_exponent, flux_exponent, loss_exponent = -0.655, -1.74, 0.79

    mass_loss = physics.mass_loss(age, flux_exponent, loss_exponent)
    core_density = physics.density(rho)
    rotation = physics.rotation(T, a, spin.sample(1, rng)[0], M, R)
    core_radius = physics.convective_radius(M, core_density, R)
    field = physics.magnetic_field(physics.magnetic_moment(core_density, rotation, core_radius, 1), R)

    distance_m = physics.light_years_to_meters(physics.parsecs_to_light_years(float(planet["sy_dist"])))
    b_perp = physics.imf_perp_complete(M_s, a, R_s, age, wind_speed, b0_exponent)
    v_eff = physics.v_eff(wind_speed, physics.keplerian(M_s, a))
    b_star = physics.imf_complete(M_s, a, wind_speed, age, R_s, b0_exponent)
    density = physics.number_density(mass_loss, v_eff, a)
    magnetopause = physics.magnetopause_to_meters(
        physics.Rm(field, R, density, wind_temperature, wind_speed, b_star))
    frequency_hz = physics.max_freq(field)
    p_mag = physics.P_input_mag(b_perp, v_eff * 1e3, magnetopause, density)
    p_kin = physics.P_input_kin(b_perp, v_eff * 1e3, magnetopause, density)
    flux = physics.radio_power(p_mag, p_kin, frequency_hz, distance_m, both=True) * burst_factor
    return float(frequency_hz / 1e6), float(flux)


def compare_with_nominal(catalog: pd.DataFrame, winds: pd.DataFrame, paper_table: pd.DataFrame,
                         spin: SpinDistribution, rng: np.random.Generator,
                         max_semi_major_axis: float = 0.075) -> pd.DataFrame:
    """Ratio of Monte Carlo medians to nominal predictions for close-in planets."""
    close = catalog[catalog["pl_orbsmax"] < max_semi_major_axis]
    rows = {row["pl_name"]: row for _, row in close.iterrows()}
    merged = paper_table[paper_table["Name"].isin(rows)].copy()
    nominal = [nominal_prediction(rows[name], winds, spin, rng) for name in merged["Name"]]
    merged["Freq"] = [value[0] for value in nominal]
    merged["Flux"] = [value[1] for value in nominal]
    merged["freq_ratio"] = merged["Max. Frequency [MHz]"] / merged["Freq"]
    merged["flux_ratio"] = merged["Max. Flux Density [Jy]"] / merged["Flux"]
    return merged
