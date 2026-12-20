"""Isothermal Parker (1958) stellar-wind profiles for each host star."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import brentq, fsolve
from tdpy.statistics import all_adjacent_increasing
from tdpy.verbosity import print

from aegis.catalog import WIND_SPEED, WIND_TEMPERATURE

BOLTZMANN = 1.380649e-29  # [kg km^2 s^-2 K^-1]
PROTON_MASS = 1.67262192e-27  # [kg]
GRAVITATIONAL_CONSTANT = 8.87129e2  # [AU M_sun^-1 (km/s)^2]
TEMPERATURE_GUESS_LOG10 = 6.74  # [log10 K]
# Targets whose supersonic solve needs a larger starting speed [log10 km/s].
HIGH_SPEED_GUESS_TARGETS = ("IRAS 04125+2902 b", "CI Tau c")


def v_at_1_au(age):
    """Wind speed at 1 AU [km/s] for stellar age [Gyr] (Newkirk 1980 via Lynch 2018)."""
    return 3.971e3 * (1 + age / 2.56e-2) ** (-0.43)


def sound_speed(T):
    """Isothermal sound speed [km/s] for coronal temperature ``T`` [K]."""
    return np.sqrt(BOLTZMANN * T / PROTON_MASS)


def critical_radius(M, T):
    """Parker critical radius [AU] for stellar mass ``M`` [M_sun] and temperature ``T`` [K]."""
    return PROTON_MASS * GRAVITATIONAL_CONSTANT * M / (4 * BOLTZMANN * T)


def parker_wind_residual(v, T, M, r, *, temperature_fit=False):
    """Residual of the Parker wind equation for speed ``v`` [km/s] at ``r`` [AU]."""
    gravity = PROTON_MASS * GRAVITATIONAL_CONSTANT * M
    if not temperature_fit:
        gravity = 4 * gravity
    ratio = v ** 2 * PROTON_MASS / (BOLTZMANN * T)
    return (ratio - np.log(ratio)
            - 4 * np.log((4 * BOLTZMANN * T * r) / (PROTON_MASS * GRAVITATIONAL_CONSTANT * M))
            - gravity / (4 * BOLTZMANN * T * r) + 3)


def coronal_temperature(age, mass):
    """Coronal temperature [K] that reproduces the 1 AU wind speed for the star's age."""
    target = v_at_1_au(age)

    def residual(log_temperature):
        return parker_wind_residual(target, 10 ** log_temperature, mass, 1, temperature_fit=True)

    return float(10 ** fsolve(residual, np.array([TEMPERATURE_GUESS_LOG10]))[0])


def solve_wind_speed(radius, temperature, mass, critical, target_name=""):
    """Wind speed [km/s] at ``radius`` [AU] on the subsonic or supersonic branch.

    ``fsolve`` is tried first; if it fails to converge, leaves a residual, or lands
    on the wrong branch, a bracketed root of the scaled equation is used.
    """
    if not all(np.isfinite(value) and value > 0 for value in (radius, temperature, mass, critical)):
        raise ValueError(f"Wind inputs must be finite and positive for {target_name}")
    sonic_speed = sound_speed(temperature)
    subsonic = radius < critical
    if subsonic:
        guess = 0
    elif target_name in HIGH_SPEED_GUESS_TARGETS:
        guess = 3.5
    else:
        guess = 3

    def residual(log_speed):
        return parker_wind_residual(10 ** log_speed, temperature, mass, radius)

    solution, info, status, _ = fsolve(residual, np.array([guess]), full_output=True)
    speed = 10 ** solution[0]
    correct_branch = speed < sonic_speed if subsonic else speed >= sonic_speed
    if status == 1 and np.isfinite(speed) and correct_branch and abs(info["fvec"][0]) < 1e-6:
        return speed

    constant = 4 * (np.log(radius / critical) + critical / radius) - 3

    def scaled_residual(log_ratio):
        return np.exp(2 * log_ratio) - 2 * log_ratio - constant

    boundary = -1.0 if subsonic else 1.0
    while scaled_residual(boundary) < 0 and abs(boundary) < 256:
        boundary *= 2
    left, right = sorted((0.0, boundary))
    speed = sonic_speed * np.exp(brentq(scaled_residual, left, right))
    final_residual = parker_wind_residual(speed, temperature, mass, radius)
    if not np.isfinite(speed) or speed <= 0 or not np.isfinite(final_residual) or abs(final_residual) >= 1e-6:
        raise RuntimeError(f"Could not solve wind speed for {target_name} at {radius} AU")
    return speed


@dataclass
class WindProfiles:
    """Wind solutions for every planet in a catalog."""

    names: np.ndarray
    spectral_types: np.ndarray
    temperatures: np.ndarray  # [K]
    critical_radii: np.ndarray  # [AU]
    radii: list[np.ndarray]  # [AU]
    speeds: list[np.ndarray]  # [km/s]
    speeds_at_orbit: np.ndarray  # [km/s]

    def table(self) -> pd.DataFrame:
        """Rounded table written to ``stellar_wind_predictions_[sample].tsv``."""
        return pd.DataFrame({
            "Name": self.names,
            WIND_TEMPERATURE: np.round(self.temperatures),
            WIND_SPEED: np.round(self.speeds_at_orbit),
        })

    def profile(self, name: str) -> tuple[np.ndarray, np.ndarray]:
        index = int(np.flatnonzero(self.names == name).item())
        return self.radii[index], self.speeds[index]


def compute_wind_profiles(catalog: pd.DataFrame, *, points: int = 100) -> WindProfiles:
    """Solve the Parker wind for every host star and evaluate it at each orbit."""
    names = catalog["pl_name"].to_numpy()
    semis = catalog["pl_orbsmax"].to_numpy(dtype=float)
    masses = catalog["st_mass"].to_numpy(dtype=float)
    ages = catalog["st_age"].to_numpy(dtype=float)
    spectral = catalog["st_spectype"].fillna("NA").astype(str).str[0].to_numpy() \
        if "st_spectype" in catalog else np.full(len(catalog), "N")

    temperatures = np.array([coronal_temperature(age, mass) for age, mass in zip(ages, masses)])
    critical = critical_radius(masses, temperatures)
    radii, speeds, at_orbit = [], [], []
    for name, mass, temperature, r_c, semi in zip(names, masses, temperatures, critical, semis):
        grid = np.logspace(np.log10(0.1 * r_c), np.log10(200 * r_c), points)
        profile = np.array([solve_wind_speed(r, temperature, mass, r_c, name) for r in grid])
        if not all_adjacent_increasing(profile[5:]):
            raise RuntimeError(f"Wind profile for {name} is not monotonic beyond the base")
        radii.append(grid)
        speeds.append(profile)
        at_orbit.append(solve_wind_speed(semi, temperature, mass, r_c, name))
    return WindProfiles(names, spectral, temperatures, critical, radii, speeds, np.array(at_orbit))


def write_wind_outputs(profiles: WindProfiles, table_path: Path, *, tau_boo_path: Path | None = None) -> None:
    """Write the wind table and, optionally, the tau Boo b profile used by the Parker-spiral figure."""
    table_path.parent.mkdir(parents=True, exist_ok=True)
    print(f"Writing to {table_path}...")
    profiles.table().to_csv(table_path, sep="\t", index=False)
    if tau_boo_path is not None and "tau Boo b" in profiles.names:
        radii, speeds = profiles.profile("tau Boo b")
        print(f"Writing to {tau_boo_path}...")
        np.savez(tau_boo_path, ranges=radii, speeds=speeds)
