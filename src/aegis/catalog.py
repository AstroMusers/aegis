"""Reading and validating the NASA Exoplanet Archive sample and the wind table."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from tdpy.statistics import mean_signed_uncertainty
from tdpy.verbosity import print

# Catalog column -> name used in the Monte Carlo.
MEASUREMENTS = {
    "pl_orbper": "orbital_period",  # [d]
    "pl_orbsmax": "semi_major_axis",  # [AU]
    "pl_radj": "planet_radius",  # [R_J]
    "pl_bmassj": "planet_mass",  # [M_J]
    "pl_dens": "planet_density",  # [g cm^-3]
    "st_mass": "star_mass",  # [M_sun]
    "st_age": "star_age",  # [Gyr]
    "st_rad": "star_radius",  # [R_sun]
}
REQUIRED_COLUMNS = (
    ["pl_name", "pl_bmassprov", "sy_dist"]
    + list(MEASUREMENTS)
    + [column + suffix for column in MEASUREMENTS for suffix in ("err1", "err2")]
)
WIND_TEMPERATURE = "Corona Temp. (K)"
WIND_SPEED = "Wind Speed (km/s)"
MISSING_ERROR_FRACTION = 0.2  # 1-sigma assumed when an error is not reported


def read_catalog(path: str | Path) -> pd.DataFrame:
    """Read a NASA Exoplanet Archive CSV (``#`` comment lines allowed)."""
    path = Path(path)
    print(f"Reading from {path}...")
    return pd.read_csv(path, comment="#")


def catalog_uncertainty(value, upper_error, lower_error):
    """Average the signed catalog errors; use 20% of the value if one is missing."""
    uncertainty = mean_signed_uncertainty(upper_error, lower_error)
    return np.where(np.isnan(uncertainty), value / (1 / MISSING_ERROR_FRACTION), uncertainty)


def validate_catalog(catalog: pd.DataFrame) -> None:
    """Raise ``ValueError`` unless the catalog supports the Monte Carlo."""
    missing = sorted(set(REQUIRED_COLUMNS) - set(catalog.columns))
    if missing:
        raise ValueError(f"Catalog is missing required columns: {', '.join(missing)}")
    if catalog["pl_name"].duplicated().any():
        duplicates = sorted(catalog.loc[catalog["pl_name"].duplicated(), "pl_name"])
        raise ValueError(f"Catalog lists planets more than once: {', '.join(duplicates)}")
    for column in list(MEASUREMENTS) + ["sy_dist"]:
        values = pd.to_numeric(catalog[column], errors="raise").to_numpy(dtype=float)
        if not np.isfinite(values).all() or np.any(values <= 0.0):
            raise ValueError(f"{column} must be finite and positive")
    for column in MEASUREMENTS:
        upper = pd.to_numeric(catalog[column + "err1"], errors="raise").to_numpy(dtype=float)
        lower = pd.to_numeric(catalog[column + "err2"], errors="raise").to_numpy(dtype=float)
        if np.isinf(upper).any() or np.isinf(lower).any():
            raise ValueError(f"{column} uncertainties must be finite or missing")
        if np.any(upper < 0.0) or np.any(lower > 0.0):
            raise ValueError(f"{column} uncertainties must use nonnegative upper and nonpositive lower errors")


def read_wind_table(path: str | Path) -> pd.DataFrame:
    path = Path(path)
    print(f"Reading from {path}...")
    return pd.read_csv(path, sep="\t")


def align_wind_table(catalog: pd.DataFrame, winds: pd.DataFrame) -> pd.DataFrame:
    """Return wind rows matched to the catalog by planet name, in catalog order."""
    if winds["Name"].duplicated().any():
        raise ValueError("Wind table lists a planet more than once")
    missing = sorted(set(catalog["pl_name"]) - set(winds["Name"]))
    if missing:
        raise ValueError(f"Wind table has no prediction for: {', '.join(missing[:10])}")
    aligned = winds.set_index("Name").loc[catalog["pl_name"]].reset_index()
    for column in (WIND_TEMPERATURE, WIND_SPEED):
        values = aligned[column].to_numpy(dtype=float)
        if not np.isfinite(values).all() or np.any(values <= 0.0):
            raise ValueError("Wind temperatures and speeds must be finite and positive")
    return aligned
