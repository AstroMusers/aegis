"""Shared coordinate and radio-catalog table helpers for Aegis."""

import pandas as pd
from astropy import units as u
from tdpy.astro import format_equatorial_coordinates


def format_coords(row: pd.Series) -> pd.Series:
    """Format decimal-degree coordinates as J2000-style table strings."""

    ra_string, dec_string = format_equatorial_coordinates(row["ra"], row["dec"], precision=0)
    return pd.Series({"RA": ra_string, "DEC": dec_string})


def build_radio_catalog_table(
    exoplanet_catalog: pd.DataFrame,
    predictions: pd.DataFrame,
    frequency_column: str,
    flux_column: str,
    *,
    flux_unit=None,
) -> pd.DataFrame:
    """Merge predictions into the shared schema with flux density in mJy.

    The standard Jy column is recognized by name; other columns default to mJy.
    Pass flux_unit for a differently named column or another flux-density unit.
    """
    planet_columns = [
        "pl_name", "pl_bmassj", "pl_radj", "pl_orbsmax", "sy_dist", "st_age", "ra", "dec"
    ]
    if not predictions["Name"].map(lambda name: isinstance(name, str) and bool(name.strip())).all():
        raise ValueError("Prediction names must be nonblank strings")
    planet_rows = exoplanet_catalog[
        exoplanet_catalog["pl_name"].isin(predictions["Name"])
    ][planet_columns].copy()
    planet_rows.rename(columns={"pl_name": "Name"}, inplace=True)
    prediction_rows = predictions[
        ["Name", frequency_column, flux_column]
    ].rename(columns={frequency_column: "nupeak (MHz)", flux_column: "Phi (mJy)"}).copy()
    if not prediction_rows["Name"].isin(planet_rows["Name"]).all():
        raise ValueError("Prediction names must match the exoplanet catalog")
    if flux_unit is None:
        flux_unit = u.Jy if flux_column == "Max. Flux Density [Jy]" else u.mJy
    conversion = u.Unit(flux_unit).to(u.mJy)
    if conversion != 1.0:
        prediction_rows["Phi (mJy)"] = pd.to_numeric(prediction_rows["Phi (mJy)"]) * conversion

    merged = pd.merge(planet_rows, prediction_rows, on="Name", validate="one_to_one")
    if not merged.empty:
        merged[["ra", "dec"]] = merged.apply(format_coords, axis=1)
    merged["vmax"] = merged["nupeak (MHz)"]
    merged.columns = [
        "Name", "Mass (MJ)", "Radius (RJ)", "a (AU)", "d (pc)", "t (Gyr)",
        "RA (J2000)", "DEC (J2000)", "nupeak (MHz)", "Phi (mJy)", "vmax",
    ]
    output_columns = [
        "Name", "RA (J2000)", "DEC (J2000)", "Mass (MJ)", "Radius (RJ)",
        "a (AU)", "d (pc)", "t (Gyr)", "vmax", "Phi (mJy)",
    ]
    return merged[output_columns].sort_values(by="Phi (mJy)", ascending=False)


def convert_numeric_column(column: pd.Series) -> pd.Series:
    """Convert a fully numeric column and retain its original values otherwise."""

    try:
        return pd.to_numeric(column)
    except (TypeError, ValueError):
        return column


def zero_format(x) -> str:
    """Format a numeric value with zero decimal places."""
    return "{:.0f}".format(x)


def one_format(x) -> str:
    """Format a numeric value with one decimal place."""
    return "{:.1f}".format(x)


def two_format(x) -> str:
    """Format a numeric value with two decimal places."""
    return "{:.2f}".format(x)


def three_format(x) -> str:
    """Format a numeric value with three decimal places."""
    return "{:.3f}".format(x)