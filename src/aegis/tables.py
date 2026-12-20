"""Candidate tables: coordinates, number formatting and the shared radio-catalog schema."""

from __future__ import annotations

import pandas as pd
from astropy import units as u
from tdpy.astro import format_equatorial_coordinates

PLANET_COLUMNS = ["pl_name", "pl_bmassj", "pl_radj", "pl_orbsmax", "sy_dist", "st_age", "ra", "dec"]
CATALOG_OUTPUT_COLUMNS = [
    "Name", "RA (J2000)", "DEC (J2000)", "Mass (MJ)", "Radius (RJ)",
    "a (AU)", "d (pc)", "t (Gyr)", "vmax", "Phi (mJy)",
]


def zero_format(x) -> str:
    return f"{x:.0f}"


def one_format(x) -> str:
    return f"{x:.1f}"


def two_format(x) -> str:
    return f"{x:.2f}"


def three_format(x) -> str:
    return f"{x:.3f}"


def format_coords(row: pd.Series) -> pd.Series:
    """Format decimal-degree ``ra``/``dec`` as J2000 sexagesimal strings."""
    ra_string, dec_string = format_equatorial_coordinates(row["ra"], row["dec"], precision=0)
    return pd.Series({"RA": ra_string, "DEC": dec_string})


def build_radio_catalog_table(catalog: pd.DataFrame, predictions: pd.DataFrame, frequency_column: str,
                              flux_column: str, *, flux_unit=None) -> pd.DataFrame:
    """Join predictions to catalog properties, with flux density in mJy.

    The standard Jy column is recognized by name; other columns default to mJy.
    Every prediction must match exactly one catalog row.
    """
    if not predictions["Name"].map(lambda name: isinstance(name, str) and bool(name.strip())).all():
        raise ValueError("Prediction names must be nonblank strings")
    planets = catalog[catalog["pl_name"].isin(predictions["Name"])][PLANET_COLUMNS].rename(
        columns={"pl_name": "Name"})
    rows = predictions[["Name", frequency_column, flux_column]].rename(
        columns={frequency_column: "vmax", flux_column: "Phi (mJy)"}).copy()
    if not rows["Name"].isin(planets["Name"]).all():
        raise ValueError("Prediction names must match the exoplanet catalog")
    if flux_unit is None:
        flux_unit = u.Jy if flux_column == "Max. Flux Density [Jy]" else u.mJy
    conversion = u.Unit(flux_unit).to(u.mJy)
    if conversion != 1.0:
        rows["Phi (mJy)"] = pd.to_numeric(rows["Phi (mJy)"]) * conversion

    merged = pd.merge(planets, rows, on="Name", validate="one_to_one")
    if not merged.empty:
        merged[["ra", "dec"]] = merged.apply(format_coords, axis=1)
    merged = merged.rename(columns={
        "pl_bmassj": "Mass (MJ)", "pl_radj": "Radius (RJ)", "pl_orbsmax": "a (AU)",
        "sy_dist": "d (pc)", "st_age": "t (Gyr)", "ra": "RA (J2000)", "dec": "DEC (J2000)",
    })
    return merged[CATALOG_OUTPUT_COLUMNS].sort_values(by="Phi (mJy)", ascending=False)


def ground_candidate_table(catalog: pd.DataFrame, detectables: pd.DataFrame) -> pd.DataFrame:
    """Ground-based candidates (input to Table 1) from ``detectables_both.csv``-style rows."""
    table = build_radio_catalog_table(catalog, detectables, "Freq(MHz)", "Flux(mJy)")
    for column, formatter in (("Mass (MJ)", three_format), ("a (AU)", three_format),
                              ("Radius (RJ)", two_format), ("d (pc)", two_format),
                              ("t (Gyr)", two_format), ("vmax", two_format)):
        table[column] = table[column].apply(formatter)
    return table


def space_candidate_table(catalog: pd.DataFrame, paper_table: pd.DataFrame, count: int = 5) -> pd.DataFrame:
    """Brightest 0.1-10 MHz targets for the searchable radio catalog (``append_table.csv``)."""
    frequency = paper_table["Max. Frequency [MHz]"]
    selected = paper_table[(frequency > 0.1) & (frequency < 10)][:count]
    table = build_radio_catalog_table(catalog, selected[["Name", "Max. Frequency [MHz]", "Max. Flux Density [Jy]"]],
                                      "Max. Frequency [MHz]", "Max. Flux Density [Jy]", flux_unit=u.Jy)
    table["vmax"] = table["vmax"].apply(two_format)
    table["Phi (Jy)"] = (table["Phi (mJy)"] / u.Jy.to(u.mJy)).apply(two_format)
    return table[["Name", "RA (J2000)", "DEC (J2000)", "vmax", "Phi (Jy)"]]
