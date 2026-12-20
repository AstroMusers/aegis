"""Sky coverage of the ground-based telescopes and Table 1 observing windows."""

from __future__ import annotations

import numpy as np
import pandas as pd

from aegis.tables import one_format, three_format, two_format, zero_format
from aegis.telescopes import LATITUDES_DEG

TELESCOPE_ORDER = ("LOFAR", "NenuFAR", "uGMRT", "MWA")  # numbering used in Table 1
MIN_ELEVATION_DEG = 20.0


def sexagesimal_to_float(value: str) -> float:
    """``"hh:mm:ss"`` or ``"+dd:mm:ss"`` to decimal hours or degrees."""
    main, minutes, seconds = value.split(":")
    magnitude = abs(float(main)) + float(minutes) / 60 + float(seconds) / 3600
    return -magnitude if value.strip().startswith("-") else magnitude


def max_elevation(dec, latitude):
    """Maximum elevation [deg] of a source at declination ``dec`` [deg]."""
    return np.maximum(0, 90 - np.abs(np.asarray(dec) - latitude))


def hours_above_elevation(ra, dec, latitude, minimum=MIN_ELEVATION_DEG, steps=1000):
    """Hours per sidereal day that a source at ``ra`` [h], ``dec`` [deg] is above ``minimum`` [deg]."""
    ra, dec = np.broadcast_arrays(np.asarray(ra, dtype=float), np.asarray(dec, dtype=float))
    lst = np.linspace(0, 24, steps)
    hour_angle = np.deg2rad((lst - ra[..., None]) * 15)
    dec_rad, lat_rad = np.deg2rad(dec)[..., None], np.deg2rad(latitude)
    elevation = np.arcsin(np.sin(lat_rad) * np.sin(dec_rad) + np.cos(lat_rad) * np.cos(dec_rad) * np.cos(hour_angle))
    hours = np.count_nonzero(elevation > np.deg2rad(minimum), axis=-1) / steps * 24
    return hours[()] if hours.ndim == 0 else hours


def observing_window(ra, dec, telescopes: list[str]) -> tuple[str, str]:
    """Telescope numbers sorted by time above 20 degrees, and the longest window as ``"Xh Ym"``."""
    hours = {name: float(hours_above_elevation(ra, dec, LATITUDES_DEG[name])) for name in telescopes}
    ranked = sorted(hours, key=hours.get, reverse=True)
    numbers = ", ".join(str(TELESCOPE_ORDER.index(name) + 1) for name in ranked)
    best = hours[ranked[0]]
    return numbers, f"{best // 1:.0f}h {(best - best // 1) * 60:.0f}m"


def final_table(observation_table: pd.DataFrame, observers: dict[str, list[str]]) -> pd.DataFrame:
    """Table 1: ground candidates with the telescopes that could detect them and their windows."""
    table = observation_table.copy()
    ra = table["RA (J2000)"].map(sexagesimal_to_float)
    dec = table["DEC (J2000)"].map(sexagesimal_to_float)
    windows = [observing_window(r, d, [t for t in TELESCOPE_ORDER if name in observers.get(t, ())])
               for name, r, d in zip(table["Name"], ra, dec)]
    table["Telescope"] = [window[0] for window in windows]
    table["t20"] = [window[1] for window in windows]
    table["a (AU)"] = pd.to_numeric(table["a (AU)"]) * 1e2
    table = table.rename(columns={"a (AU)": "a (10^-2 AU)"})
    for column, formatter in (("Mass (MJ)", three_format), ("a (10^-2 AU)", one_format),
                              ("Radius (RJ)", two_format), ("d (pc)", zero_format),
                              ("t (Gyr)", two_format), ("vmax", zero_format), ("Phi (mJy)", two_format)):
        table[column] = pd.to_numeric(table[column]).apply(formatter)
    return table
