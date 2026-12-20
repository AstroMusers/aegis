"""Five-sigma sensitivities of the ground-based radio telescopes considered."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
from tdpy.verbosity import print

from aegis import paths

INTEGRATION_TIME_MIN = 8 * 60  # [min]
UGMRT_BANDWIDTH_MHZ = 100  # [MHz]

# uGMRT: RMS noise [uJy] for 10 min integration and 100 MHz bandwidth.
UGMRT_BANDS_MHZ = ((120, 250), (250, 500), (550, 850), (1050, 1450))
UGMRT_RMS_UJY = (190, 50, 40, 45)
# MWA: RMS noise [mJy] for 2 min integration and 40 kHz bandwidth.
MWA_BANDS_MHZ = ((72.30, 103.04), (103.04, 133.76), (138.88, 169.60), (169.60, 200.32), (200.32, 231.04))
MWA_RMS_MJY = (24, 14, 7, 5, 5)

LATITUDES_DEG = {"LOFAR": 54.9, "NenuFAR": 47.38, "uGMRT": 19.1, "MWA": -26.7}


@dataclass(frozen=True)
class BandSensitivities:
    """Flat sensitivities [Jy] over frequency bands [MHz]."""

    bands: tuple[tuple[float, float], ...]
    noise: tuple[float, ...]

    @property
    def low(self) -> float:
        return self.bands[0][0]

    @property
    def high(self) -> float:
        return self.bands[-1][1]


@dataclass(frozen=True)
class Telescopes:
    """Sensitivity curves [Jy] against frequency [MHz]."""

    lofar_lba_freq: np.ndarray
    lofar_lba_noise: np.ndarray
    lofar_hba_freq: np.ndarray
    lofar_hba_noise: np.ndarray
    nenufar_freq: np.ndarray
    nenufar_noise: np.ndarray
    ugmrt: BandSensitivities
    mwa: BandSensitivities


def load_lofar(path: str | Path) -> pd.DataFrame:
    """Read LOFAR sensitivities (van Haarlem et al. 2017, 8 h, 4.66 MHz) as 5-sigma Jy."""
    path = Path(path)
    print(f"Reading from {path}...")
    table = pd.read_csv(path)
    table.columns = table.iloc[0]
    table = table[1:].drop([1, 2, 3, 11, 12, 13]).reset_index(drop=True)
    table = table.apply(_numeric)
    for column in ("NL Core", "Full EU"):
        table[column] = table[column] * 1e-3 * 5
    return table


def _numeric(column: pd.Series) -> pd.Series:
    try:
        return pd.to_numeric(column)
    except (TypeError, ValueError):
        return column


def load_nenufar(path: str | Path) -> tuple[np.ndarray, np.ndarray]:
    """Read NenuFAR frequencies [MHz] and 5-sigma noise [Jy]."""
    path = Path(path)
    print(f"Reading from {path}...")
    with np.load(path) as archive:
        return np.array(archive["nenu_freqs"]), np.array(archive["nenu_noise"]) * 5


def ugmrt_sensitivities() -> BandSensitivities:
    scale = np.sqrt((100 * 10) / (UGMRT_BANDWIDTH_MHZ * INTEGRATION_TIME_MIN)) * 1e-6 * 5
    return BandSensitivities(UGMRT_BANDS_MHZ, tuple(rms * scale for rms in UGMRT_RMS_UJY))


def mwa_sensitivities() -> BandSensitivities:
    scale = np.sqrt(2 / INTEGRATION_TIME_MIN) * 1e-3 * 5
    return BandSensitivities(MWA_BANDS_MHZ, tuple(rms * scale for rms in MWA_RMS_MJY))


def load_telescopes(directory: str | Path | None = None) -> Telescopes:
    directory = Path(directory) if directory is not None else paths.data_dir()
    lofar = load_lofar(directory / "sensitivities.csv")
    frequency = lofar["Freq."].to_numpy(dtype=float)
    full_eu = lofar["Full EU"].to_numpy(dtype=float)
    nenufar_freq, nenufar_noise = load_nenufar(directory / "nenufar.npz")
    return Telescopes(
        lofar_lba_freq=frequency[:4], lofar_lba_noise=full_eu[:4],
        lofar_hba_freq=frequency[4:], lofar_hba_noise=full_eu[4:],
        nenufar_freq=nenufar_freq, nenufar_noise=nenufar_noise,
        ugmrt=ugmrt_sensitivities(), mwa=mwa_sensitivities(),
    )
