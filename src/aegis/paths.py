"""Locations of Aegis inputs and archived results.

``AEGIS_PATH`` points to an Aegis checkout. When it is unset, the checkout that
contains this package is used, which is correct for an editable install
(``pip install -e .``).
"""

from __future__ import annotations

import os
from pathlib import Path

PATH_ENV_VAR = "AEGIS_PATH"
PAPER_SAMPLE = "3004"


def repository_path() -> Path:
    """Return the Aegis checkout that holds ``data/`` and ``results/``."""
    configured = os.environ.get(PATH_ENV_VAR)
    if configured:
        return Path(configured).expanduser().resolve()
    return Path(__file__).resolve().parents[2]


def data_dir() -> Path:
    """Return the directory with tracked model inputs."""
    return repository_path() / "data"


def archive_dir() -> Path:
    """Return the archived Kaya & Daylan (2025) results."""
    return repository_path() / "results" / "kaya_daylan_2025"


def catalog_path(sample: str = PAPER_SAMPLE) -> Path:
    """Return the NASA Exoplanet Archive table for a sample label (DDMM)."""
    return data_dir() / f"NASA{sample}.csv"


def sample_label(catalog: str | Path) -> str:
    """Return the sample label of a ``NASA[sample].csv`` file name."""
    stem = Path(catalog).stem
    return stem[4:] if stem.startswith("NASA") else stem


def wind_table_path(catalog: str | Path, directory: str | Path) -> Path:
    """Return ``stellar_wind_predictions_[sample].tsv`` inside ``directory``."""
    return Path(directory) / f"stellar_wind_predictions_{sample_label(catalog)}.tsv"


def slugify(name: str) -> str:
    """Return a file-name-safe version of a planet name."""
    return "".join(character if character.isalnum() or character in "-." else "_" for character in name)
