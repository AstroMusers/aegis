"""Planetary spin angular momenta drawn from the Solar System distribution."""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.stats import gaussian_kde
from tdpy.astro import seconds_per_day
from tdpy.dynamics import angular_frequency_from_period
from tdpy.verbosity import print

from aegis import paths


def time_string_to_days(time_str: str) -> float:
    """Convert a period such as ``"9h 55m 29s 710ms"`` to days (milliseconds ignored)."""
    hours, minutes, seconds = (int(component[:-1]) for component in time_str.split()[:3])
    return round((hours * 3600 + minutes * 60 + seconds) / int(seconds_per_day()), 3)


@dataclass(frozen=True)
class SpinDistribution:
    """Kernel density estimate of log10 spin angular momenta in Jupiter units."""

    names: np.ndarray
    log_momenta: np.ndarray

    @classmethod
    def from_csv(cls, path: str | Path) -> "SpinDistribution":
        path = Path(path)
        print(f"Reading from {path}...")
        names, _, periods = np.genfromtxt(path, delimiter=",", dtype=str, skip_header=1,
                                          skip_footer=2, unpack=True, usecols=(0, 1, 2))
        flag, mass, radius = np.genfromtxt(path, delimiter=",", dtype=float, skip_header=1,
                                           skip_footer=2, unpack=True, usecols=(3, 4, 5))
        days = np.array([time_string_to_days(period) if is_text == 1 else float(period)
                         for period, is_text in zip(periods, flag)])
        jupiter = np.flatnonzero(names == "Jupiter")[0]
        omega = angular_frequency_from_period(days)
        momenta = 2 / 5 * (mass / mass[jupiter]) * (radius / radius[jupiter]) ** 2 * (omega / omega[jupiter])
        return cls(names=names, log_momenta=np.log10(momenta / momenta[jupiter]))

    @property
    def kde(self) -> gaussian_kde:
        return _kde(self.log_momenta.tobytes())

    def sample(self, size: int, rng: np.random.Generator) -> np.ndarray:
        """Draw ``size`` spin angular momenta [L_J]."""
        return 10 ** self.kde.resample(size, seed=rng)[0]


@lru_cache(maxsize=4)
def _kde(log_momenta_bytes: bytes) -> gaussian_kde:
    return gaussian_kde(np.frombuffer(log_momenta_bytes))


@lru_cache(maxsize=4)
def load_spin_distribution(path: str | Path | None = None) -> SpinDistribution:
    """Load and cache the spin distribution from ``rotation.csv``."""
    return SpinDistribution.from_csv(path or paths.data_dir() / "rotation.csv")
