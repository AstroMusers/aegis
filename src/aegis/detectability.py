"""Whether a planet's predicted emission clears a ground-based telescope's sensitivity.

These rules reproduce the candidate selection of Kaya & Daylan (2025) exactly,
including its idiosyncrasies (see ``NENUFAR_FALLBACK`` below). A planet is
considered only if its median maximum frequency exceeds the 10 MHz ionospheric
cutoff and its frequency interval is narrower than 0.7 dex on average.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from tdpy.numerics import arithmetic_midpoint

from aegis.telescopes import BandSensitivities, Telescopes

IONOSPHERE_CUTOFF_MHZ = 10.0
MAX_LOG_FREQUENCY_SPREAD = 0.7  # [dex]
BAND_FRACTION = 0.3  # draws that must fall in a band before it is tested
# NenuFAR: when the median lies outside a sensitivity segment, the paper still
# counts the planet (as an out-of-band "outlier") if enough draws fall in the
# NenuFAR range and the combined flux exceeds 2/3 of the lowest-frequency noise.
NENUFAR_FALLBACK = 2 / 3
TELESCOPES = ("LOFAR", "NenuFAR", "MWA", "uGMRT")
MODES = ("mag", "kin", "both")


@dataclass
class Detection:
    """Detectability of one planet for the magnetic, kinetic and combined fluxes."""

    modes: set[str] = field(default_factory=set)
    telescopes: list[str] = field(default_factory=list)  # combined-flux detections
    outside_band: bool = False  # combined flux detectable only outside a band's range
    inside_band: bool = False

    @property
    def outlier(self) -> bool:
        return self.outside_band and not self.inside_band

    def _hit(self, fluxes: dict[str, float], threshold: float, telescope: str, in_range: bool,
             strict: bool = False) -> None:
        for mode in MODES:
            passed = fluxes[mode] > threshold if strict else fluxes[mode] >= threshold
            if passed:
                self.modes.add(mode)
        passed_both = fluxes["both"] > threshold if strict else fluxes["both"] >= threshold
        if passed_both:
            self._record_both(telescope, in_range)

    def _record_both(self, telescope: str, in_range: bool) -> None:
        self.modes.add("both")
        if telescope not in self.telescopes:
            self.telescopes.append(telescope)
        if in_range:
            self.inside_band = True
        else:
            self.outside_band = True


def _fraction_within(draws: np.ndarray, low: float, high: float) -> float:
    return np.count_nonzero((low <= draws) & (draws <= high)) / draws.size


def _lofar(detection, draws, fluxes, median, frequency, noise):
    for low, high, noise_low, noise_high in zip(frequency[:-1], frequency[1:], noise[:-1], noise[1:]):
        if _fraction_within(draws, low, high) > BAND_FRACTION:
            detection._hit(fluxes, arithmetic_midpoint(noise_low, noise_high, divide=True), "LOFAR",
                           frequency[0] <= median <= frequency[-1])


def _nenufar(detection, draws, fluxes, median, frequency, noise):
    fraction = _fraction_within(draws, frequency[0], frequency[-1])
    for index in range(len(frequency) - 1):
        low, high = frequency[index], frequency[index + 1]
        if low <= median <= high:
            threshold = noise[index] + (noise[index + 1] - noise[index]) / (high - low) * (median - low)
            detection._hit(fluxes, threshold, "NenuFAR", True)
        elif fraction > BAND_FRACTION and fluxes["both"] > noise[0] * NENUFAR_FALLBACK:
            detection._record_both("NenuFAR", False)


def _bands(detection, draws, fluxes, median, sensitivities: BandSensitivities, name):
    in_range = sensitivities.low <= median <= sensitivities.high
    for (low, high), threshold in zip(sensitivities.bands, sensitivities.noise):
        if _fraction_within(draws, low, high) > BAND_FRACTION:
            for mode in ("mag", "kin"):
                if fluxes[mode] > threshold:
                    detection.modes.add(mode)
            if fluxes["both"] > threshold:
                detection._record_both(name, in_range)
                break


def assess(frequency_draws: np.ndarray, median_frequency: float, fluxes: dict[str, float],
           mean_log_frequency_error: float, telescopes: Telescopes) -> Detection:
    """Classify one planet from its retained frequency draws [MHz] and median fluxes [Jy]."""
    detection = Detection()
    if not (mean_log_frequency_error < MAX_LOG_FREQUENCY_SPREAD and median_frequency > IONOSPHERE_CUTOFF_MHZ):
        return detection
    _lofar(detection, frequency_draws, fluxes, median_frequency,
           telescopes.lofar_lba_freq, telescopes.lofar_lba_noise)
    _lofar(detection, frequency_draws, fluxes, median_frequency,
           telescopes.lofar_hba_freq, telescopes.lofar_hba_noise)
    _nenufar(detection, frequency_draws, fluxes, median_frequency,
             telescopes.nenufar_freq, telescopes.nenufar_noise)
    _bands(detection, frequency_draws, fluxes, median_frequency, telescopes.mwa, "MWA")
    _bands(detection, frequency_draws, fluxes, median_frequency, telescopes.ugmrt, "uGMRT")
    return detection
