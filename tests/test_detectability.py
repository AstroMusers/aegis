"""``assess`` must classify planets exactly like the loop of the pre-package code.

``_original`` below is that loop, transcribed from ``exoplanet_predictions.py``
(commit e1c31dc) with only the variable plumbing changed.
"""

import numpy as np
import pandas as pd
import pytest
from tdpy.numerics import mean_log10_interval_error

from aegis.detectability import assess


def _original(name, freqs, nu, I_mag, I_kin, I_both, x_err_avg, t):
    Freq_1, L_EU_1 = pd.Series(t.lofar_lba_freq), pd.Series(t.lofar_lba_noise)
    Freq_2 = pd.Series(t.lofar_hba_freq, index=range(4, 4 + len(t.lofar_hba_freq)))
    L_EU_2 = pd.Series(t.lofar_hba_noise, index=range(4, 4 + len(t.lofar_hba_noise)))
    NenuFreq, NenuNoise = t.nenufar_freq, t.nenufar_noise
    MWA = {"Frequencies": list(t.mwa.bands), "RMS Noise": [[n, n] for n in t.mwa.noise]}
    uGMRT = {"Frequencies": list(t.ugmrt.bands), "RMS Noise": [[n, n] for n in t.ugmrt.noise]}
    obs = {"LOFAR": [], "NenuFAR": [], "MWA": [], "uGMRT": []}
    outliers, insiders = set(), set()
    observable_mag = observable_kin = observable_both = False
    if x_err_avg < 0.7 and nu > 10:
        frac_lim = 0.3
        for m in range(3):
            x = freqs[(Freq_1[m] <= freqs) & (freqs <= Freq_1[m + 1])]
            if len(x) / len(freqs) > frac_lim:
                sens = (L_EU_1[m] + L_EU_1[m + 1]) / 2.0
                observable_mag |= I_mag >= sens
                observable_kin |= I_kin >= sens
                if I_both >= sens:
                    observable_both = True
                    obs["LOFAR"].append(name)
                    (outliers if not Freq_1[0] <= nu <= Freq_1[3] else insiders).add(name)
        for m in range(4, 6):
            x = freqs[(Freq_2[m] <= freqs) & (freqs <= Freq_2[m + 1])]
            if len(x) / len(freqs) > frac_lim:
                sens = (L_EU_2[m] + L_EU_2[m + 1]) / 2.0
                observable_mag |= I_mag >= sens
                observable_kin |= I_kin >= sens
                if I_both >= sens:
                    observable_both = True
                    obs["LOFAR"].append(name)
                    (outliers if not Freq_2[4] <= nu <= Freq_2[6] else insiders).add(name)
        x = freqs[(NenuFreq[0] <= freqs) & (freqs <= NenuFreq[-1])]
        frac = len(x) / len(freqs)
        for i in range(len(NenuFreq) - 1):
            if NenuFreq[i] <= nu <= NenuFreq[i + 1]:
                sens = NenuNoise[i] + (NenuNoise[i + 1] - NenuNoise[i]) / (NenuFreq[i + 1] - NenuFreq[i]) * (nu - NenuFreq[i])
                observable_mag |= I_mag >= sens
                observable_kin |= I_kin >= sens
                if I_both >= sens:
                    observable_both = True
                    obs["NenuFAR"].append(name)
                    insiders.add(name)
            elif frac > frac_lim and I_both > NenuNoise[0] * 2 / 3:
                observable_both = True
                obs["NenuFAR"].append(name)
                outliers.add(name)
        for table, label, count in ((MWA, "MWA", 5), (uGMRT, "uGMRT", 4)):
            for m in range(count):
                low, high = table["Frequencies"][m]
                frac = len(freqs[(low <= freqs) & (freqs <= high)]) / len(freqs)
                noise = table["RMS Noise"][m][0]
                observable_mag |= frac > frac_lim and I_mag > noise
                observable_kin |= frac > frac_lim and I_kin > noise
                if frac > frac_lim and I_both > noise:
                    observable_both = True
                    obs[label].append(name)
                    in_range = table["Frequencies"][0][0] <= nu <= table["Frequencies"][count - 1][1]
                    (insiders if in_range else outliers).add(name)
                    break
    modes = {mode for mode, flag in (("mag", observable_mag), ("kin", observable_kin), ("both", observable_both)) if flag}
    telescopes = [label for label in ("LOFAR", "NenuFAR", "MWA", "uGMRT") if obs[label]]
    return modes, telescopes, bool(outliers - insiders)


def _cases(count):
    rng = np.random.default_rng(42)
    for _ in range(count):
        center = 10 ** rng.uniform(0.5, 3.2)
        draws = center * 10 ** rng.normal(0, rng.uniform(0.01, 0.6), rng.integers(5, 400))
        p16, nu, p84 = np.percentile(draws, [16, 50, 84])
        fluxes = 10 ** rng.uniform(-5, 0, 3)
        yield draws, nu, fluxes, mean_log10_interval_error(p16, nu, p84)


def test_matches_original_selection(telescopes):
    for draws, nu, (mag, kin, both), spread in _cases(3000):
        detection = assess(draws, nu, {"mag": mag, "kin": kin, "both": both}, spread, telescopes)
        modes, observed_by, outlier = _original("planet", draws, nu, mag, kin, both, spread, telescopes)
        assert detection.modes == modes, (nu, mag, kin, both)
        assert sorted(detection.telescopes) == sorted(observed_by)
        assert detection.outlier == outlier


def test_cases_exercise_every_telescope_and_outliers(telescopes):
    seen, outliers = set(), 0
    for draws, nu, (mag, kin, both), spread in _cases(3000):
        detection = assess(draws, nu, {"mag": mag, "kin": kin, "both": both}, spread, telescopes)
        seen.update(detection.telescopes)
        outliers += detection.outlier
    assert seen == {"LOFAR", "NenuFAR", "MWA", "uGMRT"}
    assert outliers > 0


def test_ionosphere_and_spread_gates(telescopes):
    loud = {"mag": 10.0, "kin": 10.0, "both": 10.0}
    assert not assess(np.full(10, 9.0), 9.0, loud, 0.0, telescopes).modes
    assert not assess(np.full(10, 50.0), 50.0, loud, 0.8, telescopes).modes
    assert assess(np.full(10, 50.0), 50.0, loud, 0.0, telescopes).modes == {"mag", "kin", "both"}
