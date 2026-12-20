"""Saved Monte Carlo results and the tables derived from them.

A results directory holds

* ``predictions.csv`` - one row per planet whose emission escapes, with
  percentiles, detectability flags and the telescopes that could detect it;
* ``summary.json`` - population statistics;
* ``distributions/*.npz`` - escaping draws for the targets with distribution plots;
* ``tables/`` and ``detectables_*.csv`` - the tables of Kaya & Daylan (2025).
"""

from __future__ import annotations

import json
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import pandas as pd
from tdpy.verbosity import print

from aegis import paths
from aegis.montecarlo import MonteCarloRun, PlanetDraws
from aegis.tables import format_coords, three_format, two_format

MODES = ("mag", "kin", "both")
PREDICTION_COLUMNS = [
    "name", "frequency_mhz", "frequency_p16_mhz", "frequency_p84_mhz",
    *[f"flux_{mode}{suffix}_jy" for mode in MODES for suffix in ("", "_p16", "_p84")],
    "field_gauss", "plasma_frequency_mhz", "semi_major_axis_au", "distance_pc",
    "detectable_mag", "detectable_kin", "detectable_both", "telescopes", "outside_band", "inside_band",
]
PAPER_TABLE_COLUMNS = {
    "name": "Name",
    "frequency_mhz": "Max. Frequency [MHz]",
    "flux_both_jy": "Max. Flux Density [Jy]",
    "frequency_lower_mhz": "Max. Frequency Lower Uncertainty [MHz]",
    "frequency_upper_mhz": "Max. Frequency Upper Uncertainty [MHz]",
    "flux_lower_jy": "Max. Flux Density Lower Uncertainty [Jy]",
    "flux_upper_jy": "Max. Flux Density Upper Uncertainty [Jy]",
}
FREQUENCY_BANDS_MHZ = ((0.1, 1), (1, 10), (10, 100), (100, 1000))


def _band_name(low: float, high: float) -> str:
    return f"{low:g}-{high:g}MHz.csv"


@dataclass
class Results:
    """Predictions for the planets whose emission escapes, plus population statistics."""

    predictions: pd.DataFrame
    summary: dict
    draws: dict[str, PlanetDraws] = field(default_factory=dict)

    # ------------------------------------------------------------------ views
    @property
    def outliers(self) -> set[str]:
        """Planets detectable only outside the frequency range of the telescope."""
        table = self.predictions
        return set(table.loc[table["outside_band"] & ~table["inside_band"], "name"])

    def lower_error(self, column: str) -> np.ndarray:
        return (self.predictions[column] - self.predictions[_p16(column)]).to_numpy()

    def upper_error(self, column: str) -> np.ndarray:
        return (self.predictions[_p84(column)] - self.predictions[column]).to_numpy()

    def detectables(self, mode: str = "both") -> pd.DataFrame:
        """Name, frequency [MHz] and flux [Jy] of the planets detectable in ``mode``."""
        table = self.predictions[self.predictions[f"detectable_{mode}"]]
        return pd.DataFrame({"Name": table["name"], "Freq": table["frequency_mhz"],
                             "Flux": table[f"flux_{mode}_jy"]}).reset_index(drop=True)

    def observers(self) -> dict[str, list[str]]:
        """Planets with a combined-flux detection, for each telescope."""
        result: dict[str, list[str]] = {}
        for name, telescopes in zip(self.predictions["name"], self.predictions["telescopes"].fillna("")):
            for telescope in filter(None, str(telescopes).split(";")):
                result.setdefault(telescope, []).append(name)
        return result

    # --------------------------------------------------------------- creation
    @classmethod
    def from_run(cls, run: MonteCarloRun) -> "Results":
        predictions = run.predictions.reindex(columns=PREDICTION_COLUMNS)
        return cls(predictions, population_summary(predictions, run.input_planets), dict(run.draws))

    # -------------------------------------------------------------------- I/O
    @classmethod
    def load(cls, directory: str | Path | None = None) -> "Results":
        directory = Path(directory) if directory is not None else paths.archive_dir()
        predictions_path = directory / "predictions.csv"
        print(f"Reading from {predictions_path}...")
        predictions = pd.read_csv(predictions_path, keep_default_na=False,
                                  na_values={column: [""] for column in PREDICTION_COLUMNS
                                             if column not in ("name", "telescopes")})
        summary_path = directory / "summary.json"
        print(f"Reading from {summary_path}...")
        summary = json.loads(summary_path.read_text(encoding="utf-8"))
        draws = {}
        for path in sorted((directory / "distributions").glob("*.npz")):
            with np.load(path) as archive:
                name = str(archive["name"])
                draws[name] = PlanetDraws(
                    frequency_mhz=archive["frequency_mhz"],
                    flux_jy={mode: archive[f"flux_{mode}_jy"] for mode in MODES},
                    field_gauss=archive["field_gauss"],
                    plasma_frequency_mhz=archive["plasma_frequency_mhz"],
                )
        return cls(predictions, summary, draws)

    def save(self, directory: str | Path, catalog: pd.DataFrame) -> None:
        directory = Path(directory)
        directory.mkdir(parents=True, exist_ok=True)
        _write_csv(self.predictions, directory / "predictions.csv")
        summary_path = directory / "summary.json"
        print(f"Writing to {summary_path}...")
        summary_path.write_text(json.dumps(self.summary, indent=2) + "\n", encoding="utf-8")
        if self.draws:
            (directory / "distributions").mkdir(exist_ok=True)
        for name, draws in self.draws.items():
            path = directory / "distributions" / f"{paths.slugify(name)}.npz"
            print(f"Writing to {path}...")
            np.savez_compressed(path, name=name, frequency_mhz=draws.frequency_mhz,
                                field_gauss=draws.field_gauss, plasma_frequency_mhz=draws.plasma_frequency_mhz,
                                **{f"flux_{mode}_jy": draws.flux_jy[mode] for mode in MODES})
        self.write_paper_tables(directory, catalog)

    # ------------------------------------------------------------ paper tables
    def paper_table(self, catalog: pd.DataFrame) -> pd.DataFrame:
        """Table of all escaping planets with coordinates, sorted by flux density."""
        table = pd.DataFrame({
            "name": self.predictions["name"],
            "frequency_mhz": self.predictions["frequency_mhz"],
            "flux_both_jy": self.predictions["flux_both_jy"],
            "frequency_lower_mhz": self.lower_error("frequency_mhz"),
            "frequency_upper_mhz": self.upper_error("frequency_mhz"),
            "flux_lower_jy": self.lower_error("flux_both_jy"),
            "flux_upper_jy": self.upper_error("flux_both_jy"),
        }).rename(columns=PAPER_TABLE_COLUMNS)
        coordinates = catalog.set_index("pl_name").loc[table["Name"], ["ra", "dec"]].reset_index()
        formatted = coordinates.apply(format_coords, axis=1) if len(coordinates) else \
            pd.DataFrame({"RA": [], "DEC": []})
        table.insert(1, "RA (J2000)", formatted["RA"].to_numpy())
        table.insert(2, "DEC (J2000)", formatted["DEC"].to_numpy())
        return table.sort_values(by="Max. Flux Density [Jy]", ascending=False)

    def write_paper_tables(self, directory: Path, catalog: pd.DataFrame) -> None:
        tables = directory / "tables"
        tables.mkdir(parents=True, exist_ok=True)
        table = self.paper_table(catalog)
        _write_csv(table, tables / "all.csv")
        frequency = table["Max. Frequency [MHz]"]
        for low, high in FREQUENCY_BANDS_MHZ + ((0.1, 10),):
            _write_csv(table[(frequency > low) & (frequency < high)], tables / _band_name(low, high))
        for mode in MODES:
            detectables = self.detectables(mode)
            formatted = pd.DataFrame({
                "Name": detectables["Name"],
                "Freq(MHz)": detectables["Freq"].map(two_format),
                "Flux(mJy)": (detectables["Flux"] * 1e3).map(three_format),
            }).sort_values(by="Name")
            _write_csv(formatted, directory / f"detectables_{mode}.csv")


def _p16(column: str) -> str:
    return column.replace("_mhz", "_p16_mhz") if column.endswith("_mhz") else column.replace("_jy", "_p16_jy")


def _p84(column: str) -> str:
    return column.replace("_mhz", "_p84_mhz") if column.endswith("_mhz") else column.replace("_jy", "_p84_jy")


def _write_csv(table: pd.DataFrame, path: Path) -> None:
    print(f"Writing to {path}...")
    table.to_csv(path, index=False)


def _geometric_mean(values) -> float | None:
    values = np.asarray(values, dtype=float)
    return float(np.exp(np.mean(np.log(values)))) if values.size else None


def population_summary(predictions: pd.DataFrame, input_planets: int) -> dict:
    """Counts of escaping planets and the typical relative uncertainties."""
    frequency = predictions["frequency_mhz"].to_numpy()
    escaping = len(predictions)
    above_ionosphere = int(np.count_nonzero(frequency > 10))
    return {
        "input_planets": int(input_planets),
        "escaping_planets": escaping,
        "escaping_percent": round(escaping / input_planets * 100, 1) if input_planets else 0.0,
        "above_ionosphere": above_ionosphere,
        "above_ionosphere_percent_of_escaping": round(above_ionosphere / escaping * 100, 1) if escaping else 0.0,
        "above_ionosphere_beyond_0.1_au": int(np.count_nonzero(
            (frequency > 10) & (predictions["semi_major_axis_au"].to_numpy() > 0.1))),
        "ground_candidates": int(predictions["detectable_both"].sum()),
        # Geometric means of p16/median and p84/median, drawn as the error cross in Figure 7.
        "average_relative_errors": {
            "frequency_lower": _geometric_mean(predictions["frequency_p16_mhz"] / frequency),
            "frequency_upper": _geometric_mean(predictions["frequency_p84_mhz"] / frequency),
            "flux_lower": _geometric_mean(predictions["flux_both_p16_jy"] / predictions["flux_both_jy"]),
            "flux_upper": _geometric_mean(predictions["flux_both_p84_jy"] / predictions["flux_both_jy"]),
        },
    }


def convert_legacy_archive(df1_path: Path, all_npz_path: Path, observables_path: Path,
                           input_planets: int) -> Results:
    """Convert the pre-package ``df1.csv``, ``all.npz`` and ``observables.npz`` files.

    The legacy files differ from new runs in three documented ways, which are
    carried into the converted table rather than repaired:

    * kinetic-only flux uncertainties were overwritten by the magnetic ones, so
      the kinetic percentiles are left empty;
    * ``field_gauss`` and ``semi_major_axis_au`` hold the final Monte Carlo draw of
      each planet rather than a median or the catalog value;
    * the plasma frequency was not stored.
    """
    df1 = pd.read_csv(df1_path, keep_default_na=False, na_values={"y_err_min": [""]})
    with np.load(all_npz_path, allow_pickle=True) as legacy:
        arrays = {key: legacy[key] for key in legacy.files if key != "detectables_both"}
    with np.load(observables_path) as legacy:
        observers = {telescope: set(legacy[key].tolist()) for telescope, key in
                     (("LOFAR", "lofar"), ("NenuFAR", "nenufar"), ("MWA", "mwa"), ("uGMRT", "ugmrt"))}
    outliers = set(arrays["real_outliers"].tolist())

    table = pd.DataFrame({"name": df1["Names"]})
    table["frequency_mhz"] = df1["x"]
    table["frequency_p16_mhz"] = df1["x"] - arrays["x_minerr"]
    table["frequency_p84_mhz"] = df1["x"] + arrays["x_maxerr"]
    for mode, column in (("mag", "y_mag"), ("kin", "y_kin"), ("both", "y_both")):
        table[f"flux_{mode}_jy"] = df1[column]
        if mode == "kin":
            table["flux_kin_p16_jy"] = np.nan
            table["flux_kin_p84_jy"] = np.nan
        else:
            table[f"flux_{mode}_p16_jy"] = df1[column] - arrays[f"y_{mode}_minerr"]
            table[f"flux_{mode}_p84_jy"] = df1[column] + arrays[f"y_{mode}_maxerr"]
    table["field_gauss"] = arrays["magnetic_fields"]
    table["plasma_frequency_mhz"] = np.nan
    table["semi_major_axis_au"] = 10 ** df1["s"]
    table["distance_pc"] = 10 ** 2.7 / df1["d"] / 3.261561
    for mode in MODES:
        table[f"detectable_{mode}"] = df1[f"l_{mode}"].astype(str).ne("")
    table["telescopes"] = [";".join(t for t in ("LOFAR", "NenuFAR", "MWA", "uGMRT") if name in observers[t])
                           for name in table["name"]]
    table["outside_band"] = table["name"].isin(outliers)
    table["inside_band"] = ~table["outside_band"] & table["detectable_both"]
    table = table[PREDICTION_COLUMNS]
    summary = population_summary(table, input_planets)
    lower_x, upper_x, lower_y, upper_y = (float(value) for value in arrays["average_errors"])
    summary["average_relative_errors"] = {"frequency_lower": lower_x, "frequency_upper": upper_x,
                                          "flux_lower": lower_y, "flux_upper": upper_y}
    return Results(table, summary)
