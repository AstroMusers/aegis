from pathlib import Path
import pandas as pd
from astropy import units as u

from coordinate_formatting import (
    build_radio_catalog_table,
    one_format,
    three_format,
    two_format,
    zero_format,
)
from repository_paths import get_repository_path
from tdpy.verbosity import print

DATA_DIR = get_repository_path()


def append_predictions(save=True):
    filename = DATA_DIR / "NASA3004.csv"
    print(f"Reading from {filename}...")
    df = pd.read_csv(filename, comment="#")

    predictions_path = DATA_DIR / "Output Tables" / "all.csv"
    print(f"Reading from {predictions_path}...")
    df2 = pd.read_csv(predictions_path)
    print(len(df2[0.1 < df2["Max. Frequency [MHz]"]]))
    df2 = df2[(0.1 < df2["Max. Frequency [MHz]"]) & (df2["Max. Frequency [MHz]"] < 10)]
    if save:
        filtered_path = DATA_DIR / "Output Tables" / "0.1-10MHz.csv"
        print(f"Writing to {filtered_path}...")
        df2.to_csv(filtered_path, index=False)
    df2 = df2[:5]
    df2 = df2[["Name", "Max. Frequency [MHz]", "Max. Flux Density [Jy]"]]

    final = build_radio_catalog_table(
        df, df2, "Max. Frequency [MHz]", "Max. Flux Density [Jy]", flux_unit=u.Jy
    )

    final["Mass (MJ)"] = final["Mass (MJ)"].apply(three_format)
    final["a (AU)"] = final["a (AU)"].apply(three_format)

    final["Radius (RJ)"] = final["Radius (RJ)"].apply(two_format)
    final["d (pc)"] = final["d (pc)"].apply(zero_format)
    final["t (Gyr)"] = final["t (Gyr)"].apply(two_format)
    final["vmax"] = final["vmax"].apply(two_format)
    final["Phi (Jy)"] = (final["Phi (mJy)"] / u.Jy.to(u.mJy)).apply(two_format)

    if save:
        output_path = DATA_DIR / "append_table.csv"
        print(f"Writing to {output_path}...")
        final.to_csv(output_path, columns=["Name", "RA (J2000)", "DEC (J2000)", "vmax", "Phi (Jy)"], index=False)
    return final


if __name__ == "__main__":
    append_predictions()
