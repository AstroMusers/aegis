#!/usr/bin/env python3
"""Generate the tables and figures of Kaya & Daylan (2025), arXiv:2506.04604."""

import argparse
import importlib.util
import json
import os
from pathlib import Path
import runpy
import shutil
import sys

from tdpy.serialization import file_sha256
from tdpy.verbosity import print

REPOSITORY = Path(__file__).resolve().parents[1]
INPUTS = (
    "NASA3004.csv", "rotation.csv", "sensitivities.csv", "nenufar.npz",
    "stellar_wind_predictions_3004.tsv", "taub_wind.npz", "all.npz", "df1.csv",
    "detectables_both.csv", "observables.npz", "Output Tables/all.csv",
    "Distribution Plots/tau Boo b.pdf",
)
SOURCES = (
    "wind.py", "sketch.py", "parker_spiral.py", "exoplanet_predictions.py",
    "plotter.py", "extract.py", "visibility.py", "radius_valley.py",
    "radio_module.py", "rotation_script.py", "coordinate_formatting.py", "repository_paths.py",
)


def copy_input(source, destination):
    print(f"Reading from {source}...")
    destination.parent.mkdir(parents=True, exist_ok=True)
    print(f"Writing to {destination}...")
    shutil.copyfile(source, destination)


def verify_source_hashes(source_paths, source_hashes):
    if any(file_sha256(path) != source_hashes[name] for name, path in source_paths.items()):
        raise RuntimeError("Reproduction source changed during the run; manifest not written")


def summarize_results(directory):
    import pandas as pd

    tables = {}
    for name in ("NASA3004.csv", "Output Tables/all.csv", "detectables_both.csv"):
        filename = directory / name
        print(f"Reading from {filename}...")
        tables[name] = pd.read_csv(filename, comment="#")
    predictions = tables["Output Tables/all.csv"]
    tau_boo = predictions.set_index("Name").loc["tau Boo b"]
    return {
        "input_planets": len(tables["NASA3004.csv"]),
        "escaping_planets": len(predictions),
        "ground_candidates": len(tables["detectables_both.csv"]),
        "tau_boo_frequency_mhz": float(tau_boo["Max. Frequency [MHz]"]),
        "tau_boo_flux_mjy": float(tau_boo["Max. Flux Density [Jy]"] * 1000),
        "tau_boo_flux_lower_error_mjy": float(tau_boo["Max. Flux Density Lower Uncertainty [Jy]"] * 1000),
        "tau_boo_flux_upper_error_mjy": float(tau_boo["Max. Flux Density Upper Uncertainty [Jy]"] * 1000),
    }


def check_archived_results(summary):
    expected = {"input_planets": 1579, "escaping_planets": 1111, "ground_candidates": 16}
    for name, value in expected.items():
        if summary[name] != value:
            raise ValueError(f"Archived {name} differs from Kaya & Daylan (2025)")
    for name, value in (("tau_boo_frequency_mhz", 48), ("tau_boo_flux_mjy", 51),
                        ("tau_boo_flux_lower_error_mjy", 22), ("tau_boo_flux_upper_error_mjy", 36)):
        if round(summary[name]) != value:
            raise ValueError(f"Archived {name} differs from Kaya & Daylan (2025)")


def sample_figure(directory):
    import matplotlib.pyplot as plt
    import numpy as np
    import pandas as pd

    filename = directory / "NASA3004.csv"
    print(f"Reading from {filename}...")
    sample = pd.read_csv(filename, comment="#")
    columns = ("pl_orbper", "pl_orbsmax", "pl_bmassj", "st_mass", "st_age", "sy_dist")
    labels = ("Orbital period [d]", "Semi-major axis [AU]", r"Planet mass [$M_J$]",
              r"Star mass [$M_\odot$]", "Star age [Gyr]", "Distance [pc]")
    bins = ((-1, 5, 13), (-2.5, 1.5, 13), (-3, 1.5, 9),
            (-1, 1, 9), (-2, 1.5, 15), (0.5, 2.5, 10))
    figure, axes = plt.subplots(2, 3, figsize=(10, 5), layout="constrained")
    for axis, column, label, edges in zip(axes.flat, columns, labels, bins):
        axis.hist(sample[column], bins=np.logspace(*edges), color="black", histtype="step")
        axis.set(xlabel=label, xscale="log", yscale="log", ylabel="Number of planets")
        axis.grid(False)
    return figure


def geometry_figure():
    import matplotlib.pyplot as plt
    import numpy as np

    wind = np.array([1.0, 0.0])
    orbital = np.array([0.0, -0.65])
    effective = wind - orbital
    field = np.array([0.65, 1.0])
    perpendicular = field - np.dot(field, effective) / np.dot(effective, effective) * effective
    figure, axis = plt.subplots(figsize=(5, 4), layout="constrained")
    for vector, label, color in ((wind, r"$\vec v$", "black"),
                                 (orbital, r"$\vec v_k$", "#b12b35"),
                                 (effective, r"$\vec v_{\rm eff}$", "#18764c"),
                                 (field, r"$\vec B$", "#185aa5"),
                                 (perpendicular, r"$\vec B_\perp$", "#805119")):
        axis.annotate("", vector, (0, 0), arrowprops={"arrowstyle": "->", "color": color, "lw": 2})
        axis.text(*(vector * 1.12), label, color=color, ha="center", va="center")
    axis.plot(0, 0, "ko")
    axis.set(xlim=(-0.7, 1.4), ylim=(-1, 1.4), aspect="equal")
    axis.axis("off")
    return figure


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=REPOSITORY / "visuals" / "kaya_daylan_2025")
    parser.add_argument("--full", action="store_true", help="Rerun Monte Carlo predictions instead of using archived results")
    parser.add_argument("--samples", type=int, default=10000, help="Draws per planet in --full mode")
    parser.add_argument("--seed", type=int, default=2025)
    parser.add_argument("--typefileplot", choices=("png", "pdf"), default="png")
    arguments = parser.parse_args()
    if arguments.samples < 1 or arguments.seed < 0 or arguments.seed >= 2**32:
        parser.error("--samples must be positive and --seed must be in [0, 2**32)")
    if importlib.util.find_spec("adjustText") is None:
        parser.error("Install requirements.txt, including adjustText, to avoid overlapping target labels")
    directory = arguments.output.resolve()
    input_names = INPUTS[:4] if arguments.full else INPUTS
    for name in input_names:
        if not (REPOSITORY / name).is_file():
            parser.error(f"Missing archived input {REPOSITORY / name}")
    archived_summary = None
    if not arguments.full:
        archived_summary = summarize_results(REPOSITORY)
        check_archived_results(archived_summary)
    directory.mkdir(parents=True, exist_ok=False)
    hashes = {}
    for name in input_names:
        source = REPOSITORY / name
        copy_input(source, directory / name)
        hashes[name] = file_sha256(directory / name)
    source_paths = {name: REPOSITORY / name for name in SOURCES}
    source_paths["examples/reproduce_kaya_daylan_2025.py"] = Path(__file__).resolve()
    source_hashes = {name: file_sha256(path) for name, path in source_paths.items()}
    for name in ("Distribution Plots", "Old Result Tables", "Output Tables"):
        (directory / name).mkdir(exist_ok=True)
    os.environ["AEGIS_PATH"] = str(directory)
    os.environ["AEGIS_SEED"] = str(arguments.seed)
    os.environ["AEGIS_MC_SAMPLES"] = str(arguments.samples)
    os.chdir(directory)
    sys.path.insert(0, str(REPOSITORY))

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np
    import pandas as pd
    from tdpy.plotting import plot_style

    np.random.seed(arguments.seed)
    import wind
    import sketch
    import parker_spiral

    figures = {}

    def save(figure, number, name):
        filename = directory / f"figure_{number:02d}_{name}.{arguments.typefileplot}"
        print(f"Writing to {filename}...")
        figure.savefig(filename, dpi=300, bbox_inches="tight")
        plt.close(figure)
        figures[str(number)] = {"file": filename.name, "origin": "regenerated"}

    with plot_style(typeplotback="white"):
        save(sketch.draw_magnetosphere_sketch(), 1, "magnetosphere")
        save(wind.run_wind_simulation(save=False), 2, "stellar_winds")
        save(geometry_figure(), 3, "imf_geometry")
        save(parker_spiral.plot_parker_spiral(save=False), 4, "parker_spiral")
        save(sample_figure(directory), 5, "sample")
        if arguments.full:
            runpy.run_path(str(REPOSITORY / "exoplanet_predictions.py"), run_name="__main__")
            plt.close("all")
        distribution = directory / "figure_06_tau_boo_distribution.pdf"
        copy_input(directory / "Distribution Plots" / "tau Boo b.pdf", distribution)
        figures["6"] = {"file": distribution.name,
                        "origin": "regenerated" if arguments.full else "archived PDF; individual draws are not stored"}

        import plotter
        import extract
        extract.extract_observable_targets()
        import visibility
        import radius_valley

        for number, zoom in ((7, False), (8, True)):
            figure = plotter.scatter_plot(
                plotter.df, "both", plotter.y_err, plotter.x_err, plotter.df_det,
                plotter.average_errors, zoom=zoom, others=10 if zoom else 0,
                return_figure=True,
            )
            save(figure, number, "candidates" if zoom else "population")
        visibility.generate_final_table()
        save(visibility.visibility_plot(), 9, "sky_coverage")
        valleys, combined = radius_valley.plot_radius_valleys(save=False)
        save(valleys, 10, "radius_valley")
        plt.close(combined)

    predictions_path = directory / "Output Tables" / "all.csv"
    print(f"Reading from {predictions_path}...")
    predictions = pd.read_csv(predictions_path)
    space = predictions[predictions["Max. Frequency [MHz]"].between(0.1, 10, inclusive="neither")]
    table_path = directory / "table_2_space_candidates.csv"
    print(f"Writing to {table_path}...")
    space.nlargest(5, "Max. Flux Density [Jy]").to_csv(table_path, index=False)
    summary = summarize_results(directory)
    if not arguments.full:
        check_archived_results(summary)
    verify_source_hashes(source_paths, source_hashes)
    manifest = {
        "paper": "https://doi.org/10.3847/1538-4357/adde5c",
        "arxiv": "https://arxiv.org/abs/2506.04604v1",
        "mode": "fresh Monte Carlo" if arguments.full else "archived predictions",
        "seed": arguments.seed, "samples_per_planet": arguments.samples if arguments.full else None,
        "versions": {"python": sys.version, "numpy": np.__version__,
                 "pandas": pd.__version__, "matplotlib": matplotlib.__version__},
        "input_sha256": hashes, "source_sha256": source_hashes, "archived_results": archived_summary,
        "results": summary, "figures": figures,
        "table_1": "final-table.csv", "table_2": table_path.name,
    }
    manifest_path = directory / "reproduction.json"
    print(f"Writing to {manifest_path}...")
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()