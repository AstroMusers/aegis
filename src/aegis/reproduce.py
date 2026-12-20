"""Regenerate the tables and figures of Kaya & Daylan (2025), arXiv:2506.04604.

By default the archived Monte Carlo predictions are used and checked against the
published numbers. With ``full=True`` the stellar winds and the Monte Carlo are
rerun from the catalog.
"""

from __future__ import annotations

import importlib.metadata
import json
import shutil
import sys
from dataclasses import dataclass
from pathlib import Path

import matplotlib
import pandas as pd
from tdpy.plotting import plot_style
from tdpy.serialization import file_sha256
from tdpy.verbosity import print

from aegis import paths, pipeline
from aegis.catalog import read_catalog
from aegis.montecarlo import MonteCarloConfig
from aegis.results import Results
from aegis.telescopes import load_telescopes

PAPER = "https://doi.org/10.3847/1538-4357/adde5c"
ARXIV = "https://arxiv.org/abs/2506.04604v1"
PUBLISHED = {"input_planets": 1579, "escaping_planets": 1111, "ground_candidates": 16}
PUBLISHED_TAU_BOO = {"tau_boo_frequency_mhz": 48, "tau_boo_flux_mjy": 51,
                     "tau_boo_flux_lower_error_mjy": 22, "tau_boo_flux_upper_error_mjy": 36}
INPUTS = ("NASA3004.csv", "rotation.csv", "sensitivities.csv", "nenufar.npz")
ARCHIVED = ("stellar_wind_predictions_3004.tsv", "predictions.csv", "summary.json", "detectables_both.csv",
            "distributions/tau_Boo_b.pdf")


def headline(results: Results) -> dict:
    """The numbers quoted in the paper's abstract and text."""
    tau_boo = results.predictions.set_index("name").loc["tau Boo b"]
    return {
        "input_planets": results.summary["input_planets"],
        "escaping_planets": len(results.predictions),
        "ground_candidates": int(results.predictions["detectable_both"].sum()),
        "tau_boo_frequency_mhz": float(tau_boo["frequency_mhz"]),
        "tau_boo_flux_mjy": float(tau_boo["flux_both_jy"] * 1e3),
        "tau_boo_flux_lower_error_mjy": float((tau_boo["flux_both_jy"] - tau_boo["flux_both_p16_jy"]) * 1e3),
        "tau_boo_flux_upper_error_mjy": float((tau_boo["flux_both_p84_jy"] - tau_boo["flux_both_jy"]) * 1e3),
    }


def check_published(summary: dict) -> None:
    """Raise ``ValueError`` unless ``summary`` matches the published numbers."""
    for name, value in PUBLISHED.items():
        if summary[name] != value:
            raise ValueError(f"{name} is {summary[name]}, but Kaya & Daylan (2025) report {value}")
    for name, value in PUBLISHED_TAU_BOO.items():
        if round(summary[name]) != value:
            raise ValueError(f"{name} is {summary[name]:.1f}, but Kaya & Daylan (2025) report {value}")


def source_hashes() -> dict[str, str]:
    package = Path(__file__).resolve().parent
    return {str(path.relative_to(package.parent)): file_sha256(path) for path in sorted(package.rglob("*.py"))}


@dataclass
class ReproductionOptions:
    output: Path
    full: bool = False
    samples: int = 10_000
    seed: int = 2025
    typefileplot: str = "png"


def reproduce(options: ReproductionOptions) -> dict:
    """Write tables, figures and ``reproduction.json`` into a new ``options.output`` directory."""
    if options.typefileplot not in ("png", "pdf"):
        raise ValueError("typefileplot must be 'png' or 'pdf'")
    output = Path(options.output).resolve()
    data, archive = paths.data_dir(), paths.archive_dir()
    required = [data / name for name in INPUTS] + ([] if options.full else [archive / name for name in ARCHIVED])
    missing = [str(path) for path in required if not path.is_file()]
    if missing:
        raise FileNotFoundError(f"Missing inputs: {', '.join(missing)}")

    archived_summary = None
    if not options.full:
        archived = Results.load(archive)
        archived_summary = headline(archived)
        check_published(archived_summary)

    output.mkdir(parents=True, exist_ok=False)
    input_hashes = {str(path.relative_to(paths.repository_path())): file_sha256(path) for path in required}
    sources = source_hashes()

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    from aegis import plotting

    catalog_file = paths.catalog_path()
    catalog = read_catalog(catalog_file)
    figures: dict[str, dict] = {}

    def save(figure, number, name, origin="regenerated"):
        filename = output / f"figure_{number:02d}_{name}.{options.typefileplot}"
        print(f"Writing to {filename}...")
        figure.savefig(filename, dpi=300, bbox_inches="tight")
        plt.close(figure)
        figures[str(number)] = {"file": filename.name, "origin": origin}

    with plot_style(typeplotback="white"):
        profiles = pipeline.compute_winds(catalog_file, output)
        save(plotting.draw_magnetosphere_sketch(), 1, "magnetosphere")
        save(plotting.plot_wind_profiles(profiles), 2, "stellar_winds")
        save(plotting.plot_imf_geometry(), 3, "imf_geometry")
        save(plotting.plot_parker_spiral(*profiles.profile("tau Boo b")), 4, "parker_spiral")
        save(plotting.plot_sample(catalog), 5, "sample")

        if options.full:
            config = MonteCarloConfig(samples=options.samples, seed=options.seed)
            wind_file = paths.wind_table_path(catalog_file, output)
            results = pipeline.predict(catalog_file, wind_file, output, config)
            save(plotting.plot_target_distribution("tau Boo b", results.draws["tau Boo b"]), 6,
                 "tau_boo_distribution")
        else:
            results = archived
            results.save(output, catalog)
            pipeline.write_candidate_tables(results, catalog, output)
            figure_6 = output / "figure_06_tau_boo_distribution.pdf"
            print(f"Writing to {figure_6}...")
            shutil.copyfile(archive / "distributions" / "tau_Boo_b.pdf", figure_6)
            figures["6"] = {"file": figure_6.name, "origin": "archived PDF; the archived draws were not stored"}

        telescopes = load_telescopes()
        save(plotting.scatter_plot(results, telescopes, return_figure=True), 7, "population")
        save(plotting.scatter_plot(results, telescopes, zoom=True, others=10, return_figure=True), 8, "candidates")
        ground = pd.read_csv(output / "obs_table.csv")
        save(plotting.plot_sky_coverage(ground, results.observers()), 9, "sky_coverage")
        valleys, single = plotting.plot_radius_valleys(catalog, results.paper_table(catalog))
        plt.close(single)
        save(valleys, 10, "radius_valley")

    summary = headline(results)
    if not options.full:
        check_published(summary)
    if source_hashes() != sources:
        raise RuntimeError("Aegis source changed during the run; manifest not written")
    manifest = {
        "paper": PAPER, "arxiv": ARXIV,
        "mode": "fresh Monte Carlo" if options.full else "archived predictions",
        "seed": options.seed if options.full else None,
        "samples_per_planet": options.samples if options.full else None,
        "versions": {"python": sys.version, **{name: importlib.metadata.version(name) for name in
                                                ("numpy", "pandas", "scipy", "matplotlib", "astropy", "tdpy")}},
        "input_sha256": input_hashes, "source_sha256": sources,
        "archived_results": archived_summary, "results": summary, "figures": figures,
        "table_1": "final-table.csv", "table_2": "table_2_space_candidates.csv",
    }
    manifest_path = output / "reproduction.json"
    print(f"Writing to {manifest_path}...")
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    return summary

