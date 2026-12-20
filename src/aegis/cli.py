"""Command-line interface: ``aegis fetch | planets | wind | predict | reproduce | publish-catalog``."""

from __future__ import annotations

import argparse
from pathlib import Path

from aegis import paths

DEFAULT_OUTPUT = Path("output")


def _positive(value: str) -> int:
    number = int(value)
    if number < 1:
        raise argparse.ArgumentTypeError("must be a positive integer")
    return number


def _seed(value: str) -> int:
    number = int(value)
    if not 0 <= number < 2 ** 32:
        raise argparse.ArgumentTypeError("must be in [0, 2**32)")
    return number


def _new_directory(value: str) -> Path:
    path = Path(value)
    if path.exists():
        raise argparse.ArgumentTypeError(f"{path} already exists; choose a new output directory")
    return path


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="aegis", description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)

    fetch = commands.add_parser("fetch", help="download the latest NASA Exoplanet Archive sample")
    fetch.add_argument("--output", type=Path, default=None, help="directory for NASA[DDMM].csv (default: data/)")
    fetch.add_argument("--label", default=None, help="sample label in the file name (default: today, DDMM)")
    fetch.add_argument("--no-cuts", action="store_true",
                       help="every confirmed planet, instead of the paper's selection")
    fetch.add_argument("--overwrite", action="store_true")

    planets = commands.add_parser("planets", help="run the model on planets given by name")
    planets.add_argument("names", nargs="+", metavar="NAME", help='planet name as in the archive, e.g. "tau Boo b"')
    planets.add_argument("--catalog", type=Path, default=None,
                         help="NASA[sample].csv to use instead of the latest archive parameters")
    planets.add_argument("--samples", type=_positive, default=10_000, help="draws per planet")
    planets.add_argument("--seed", type=_seed, default=None)
    planets.add_argument("--output", type=_new_directory, default=None, help="also write results and tables here")
    planets.add_argument("--figures", action="store_true", help="with --output, draw each planet's distributions")
    planets.add_argument("--skip-incomplete", action="store_true",
                         help="leave out planets that lack a parameter instead of stopping")

    wind = commands.add_parser("wind", help="solve the Parker wind for every host star")
    wind.add_argument("--catalog", type=Path, default=None,
                      help="NASA Exoplanet Archive CSV (default: data/NASA3004.csv)")
    wind.add_argument("--output", type=_new_directory, default=DEFAULT_OUTPUT / "wind")

    predict = commands.add_parser("predict", help="Monte Carlo radio predictions and candidate tables")
    predict.add_argument("--catalog", type=Path, default=None,
                         help="NASA Exoplanet Archive CSV (default: data/NASA3004.csv)")
    predict.add_argument("--winds", type=Path, default=None,
                         help="wind table from 'aegis wind' (default: the archived table for the paper sample)")
    predict.add_argument("--latest", action="store_true",
                         help="download today's sample (paper selection) and solve its winds first")
    predict.add_argument("--samples", type=_positive, default=10_000, help="draws per planet")
    predict.add_argument("--seed", type=_seed, default=None)
    predict.add_argument("--output", type=_new_directory, default=DEFAULT_OUTPUT / "predictions")
    predict.add_argument("--figures", action="store_true", help="also draw Figures 7 and 8 and the distributions")

    reproduce = commands.add_parser("reproduce", help="regenerate the tables and figures of Kaya & Daylan (2025)")
    reproduce.add_argument("--output", type=_new_directory, default=DEFAULT_OUTPUT / "kaya_daylan_2025")
    reproduce.add_argument("--full", action="store_true",
                           help="rerun winds and Monte Carlo instead of using the archived predictions")
    reproduce.add_argument("--samples", type=_positive, default=10_000, help="draws per planet with --full")
    reproduce.add_argument("--seed", type=_seed, default=2025)
    reproduce.add_argument("--typefileplot", choices=("png", "pdf"), default="png")

    publish = commands.add_parser("publish-catalog", help="write the radio catalog for the website")
    publish.add_argument("--source", type=Path, default=None,
                         help="append_table.csv to publish (default: the archived table)")
    publish.add_argument("--output", type=Path, default=None, help="default: docs/")
    publish.add_argument("--check-physicality", action="store_true",
                         help="reject nonpositive or nonfinite frequencies and fluxes")
    return parser


def format_planet_summary(results) -> str:
    """Plain-text table of the median prediction and 68% interval for each planet."""
    table = results.predictions
    if table.empty:
        return "No planet has escaping emission."
    lines = [f"{'Planet':<22}{'f_max [MHz]':>24}{'Flux density [mJy]':>30}{'B_surf [G]':>12}  Ground-based"]
    for _, row in table.iterrows():
        frequency = (f"{row['frequency_mhz']:.3g} (+{row['frequency_p84_mhz'] - row['frequency_mhz']:.2g}"
                     f"/-{row['frequency_mhz'] - row['frequency_p16_mhz']:.2g})")
        flux = row["flux_both_jy"] * 1e3
        flux_text = (f"{flux:.3g} (+{row['flux_both_p84_jy'] * 1e3 - flux:.2g}"
                     f"/-{flux - row['flux_both_p16_jy'] * 1e3:.2g})")
        ground = str(row["telescopes"]).replace(";", ", ") if row["detectable_both"] else "no"
        lines.append(f"{row['name']:<22}{frequency:>24}{flux_text:>30}{row['field_gauss']:>12.3g}  {ground}")
    return "\n".join(lines)


def _draw_prediction_figures(results, output: Path) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    from aegis import plotting
    from aegis.paths import slugify
    from aegis.telescopes import load_telescopes

    telescopes = load_telescopes()
    output.joinpath("distributions").mkdir(parents=True, exist_ok=True)
    for zoom, name in ((False, "population"), (True, "candidates")):
        if results.predictions.empty or (zoom and not results.predictions["detectable_both"].any()):
            continue
        figure = plotting.scatter_plot(results, telescopes, zoom=zoom, others=10 if zoom else 0, return_figure=True)
        path = output / f"{name}.pdf"
        print(f"Writing to {path}...")
        figure.savefig(path)
        plt.close(figure)
    for name, draws in results.draws.items():
        figure = plotting.plot_target_distribution(name, draws)
        path = output / "distributions" / f"{slugify(name)}.pdf"
        print(f"Writing to {path}...")
        figure.savefig(path)
        plt.close(figure)


def main(argv: list[str] | None = None) -> int:
    from aegis.archive import ArchiveError

    try:
        return _main(argv)
    except (ArchiveError, LookupError, FileExistsError, ValueError) as error:
        raise SystemExit(f"aegis: {error}") from None


def _main(argv: list[str] | None = None) -> int:
    arguments = build_parser().parse_args(argv)

    if arguments.command == "fetch":
        from aegis import archive
        output = arguments.output or paths.data_dir()
        path = archive.download_latest_catalog(output, label=arguments.label, overwrite=arguments.overwrite,
                                               criteria=None if arguments.no_cuts else "paper")
        print(f"Saved {path}")
    elif arguments.command == "planets":
        from aegis import pipeline
        from aegis.montecarlo import MonteCarloConfig
        if arguments.figures and arguments.output is None:
            raise SystemExit("aegis planets: --figures needs --output")
        results = pipeline.predict_planets(
            arguments.names, catalog=arguments.catalog, output=arguments.output,
            config=MonteCarloConfig(samples=arguments.samples, seed=arguments.seed),
            skip_incomplete=arguments.skip_incomplete)
        print(format_planet_summary(results))
        for name in results.summary["planets_without_escaping_emission"]:
            print(f"{name}: no draw escapes the stellar wind (maximum frequency below the plasma frequency)")
        for name, reasons in results.summary["skipped"].items():
            print(f"{name}: skipped ({'; '.join(reasons)})")
        if arguments.figures:
            _draw_prediction_figures(results, arguments.output)
    elif arguments.command == "wind":
        from aegis import pipeline
        pipeline.compute_winds(arguments.catalog, arguments.output)
    elif arguments.command == "predict":
        from aegis import pipeline
        from aegis.montecarlo import MonteCarloConfig
        config = MonteCarloConfig(samples=arguments.samples, seed=arguments.seed)
        if arguments.latest:
            if arguments.catalog or arguments.winds:
                raise SystemExit("aegis predict: --latest cannot be combined with --catalog or --winds")
            results = pipeline.predict_latest(config=config, output=arguments.output)
        else:
            results = pipeline.predict(arguments.catalog, arguments.winds, arguments.output, config)
        if arguments.figures:
            _draw_prediction_figures(results, arguments.output)
    elif arguments.command == "reproduce":
        import json

        from aegis.reproduce import ReproductionOptions, reproduce
        summary = reproduce(ReproductionOptions(output=arguments.output, full=arguments.full,
                                                samples=arguments.samples, seed=arguments.seed,
                                                typefileplot=arguments.typefileplot))
        print(json.dumps(summary, indent=2))
    elif arguments.command == "publish-catalog":
        from aegis.site import publish_radio_catalog
        publish_radio_catalog(arguments.source, arguments.output or paths.repository_path() / "docs",
                              boolcheckphys=arguments.check_physicality)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
